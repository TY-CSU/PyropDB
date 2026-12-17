"""Offline recomputation of the cross-dataset summaries from archived PyropDB outputs."""

import base64, csv, json, hashlib, itertools, math
from pathlib import Path
from collections import Counter

B = Path(__file__).resolve().parents[1]
R = B / "results"
A = B / "archive"
DS = ["GSE96804", "GSE199838", "GSE185616"]
TERMS = ["driver", "all", "suppressor", "marker"]


def read(file):
    return json.loads(file.read_bytes())


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write(name, table):
    assert table
    with (R / name).open("w", encoding="utf8", newline="") as f:
        dst = csv.DictWriter(
            f, delimiter="\t", fieldnames=list(table[0]), lineterminator="\n"
        )
        dst.writeheader()
        dst.writerows(table)


def parse(ds):
    src = A / ds
    info = read(src / "request_metadata.json")
    assert digest(src / "request_payload.json") == info["request_sha256"]
    resp = read(src / "response_raw.json")
    assert digest(src / "response_raw.json") == info["response_sha256"]
    assert resp["status"] == "success"
    current = ds
    submitted = read(src / "request_payload.json")["data"]
    scores = {v["gene"]: v["value"] for v in submitted}
    assert (
        len(scores)
        == len(submitted)
        == {"GSE96804": 20000, "GSE199838": 16442, "GSE185616": 12854}[current]
    )
    assert all(math.isfinite(v) for v in scores.values())
    assert all(a >= b for a, b in zip(list(scores.values()), list(scores.values())[1:]))
    terms = {}
    for vals, image in zip(resp["dataframe"], resp["images"], strict=True):
        t = {"dataset": current, **dict(zip(resp["columns"], vals, strict=True))}
        term = t["Term"]
        assert term not in terms and term in TERMS
        assert set(t["Lead_genes"].split(";")) <= set(scores)
        assert len(t["Lead_genes"].split(";")) == int(t["Tag %"].split("/")[0])
        t["joint_significant"] = (
            abs(t["NES"]) > 1 and t["NOM p-val"] < 0.05 and t["FDR q-val"] < 0.25
        )
        terms[term] = t
        if current in DS[:2] and term == "driver":
            (R / current).mkdir(exist_ok=True)
            img = base64.b64decode(image.split(",", 1)[1])
            assert hashlib.sha256(img).hexdigest() == info["image_sha256"][term]
            (R / current / "driver.jpg").write_bytes(img)
    assert set(terms) == set(TERMS)
    return scores, terms


def common(profiles):
    driver = [set(p[1]["driver"]["Lead_genes"].split(";")) for p in profiles]
    seen = Counter(g for st in driver for g in st)
    out = []
    for k in sorted(seen, key=lambda g: (-seen[g], g)):
        if seen[k] < 2:
            continue
        row = {
            "gene": k,
            "datasets_present": ";".join(d for j, d in enumerate(DS) if k in driver[j]),
            "dataset_count": seen[k],
        }
        for i, d in enumerate(DS):
            row[d + "_leading_edge"] = k in driver[i]
            row[d + "_log2FC"] = profiles[i][0].get(k, "")
        out.append(row)
    return out, driver


def main():
    R.mkdir(exist_ok=True)
    profiles = [parse(n) for n in DS]
    recurrent, sets = common(profiles)
    enrichment = [t for _, terms in profiles for t in terms.values()]
    write("api_enrichment_summary.tsv", enrichment)
    write("api_driver_consensus_genes.tsv", recurrent)
    evidence = []
    with (A / "gene_hits/sources.tsv").open(encoding="utf8") as h:
        hits = {r["symbol"]: r for r in csv.DictReader(h, delimiter="\t")}
    assert set(hits) == {r["gene"] for r in recurrent}
    for entry in recurrent:
        gene = entry["gene"]
        records = read(A / "gene_hits" / (gene + ".json"))
        assert len(records) == int(hits[gene]["records"])
        for i, r in enumerate(records, 1):
            assert r["symbol"].upper() == gene
            evidence.append(
                dict(
                    gene=gene,
                    id=r["id"],
                    record_index=i,
                    role=r["role"],
                    species=r["species"],
                    disease=r["disease"],
                    confidence=r["confidence"],
                    api_url=hits[gene]["url"],
                )
            )
    assert len({r["id"] for r in evidence}) == len(evidence)
    write("api_gene_evidence_records.tsv", evidence)
    summary = {
        "joint_hits": [
            [r["dataset"], r["Term"]] for r in enrichment if r["joint_significant"]
        ],
        "at_least_two": len(recurrent),
        "all_three": sorted(set.intersection(*sets)),
        "pairs": {
            DS[i] + " + " + DS[j]: sorted(sets[i] & sets[j])
            for i, j in itertools.combinations(range(3), 2)
        },
        "gene_records": len(evidence),
    }
    (R / "overlap.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf8"
    )
    print(
        f"{len(enrichment)} gene-set results, {len(recurrent)} recurrent genes, {len(evidence)} PyropDB records."
    )


if __name__ == "__main__":
    main()
