"""Refit GSE185616 using numeric sample IDs from two GEO metadata sources."""

import csv, gzip, json, os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ROOT = Path(__file__).resolve().parents[1]
IN = ROOT / "input"
ARCH = ROOT / "archive"
RES = ROOT / "results"
RES.mkdir(exist_ok=True)


def geo_labels():
    def val(line):
        return line.split(" = ", 1)[1].strip()

    soft = {}
    with open(IN / "GSE185616_family_labels.txt", "rt", encoding="utf8") as h:
        for line in h:
            if line.startswith("^SAMPLE = "):
                gsm = val(line)
            if line.startswith("!Sample_title = "):
                title = val(line)
            if line.startswith("!Sample_description = "):
                key = val(line)
                assert key.isdigit() and key not in soft
                soft[key] = (gsm, title)
    with open(IN / "GSE185616_series_matrix_labels.txt", "rt", encoding="utf8") as h:
        data = {
            r[0]: r[1:]
            for r in csv.reader(h, delimiter="\t")
            if r
            and r[0]
            in {"!Sample_title", "!Sample_geo_accession", "!Sample_description"}
        }
    ids = data["!Sample_description"]
    assert len(ids) == len(set(ids)) == len(set(data["!Sample_geo_accession"])) == 30
    mat = dict(
        zip(
            ids,
            zip(data["!Sample_geo_accession"], data["!Sample_title"], strict=True),
            strict=True,
        )
    )
    assert mat == soft
    return soft


def group(title):
    if title.startswith("Healthy db/m control "):
        return "Control"
    if title.startswith("UNx db/db LacZAAV "):
        return "DKD"
    if title.startswith("UNx db/db ReninAAV "):
        return "DKD_HTN"
    raise ValueError(title)


def inputs():
    labels = geo_labels()
    with gzip.open(IN / "GSE185616_gene_counts.txt.gz", "rt") as h:
        header = h.readline().split()
    assert set(header) == set(labels) and len(header) == 30
    x = pd.read_csv(IN / "GSE185616_gene_counts.txt.gz", sep=r"\s+", index_col=0)
    assert x.columns.tolist() == header and x.shape == (55536, 30)
    assert x.index.is_unique and (x.to_numpy() >= 0).all()
    x = x[(x >= 10).sum(axis=1) >= 5]
    assert len(x) == 15585
    orth = pd.read_csv(
        IN / "frozen_ortholog_rows.tsv", sep="\t", index_col=0, keep_default_na=False
    )
    assert orth.index.is_unique and orth.human_symbol.is_unique and len(orth) == 12854
    x = x.loc[orth.index].copy()
    x.index = orth.human_symbol
    samples = []
    for numeric_id in header:
        gsm, title = labels[numeric_id]
        samples.append([numeric_id, gsm, group(title), title])
    m = pd.DataFrame(
        samples, columns=["numeric_id", "gsm", "group", "title"]
    ).set_index("numeric_id")
    m["included"] = m.group != "DKD_HTN"
    assert m.group.value_counts().to_dict() == dict(DKD=13, Control=12, DKD_HTN=5)
    m.to_csv(RES / "mouse_samples.tsv", sep="\t")
    return x, m


def fit(x, m):
    typed = m[["group"]]
    typed = typed[typed.group.isin(["Control", "DKD"])]
    counts = x.loc[:, typed.index].T.astype(int)
    assert counts.index.equals(typed.index) and len(counts) == 25
    print("Fitting GSE185616", counts.shape, flush=True)
    des = DeseqDataSet(counts=counts, metadata=typed, design="~group", n_cpus=4)
    des.deseq2()
    test = DeseqStats(des, contrast=["group", "DKD", "Control"], n_cpus=4)
    test.summary()
    result = test.results_df.copy()
    result.to_csv(RES / "mouse_DE.tsv", sep="\t")
    assert result.index.is_unique and np.isfinite(result.log2FoldChange).all()
    return result.log2FoldChange


def main():
    x, m = inputs()
    lfc = fit(x, m)
    ranked = lfc.rename("log2fc").rename_axis("gene").sort_values(ascending=False)
    ranked.to_csv(RES / "mouse_ranked.tsv", sep="\t")
    counts = pd.read_csv(RES / "mouse_ranked.tsv", sep="\t", keep_default_na=False)
    assert len(counts) == 12854
    assert not counts.gene.str.upper().duplicated().any()
    rows = [
        dict(gene=k.strip().upper(), value=float(v))
        for k, v in counts.itertuples(index=False, name=None)
    ]
    (RES / "mouse_payload.json").write_bytes(
        json.dumps(
            {"data": rows}, ensure_ascii=False, allow_nan=False, separators=(",", ":")
        ).encode()
    )
    submitted = json.loads((ARCH / "GSE185616/request_payload.json").read_bytes())[
        "data"
    ]
    stored = {r["gene"]: r["value"] for r in submitted}
    assert set(stored) == {r["gene"] for r in rows}
    err = max(abs(stored[r["gene"]] - r["value"]) for r in rows)
    print("Maximum absolute difference from archived mouse log2 fold changes:", err)
    assert err < 1e-6, "Mouse refit differs from archived profile"


if __name__ == "__main__":
    main()
