"""Independent local diagnostic against the archived mouse responses.
GSEApy settings here are explicit and are not asserted to be the server configuration.
"""

import pandas as pd
import gseapy as gp
from replay import B, parse, write, TERMS


def main():
    genesets = {}
    for line in (
        (B / "input/public_annotations_20261215.gmt")
        .read_text(encoding="utf8")
        .splitlines()
    ):
        k, _, *genes = line.split("\t")
        genesets[k] = genes
    records = []
    ds = "GSE185616"
    scores, terms = parse(ds)
    frame = pd.DataFrame(list(scores.items()), columns=["gene", "value"])
    fit = gp.prerank(
        rnk=frame,
        gene_sets=genesets,
        outdir=None,
        min_size=5,
        max_size=500,
        permutation_num=1000,
        weight=1,
        ascending=False,
        threads=2,
        seed=42,
        no_plot=True,
        verbose=False,
    )
    res = fit.res2d.set_index("Term")
    for k in TERMS:
        a = terms[k]
        loc = res.loc[k]
        hit = (
            abs(loc["NES"]) > 1 and loc["NOM p-val"] < 0.05 and loc["FDR q-val"] < 0.25
        )
        same_genes = set(loc["Lead_genes"].split(";")) == set(
            a["Lead_genes"].split(";")
        )
        records.append(
            {
                "comparison": ds,
                "term": k,
                "server_ES": a["ES"],
                "local_ES": loc["ES"],
                "server_NES": a["NES"],
                "local_NES": loc["NES"],
                "server_P": a["NOM p-val"],
                "local_P": loc["NOM p-val"],
                "server_FDR": a["FDR q-val"],
                "local_FDR": loc["FDR q-val"],
                "server_joint": a["joint_significant"],
                "local_joint": hit,
                "same_leading_edge": same_genes,
                "local_hits": loc["Tag %"],
                "server_hits": a["Tag %"],
            }
        )
    write("local_GSEA_check.tsv", records)
    for d in records:
        print(
            d["comparison"],
            d["term"],
            round(d["local_NES"], 4),
            d["local_joint"],
            d["same_leading_edge"],
        )
        assert (
            abs(d["server_ES"] - d["local_ES"]) < 1e-8
            and d["local_joint"] == d["server_joint"]
            and d["same_leading_edge"]
            and d["server_hits"] == d["local_hits"]
        )


if __name__ == "__main__":
    main()
