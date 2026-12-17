"""Prepare deterministic ranked profiles that fit the public PyropDB API.

The API gateway rejects the unfiltered 30,906-gene GSE96804 payload with HTTP
413. For this microarray only, we therefore apply an outcome-independent,
expression filter: retain the 20,000 genes with the highest mean
log2 expression across all 61 samples, then rank those genes by the original
DKD-versus-control log2 fold change. The human RNA-seq profile already underwent
low-expression filtering and fit the API, so it is copied without further
gene removal.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import GEOparse
import pandas as pd


BASE = Path(__file__).resolve().parent / "work"
PROFILE_DIR = BASE / "04_ranked_profiles"
OUT_DIR = PROFILE_DIR / "api_inputs"
TOP_EXPRESSED_GSE96804 = 20_000


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_gse96804_mean_expression() -> pd.Series:
    gse = GEOparse.get_GEO(
        filepath=str(BASE / "01_metadata/GSE96804_family.soft.gz"), silent=True
    )
    sample_ids = sorted(gse.gsms)
    first = gse.gsms[sample_ids[0]].table
    expression = pd.DataFrame({"ID_REF": first["ID_REF"].values})
    for sample_id in sample_ids:
        table = gse.gsms[sample_id].table
        if len(table) != len(expression):
            raise ValueError(f"Probe-count mismatch for {sample_id}")
        expression[sample_id] = table["VALUE"].values

    platform = gse.gpls["GPL17586"].table[["ID", "gene_assignment"]].copy()
    platform.columns = ["ID_REF", "gene_assignment"]

    def symbol_from_assignment(value: object) -> str | None:
        if pd.isna(value) or value == "---":
            return None
        parts = str(value).split(" // ")
        return parts[1].strip().upper() if len(parts) >= 2 else None

    platform["gene"] = platform["gene_assignment"].map(symbol_from_assignment)
    mapped = expression.merge(platform[["ID_REF", "gene"]], on="ID_REF", how="left")
    mapped = mapped.dropna(subset=["gene"])
    gene_expression = mapped.groupby("gene")[sample_ids].median()
    return gene_expression.mean(axis=1).rename("mean_log2_expression")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    audit_rows: list[dict[str, object]] = []

    original_96804 = PROFILE_DIR / "ranked_GSE96804.tsv"
    ranks = pd.read_csv(original_96804, sep="\t")
    ranks.columns = ["gene", "log2fc"]
    ranks["gene"] = ranks["gene"].astype(str).str.strip().str.upper()
    means = build_gse96804_mean_expression()
    joined = ranks.merge(means, left_on="gene", right_index=True, how="inner")
    selected = joined.nlargest(TOP_EXPRESSED_GSE96804, "mean_log2_expression")
    selected = selected.sort_values("log2fc", ascending=False, kind="mergesort")
    out_96804 = OUT_DIR / "ranked_GSE96804_api.tsv"
    selected[["gene", "log2fc"]].to_csv(out_96804, sep="\t", index=False)
    joined[["gene", "log2fc", "mean_log2_expression"]].to_csv(
        OUT_DIR / "GSE96804_expression_filter_audit.tsv", sep="\t", index=False
    )
    audit_rows.append(
        {
            "dataset": "GSE96804",
            "source_rows": len(ranks),
            "mapped_expression_rows": len(joined),
            "submitted_rows": len(selected),
            "filter": "top 20,000 genes by mean log2 expression across all samples",
            "outcome_independent": True,
            "source_sha256": sha256(original_96804),
            "submitted_sha256": sha256(out_96804),
        }
    )

    copies = {
        "GSE199838": PROFILE_DIR / "ranked_GSE199838.tsv",
    }
    for dataset, source in copies.items():
        data = pd.read_csv(source, sep="\t")
        data.columns = ["gene", "log2fc"]
        output = OUT_DIR / f"ranked_{dataset}_api.tsv"
        data.to_csv(output, sep="\t", index=False)
        audit_rows.append(
            {
                "dataset": dataset,
                "source_rows": len(data),
                "mapped_expression_rows": len(data),
                "submitted_rows": len(data),
                "filter": "none beyond existing preprocessing and identifier mapping",
                "outcome_independent": True,
                "source_sha256": sha256(source),
                "submitted_sha256": sha256(output),
            }
        )

    audit = pd.DataFrame(audit_rows)
    audit.to_csv(OUT_DIR / "api_input_audit.tsv", sep="\t", index=False)
    (OUT_DIR / "api_input_policy.json").write_text(
        json.dumps(
            {
                "reason": "Public API gateway returned HTTP 413 for the complete 30,906-gene GSE96804 JSON payload.",
                "GSE96804_rule": "Retain the 20,000 genes with the highest across-sample mean log2 expression before ranking by log2 fold change.",
                "sampling": False,
                "selection_uses_case_control_effect": False,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(audit.to_string(index=False))


if __name__ == "__main__":
    main()
