"""GSE199838 exploratory human kidney analysis using PyDESeq2 on raw counts."""

import pandas as pd
import numpy as np
import gzip


from pathlib import Path

BASE = Path(__file__).resolve().parent / "work"
for name in (
    "01_metadata",
    "02_qc",
    "03_differential_expression",
    "04_ranked_profiles",
):
    (BASE / name).mkdir(parents=True, exist_ok=True)
GSE = "GSE199838"

print(f"=== {GSE}: Exploratory analysis (PyDESeq2) ===", flush=True)

# ========== Load data ==========
print("Loading all_genes.xls.gz...", flush=True)
with gzip.open(
    f"{BASE}/01_metadata/GSE199838_all_genes.xls.gz", "rt", encoding="utf-8"
) as f:
    raw = pd.read_csv(f, sep="\t", low_memory=False)

print(f"Raw data: {raw.shape}", flush=True)
print(f"Columns: {list(raw.columns)}", flush=True)

# ========== Build metadata ==========
sample_cols = ["N-4-Y", "N-1-H", "N-2-G", "FN-1-Y", "FN-2-L", "FN-3-C"]
control_samples = ["N-4-Y", "N-1-H", "N-2-G"]
dkd_samples = ["FN-1-Y", "FN-2-L", "FN-3-C"]

metadata_rows = []
for s in control_samples:
    metadata_rows.append({"sample_id": s, "group": "Control", "dataset": GSE})
for s in dkd_samples:
    metadata_rows.append({"sample_id": s, "group": "DKD", "dataset": GSE})

meta_df = pd.DataFrame(metadata_rows)
meta_df.to_csv(f"{BASE}/01_metadata/sample_metadata_{GSE}.tsv", sep="\t", index=False)
print(f"Metadata: {meta_df.shape}", flush=True)

# ========== Verify data is raw counts ==========
print("\nVerifying data type...", flush=True)
for col in sample_cols:
    vals = raw[col].dropna()
    all_int = (vals == vals.round(0)).all()
    all_nonneg = (vals >= 0).all()
    assert all_int and all_nonneg and len(vals) == len(raw)
    print(
        f"  {col}: all_integer={all_int}, all_nonneg={all_nonneg}, max={vals.max():.0f}",
        flush=True,
    )
print(
    "Conclusion: Sample columns contain raw counts → DESeq2 is appropriate", flush=True
)

# ========== Save author DE stats ==========
print("\nSaving author-provided DE statistics...", flush=True)
coding = raw[raw["gene_type"] == "protein_coding"].copy()
author_de = coding[
    ["gene", "gene_type", "log2(Fold_change)", "p-value", "q-value"]
].copy()
author_de.columns = [
    "gene",
    "gene_type",
    "author_log2fc",
    "author_pvalue",
    "author_qvalue",
]
author_de.to_csv(
    f"{BASE}/03_differential_expression/full_DE_{GSE}_author.tsv", sep="\t", index=False
)
print(f"Author DE stats saved: {author_de.shape}", flush=True)

# ========== Low-expression filtering ==========
print("\nLow-expression filtering...", flush=True)
count_matrix = raw[["gene"] + sample_cols].copy()
count_matrix = count_matrix.set_index("gene")
# Filter: >= 10 counts in at least 2 samples (small dataset, lenient)
min_count = 10
min_samples = 2
keep_mask = (count_matrix >= min_count).sum(axis=1) >= min_samples
count_filtered = count_matrix[keep_mask].copy()
print(
    f"Genes before filter: {count_matrix.shape[0]}, after: {count_filtered.shape[0]}",
    flush=True,
)

# ========== QC: Library size, PCA ==========
print("\n=== QC ===", flush=True)
lib_sizes = count_filtered.sum(axis=0)
print(f"Library sizes: {lib_sizes.to_dict()}", flush=True)

# PCA
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

gene_var = count_filtered.var(axis=1).sort_values(ascending=False)
top1k = gene_var.head(1000).index
expr_top = count_filtered.loc[top1k].T
scaler = StandardScaler()
expr_scaled = scaler.fit_transform(np.log2(expr_top + 1))
pca = PCA(n_components=2)
pca_result = pca.fit_transform(expr_scaled)

pca_df = pd.DataFrame(
    {
        "PC1": pca_result[:, 0],
        "PC2": pca_result[:, 1],
        "sample_id": sample_cols,
        "group": ["Control", "Control", "Control", "DKD", "DKD", "DKD"],
    }
)
print(
    f"PCA: Control mean PC1={pca_df[pca_df.group == 'Control']['PC1'].mean():.2f}, DKD mean PC1={pca_df[pca_df.group == 'DKD']['PC1'].mean():.2f}",
    flush=True,
)

# Sample correlation
corr = np.corrcoef(expr_scaled)
print(f"Sample correlations: min={corr.min():.3f}, mean={corr.mean():.3f}", flush=True)

# ========== DESeq2 analysis ==========
print("\n=== Running PyDESeq2 ===", flush=True)
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# Use protein-coding genes only
coding_counts = count_filtered[count_filtered.index.isin(coding["gene"])]
print(f"Protein-coding genes for DESeq2: {coding_counts.shape}", flush=True)

# Prepare metadata
sample_meta = meta_df.set_index("sample_id")
sample_meta = sample_meta.loc[coding_counts.columns]

dds = DeseqDataSet(
    counts=coding_counts.T.astype(int), metadata=sample_meta, design="~group", n_cpus=4
)

dds.deseq2()

stat_res = DeseqStats(dds, contrast=["group", "DKD", "Control"], n_cpus=4)
stat_res.summary()

de_results = stat_res.results_df.copy()
de_results.to_csv(f"{BASE}/03_differential_expression/full_DE_{GSE}.tsv", sep="\t")

print(f"DE results: {de_results.shape}", flush=True)
padj_col = "padj" if "padj" in de_results.columns else "p_adj"
if padj_col in de_results.columns:
    n_sig = (de_results[padj_col] < 0.05).sum()
    print(f"DEGs (padj<0.05): {n_sig}", flush=True)

# ========== Build ranked profile ==========
lfc_col = (
    "log2FoldChange"
    if "log2FoldChange" in de_results.columns
    else de_results.columns[0]
)
ranked = de_results[[lfc_col]].copy()
ranked.columns = ["log2fc"]
ranked.index.name = "gene"
ranked = ranked.dropna()
ranked = ranked.sort_values("log2fc", ascending=False)
ranked.to_csv(f"{BASE}/04_ranked_profiles/ranked_{GSE}.tsv", sep="\t")
print(f"Ranked profile: {ranked.shape[0]} genes", flush=True)

# ========== QC plots ==========
print("\n=== QC: Generating plots ===", flush=True)
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 3, figsize=(12, 4))

# PCA
for grp, color in [("Control", "#2485bc"), ("DKD", "#ce5a5b")]:
    mask = pca_df["group"] == grp
    axes[0].scatter(
        pca_df.loc[mask, "PC1"],
        pca_df.loc[mask, "PC2"],
        c=color,
        label=grp,
        s=80,
        alpha=0.8,
    )
axes[0].set_title(f"PCA - {GSE}", fontsize=11, fontweight="bold")
axes[0].set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%})")
axes[0].set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%})")
axes[0].legend()

# Library sizes
axes[1].bar(
    range(len(lib_sizes)), lib_sizes.values, color=["#2485bc"] * 3 + ["#ce5a5b"] * 3
)
axes[1].set_title("Library Sizes", fontsize=11, fontweight="bold")
axes[1].set_xticks(range(6))
axes[1].set_xticklabels(sample_cols, rotation=45, fontsize=7)

# Volcano
if "log2FoldChange" in de_results.columns and padj_col in de_results.columns:
    de_results["-log10padj"] = -np.log10(de_results[padj_col].clip(lower=1e-300))
    axes[2].scatter(
        de_results["log2FoldChange"],
        de_results["-log10padj"],
        s=3,
        alpha=0.3,
        color="gray",
    )
    sig = de_results[de_results[padj_col] < 0.05]
    axes[2].scatter(
        sig["log2FoldChange"], sig["-log10padj"], s=5, alpha=0.5, color="#ce5a5b"
    )
    axes[2].axhline(-np.log10(0.05), color="gray", linestyle="--", alpha=0.5)
    axes[2].set_title("Volcano - DKD vs Control", fontsize=11, fontweight="bold")
    axes[2].set_xlabel("log2FC")

plt.tight_layout()
plt.savefig(f"{BASE}/02_qc/QC_{GSE}.pdf", bbox_inches="tight", dpi=150)
plt.savefig(f"{BASE}/02_qc/QC_{GSE}.png", dpi=150, bbox_inches="tight")
plt.close()
print("QC plots saved.", flush=True)

# ========== Method documentation ==========
method_doc = f"""GSE199838 Analysis Method Documentation
========================================
Data type: Bulk RNA-seq, raw gene counts (confirmed: all integers, non-negative)
Samples: 3 DKD + 3 Control (human kidney)
Low-expression filter: >= 10 counts in >= 2 samples
  - Genes before filter: {count_matrix.shape[0]}
  - Genes after filter: {count_filtered.shape[0]}
  - Protein-coding for DESeq2: {coding_counts.shape[0]}
DE method: PyDESeq2 (Wald test, DKD vs Control)
Note: Author-provided DE statistics also preserved in full_DE_GSE199838_author.tsv
QC: PCA, library size, sample correlation, volcano
This exploratory comparison includes three cases and three controls.
Ranked profile: from DESeq2 log2FoldChange
"""
with open(f"{BASE}/02_qc/method_doc_{GSE}.txt", "w", encoding="utf8") as f:
    f.write(method_doc)
print("Method documentation saved.", flush=True)

print(f"\n{GSE} exploratory analysis complete!", flush=True)
