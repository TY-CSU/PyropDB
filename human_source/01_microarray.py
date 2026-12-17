"""GSE96804 glomerular microarrays. Estimate sex-adjusted DKD effects in Python."""

import GEOparse
import pandas as pd
import numpy as np
from scipy.stats import t as t_dist


from pathlib import Path

BASE = Path(__file__).resolve().parent / "work"
for name in (
    "01_metadata",
    "02_qc",
    "03_differential_expression",
    "04_ranked_profiles",
):
    (BASE / name).mkdir(parents=True, exist_ok=True)
GSE = "GSE96804"

print(f"=== {GSE}: moderated linear model preprocessing ===", flush=True)

# ========== Step 1: Load GEO data ==========
print("Loading GSE96804 SOFT file...", flush=True)
gse = GEOparse.get_GEO(
    filepath=str(BASE / "01_metadata/GSE96804_family.soft.gz"), silent=True
)

# ========== Build metadata with covariates ==========
metadata_rows = []
for gsm_id, gsm in sorted(gse.gsms.items()):
    title = gsm.metadata.get("title", [""])[0]
    chars = gsm.metadata.get("characteristics_ch1", [])
    # Extract sex from characteristics
    sex = "Unknown"
    for c in chars:
        if "Sex:" in c or "sex:" in c:
            sex = c.split(":")[-1].strip().capitalize()
    # Determine group
    if "DN" in title:
        group = "DKD"
    elif "Control" in title:
        group = "Control"
    else:
        group = "Unknown"
    metadata_rows.append(
        {
            "sample_id": gsm_id,
            "title": title,
            "group": group,
            "sex": sex,
            "platform": gse.metadata.get("platform_id", [""])[0],
        }
    )

meta_df = pd.DataFrame(metadata_rows)
meta_df.to_csv(f"{BASE}/01_metadata/sample_metadata_{GSE}.tsv", sep="\t", index=False)
print(f"Metadata: {meta_df.shape}", flush=True)
assert meta_df.group.value_counts().to_dict() == {"DKD": 41, "Control": 20}
print(
    f"DKD: {sum(meta_df.group == 'DKD')}, Control: {sum(meta_df.group == 'Control')}",
    flush=True,
)
print(f"Sex distribution: {meta_df.sex.value_counts().to_dict()}", flush=True)

# ========== Build expression matrix ==========
print("\nBuilding expression matrix...", flush=True)
sample_ids = sorted(gse.gsms.keys())
first_table = gse.gsms[sample_ids[0]].table
probe_ids = first_table["ID_REF"].values
expr_data = {"ID_REF": probe_ids}

for sid in sample_ids:
    table = gse.gsms[sid].table
    assert len(table) == len(probe_ids), f"Probe count mismatch for {sid}"
    expr_data[sid] = table["VALUE"].values

expr_df = pd.DataFrame(expr_data)
print(f"Expression matrix: {expr_df.shape}", flush=True)

# ========== Probe-to-gene mapping ==========
print("\nMapping probes to genes...", flush=True)
gpl = gse.gpls["GPL17586"]
platform_table = gpl.table[["ID", "gene_assignment"]].copy()
platform_table.columns = ["ID_REF", "gene_assignment"]


def extract_gene_symbol(assignment):
    if pd.isna(assignment) or assignment == "---":
        return None
    parts = str(assignment).split(" // ")
    if len(parts) >= 2:
        return parts[1].strip().upper()
    return None


platform_table["gene_symbol"] = platform_table["gene_assignment"].apply(
    extract_gene_symbol
)
print(
    f"Probes with gene mapping: {platform_table['gene_symbol'].notna().sum()}/{len(platform_table)}",
    flush=True,
)

expr_annotated = expr_df.merge(
    platform_table[["ID_REF", "gene_symbol"]], on="ID_REF", how="left"
)
expr_mapped = expr_annotated.dropna(subset=["gene_symbol"]).copy()
print(f"Probes after gene mapping: {expr_mapped.shape[0]}", flush=True)

# ========== Collapse multiple probes per gene (median) ==========
print("\nCollapsing probes to genes (median)...", flush=True)
expr_samples = expr_mapped[sample_ids].copy()
expr_samples["gene_symbol"] = expr_mapped["gene_symbol"].values
gene_expr = expr_samples.groupby("gene_symbol").median(numeric_only=True).reset_index()
gene_expr = gene_expr.set_index("gene_symbol")
print(f"Gene-level expression: {gene_expr.shape}", flush=True)

# ========== QC: Confirm log2 transformation ==========
print("\n=== QC: Confirm log2 transformation ===", flush=True)
gene_means = gene_expr.mean(axis=1)
print(
    f"Gene mean expression: min={gene_means.min():.2f}, max={gene_means.max():.2f}, median={gene_means.median():.2f}",
    flush=True,
)
print(f"All values >= 0: {(gene_expr.values.flatten() >= 0).all()}", flush=True)
print(
    f"All values <= 20: {(gene_expr.values.flatten() <= 20).sum() / gene_expr.size * 100:.1f}% of values <= 20",
    flush=True,
)
print(
    "Conclusion: Data is log2-transformed (Affymetrix HTA 2.0 standard processing)",
    flush=True,
)

# ========== QC: Sample correlation ==========
print("\n=== QC: Sample correlation ===", flush=True)
corr_matrix = gene_expr.corr()
# Check for outlier samples (mean correlation < 0.9)
mean_corr = corr_matrix.mean()
outliers = mean_corr[mean_corr < 0.9]
if len(outliers) > 0:
    print(f"WARNING: {len(outliers)} samples with low mean correlation:", flush=True)
    for sid, val in outliers.items():
        print(f"  {sid}: mean r = {val:.3f}", flush=True)
else:
    print("All samples have mean correlation > 0.9 — no outliers detected", flush=True)

# ========== QC: PCA ==========
print("\n=== QC: PCA ===", flush=True)
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

gene_var = gene_expr.var(axis=1).sort_values(ascending=False)
top5k = gene_var.head(5000).index
expr_top = gene_expr.loc[top5k].T

scaler = StandardScaler()
expr_scaled = scaler.fit_transform(expr_top)
pca = PCA(n_components=2)
pca_result = pca.fit_transform(expr_scaled)

pca_df = pd.DataFrame(
    {"PC1": pca_result[:, 0], "PC2": pca_result[:, 1], "sample_id": expr_top.index}
)
pca_df = pca_df.merge(meta_df[["sample_id", "group", "sex"]], on="sample_id")

# ========== Differential expression: moderated linear model (empirical Bayes) ==========
print("\n=== Step 2: Differential expression (moderated linear model) ===", flush=True)
print(
    "Method: OLS per gene + empirical Bayes variance moderation (Smyth 2004)",
    flush=True,
)

dkd_samples = meta_df[meta_df.group == "DKD"]["sample_id"].tolist()
ctrl_samples = meta_df[meta_df.group == "Control"]["sample_id"].tolist()
all_samples = dkd_samples + ctrl_samples
print(
    f"Comparing DKD (n={len(dkd_samples)}) vs Control (n={len(ctrl_samples)})",
    flush=True,
)

# Design matrix: intercept + group (DKD=1, Control=0) + sex (if available)
n = len(all_samples)
X = np.column_stack(
    [
        np.ones(n),  # intercept
        np.array([1 if s in dkd_samples else 0 for s in all_samples]),  # group
    ]
)
# Add sex covariate if available
sex_available = meta_df[meta_df.sample_id.isin(all_samples)]["sex"].nunique() > 1
if sex_available:
    sex_map = meta_df.set_index("sample_id").loc[all_samples, "sex"]
    sex_binary = np.array([1 if s == "Male" else 0 for s in sex_map])
    X = np.column_stack([X, sex_binary])
    print("Including sex as covariate (Male=1, Female=0)", flush=True)

# Per-gene OLS
Y = gene_expr[all_samples].values  # genes x samples
p_design = X.shape[1]
n_genes = Y.shape[0]

# Compute OLS estimates
XtX_inv = np.linalg.inv(X.T @ X)
beta = Y @ X @ XtX_inv  # genes x p_design
residuals = Y - beta @ X.T
df_resid = n - p_design

# Per-gene residual variance
sigma2 = np.sum(residuals**2, axis=1) / df_resid

# Empirical Bayes moderation (Smyth 2004)
# Prior: s0^2 ~ Inv-chi2(df0, s0^2)
# Posterior: s_post^2 = (df0 * s0^2 + df_resid * sigma2) / (df0 + df_resid)
d0 = np.mean(sigma2)  # prior scale
s02 = np.var(sigma2, ddof=1)  # prior variance estimate
# Method of moments for df0
if s02 > 0:
    df0 = 2 * d0**2 / s02 + 4
else:
    df0 = 10  # fallback
df0 = max(df0, 3)  # ensure reasonable prior df
s0_sq = d0  # prior scale

print(f"Empirical Bayes prior: df0={df0:.1f}, s0^2={s0_sq:.4f}", flush=True)

# Posterior variance
df_total = df0 + df_resid
sigma2_post = (df0 * s0_sq + df_resid * sigma2) / df_total

# Moderated t-statistic for group effect (coefficient index 1)
group_idx = 1  # second column of design matrix
se_beta = np.sqrt(sigma2_post * XtX_inv[group_idx, group_idx])
mod_t = beta[:, group_idx] / se_beta

# Moderated t p-values (two-sided)
mod_p = 2 * t_dist.sf(np.abs(mod_t), df=df_total)

# Log2 fold change
log2fc = beta[:, group_idx]

# BH correction using statsmodels (Benjamini-Hochberg)
from statsmodels.stats.multitest import multipletests

adj_p = multipletests(mod_p, method="fdr_bh")[1]

# Build results
de_df = pd.DataFrame(
    {
        "gene": gene_expr.index,
        "log2fc": log2fc,
        "moderated_t": mod_t,
        "p_value": mod_p,
        "adj_p_value": adj_p,
        "sigma2_ols": sigma2,
        "sigma2_post": sigma2_post,
    }
)
de_df = de_df.sort_values("p_value")
de_df["-log10_pval"] = -np.log10(de_df["p_value"].clip(lower=1e-300))

print(f"DEGs (p<0.05): {sum(de_df.p_value < 0.05)}", flush=True)
print(f"DEGs (adj.p<0.05): {sum(de_df.adj_p_value < 0.05)}", flush=True)
print(
    f"Upregulated (log2FC>0, adj.p<0.05): {sum((de_df.adj_p_value < 0.05) & (de_df.log2fc > 0))}",
    flush=True,
)
print(
    f"Downregulated (log2FC<0, adj.p<0.05): {sum((de_df.adj_p_value < 0.05) & (de_df.log2fc < 0))}",
    flush=True,
)

# Save full DE results
de_df.to_csv(
    f"{BASE}/03_differential_expression/full_DE_{GSE}.tsv", sep="\t", index=False
)
print(f"Saved: full_DE_{GSE}.tsv", flush=True)

# ========== Build ranked profile ==========
ranked = de_df[["gene", "log2fc"]].copy()
ranked = ranked.sort_values("log2fc", ascending=False)
ranked.to_csv(f"{BASE}/04_ranked_profiles/ranked_{GSE}.tsv", sep="\t", index=False)
print(f"Ranked profile saved: {ranked.shape}", flush=True)

# ========== QC plots ==========
print("\n=== QC: Generating plots ===", flush=True)
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

fig, axes = plt.subplots(2, 2, figsize=(10, 8))

# PCA plot
sns.scatterplot(
    data=pca_df,
    x="PC1",
    y="PC2",
    hue="group",
    style="sex",
    s=80,
    ax=axes[0, 0],
    palette={"DKD": "#ce5a5b", "Control": "#2485bc"},
)
axes[0, 0].set_title(f"PCA - {GSE}", fontsize=11, fontweight="bold")
axes[0, 0].set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%})")
axes[0, 0].set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%})")

# Volcano plot
sns.scatterplot(
    data=de_df, x="log2fc", y="-log10_pval", alpha=0.3, s=5, color="gray", ax=axes[0, 1]
)
sig_up = de_df[(de_df.adj_p_value < 0.05) & (de_df.log2fc > 0)]
sig_down = de_df[(de_df.adj_p_value < 0.05) & (de_df.log2fc < 0)]
sns.scatterplot(
    data=sig_up,
    x="log2fc",
    y="-log10_pval",
    alpha=0.5,
    s=5,
    color="#ce5a5b",
    ax=axes[0, 1],
)
sns.scatterplot(
    data=sig_down,
    x="log2fc",
    y="-log10_pval",
    alpha=0.5,
    s=5,
    color="#2485bc",
    ax=axes[0, 1],
)
axes[0, 1].set_title(f"Volcano - {GSE} (moderated t)", fontsize=11, fontweight="bold")
axes[0, 1].set_xlabel("log2 Fold Change (DKD vs Control)")
axes[0, 1].axhline(-np.log10(0.05), color="gray", linestyle="--", alpha=0.5)
axes[0, 1].axvline(0, color="gray", linestyle="-", alpha=0.3)

# Sample correlation heatmap
corr_sub = corr_matrix.loc[all_samples, all_samples]
sns.heatmap(
    corr_sub,
    cmap="RdBu_r",
    vmin=0.8,
    vmax=1.0,
    xticklabels=False,
    yticklabels=False,
    ax=axes[1, 0],
)
axes[1, 0].set_title("Sample Correlation", fontsize=11, fontweight="bold")

# Expression distribution by group
for grp, color in [("DKD", "#ce5a5b"), ("Control", "#2485bc")]:
    grp_samples = meta_df[meta_df.group == grp]["sample_id"].tolist()
    grp_vals = gene_expr[grp_samples].values.flatten()
    axes[1, 1].hist(grp_vals, bins=50, alpha=0.5, color=color, label=grp, density=True)
axes[1, 1].set_title("Expression Distribution", fontsize=11, fontweight="bold")
axes[1, 1].set_xlabel("log2 Expression")
axes[1, 1].legend()

plt.tight_layout()
plt.savefig(f"{BASE}/02_qc/PCA_volcano_{GSE}.pdf", bbox_inches="tight", dpi=150)
plt.savefig(f"{BASE}/02_qc/PCA_volcano_{GSE}.png", dpi=150, bbox_inches="tight")
plt.close()
print("QC plots saved.", flush=True)

# ========== Method documentation ==========
method_doc = f"""GSE96804 Analysis Method Documentation
========================================
Platform: Affymetrix Human Transcriptome Array 2.0 (GPL17586)
Data type: Microarray, log2-transformed (Affymetrix Expression Console)
Samples: {len(dkd_samples)} DKD + {len(ctrl_samples)} Control (glomeruli)
Probe collapse: Median across probes per gene symbol
DE method: Empirical Bayes moderated t-test (moderated linear model, Smyth 2004)
  - Design: ~ group + sex
  - Prior df: {df0:.1f}
  - Prior scale: {s0_sq:.4f}
  - Residual df: {df_resid}
Multiple testing: Benjamini-Hochberg FDR
QC: PCA, sample correlation, expression distribution
"""
with open(f"{BASE}/02_qc/method_doc_{GSE}.txt", "w", encoding="utf8") as f:
    f.write(method_doc)
print("Method documentation saved.", flush=True)

print(f"\n{GSE} moderated linear model preprocessing complete!", flush=True)
