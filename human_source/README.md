# Rebuild the two human ranked profiles

The archived workflow already includes the profiles used by PyropDB. To reproduce them from primary inputs, use Python 3.12 and start in the repository root.

1. Create a directory named `geo` and save these two public files in it without decompressing or renaming them.

   - [GSE96804_family.soft.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96804/soft/GSE96804_family.soft.gz)
   - [GSE199838_all_genes.xls.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199838/suppl/GSE199838_all_genes.xls.gz)

2. Run the following in an isolated environment.

```bash
python -m pip install -r human_source/requirements.txt
python human_source/rebuild.py geo
```

You may replace `geo` with the path to an existing folder. The script checks both files against [input_sha256.txt](input_sha256.txt) before copying them to `human_source/work/01_metadata/`. It makes no online requests.

- [01_microarray.py](01_microarray.py) maps GSE96804 probes to genes, fits the sex-adjusted linear model and computes moderated statistics in Python.
- [02_rnaseq.py](02_rnaseq.py) fits the exploratory GSE199838 contrast with PyDESeq2.
- [03_rank.py](03_rank.py) selects the 20,000 genes with the highest mean expression in GSE96804 and retains all 16,442 ranked genes in GSE199838.

The resulting tables appear in `human_source/work/04_ranked_profiles/api_inputs/`. The script verifies gene coverage and compares the fold changes with the two stored API requests. It reports exact table digest matches separately from the numeric comparison, since line endings and numeric libraries can affect file hashes.
