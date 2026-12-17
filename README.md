# PyropDB

**A manually curated knowledgebase of genetic and chemical regulators of pyroptosis and their disease associations**

[Open PyropDB](https://pyropdb.scbdd.com/) · [Database downloads](https://pyropdb.scbdd.com/download) · [API documentation](https://pyropdb.scbdd.com/api-docs) · [Case study figure](docs/assets/Fig5.pdf)

PyropDB links regulatory roles to the species, disease, experimental model and publication that support each annotation. The study snapshot covers 1,124 publications, 801 gene records across six named species, 1,741 chemical records and 119 associations involving 94 diseases.

![PyropDB workflow from literature curation to role-specific enrichment in diabetic kidney disease and retrieval of 16 records for 12 genes.](docs/assets/overview.svg)

## Explore the diabetic kidney disease case study

Open [docs/index.html](docs/index.html) in a browser after downloading the repository. Select a gene to see its fold changes, the datasets in which it entered the driver leading edge and the corresponding PyropDB records. The page works offline. Links to the live database and original studies require internet access.

| GEO study | Tissue | DKD | Controls | Ranked genes |
| --- | --- | ---: | ---: | ---: |
| [GSE96804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96804) | Human glomeruli | 41 | 20 | 20,000 |
| [GSE199838](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199838) | Human kidney tissue, exploratory | 3 | 3 | 16,442 |
| [GSE185616](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185616) | Mouse renal cortex | 13 | 12 | 12,854 human ortholog labels |

We tested four gene sets in each ranked profile. Only the mouse marker set met all three enrichment criteria (NES −1.542, nominal *P* = 0.028, FDR *q* = 0.023). We separately screened the driver leading edges for genes recurring in at least two datasets. Nine genes recurred in the two human datasets, one in GSE96804 and GSE185616, and two in GSE199838 and GSE185616.

Queries for these 12 genes returned 16 PyropDB records. For example, **KLF6** appeared in the two human driver leading edges. [Record 183](https://pyropdb.scbdd.com/pyr/api/v1/genes/KLF6) links it to a different renal condition. [Gao et al. (2022)](https://doi.org/10.1097/SHK.0000000000001881) reported that KLF6 promoted renal tubular epithelial cell pyroptosis in sepsis-associated acute kidney injury.

[Enrichment results](docs/assets/api_enrichment_summary.tsv) · [Leading edges and fold changes](docs/assets/api_driver_consensus_genes.tsv) · [Evidence index](docs/assets/api_gene_evidence_records.tsv) · [Fig. 5 source data](docs/assets/Fig5_source_data.tsv)

## Reproduce the results

Run the commands from the repository root with Python 3.12. All workflows read local files and leave the archived requests and responses untouched. Each run replaces its generated outputs.

### Replay the saved results

```bash
python run.py --archive-only
```

This uses only the Python standard library. It verifies input checksums, reads the three saved API responses, identifies recurrent driver genes and joins them to the archived evidence index. Look in `results/` for three TSV tables, the two original human driver plots and `overlap.json`.

### Refit the mouse model and generate Fig. 5

In a fresh virtual environment, run

```bash
python -m pip install -r requirements.txt
python run.py --plot
```

The workflow joins GEO sample labels to count columns, fits the DKD versus control contrast with PyDESeq2, compares the ranking with the archived input and runs an independent GSEApy check. It renders Fig. 5 as PDF, SVG and PNG. Arial reproduces the original typography. The script uses a substitute font for previews if Arial is unavailable.

- `python run.py` runs the same workflow without drawing the figure.
- `python run.py --archive-only --plot` draws Fig. 5 from the saved results without refitting the model. Install the plotting dependencies first.
- To rebuild the human rankings from the original GEO downloads, follow the [human preprocessing instructions](human_source/README.md).

## Files and provenance

| Location | Contents |
| --- | --- |
| [scripts/](scripts/) | Mouse differential expression, saved API replay, an independent enrichment check and figure code |
| [human_source/](human_source/) | Optional human microarray and RNA sequencing analyses |
| [archive/](archive/) | Aggregate ranked profiles, website responses and a compact index of gene records |
| [input/](input/) | Mouse counts, matching sample labels, retained ortholog rows and public gene sets |
| [docs/](docs/) | Interactive companion page, figure and reference tables |
| [sources.tsv](sources.tsv) | Source URLs, query dates and original GEO file checksums |
| [environment.txt](environment.txt) | Python packages used to test both workflows on Windows |

See [Methods and data provenance](METHODS.md) for sample selection, ranking, thresholds, validation and data reuse. This repository covers the DKD case study and Fig. 5. The live knowledgebase and its API are hosted at [pyropdb.scbdd.com](https://pyropdb.scbdd.com/).
