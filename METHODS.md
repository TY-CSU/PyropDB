# Methods and data provenance

## Ranked profiles

The signed ranking statistic is the log₂ fold change for diabetic kidney disease (DKD) versus control. Each saved enrichment request contains one aggregate value per gene. The website received the human profiles on 17 July 2026 and the mouse profile on 15 December 2026. [Source files and dates](sources.tsv) identify the inputs.

| Dataset | Processing |
| --- | --- |
| GSE96804 | Collapse multiple probes per gene by the median. Fit a linear model with disease status and sex in Python. Use the disease coefficient to rank genes. To fit the API input limit, retain the 20,000 genes with the highest mean log₂ expression across all 61 samples. |
| GSE199838 | Use the six count columns from the source table. Retain genes with at least 10 counts in at least two samples, select protein-coding genes and fit the group contrast in PyDESeq2. |
| GSE185616 | Join count columns to the numeric GEO `Sample_description`. Confirm that the series matrix and SOFT records agree on every accession and sample title. Retain genes with at least 10 counts in five or more of the 30 samples. Apply the saved mouse-to-human gene map, then fit 13 UNx db/db LacZAAV mice against 12 healthy db/m controls. Exclude the five ReninAAV mice from the contrast. |

The two small mouse label files retain only the GEO fields used for matching. The input count file is the original compressed GEO table. The 12,854 rows of [the saved mapping](input/frozen_ortholog_rows.tsv) specify the mouse Ensembl identifiers and human gene labels used in the analysis. The workflow reuses this mapping without querying a newer orthology release.

## Enrichment and evidence retrieval

1. Read the three request payloads and the corresponding API responses. Verify their digests, rank counts, ordering and leading-edge membership. The server reports enrichment scores for driver, suppressor, marker and combined sets.
2. Flag results with |NES| > 1, nominal *P* < 0.05 and FDR *q* < 0.25. FDR values come from each individual query.
3. Count each symbol once per driver leading edge, independently of set significance. Keep genes found in at least two datasets and retrieve their fold changes in all three profiles. In panel D, NA means the gene was absent from that ranked profile.
4. Match the recurrent genes to their PyropDB lookup results from 16 December 2026. Each row in the [record index](docs/assets/api_gene_evidence_records.tsv) represents a database record. A gene can return several records, including records with different regulatory roles and disease contexts. The 16 rows count records, not independent DKD studies.
5. Use the two original human driver images embedded in the API responses for panel C. The source table includes 3 design rows, 12 heatmap rows, 8 human query rows and 36 gene-by-dataset rows. The two driver rows among the eight human query rows identify the curves shown.

## Independent checks

The local mouse refit compares all gene scores with the archived request at an absolute tolerance of 10⁻⁶. The optional human rebuild also checks both gene lists and reports the SHA-256 comparison for the two ranking tables.

[The local mouse check](scripts/check_local.py) uses GSEApy with 1,000 permutations, seed 42, weight 1 and bounds of 5 to 500 matched genes. The GMT file contains unique symbols from the public role annotations, with 337 drivers, 241 suppressors, 47 markers and 562 symbols in the union. A symbol may have more than one role. Before testing, the software intersects each set with the ranked input.

The check compares raw enrichment scores, hit counts, leading-edge membership and the joint significance decision. Permutation estimates of NES, nominal *P* and FDR can differ between implementations. The figure uses the archived website results. See `results/local_GSEA_check.tsv` for the comparison and `results/mouse_samples.tsv` for the sample assignments.

## Provenance and reuse

- [checksums.json](checksums.json) covers the archived and input files distributed here. [The gene lookup manifest](archive/gene_hits/sources.tsv) lists digests of the original API replies. The distributed gene records retain identifiers, role, species, disease and evidence category. Follow each API link for the current full annotation.
- [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/) hosts the expression studies. Follow the accession links in the [README](README.md) for the original investigators, publications and study descriptions. Cite the original studies and PyropDB when using their data.
- Third-party data and publications retain their original terms. The scripts and accompanying materials are provided for research review. No separate open-source license is specified in this version.
