# Cross-study analysis of HiGom and StAMP51.2

This directory accompanies Fig. 7, Supplementary Fig. 1 and Supplementary Tables 6–8 of the v9 manuscript. The repository provides code and documentation. The five processed tables described below are generated locally. Once prepared, they support offline analysis without a running ACPNexus installation.

## Analysis files

* [00_prepare_inputs.py](00_prepare_inputs.py) builds the five tables in `data/` using Python, pandas, NumPy and openpyxl. It takes the parent directory of the two GEO studies, the ACPNexus `OCI_resistant_vs_vehicle` contrast file `unified_gene_evidence.csv`, the PRISM workbook with sheet `Fig 1a-c`, and the DepMap Public 26Q1 directory containing `Model.csv` and `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv`.
* 01_cross_study.R reconstructs the ten positive hits using the published MAGeCK thresholds, matches them to the expression contrast, refits the two population comparisons with shared vehicle controls, and calculates guide and ranking sensitivity results. The ten hits are defined before the expression join. No pathway filter is used. The genome-wide ranks and alternative false discovery rate thresholds provide additional summaries.
* 02_rank_associations.R uses ranks for 684 matched models and coded tissue strata. It computes a partial Spearman correlation, 20,000 within-tissue permutations, 5,000 stratified bootstrap samples, and HC3 tests with Benjamini-Hochberg adjustment across 20 associations. The random seed is 23122026.
* 03_figures.R draws Fig. 7 and Supplementary Fig. 1 from the resulting tables. PNG and TIFF files are rendered at 600 dpi. PDF and SVG text remains selectable.

The R scripts use this directory as their working directory and write to `results/` and `figures/`. The R environment used for verification is recorded in [versions.txt](versions.txt). Reproducing the typography requires Arial and Cairo support. Minor differences in numerical rounding can occur across versions.

## Processed inputs

* data/screen.tsv contains the deposited gene-level log2 fold change and RRA false discovery rate for 18,032 genes in GSE307218. data/guides.tsv contains guide identifiers, gene symbols, log2 fold changes and pooled read counts. Positive guides have log2 fold change above zero. A guide is a targeting sequence, not a biological replicate.
* data/expression.tsv contains the study-wide resistance contrast for 12,715 genes in GSE315958. data/counts.tsv contains nine samples from sequencing batch 2, ordered as three vehicle controls, three R1 and three R2 samples. Sample-level plots and group-specific tests use the latter matrix. The precomputed overall DESeq2 contrast supplies the horizontal axis in Fig. 7A.
* data/sensitivity_ranks.tsv contains ranks for four baseline transcripts, four dose responses and the integrated response in the final 684-model cohort. The block variable encodes tissue membership. This input is sufficient to reproduce the primary association and the dose-specific tests. Model matching, duplicate exclusions, score integration and the secondary cohorts in Supplementary Table 8a precede this rank matrix. For original measurements see the PRISM source and DepMap Public 26Q1.

## Source records

* HiGom CRISPR screen, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307218 and https://doi.org/10.1038/s41420-025-02817-x (Figs. 5 and 6).
* StAMP51.2 resistance, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315958
* PRISM, https://doi.org/10.1158/0008-5472.32530964
* DepMap Public 26Q1, https://depmap.org/portal/data_page/

The original data providers' terms apply. [SHA256SUMS](SHA256SUMS) covers the four scripts, this README and the software version record.

