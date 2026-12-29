# ACPNexus analysis scripts

Selected R and Python scripts for the ACPNexus manuscript cover multiomics processing, literature evidence assessment and two case studies. The case studies ask how myeloma cells respond to LFch and which HiGom screen hits also show altered expression in StAMP51.2-resistant leukaemia cells.

## 01 · Multiomics analysis

- [atlas_dataset_config.R](01_omics/atlas_dataset_config.R) defines the study designs, sample groups, treatment conditions and contrasts used in the atlas.
- [final_analysis.R](01_omics/final_analysis.R) estimates differential expression, scores cell-state programmes, identifies co-expression modules with WGCNA and infers regulatory networks with GENIE3.
- [rerun_enrichment_from_results.R](01_omics/rerun_enrichment_from_results.R) uses archived expression results for GO and KEGG over-representation and ranked gene set enrichment analyses.
- [rna_regulation_extension.R](01_omics/rna_regulation_extension.R) annotates RNA biotypes and summarises changes in non-coding RNAs, RNA-binding proteins, splicing factors and RNA-processing programmes.

## 02 · Literature evidence and reviewer agreement

- [build_evidence_graph.py](02_knowledge_graph/build_evidence_graph.py) checks quotations against source abstracts and exports verified assertions, their endpoint nodes and unmatched records. It accepts either the original extraction files or a read-only ACPNexus database snapshot. The snapshot retains the resolved entity identifiers used in the manuscript.
- [report_review.py](02_knowledge_graph/report_review.py) checks adjudicated support and Wilson confidence intervals for 100 assertions. It verifies observed agreement, Krippendorff’s α and pairwise Cohen’s κ for entity identification, relation type and direction, contextual consistency and quotation support.

## 03 · LFch responses in myeloma cells

**Figure 6 and Supplementary Tables 4–5.** This retrospective analysis links literature available by 31 December 2023 to a later expression study of MM1R, MM1S and RPMI8226 cells ([GSE273287](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273287)).

- [test_graph_specificity.py](03_LFch/test_graph_specificity.py) compares outcomes reported for peptides associated with necrosis against 50,000 random sets matched by the number of other annotated outcomes. It also examines the effects of removing a source paper, changing review criteria and broadening outcome definitions.
- [test_LFch_interaction.R](03_LFch/test_LFch_interaction.R) compares treatment effects across cell lines using 18 samples. It applies directional `fry` and competitive `camera` tests to 5,902 gene sets across three contrasts, with Benjamini–Hochberg correction across 17,706 tests separately for each method. It estimates effect sizes and 95% confidence intervals for three focal programmes and repeats their nine directional tests after omitting each sample in turn.
- [summarize_LFch.py](03_LFch/summarize_LFch.py) brings together the four source assertions, within-model enrichment results, marker expression and between-model comparisons. It reports the nine-test correction for each omission separately from the full analysis.

## 04 · HiGom screen hits and StAMP51.2 resistance

**Figure 7, Supplementary Figure 1 and Supplementary Tables 6–8.** The analysis compares a HiGom knockout screen in MM96L melanoma cells ([GSE307218](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307218)) with expression in two StAMP51.2-resistant OCI-AML3 populations ([GSE315958](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315958)). A separate analysis tests whether baseline expression tracks drug sensitivity across cancer models.

The [v9 analysis notes](04_HiGom_StAMP51.2/README.md) describe the five input tables, [software versions](04_HiGom_StAMP51.2/versions.txt) and [SHA-256 checksums](04_HiGom_StAMP51.2/SHA256SUMS) for the published scripts and documentation. The input tables are not bundled. Once the tables are prepared, the three R scripts can reproduce both figures offline.

- [00_prepare_inputs.py](04_HiGom_StAMP51.2/00_prepare_inputs.py) builds the five tables from the original studies and the ACPNexus expression contrast. It matches drug responses to expression profiles, integrates responses over log dose and calculates ranks for 684 models.
- [01_cross_study.R](04_HiGom_StAMP51.2/01_cross_study.R) identifies the ten published screen hits before matching expression data. It compares each resistant population with shared vehicle controls and examines how guide coverage and ranking choices affect the comparison across 11,006 shared genes.
- [02_rank_associations.R](04_HiGom_StAMP51.2/02_rank_associations.R) estimates tissue-adjusted rank correlations, performs 20,000 within-tissue permutations and 5,000 stratified bootstrap resamples, and adjusts 20 robust regression tests for multiple comparisons.
- [03_figures.R](04_HiGom_StAMP51.2/03_figures.R) draws Figure 7 and Supplementary Figure 1 from the cross-study and drug sensitivity results.

## Data and scope

[ACPNexus](https://bis.zju.edu.cn/acpnexus/) provides [downloads](https://bis.zju.edu.cn/acpnexus/download/) of the peptide catalogue, knowledge graph and processed multiomics data. Sections 01–03 contain selected scripts. Their archived R objects, source assertions, review records, resolved SQLite snapshot and supplementary publication dates are outside this repository.

Section 04 uses GSE307218 and GSE315958 together with [Adhikary et al., PRISM supplementary data](https://doi.org/10.1158/0008-5472.32530964) and [DepMap, Broad Institute, Public 26Q1](https://depmap.org/portal/data_page/). The original measurements and processed data tables are excluded from this repository.
