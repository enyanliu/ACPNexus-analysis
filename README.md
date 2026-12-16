# ACPNexus — Selected Core Analysis Scripts

This collection includes eight core scripts selected from the analyses reported in the ACPNexus manuscript. They cover multiomics analysis, construction and evaluation of the literature evidence graph, and the retrospective LFch case study.

## 01 · Multiomics analysis

- [atlas_dataset_config.R](01_omics/atlas_dataset_config.R) defines the study designs, sample groups, treatment conditions and comparisons for each dataset.
- [final_analysis.R](01_omics/final_analysis.R) analyses differential gene expression, scores cell-state programmes, identifies co-expression modules with WGCNA and infers regulatory networks with GENIE3.
- [rerun_enrichment_from_results.R](01_omics/rerun_enrichment_from_results.R) performs GO and KEGG over-representation and ranked gene-set enrichment analyses using previously computed expression results.
- [rna_regulation_extension.R](01_omics/rna_regulation_extension.R) annotates RNA biotypes and summarises expression changes involving non-coding RNAs, RNA-binding proteins, splicing factors and RNA-processing programmes.

## 02 · Literature evidence graph

- [build_evidence_graph.py](02_knowledge_graph/build_evidence_graph.py) builds a directed graph from previously extracted literature assertions. It checks each quotation against its source abstract and records unmatched quotations separately.
- [report_review.py](02_knowledge_graph/report_review.py) summarises adjudicated support and calculates reviewer agreement for four criteria — entity identification, relation type and direction, contextual consistency and quotation support.

## 03 · LFch case study

- [test_LFch_interaction.R](03_LFch/test_LFch_interaction.R) compares transcriptional responses to the lactoferrin-derived chimera (LFch) across three myeloma cell lines in GSE273287. It tests three gene programmes and assesses sensitivity to individual samples through 18 leave-one-out refits.
- [summarize_LFch.py](03_LFch/summarize_LFch.py) assembles the four literature assertions published by 31 December 2023 that informed the retrospective hypothesis and summarises pathway enrichment, marker-gene expression and between-model comparisons.
