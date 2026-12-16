options(stringsAsFactors = FALSE)

atlas_dataset_registry <- function() {
  data.frame(
    dataset_id = c(
      "GSE266110", "GSE228172", "GSE198881",
      "GSE118397", "GSE228509", "GSE307218",
      "GSE139291", "GSE98616", "GSE281040",
      "GSE279005", "GSE273287", "GSE311775",
      "GSE316013", "GSE208776", "GSE315958",
      "GSE322735", "GSE111827", "GSE74764",
      "SRP392963", "GSE2992", "GSE171954",
      "GSE176091"
    ),
    peptide = c(
      "7aaRGD", "CIGB-300", "Carnosine",
      "ChMAP-28", "Galaxamide", "Gomesin",
      "minP1", "Indolicidin", "Carnosine",
      "LA3IK", "LFch", "LL-37",
      "Melittin", "LA3IK;RP-7", "StAMP51.2",
      "SAp-CD28;SA-CD28p", "TP4/FOSB", "TP4",
      "Q7", "Lunasin", "YPB;OPB",
      "CA170;Kras vaccine"
    ),
    organism = c(
      "Mus musculus", "Homo sapiens", "Homo sapiens",
      "Homo sapiens", "Homo sapiens", "Homo sapiens",
      "Mus musculus", "Homo sapiens", "Mus musculus",
      "Homo sapiens", "Homo sapiens", "Homo sapiens",
      "Homo sapiens", "Homo sapiens", "Homo sapiens",
      "Homo sapiens", "Homo sapiens", "Homo sapiens",
      "Homo sapiens", "Homo sapiens", "Homo sapiens",
      "Mus musculus"
    ),
    assay_family = c(
      "RNA-seq", "microarray", "RNA-seq",
      "microarray", "RNA-seq", "CRISPR screen",
      "SAGE-seq", "microarray", "RNA-seq",
      "RNA-seq", "RNA-seq", "RNA-seq",
      "RNA-seq", "RNA-seq", "RNA-seq",
      "RNA-seq", "microarray", "microarray",
      "RNA-seq", "microarray", "ChIP-seq",
      "single-cell RNA-seq"
    ),
    matrix_kind = c(
      "normalized_expression", "normalized_expression", "normalized_expression",
      "normalized_expression", "normalized_expression", "screen_counts",
      "raw_counts", "normalized_expression", "raw_counts",
      "raw_counts", "normalized_expression", "normalized_expression",
      "raw_counts", "raw_counts", "raw_counts",
      "author_deg_table", "normalized_expression", "normalized_expression",
      "raw_counts", "normalized_expression", "chipseq_signal",
      "single_cell_pseudobulk_counts"
    ),
    feature_id_type = c(
      "SYMBOL", "PROBE", "SYMBOL",
      "PROBE", "ENSEMBL", "SGRNA",
      "SYMBOL", "PROBE", "ENSEMBL",
      "ENSEMBL", "ENSEMBL", "ENSEMBL",
      "ENSEMBL", "ENSEMBL", "SYMBOL",
      "ENSEMBL", "PROBE", "PROBE",
      "ENSEMBL", "PROBE", "PEAK",
      "ENSEMBL"
    ),
    atlas_role = c(
      "core_tme", "core_direct", "supporting_indirect",
      "descriptive_only", "core_small_n", "functional_dependency",
      "core_tme", "descriptive_only", "normal_safety",
      "core_timecourse", "core_multimodel", "other_context",
      "core_tme", "core_multipeptide", "resistance",
      "core_multipeptide", "supporting_indirect", "core_plus_safety",
      "core_timecourse", "descriptive_direct_selectivity", "epigenomic_supporting",
      "conditional_single_cell_tme"
    ),
    website_layer = c(
      "Cancer/TME Atlas", "Cell Line Atlas", "Molecular supporting evidence",
      "Molecular descriptive evidence", "Cell Line Atlas", "Molecular CRISPR evidence",
      "Cancer/TME Atlas", "Molecular descriptive evidence", "Safety/normal context",
      "Cell Line Atlas", "Cell Line + Cancer Atlas", "Other biological context",
      "Cancer/TME Atlas", "Cell Line + Molecular Atlas", "Resistance Atlas",
      "Cell Line + Molecular Atlas", "Molecular supporting evidence", "Cell Line Atlas + Safety",
      "Cell Line Atlas", "Molecular descriptive evidence + Safety", "Epigenomic supporting evidence",
      "Conditional single-cell TME extension"
    ),
    default_matrix_relpath = c(
      "expression/expression_matrix.txt", "expression/expression_matrix.txt", "expression/expression_matrix.txt",
      "expression/expression_matrix.txt", "expression/expression_matrix.txt", "screen/sgRNA_count_matrix.txt",
      "counts/counts_matrix.txt", "expression/expression_matrix.txt", "counts/counts_matrix.txt",
      "counts/counts_matrix.txt", "expression/expression_matrix.txt", "expression/expression_matrix.txt",
      "counts/counts_matrix.txt", "counts/counts_matrix.txt", "counts/counts_matrix.txt",
      "author_results/differential_results.txt", "expression/expression_matrix.txt", "expression/expression_matrix.txt",
      "counts/counts_matrix.txt", "expression/expression_matrix.txt", "chipseq/peak_count_matrix.txt",
      "single_cell/pseudobulk_count_matrix.txt"
    ),
    stringsAsFactors = FALSE
  )
}

atlas_group_registry <- function() {
  rows <- list()
  add_group <- function(dataset_id, group_id, sample_ids, model, treatment,
                        time = "NA", context = "cancer_cell", batch = "1",
                        include = TRUE, note = "") {
    n <- length(sample_ids)
    if (length(batch) == 1) batch <- rep(batch, n)
    rows[[length(rows) + 1L]] <<- data.frame(
      dataset_id = dataset_id,
      group_id = group_id,
      sample_id = sample_ids,
      model = model,
      treatment = treatment,
      time = time,
      context = context,
      batch = batch,
      include = include,
      note = note,
      stringsAsFactors = FALSE
    )
  }
  gsm <- function(from, to) paste0("GSM", seq.int(from, to))


  add_group("GSE266110", "U87MG_naive", gsm(8240837, 8240845)[c(1, 5, 9)],
            "U87MG xenograft host", "Naive", context = "whole_tissue")
  add_group("GSE266110", "U87MG_solvent", gsm(8240838, 8240846)[c(1, 5, 9)],
            "U87MG xenograft", "Solvent", context = "whole_tissue")
  add_group("GSE266110", "U87MG_RGD", gsm(8240839, 8240847)[c(1, 5, 9)],
            "U87MG xenograft", "7aaRGD", context = "whole_tissue")
  add_group("GSE266110", "U87MG_RAE", gsm(8240840, 8240848)[c(1, 5, 9)],
            "U87MG xenograft", "RAE control peptide", context = "whole_tissue")
  add_group("GSE266110", "GL261_naive", gsm(8240849, 8240857)[c(1, 5, 9)],
            "GL261 syngeneic host", "Naive", context = "whole_tissue")
  add_group("GSE266110", "GL261_solvent", gsm(8240850, 8240858)[c(1, 5, 9)],
            "GL261 glioma", "Solvent", context = "whole_tissue")
  add_group("GSE266110", "GL261_RGD", gsm(8240851, 8240859)[c(1, 5, 9)],
            "GL261 glioma", "7aaRGD", context = "whole_tissue")
  add_group("GSE266110", "GL261_RAE", gsm(8240852, 8240860)[c(1, 5, 9)],
            "GL261 glioma", "RAE control peptide", context = "whole_tissue")
  add_group("GSE266110", "GAM_solvent", gsm(8240861, 8240864),
            "Glioma-associated CD11b+ cells", "Solvent", context = "TME_myeloid")
  add_group("GSE266110", "GAM_RGD", gsm(8240865, 8240868),
            "Glioma-associated CD11b+ cells", "7aaRGD", context = "TME_myeloid")
  add_group("GSE266110", "GAM_antiPD1", gsm(8240869, 8240871),
            "Glioma-associated CD11b+ cells", "Anti-PD-1", context = "TME_myeloid",
            note = "The submitted normalized-count attachment contains three profiles.")
  add_group("GSE266110", "GAM_combo", gsm(8240873, 8240875),
            "Glioma-associated CD11b+ cells", "7aaRGD + anti-PD-1", context = "TME_myeloid",
            note = "The submitted normalized-count attachment contains three profiles.")

  add_group("GSE228172", "HL60_CK_30m", gsm(7116023, 7116025), "HL60", "Control", "30 min")
  add_group("GSE228172", "HL60_CIGB300_30m", gsm(7116020, 7116022), "HL60", "CIGB-300", "30 min")
  add_group("GSE228172", "HL60_CK_3h", gsm(7116029, 7116031), "HL60", "Control", "3 h")
  add_group("GSE228172", "HL60_CIGB300_3h", gsm(7116026, 7116028), "HL60", "CIGB-300", "3 h")
  add_group("GSE228172", "OCIAML3_CK_30m", gsm(7116035, 7116036), "OCI-AML3", "Control", "30 min",
            note = "Only two controls are listed; expected rep1 is absent.")
  add_group("GSE228172", "OCIAML3_CIGB300_30m", gsm(7116032, 7116034), "OCI-AML3", "CIGB-300", "30 min")
  add_group("GSE228172", "OCIAML3_CK_3h", gsm(7116040, 7116042), "OCI-AML3", "Control", "3 h",
            note = "GEO label says 30h; interpreted as 3h after manual verification.")
  add_group("GSE228172", "OCIAML3_CIGB300_3h", gsm(7116037, 7116039), "OCI-AML3", "CIGB-300", "3 h")

  add_group("GSE198881", "PLC_EV", "GSM5958808", "PLC/PRF/5", "Empty vector", "hypoxia", "supporting")
  add_group("GSE198881", "PLC_NFX1", "GSM5958809", "PLC/PRF/5", "NFX1 overexpression", "hypoxia", "supporting")

  add_group("GSE118397", "ChMAP28_1.25uM", "GSM3327815", "HL60", "ChMAP-28", "1.25 uM",
            context = "descriptive")
  add_group("GSE118397", "ChMAP28_2.5uM", "GSM3327814", "HL60", "ChMAP-28", "2.5 uM",
            context = "descriptive")
  add_group("GSE118397", "ChMAP28_5uM", "GSM3327813", "HL60", "ChMAP-28", "5 uM",
            context = "descriptive")

  add_group("GSE228509", "HeLa_control", gsm(7122969, 7122970), "HeLa", "Control")
  add_group("GSE228509", "HeLa_Galaxamide", gsm(7122971, 7122972), "HeLa", "Galaxamide")

  add_group("GSE307218", "Gomesin_control", gsm(9219287, 9219288), "MM96L", "Control", context = "CRISPR_screen")
  add_group("GSE307218", "Gomesin_selected", gsm(9219289, 9219290), "MM96L", "Gomesin-selected", context = "CRISPR_screen")

  add_group("GSE139291", "Colon26_control", gsm(4136279, 4136281), "Colon26 tumor", "Control", context = "whole_tissue")
  add_group("GSE139291", "Colon26_minP1", gsm(4136282, 4136284), "Colon26 tumor", "minP1", context = "whole_tissue")
  add_group("GSE139291", "Colon26_antiPDL1", gsm(4136285, 4136287), "Colon26 tumor", "Anti-PD-L1", context = "whole_tissue")
  add_group("GSE139291", "Colon26_combo", gsm(4136288, 4136290), "Colon26 tumor", "minP1 + anti-PD-L1", context = "whole_tissue")

  indolicidin_ids <- gsm(2601773, 2601784)
  indolicidin_groups <- c(
    "untreated", "CNT_conjugate", "GNP_conjugate", "CNT_GNP_conjugate",
    "free_CNT", "free_GNP", "free_CNT_GNP", "free_indolicidin_high",
    "CNT_indolicidin_spike", "GNP_indolicidin_spike", "CNT_GNP_indolicidin_spike",
    "free_indolicidin_low"
  )
  for (i in seq_along(indolicidin_ids)) {
    add_group("GSE98616", indolicidin_groups[i], indolicidin_ids[i], "THP-1",
              indolicidin_groups[i], "6 h", "descriptive_pooled")
  }

  add_group("GSE281040", "LTHSC_saline", gsm(8609728, 8609730), "Mouse LT-HSC", "Saline", context = "normal_safety")
  add_group("GSE281040", "LTHSC_carnosine", gsm(8609731, 8609733), "Mouse LT-HSC", "Carnosine", context = "normal_safety")

  for (tm in c("0h", "30m", "1h", "6h")) {
    ids <- switch(tm,
      "0h" = gsm(8559536, 8559541),
      "30m" = gsm(8559542, 8559547),
      "1h" = gsm(8559548, 8559553),
      "6h" = gsm(8559554, 8559559)
    )
    add_group("GSE279005", paste0("PC3_EGF_", tm), ids[1:3], "PC3", "EGF", tm)
    add_group("GSE279005", paste0("PC3_EGF_LA3IK_", tm), ids[4:6], "PC3", "EGF + LA3IK", tm)
  }
  add_group("GSE279005", "PC3_LA3IK_only_6h", "GSM8559560", "PC3", "LA3IK only", "6h",
            include = FALSE, note = "Unmatched single sample; exclude from inferential contrasts.")

  for (i in seq_along(c("MM1S", "MM1R", "RPMI8226"))) {
    model <- c("MM1S", "MM1R", "RPMI8226")[i]
    start <- c(8425750, 8425756, 8425762)[i]
    add_group("GSE273287", paste0(model, "_control"), gsm(start, start + 2), model, "Untreated")
    add_group("GSE273287", paste0(model, "_LFch"), gsm(start + 3, start + 5), model, "LFch")
  }

  add_group("GSE311775", "Caco2_mock", gsm(9331885, 9331887), "Caco-2", "Mock", "24 h", "other_context")
  add_group("GSE311775", "Caco2_EV71", gsm(9331888, 9331890), "Caco-2", "EV71", "24 h", "other_context")
  add_group("GSE311775", "Caco2_EV71_LL37", gsm(9331891, 9331893), "Caco-2", "EV71 + LL-37", "24 h", "other_context")
  add_group("GSE311775", "Caco2_EV71_scr", gsm(9331894, 9331896), "Caco-2", "EV71 + scramble", "24 h", "other_context")
  add_group("GSE311775", "Caco2_LL37", gsm(9331897, 9331899), "Caco-2", "LL-37", "24 h", "other_context")
  add_group("GSE311775", "Caco2_scr", gsm(9331900, 9331902), "Caco-2", "Scramble", "24 h", "other_context")

  add_group("GSE316013", "THP1mac_control", gsm(9443304, 9443306),
            "THP-1-derived macrophages", "Control", "48 h", "TME_myeloid")
  add_group("GSE316013", "THP1mac_melittin", gsm(9443307, 9443309),
            "THP-1-derived macrophages", "Melittin", "48 h", "TME_myeloid")

  add_group("GSE208776", "MB231_control", gsm(6369202, 6369204), "MDA-MB-231", "Untreated")
  add_group("GSE208776", "MB231_LA3IK", gsm(6369205, 6369207), "MDA-MB-231", "LA3IK")
  add_group("GSE208776", "MB231_RP7", gsm(6369208, 6369210), "MDA-MB-231", "RP-7")

  add_group(
    "GSE315958", "OCI_vehicle", paste0("OCI_vehicle_", 1:3),
    "OCI-AML3", "Vehicle", batch = "combined_batch1_batch2",
    context = "resistance",
    note = "Each profile is the sum of the same biological sample sequenced in batches 1 and 2."
  )
  add_group(
    "GSE315958", "OCI_resistant", c(
      paste0("OCI_resistant_biorep1_", 1:3),
      paste0("OCI_resistant_biorep2_", 1:3)
    ),
    "OCI-AML3", "StAMP-resistant",
    batch = c(rep("combined_batch1_batch2", 3), rep("batch2_only", 3)),
    context = "resistance",
    note = "BioRep1 was summed across sequencing batches; BioRep2 was sequenced only in batch 2."
  )
  add_group("GSE315958", "K562_parental", gsm(9441717, 9441719), "K562", "Parental", context = "resistance")
  add_group("GSE315958", "OCI_parental", gsm(9441720, 9441722), "OCI-AML3", "Parental", context = "resistance")

  add_group("GSE322735", "Jurkat_control", gsm(9557449, 9557451), "Jurkat", "PBS")
  add_group("GSE322735", "Jurkat_SApCD28", gsm(9557452, 9557454), "Jurkat", "SAp-CD28")
  add_group("GSE322735", "Jurkat_SACD28p", gsm(9557455, 9557457), "Jurkat", "SA-CD28p")

  add_group("GSE111827", "A549_GFP", gsm(3040305, 3040306), "A549", "GFP vector", "40 h", "supporting")
  add_group("GSE111827", "A549_FOSB", gsm(3040303, 3040304), "A549", "FOSB-GFP", "40 h", "supporting")

  add_group("GSE74764", "HDF_control", gsm(1932085, 1932086), "HDF", "Control", "6 h", "normal_safety")
  add_group("GSE74764", "HDF_TP4", gsm(1932083, 1932084), "HDF", "TP4", "6 h", "normal_safety")
  add_group("GSE74764", "MB231_control", gsm(1932089, 1932090), "MDA-MB-231", "Control", "6 h")
  add_group("GSE74764", "MB231_TP4", gsm(1932087, 1932088), "MDA-MB-231", "TP4", "6 h")

  q7 <- list(
    HEC1A_control_1h = c("SRX17145599", "SRX17145600", "SRX17145601"),
    HEC1A_Q7_1h = c("SRX17145594", "SRX17145595", "SRX17145598"),
    HEC1A_control_6h = c("SRX17145596", "SRX17145597", "SRX17145605"),
    HEC1A_Q7_6h = c("SRX17145602", "SRX17145603", "SRX17145604")
  )
  for (nm in names(q7)) {
    add_group("SRP392963", nm, q7[[nm]], "HEC-1-A",
              if (grepl("_Q7_", nm)) "Q7" else "Control",
              if (grepl("_1h$", nm)) "1 h" else "6 h")
  }

  add_group("GSE2992", "RWPE1_control", "GSM65385", "RWPE1",
            "Untreated", "24 h", "normal_safety")
  add_group("GSE2992", "RWPE1_Lunasin", "GSM65386", "RWPE1",
            "Lunasin 2 uM", "24 h", "normal_safety")
  add_group("GSE2992", "RWPE2_control", "GSM65387", "RWPE2",
            "Untreated", "24 h", "cancer_cell")
  add_group("GSE2992", "RWPE2_Lunasin", "GSM65412", "RWPE2",
            "Lunasin 2 uM", "24 h", "cancer_cell")

  add_group("GSE171954", "YPB_input", "GSM5238754", "MDA-MB-231",
            "YPB input", context = "ChIP_input")
  add_group("GSE171954", "YPB_H3K27me3", paste0("GSM", 5238755:5238757), "MDA-MB-231",
            "YPB", context = "H3K27me3_ChIP")
  add_group("GSE171954", "OPB_input", "GSM5238758", "MDA-MB-231",
            "OPB input", context = "ChIP_input")
  add_group("GSE171954", "OPB_H3K27me3", paste0("GSM", 5238759:5238761), "MDA-MB-231",
            "OPB", context = "H3K27me3_ChIP")
  add_group("GSE171954", "CPPS_input", "GSM5238762", "MDA-MB-231",
            "CPPS input", context = "ChIP_input")
  add_group("GSE171954", "CPPS_H3K27me3", paste0("GSM", 5238763:5238765), "MDA-MB-231",
            "CPPS control peptide", context = "H3K27me3_ChIP")

  sc_groups <- c("Control", "Adjuvant", "CA170", "Kvax", "CA170_Kvax")
  for (compartment in c("CD3", "CD45")) {
    starts <- if (compartment == "CD3") {
      c(5354862, 5354864, 5354866, 5354868, 5354870)
    } else {
      c(5354872, 5354874, 5354876, 5354878, 5354880)
    }
    for (i in seq_along(sc_groups)) {
      add_group(
        "GSE176091",
        paste0(compartment, "_", sc_groups[i]),
        paste0("GSM", starts[i]:(starts[i] + 1)),
        paste0(compartment, "+ tumor-infiltrating leukocytes"),
        sc_groups[i],
        context = "single_cell_TME"
      )
    }
  }

  do.call(rbind, rows)
}

atlas_contrast_registry <- function() {
  rows <- list()
  add <- function(dataset_id, contrast_id, numerator_group, denominator_group,
                  analysis_mode = "full", role = "primary",
                  runnable = TRUE, note = "", ...) {
    rows[[length(rows) + 1L]] <<- data.frame(
      dataset_id = dataset_id,
      contrast_id = contrast_id,
      numerator_group = numerator_group,
      denominator_group = denominator_group,
      analysis_mode = analysis_mode,
      role = role,
      run_wgcna = TRUE,
      run_grn = TRUE,
      runnable = runnable,
      note = note,
      stringsAsFactors = FALSE
    )
  }

  for (model in c("U87MG", "GL261")) {
    add("GSE266110", paste0(model, "_RGD_vs_solvent"), paste0(model, "_RGD"), paste0(model, "_solvent"))
    add("GSE266110", paste0(model, "_RAE_vs_solvent"), paste0(model, "_RAE"), paste0(model, "_solvent"),
        role = "control_peptide")
    add("GSE266110", paste0(model, "_RGD_vs_RAE"), paste0(model, "_RGD"), paste0(model, "_RAE"),
        role = "specificity")
  }
  add("GSE266110", "GAM_RGD_vs_solvent", "GAM_RGD", "GAM_solvent")
  add("GSE266110", "GAM_antiPD1_vs_solvent", "GAM_antiPD1", "GAM_solvent", role = "therapy_reference")
  add("GSE266110", "GAM_combo_vs_solvent", "GAM_combo", "GAM_solvent", role = "combination")
  add("GSE266110", "GAM_combo_vs_RGD", "GAM_combo", "GAM_RGD", role = "combination_increment")
  add("GSE266110", "GAM_combo_vs_antiPD1", "GAM_combo", "GAM_antiPD1", role = "combination_increment")

  for (model in c("HL60", "OCIAML3")) {
    for (tm in c("30m", "3h")) {
      ctrl <- paste0(model, "_CK_", tm)
      trt <- paste0(model, "_CIGB300_", tm)
      total_n <- if (model == "OCIAML3" && tm == "30m") 5 else 6
      add("GSE228172", paste0(model, "_CIGB300_", tm, "_vs_control"), trt, ctrl,
          analysis_mode = if (total_n < 6) "small_n" else "full",
          note = "Series Matrix expression is mapped with the local GPL24324 Clariom annotation.")
    }
  }

  add("GSE198881", "NFX1_vs_EV_hypoxia", "PLC_NFX1", "PLC_EV",
      analysis_mode = "descriptive", role = "supporting_indirect",
      runnable = FALSE, note = "n=1 per group; no inferential DEG.")
  add("GSE118397", "ChMAP28_dose_trend", "ChMAP28_5uM", "ChMAP28_1.25uM",
      analysis_mode = "descriptive",
      note = "No untreated control and n=1 per dose; fold changes are descriptive.")

  add("GSE228509", "Galaxamide_vs_control", "HeLa_Galaxamide", "HeLa_control",
      analysis_mode = "small_n")
  add("GSE307218", "Gomesin_selected_vs_control", "Gomesin_selected", "Gomesin_control",
      analysis_mode = "CRISPR_MAGeCK", runnable = FALSE,
      note = "Use MAGeCK; sgRNA counts are not a gene-expression matrix.")

  add("GSE139291", "minP1_vs_control", "Colon26_minP1", "Colon26_control")
  add("GSE139291", "antiPDL1_vs_control", "Colon26_antiPDL1", "Colon26_control",
      role = "therapy_reference")
  add("GSE139291", "combo_vs_control", "Colon26_combo", "Colon26_control", role = "combination")
  add("GSE139291", "combo_vs_minP1", "Colon26_combo", "Colon26_minP1", role = "combination_increment")
  add("GSE139291", "combo_vs_antiPDL1", "Colon26_combo", "Colon26_antiPDL1", role = "combination_increment")

  add("GSE98616", "free_indolicidin_high_vs_untreated", "free_indolicidin_high", "untreated",
      analysis_mode = "descriptive",
      note = "Replicates were pooled before hybridization; one array per condition.")

  add("GSE281040", "Carnosine_vs_saline_LTHSC", "LTHSC_carnosine", "LTHSC_saline",
      analysis_mode = "safety")
  for (tm in c("0h", "30m", "1h", "6h")) {
    add("GSE279005", paste0("LA3IK_", tm, "_vs_EGF"), paste0("PC3_EGF_LA3IK_", tm),
        paste0("PC3_EGF_", tm), role = if (tm == "0h") "baseline_check" else "primary")
  }
  for (model in c("MM1S", "MM1R", "RPMI8226")) {
    add("GSE273287", paste0("LFch_", model, "_vs_control"),
        paste0(model, "_LFch"), paste0(model, "_control"))
  }

  add("GSE311775", "LL37_vs_scr_uninfected", "Caco2_LL37", "Caco2_scr",
      analysis_mode = "other_context")
  add("GSE311775", "LL37_vs_scr_EV71", "Caco2_EV71_LL37", "Caco2_EV71_scr",
      analysis_mode = "other_context")
  add("GSE311775", "EV71_vs_mock", "Caco2_EV71", "Caco2_mock",
      analysis_mode = "other_context", role = "infection_reference")
  add("GSE316013", "Melittin_vs_control_macrophage", "THP1mac_melittin", "THP1mac_control")

  add("GSE208776", "LA3IK_vs_control", "MB231_LA3IK", "MB231_control")
  add("GSE208776", "RP7_vs_control", "MB231_RP7", "MB231_control")
  add("GSE208776", "LA3IK_vs_RP7", "MB231_LA3IK", "MB231_RP7", role = "peptide_comparison")

  add("GSE315958", "OCI_resistant_vs_vehicle", "OCI_resistant", "OCI_vehicle",
      analysis_mode = "batch_adjusted", role = "resistance",
      note = "Technical resequencing was summed by biological sample; the model adjusts for batch2-only BioRep2.")

  add("GSE322735", "SApCD28_vs_control", "Jurkat_SApCD28", "Jurkat_control",
      runnable = FALSE,
      note = "Local attachments are filtered author DEG tables, not a complete expression matrix.")
  add("GSE322735", "SACD28p_vs_control", "Jurkat_SACD28p", "Jurkat_control",
      role = "control_peptide", runnable = FALSE,
      note = "Local attachments are filtered author DEG tables, not a complete expression matrix.")
  add("GSE322735", "SApCD28_vs_SACD28p", "Jurkat_SApCD28", "Jurkat_SACD28p",
      role = "active_vs_control_peptide", runnable = FALSE,
      note = "Local attachments are filtered author DEG tables, not a complete expression matrix.")

  add("GSE111827", "FOSB_vs_GFP", "A549_FOSB", "A549_GFP",
      analysis_mode = "supporting_small_n", role = "supporting_indirect")
  add("GSE74764", "TP4_MB231_vs_control", "MB231_TP4", "MB231_control",
      analysis_mode = "small_n")
  add("GSE74764", "TP4_HDF_vs_control", "HDF_TP4", "HDF_control",
      analysis_mode = "safety_small_n", role = "normal_safety")

  add("SRP392963", "ACP_1HR_vs_C_1HR", "HEC1A_Q7_1h", "HEC1A_control_1h")
  add("SRP392963", "ACP_6HR_vs_C_6HR", "HEC1A_Q7_6h", "HEC1A_control_6h")
  add("SRP392963", "ACP_6HR_vs_ACP_1HR", "HEC1A_Q7_6h", "HEC1A_Q7_1h", role = "temporal")
  add("SRP392963", "C_6HR_vs_C_1HR", "HEC1A_control_6h", "HEC1A_control_1h", role = "temporal")

  add("GSE2992", "Lunasin_RWPE1_vs_control", "RWPE1_Lunasin", "RWPE1_control",
      analysis_mode = "descriptive_no_replicate", role = "normal_safety",
      note = "n=1 per group; descriptive fold change only.")
  add("GSE2992", "Lunasin_RWPE2_vs_control", "RWPE2_Lunasin", "RWPE2_control",
      analysis_mode = "descriptive_no_replicate", role = "cancer_response",
      note = "n=1 per group; descriptive fold change only.")

  add("GSE171954", "YPB_vs_CPPS_H3K27me3", "YPB_H3K27me3", "CPPS_H3K27me3",
      analysis_mode = "ChIPseq_differential_binding", role = "epigenomic_supporting",
      runnable = FALSE,
      note = "ChIP-seq is not an expression matrix; use a dedicated differential-H3K27me3 workflow.")
  add("GSE171954", "OPB_vs_CPPS_H3K27me3", "OPB_H3K27me3", "CPPS_H3K27me3",
      analysis_mode = "ChIPseq_differential_binding", role = "epigenomic_supporting",
      runnable = FALSE,
      note = "ChIP-seq is not an expression matrix; use a dedicated differential-H3K27me3 workflow.")

  for (compartment in c("CD3", "CD45")) {
    add("GSE176091", paste0(compartment, "_CA170_vs_control"),
        paste0(compartment, "_CA170"), paste0(compartment, "_Control"),
        analysis_mode = "single_cell_pseudobulk", role = "conditional_TME",
        note = "Uses sample-level pseudobulk counts from the local 10x MTX/TSV archive.")
    add("GSE176091", paste0(compartment, "_Kvax_vs_adjuvant"),
        paste0(compartment, "_Kvax"), paste0(compartment, "_Adjuvant"),
        analysis_mode = "single_cell_pseudobulk", role = "vaccine_reference",
        note = "Uses sample-level pseudobulk counts from the local 10x MTX/TSV archive.")
    add("GSE176091", paste0(compartment, "_combo_vs_adjuvant"),
        paste0(compartment, "_CA170_Kvax"), paste0(compartment, "_Adjuvant"),
        analysis_mode = "single_cell_pseudobulk", role = "combination",
        note = "Uses sample-level pseudobulk counts from the local 10x MTX/TSV archive.")
    add("GSE176091", paste0(compartment, "_combo_vs_CA170"),
        paste0(compartment, "_CA170_Kvax"), paste0(compartment, "_CA170"),
        analysis_mode = "single_cell_pseudobulk", role = "combination_increment",
        note = "Uses sample-level pseudobulk counts from the local 10x MTX/TSV archive.")
    add("GSE176091", paste0(compartment, "_combo_vs_Kvax"),
        paste0(compartment, "_CA170_Kvax"), paste0(compartment, "_Kvax"),
        analysis_mode = "single_cell_pseudobulk", role = "combination_increment",
        note = "Uses sample-level pseudobulk counts from the local 10x MTX/TSV archive.")
  }
  do.call(rbind, rows)
}

atlas_normalize_sample_key <- function(x) {
  x <- as.character(x)
  out <- trimws(x)
  match_start <- regexpr("(GSM|SRX|SRS|SRR)[0-9]+", x, perl = TRUE)
  use_accession <- match_start > 0
  match_length <- attr(match_start, "match.length")
  out[use_accession] <- substring(
    x[use_accession],
    match_start[use_accession],
    match_start[use_accession] + match_length[use_accession] - 1L
  )
  out
}

resolve_atlas_contrast <- function(dataset_id, contrast_id, matrix_colnames) {
  contrasts <- atlas_contrast_registry()
  groups <- atlas_group_registry()
  hit <- contrasts[
    contrasts$dataset_id == dataset_id & contrasts$contrast_id == contrast_id,
    , drop = FALSE
  ]
  if (nrow(hit) != 1L) {
    available <- contrasts$contrast_id[contrasts$dataset_id == dataset_id]
    stop(
      "Unknown or ambiguous contrast '", contrast_id, "' for ", dataset_id,
      ". Available: ", paste(available, collapse = ", ")
    )
  }
  if (!isTRUE(hit$runnable)) {
    stop(
      "Contrast ", dataset_id, "/", contrast_id, " is not runnable by final_analysis.R. ",
      hit$note
    )
  }
  selected <- groups[
    groups$dataset_id == dataset_id &
      groups$group_id %in% c(hit$denominator_group, hit$numerator_group) &
      groups$include,
    , drop = FALSE
  ]
  selected$group <- ifelse(
    selected$group_id == hit$denominator_group, "CK",
    ifelse(selected$group_id == hit$numerator_group, "EXP", NA_character_)
  )
  matrix_keys <- atlas_normalize_sample_key(matrix_colnames)
  selected$matrix_column <- matrix_colnames[match(selected$sample_id, matrix_keys)]
  missing <- selected$sample_id[is.na(selected$matrix_column)]
  if (length(missing)) {
    stop(
      "The matrix is missing configured samples for ", dataset_id, "/", contrast_id,
      ": ", paste(missing, collapse = ", "),
      ". Keep GSM/SRX accessions in matrix column names or update atlas_dataset_config.R."
    )
  }
  selected <- selected[match(matrix_colnames[matrix_colnames %in% selected$matrix_column],
                             selected$matrix_column), , drop = FALSE]
  selected$group <- factor(selected$group, levels = c("CK", "EXP"))
  selected$batch <- factor(ifelse(is.na(selected$batch) | !nzchar(selected$batch), "1", selected$batch))
  rownames(selected) <- selected$matrix_column
  list(
    contrast = hit,
    sample_info = selected,
    sample_columns = selected$matrix_column
  )
}

available_atlas_contrasts <- function(dataset_id, runnable_only = FALSE) {
  x <- atlas_contrast_registry()
  x <- x[x$dataset_id == dataset_id, , drop = FALSE]
  if (runnable_only) x <- x[x$runnable, , drop = FALSE]
  x
}
