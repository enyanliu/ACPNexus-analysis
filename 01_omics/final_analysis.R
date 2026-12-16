args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1 && nzchar(args[1])) Sys.setenv(CELLLINE = args[1])
if (length(args) >= 2 && nzchar(args[2])) Sys.setenv(CONTRAST_ID = args[2])
skip_legacy_enrichment <- identical(
  Sys.getenv("SKIP_LEGACY_ENRICHMENT", unset = "0"),
  "1"
)

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(sva)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(reshape2)
  library(dplyr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(WGCNA)
  library(FactoMineR)
  library(factoextra)
  library(pheatmap)
  library(GENIE3)
  library(BioNERO)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
result_root <- file.path(project_root, "result")
config_file <- file.path(project_root, "atlas_dataset_config.R")
if (!file.exists(config_file)) stop("Cannot find experiment-design registry: ", config_file)
source(config_file, local = globalenv(), chdir = FALSE)

dataset_id <- Sys.getenv("CELLLINE", unset = "")
contrast_id <- Sys.getenv("CONTRAST_ID", unset = "")
dataset_registry <- atlas_dataset_registry()
dataset_record <- dataset_registry[
  dataset_registry$dataset_id == dataset_id, , drop = FALSE
]
configured_dataset <- nrow(dataset_record) == 1L
if (!configured_dataset) stop("Expected a registered public dataset.")

if (configured_dataset && !nzchar(contrast_id)) {
  runnable_contrasts <- available_atlas_contrasts(dataset_id, runnable_only = TRUE)
  if (nrow(runnable_contrasts) == 1L) {
    contrast_id <- runnable_contrasts$contrast_id[1]
  } else {
    stop(
      "Dataset ", dataset_id, " has ", nrow(runnable_contrasts),
      " runnable contrasts. Pass one explicitly, for example:\n  Rscript final_analysis.R ",
      dataset_id, " ", runnable_contrasts$contrast_id[1],
      "\nAvailable contrasts: ", paste(runnable_contrasts$contrast_id, collapse = ", ")
    )
  }
}

dataset_root <- file.path(result_root, dataset_id)
cell_dir <- file.path(dataset_root, "contrasts", contrast_id)
cellline <- paste(dataset_id, contrast_id, sep = "__")

matrix_override <- Sys.getenv("MATRIX_FILE", unset = "")
matrix_candidates <- unique(c(
  matrix_override,
  if (configured_dataset) file.path(dataset_root, dataset_record$default_matrix_relpath) else "",
  file.path(dataset_root, "counts", "counts_matrix.txt"),
  file.path(dataset_root, "expression", "expression_matrix.txt"),
  file.path(dataset_root, "matrix", "expression_matrix.txt")
))
matrix_candidates <- matrix_candidates[nzchar(matrix_candidates)]
matrix_file <- matrix_candidates[file.exists(matrix_candidates)][1]
if (is.na(matrix_file) || !length(matrix_file)) {
  stop(
    "Cannot find an input matrix for ", dataset_id, ". Checked: ",
    paste(matrix_candidates, collapse = "; "),
    ". Use MATRIX_FILE to supply a count or normalized-expression matrix."
  )
}

cat(">>> Start analysis:", cellline, "\n")
cat(">>> Input matrix:", matrix_file, "\n")
outfig_dir <- file.path(cell_dir, "figures_nobatch")
outdata_dir <- file.path(cell_dir, "R_results_nobatch")

if (!dir.exists(outfig_dir)) dir.create(outfig_dir, recursive = TRUE)
if (!dir.exists(outdata_dir)) dir.create(outdata_dir, recursive = TRUE)
setwd(outdata_dir)

matrix_raw <- read.delim(
  matrix_file,
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)
matrix_raw <- as.matrix(matrix_raw)
storage.mode(matrix_raw) <- "numeric"
matrix_study_raw <- matrix_raw

sample_names <- colnames(matrix_raw)
if (configured_dataset) {
  resolved_design <- resolve_atlas_contrast(dataset_id, contrast_id, sample_names)
  sample_info <- resolved_design$sample_info
  matrix_raw <- matrix_raw[, resolved_design$sample_columns, drop = FALSE]
  sample_info <- sample_info[colnames(matrix_raw), , drop = FALSE]
  contrast_record <- resolved_design$contrast
  run_wgcna <- isTRUE(contrast_record$run_wgcna)
    run_grn <- isTRUE(contrast_record$run_grn)
    analysis_mode <- contrast_record$analysis_mode
    organism_name <- dataset_record$organism
    feature_id_type <- dataset_record$feature_id_type
} else {
  sample_info <- data.frame(
    sample_id = sample_names,
    group = factor(ifelse(grepl("^CK", sample_names), "CK", "EXP"),
                   levels = c("CK", "EXP")),
    batch = factor("1"),
    model = dataset_id,
    treatment = ifelse(grepl("^CK", sample_names), "Control", "Treatment"),
    time = "NA",
    context = "cancer_cell",
    stringsAsFactors = FALSE,
    row.names = sample_names
  )
  run_wgcna <- TRUE
  run_grn <- TRUE
  analysis_mode <- "full"
  organism_name <- "Homo sapiens"
  feature_id_type <- "ENSEMBL"
}

if (!identical(colnames(matrix_raw), rownames(sample_info))) {
  stop("Internal design error: sample metadata is not aligned to matrix columns.")
}
if (length(unique(as.character(sample_info$group))) != 2L) {
  stop("Each final_analysis contrast must contain both matched CK and EXP groups.")
}

matrix_kind_override <- Sys.getenv("MATRIX_KIND", unset = "")
matrix_kind <- if (nzchar(matrix_kind_override)) {
  matrix_kind_override
} else if (configured_dataset) {
  dataset_record$matrix_kind
} else {
  warning(
    "Legacy/unregistered dataset: inferring matrix kind from numeric values. ",
    "Set MATRIX_KIND=raw_counts or MATRIX_KIND=normalized_expression to make this explicit."
  )
  if (
    all(is.finite(matrix_raw)) && all(matrix_raw >= 0) &&
      max(abs(matrix_raw - round(matrix_raw)), na.rm = TRUE) < 1e-8
  ) "raw_counts" else "normalized_expression"
}
supported_matrix_kinds <- c(
  "raw_counts", "normalized_expression", "single_cell_pseudobulk_counts"
)
if (!matrix_kind %in% supported_matrix_kinds) {
  stop(
    "final_analysis.R only accepts ", paste(supported_matrix_kinds, collapse = " or "),
    ". Dataset ", dataset_id, " is registered as '", matrix_kind,
    "' and requires its dedicated workflow."
  )
}
is_count_matrix <- matrix_kind %in% c("raw_counts", "single_cell_pseudobulk_counts")
if (is_count_matrix && (
  !all(is.finite(matrix_raw)) || any(matrix_raw < 0) ||
    max(abs(matrix_raw - round(matrix_raw)), na.rm = TRUE) >= 1e-8
)) {
  stop(
    "Dataset ", dataset_id, " is registered as raw_counts, but the selected matrix ",
    "contains NA/Inf, negative, or non-integer values. Do not run DESeq2 on ",
    "normalized/FPKM/TPM values; fix atlas_dataset_config.R or set MATRIX_KIND explicitly."
  )
}
analysis_backend <- if (is_count_matrix) "DESeq2" else "limma"
cat(">>> Matrix kind:", matrix_kind, "\n")
cat(">>> Differential-expression backend:", analysis_backend, "\n")

if (feature_id_type == "ENSEMBL") {

  strip_ensembl_version <- function(ids) {
    sub("^(ENS[A-Z0-9]*G[0-9]+)\\.[0-9]+$", "\\1", ids)
  }
  rownames(matrix_raw) <- strip_ensembl_version(rownames(matrix_raw))
  rownames(matrix_study_raw) <- strip_ensembl_version(rownames(matrix_study_raw))
  if (anyDuplicated(rownames(matrix_raw))) {
    stop("Duplicate feature IDs remain after Ensembl version normalization.")
  }
}

has_replicated_groups <- min(table(sample_info$group)) >= 2

descriptive_only <- !has_replicated_groups
use_batch_covariate <- FALSE
if (nlevels(droplevels(sample_info$batch)) > 1L) {
  candidate_design <- model.matrix(~ batch + group, data = sample_info)
  if (qr(candidate_design)$rank == ncol(candidate_design)) {
    use_batch_covariate <- TRUE
    cat(">>> Batch covariate enabled for differential expression.\n")
  } else {
    warning(
      "Batch is completely confounded with the contrast and cannot be included; ",
      "using a group-only differential model."
    )
  }
}



if (analysis_backend == "DESeq2") {
  counts_raw <- matrix_raw
  dge <- DGEList(counts = counts_raw, group = sample_info$group)
  keep <- rowSums(cpm(dge) > 1) >= max(2, min(table(sample_info$group)))
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  cat("Genes retained after count filtering:", nrow(dge), "\n")
  dge <- calcNormFactors(dge, method = "TMM")
  logCPM_before <- cpm(dge, log = TRUE, prior.count = 1)
  analysis_counts <- as.matrix(round(dge$counts))
  logCPM_analysis <- logCPM_before
} else {
  expression_raw <- matrix_raw
  finite_fraction <- rowMeans(is.finite(expression_raw))
  row_variance <- apply(expression_raw, 1, var, na.rm = TRUE)
  keep <- finite_fraction == 1 & is.finite(row_variance) & row_variance > 0
  logCPM_before <- expression_raw[keep, , drop = FALSE]
  logCPM_analysis <- logCPM_before
  cat("Features retained from normalized expression matrix:", nrow(logCPM_analysis), "\n")
  if (quantile(logCPM_analysis, 0.99, na.rm = TRUE) > 50) {
    warning(
      "The expression matrix does not look log2-transformed. ",
      "Normalize/log2-transform the GEO matrix before using limma."
    )
  }
}

if (descriptive_only) {
  ck_mean <- rowMeans(
    logCPM_analysis[, sample_info$group == "CK", drop = FALSE],
    na.rm = TRUE
  )
  exp_mean <- rowMeans(
    logCPM_analysis[, sample_info$group == "EXP", drop = FALSE],
    na.rm = TRUE
  )
  res_raw_df <- data.frame(
    baseMean = rowMeans(logCPM_analysis, na.rm = TRUE),
    log2FoldChange = exp_mean - ck_mean,
    lfcSE = NA_real_,
    stat = NA_real_,
    pvalue = 1,
    padj = 1,
    row.names = rownames(logCPM_analysis),
    stringsAsFactors = FALSE
  )
  warning(
    "No biological replication is available. Fold changes are descriptive; ",
    "P values are set to 1 and must not be interpreted inferentially."
  )
}




if (configured_dataset) {
  study_meta <- atlas_group_registry()
  study_meta <- study_meta[
    study_meta$dataset_id == dataset_id & study_meta$include,
    , drop = FALSE
  ]
  study_keys <- atlas_normalize_sample_key(colnames(matrix_study_raw))
  study_meta$matrix_column <- colnames(matrix_study_raw)[
    match(study_meta$sample_id, study_keys)
  ]
  study_meta <- study_meta[!is.na(study_meta$matrix_column), , drop = FALSE]
  if (!nrow(study_meta)) {
    stop("No configured study-level samples were found for WGCNA/GRN.")
  }



  contrast_models <- unique(as.character(sample_info$model))
  scoped_meta <- study_meta[study_meta$model %in% contrast_models, , drop = FALSE]
  if (nrow(scoped_meta) >= 3L) {
    study_meta <- scoped_meta
    network_scope_label <- paste(contrast_models, collapse = ";")
  } else {
    network_scope_label <- "full_study_fallback"
    warning(
      "The matched model has fewer than three profiles; WGCNA/GRN will use all ",
      "study profiles as an explicitly exploratory fallback."
    )
  }

  study_meta <- study_meta[
    match(colnames(matrix_study_raw)[
      colnames(matrix_study_raw) %in% study_meta$matrix_column
    ], study_meta$matrix_column),
    , drop = FALSE
  ]
  network_matrix_raw <- matrix_study_raw[, study_meta$matrix_column, drop = FALSE]
  network_sample_info <- study_meta
  network_sample_info$group <- factor(network_sample_info$group_id)
  rownames(network_sample_info) <- network_sample_info$matrix_column

} else {
  network_matrix_raw <- matrix_raw
  network_sample_info <- sample_info

  network_scope_label <- dataset_id
}

if (is_count_matrix) {
  network_dge <- DGEList(counts = network_matrix_raw)
  network_keep <- rowSums(cpm(network_dge) > 1) >= min(2, ncol(network_dge))
  network_dge <- network_dge[network_keep, , keep.lib.sizes = FALSE]
  network_dge <- calcNormFactors(network_dge, method = "TMM")
  network_log_expression <- cpm(network_dge, log = TRUE, prior.count = 1)
} else {
  network_variance <- apply(network_matrix_raw, 1, var, na.rm = TRUE)
  network_keep <- rowMeans(is.finite(network_matrix_raw)) == 1 &
    is.finite(network_variance) & network_variance > 0
  network_log_expression <- network_matrix_raw[network_keep, , drop = FALSE]
}

if (ncol(network_log_expression) < 3) {
  stop(
    "WGCNA/GRN require at least three study-level expression profiles. ",
    "This dataset contains only ", ncol(network_log_expression),
    " usable profiles and cannot support a gene coexpression/regulatory network."
  )
}

pca <- prcomp(t(logCPM_analysis), scale. = TRUE)
pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  group = sample_info$group,
  batch = sample_info$batch
)
p_pca <- ggplot(pca_df, aes(PC1, PC2, color = group, shape = batch)) +
  geom_point(size = 4) +
  theme_bw() +
  ggtitle(paste(cellline, "PCA (Normalized Expression)"))
p_pca
ggsave(file.path(outfig_dir, "PCA_normalized_expression.pdf"), p_pca, width = 6, height = 5)
ggsave(file.path(outfig_dir, "PCA_normalized_expression.png"), p_pca, width = 6, height = 5, dpi = 300)

plot_boxplot <- function(mat, title) {
  df <- melt(mat)
  colnames(df) <- c("Gene", "Sample", "LogCPM")
  df$Group <- as.character(sample_info[as.character(df$Sample), "group"])

  ggplot(df, aes(x = Sample, y = LogCPM, fill = Group)) +
    geom_boxplot(outlier.size = 0.5, alpha = 0.8) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = title, x = "",
         y = if (analysis_backend == "DESeq2") "log2(CPM+1)" else "Normalized expression") +
    scale_fill_manual(values = c("CK" = "#999999", "EXP" = "#E69F00"))
}

p_box <- plot_boxplot(logCPM_analysis, "Normalized Expression")
p_box
ggsave(file.path(outfig_dir, "Expression_Boxplot.pdf"), p_box, width = 6, height = 5)
ggsave(file.path(outfig_dir, "Expression_Boxplot.png"), p_box, width = 6, height = 5, dpi = 300)

plot_my_pca <- function(mat, info, title) {
  pca <- prcomp(t(mat), scale. = TRUE)
  percentVar <- round(pca$sdev^2 / sum(pca$sdev^2) * 100, 1)
  pca_data <- data.frame(
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    Group = info$group,
    Batch = info$batch
  )

  p <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Group, shape = Batch)) +
    geom_point(size = 4, alpha = 0.8) +
    theme_bw() +
    labs(
      title = title,
      x = paste0("PC1 (", percentVar[1], "%)"),
      y = paste0("PC2 (", percentVar[2], "%)")
    ) +
    scale_color_manual(values = c("CK" = "#377EB8", "EXP" = "#E41A1C"))
  if (min(table(pca_data$Group)) >= 3) {
    p <- p + stat_ellipse(aes(group = Group), linetype = 2, level = 0.95)
  }
  p
}

single_pca <- plot_my_pca(logCPM_analysis, sample_info, "Normalized Expression")
single_pca
ggsave(file.path(outfig_dir, "Normalized_Expression_PCA.pdf"), single_pca, width = 6, height = 5)
ggsave(file.path(outfig_dir, "Normalized_Expression_PCA.png"), single_pca, width = 6, height = 5, dpi = 300)

if (identical(organism_name, "Mus musculus")) {
  if (!requireNamespace("org.Mm.eg.db", quietly = TRUE)) {
    stop("Mouse dataset detected; install Bioconductor package org.Mm.eg.db.")
  }
  org_db <- getExportedValue("org.Mm.eg.db", "org.Mm.eg.db")
  kegg_organism <- "mmu"
} else {
  org_db <- org.Hs.eg.db
  kegg_organism <- "hsa"
}

if (descriptive_only) {
  analysis_backend <- paste0(analysis_backend, "_descriptive")
} else if (analysis_backend == "DESeq2") {
  deseq_design <- if (use_batch_covariate) ~ batch + group else ~ group
  dds <- DESeqDataSetFromMatrix(
    countData = analysis_counts,
    colData = sample_info,
    design = deseq_design
  )
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("group", "EXP", "CK"))
  res_shrunken <- tryCatch(
    lfcShrink(dds, coef = "group_EXP_vs_CK", type = "apeglm"),
    error = function(e) {
      warning("apeglm shrinkage failed; using unshrunk DESeq2 effects: ", conditionMessage(e))
      res
    }
  )
  res_raw_df <- as.data.frame(res_shrunken)
} else {
  if (use_batch_covariate) {
    design_limma <- model.matrix(~ 0 + group + batch, data = sample_info)
    contrast_vector <- rep(0, ncol(design_limma))
    names(contrast_vector) <- colnames(design_limma)
    contrast_vector["groupEXP"] <- 1
    contrast_vector["groupCK"] <- -1
  } else {
    design_limma <- model.matrix(~ 0 + group, data = sample_info)
    colnames(design_limma) <- levels(sample_info$group)
    contrast_vector <- makeContrasts(EXP - CK, levels = design_limma)
  }
  fit_limma <- lmFit(logCPM_analysis, design_limma)
  fit_limma <- contrasts.fit(
    fit_limma,
    contrasts = contrast_vector
  )
  fit_limma <- eBayes(fit_limma, robust = TRUE, trend = TRUE)
  limma_table <- topTable(fit_limma, number = Inf, sort.by = "none")
  res_raw_df <- data.frame(
    baseMean = rowMeans(logCPM_analysis[rownames(limma_table), , drop = FALSE], na.rm = TRUE),
    log2FoldChange = limma_table$logFC,
    lfcSE = fit_limma$stdev.unscaled[, 1] * fit_limma$sigma,
    stat = limma_table$t,
    pvalue = limma_table$P.Value,
    padj = limma_table$adj.P.Val,
    row.names = rownames(limma_table),
    stringsAsFactors = FALSE
  )
}

res_raw_df$matrix_id <- rownames(res_raw_df)
res_raw_df$ensembl <- if (feature_id_type == "ENSEMBL") res_raw_df$matrix_id else NA_character_

annotation_file <- Sys.getenv("FEATURE_ANNOTATION_FILE", unset = "")
annotation_candidates <- unique(c(
  annotation_file,
  file.path(dataset_root, "annotation", "feature_annotation.csv"),
  file.path(dataset_root, "feature_annotation.csv")
))
annotation_candidates <- annotation_candidates[nzchar(annotation_candidates)]
annotation_file <- annotation_candidates[file.exists(annotation_candidates)][1]

if (feature_id_type == "ENSEMBL") {
  ids <- suppressMessages(bitr(
    res_raw_df$matrix_id,
    fromType = "ENSEMBL",
    toType = c("SYMBOL", "ENTREZID"),
    OrgDb = org_db
  )) %>%
    rename(matrix_id = ENSEMBL)
} else if (feature_id_type == "SYMBOL") {
  ids <- suppressMessages(bitr(
    res_raw_df$matrix_id,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org_db
  )) %>%
    transmute(matrix_id = SYMBOL, SYMBOL, ENTREZID)
} else if (feature_id_type == "ENTREZID") {
  ids <- suppressMessages(bitr(
    res_raw_df$matrix_id,
    fromType = "ENTREZID",
    toType = "SYMBOL",
    OrgDb = org_db
  )) %>%
    transmute(matrix_id = ENTREZID, SYMBOL, ENTREZID)
} else if (feature_id_type == "PROBE") {
  if (is.na(annotation_file) || !length(annotation_file)) {
    stop(
      "Microarray probe IDs require feature_annotation.csv with columns ",
      "feature_id,SYMBOL and optionally ENTREZID/ENSEMBL. Checked: ",
      paste(annotation_candidates, collapse = "; ")
    )
  }
  ids <- read.csv(annotation_file, check.names = FALSE)
  required_annotation <- c("feature_id", "SYMBOL")
  if (!all(required_annotation %in% colnames(ids))) {
    stop("Feature annotation is missing columns: ",
         paste(setdiff(required_annotation, colnames(ids)), collapse = ", "))
  }
  if (!"ENTREZID" %in% colnames(ids)) ids$ENTREZID <- NA_character_
  if (!"ENSEMBL" %in% colnames(ids)) ids$ENSEMBL <- NA_character_
  ids <- ids %>%
    transmute(
      matrix_id = as.character(feature_id),
      SYMBOL = as.character(SYMBOL),
      ENTREZID = as.character(ENTREZID),
      mapped_ensembl = as.character(ENSEMBL)
    )
} else {
  stop("Unsupported feature_id_type: ", feature_id_type)
}

valid_mapped_ids <- ids %>%
  filter(
    !is.na(matrix_id), nzchar(as.character(matrix_id)),
    !is.na(SYMBOL), nzchar(as.character(SYMBOL)),
    !is.na(ENTREZID), nzchar(as.character(ENTREZID))
  ) %>%
  distinct(matrix_id)
annotation_mapping_qc <- data.frame(
  dataset_id = dataset_id,
  organism = organism_name,
  feature_id_type = feature_id_type,
  input_feature_n = length(unique(res_raw_df$matrix_id)),
  mapped_feature_n = nrow(valid_mapped_ids),
  mapped_percent = round(
    100 * nrow(valid_mapped_ids) / max(1L, length(unique(res_raw_df$matrix_id))),
    2
  ),
  stringsAsFactors = FALSE
)
write.csv(
  annotation_mapping_qc,
  file.path(outdata_dir, "Feature_Annotation_Mapping_QC.csv"),
  row.names = FALSE
)
cat(
  ">>> Feature annotation mapping: ",
  annotation_mapping_qc$mapped_feature_n, "/", annotation_mapping_qc$input_feature_n,
  " (", annotation_mapping_qc$mapped_percent, "%)\n",
  sep = ""
)

res_merged <- inner_join(res_raw_df, ids, by = "matrix_id")
if ("mapped_ensembl" %in% colnames(res_merged)) {
  res_merged$ensembl <- dplyr::coalesce(res_merged$ensembl, res_merged$mapped_ensembl)
}
if (identical(organism_name, "Mus musculus")) {
  res_merged$species_symbol <- res_merged$SYMBOL
  res_merged$SYMBOL <- toupper(res_merged$SYMBOL)
}

res_unique <- res_merged %>%
  filter(!is.na(SYMBOL), nzchar(SYMBOL)) %>%
  group_by(SYMBOL) %>%
  arrange(ifelse(is.na(padj), Inf, padj), desc(abs(log2FoldChange)), .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  ungroup()

res_unique$regulation <- ifelse(
  res_unique$padj < 0.05 & abs(res_unique$log2FoldChange) > 1,
  ifelse(res_unique$log2FoldChange > 1, "Up", "Down"),
  "NotSig"
)
res_unique <- res_unique %>%
  mutate(
    dataset_id = dataset_id,
    contrast_id = contrast_id,
    peptide = if (configured_dataset) dataset_record$peptide else NA_character_,
    model = paste(sort(unique(as.character(sample_info$model))), collapse = ";"),
    numerator = paste(sort(unique(as.character(sample_info$treatment[sample_info$group == "EXP"]))),
                      collapse = ";"),
    denominator = paste(sort(unique(as.character(sample_info$treatment[sample_info$group == "CK"]))),
                        collapse = ";"),
    time = paste(sort(unique(as.character(sample_info$time))), collapse = ";"),
    analysis_mode = analysis_mode,
    analysis_backend = analysis_backend
  )

write.csv(res_unique, file.path(outdata_dir, "DEGs_Final_Unique.csv"), row.names = FALSE)
cat(
  sprintf(
    "Unique DEGs: up = %d, down = %d\n",
    sum(res_unique$regulation == "Up"),
    sum(res_unique$regulation == "Down")
  )
)

p_vol <- ggplot(res_unique, aes(x = log2FoldChange, y = -log10(padj), color = regulation)) +
  geom_point(alpha = 0.5, size = 1.5) +
  scale_color_manual(values = c("Up" = "#E41A1C", "Down" = "#377EB8", "NotSig" = "gray")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  theme_bw() +
  ggtitle(paste(cellline, "Volcano Plot"))
p_vol
ggsave(file.path(outfig_dir, "Volcano_Plot.pdf"), p_vol, width = 7, height = 6)
ggsave(file.path(outfig_dir, "Volcano_Plot.png"), p_vol, width = 7, height = 6, dpi = 300)

res_unique$log10p <- -log10(res_unique$padj)
max_finite_p <- max(res_unique$log10p[is.finite(res_unique$log10p)], na.rm = TRUE)
res_unique$log10p[is.infinite(res_unique$log10p)] <- max_finite_p * 1.02

top_genes <- res_unique %>%
  filter(regulation != "NotSig") %>%
  group_by(regulation) %>%
  top_n(10, wt = abs(log2FoldChange)) %>%
  pull(SYMBOL)

res_unique$label <- ifelse(res_unique$SYMBOL %in% top_genes, res_unique$SYMBOL, "")
y_limit_tight <- max(res_unique$log10p, na.rm = TRUE) * 1.05

p_volcano <- ggplot(res_unique, aes(x = log2FoldChange, y = log10p, color = regulation)) +
  geom_point(alpha = 0.4, size = 1.3) +
  scale_color_manual(values = c("Up" = "#E41A1C", "Down" = "#377EB8", "NotSig" = "lightgray")) +
  geom_text_repel(
    aes(label = label),
    size = 3.2,
    max.overlaps = 50,
    box.padding = 0.8,
    point.padding = 0.3,
    segment.color = "black",
    segment.size = 0.3,
    force = 3,
    show.legend = FALSE
  ) +
  coord_cartesian(ylim = c(0, y_limit_tight), clip = "off") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black", size = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", size = 0.3) +
  theme_classic() +
  labs(
    title = paste(cellline, "Differential Expression"),
    x = "log2(Fold Change)",
    y = "-log10(Adjusted P-value)"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "plain", size = 14, margin = margin(b = 20)),
    axis.title.x = element_text(face = "plain", size = 12, margin = margin(t = 15)),
    axis.title.y = element_text(face = "plain", size = 12, margin = margin(r = 15)),
    axis.text = element_text(face = "plain", size = 10, color = "black"),
    legend.title = element_text(face = "plain"),
    legend.text = element_text(face = "plain"),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
  )

p_volcano
ggsave(file.path(outfig_dir, "Volcano_with_Labels.pdf"), p_volcano, width = 8, height = 7)
ggsave(file.path(outfig_dir, "Volcano_with_Labels.png"), p_volcano, width = 8, height = 7, dpi = 300)

deg_entrez_list <- if (skip_legacy_enrichment) character() else res_unique %>%
  filter(regulation != "NotSig", !is.na(ENTREZID), nzchar(as.character(ENTREZID))) %>%
  pull(ENTREZID) %>%
  unique()

if (length(deg_entrez_list) > 0) {
  go_bp <- enrichGO(
    gene = deg_entrez_list,
    OrgDb = org_db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    readable = TRUE
  )

  kegg_skip_file <- file.path(outdata_dir, "KEGG_ORA_SKIPPED.txt")
  if (file.exists(kegg_skip_file)) unlink(kegg_skip_file)
  kegg_error <- NA_character_
  kegg <- tryCatch(
    enrichKEGG(
      gene = deg_entrez_list,
      organism = kegg_organism,
      pvalueCutoff = 0.05
    ),
    error = function(e) {
      kegg_error <<- conditionMessage(e)
      warning(
        "KEGG ORA unavailable; continuing with GO/WGCNA/GENIE3: ",
        kegg_error
      )
      NULL
    }
  )
  if (!is.na(kegg_error)) {
    writeLines(
      c(
        "KEGG over-representation analysis was skipped.",
        paste("Reason:", kegg_error),
        "The remaining GO, WGCNA, GENIE3 and Atlas analyses continue normally."
      ),
      kegg_skip_file
    )
  }

  if (!is.null(go_bp) && nrow(as.data.frame(go_bp)) > 0) {
    cat(">>> Significant GO terms found, generating plots...\n")
    write.csv(as.data.frame(go_bp), file.path(outdata_dir, "GO_BP_results.csv"))

    p_go <- dotplot(go_bp, showCategory = 15, label_format = 50)
    ggsave(file.path(outfig_dir, "GO_dotplot.pdf"), p_go, width = 10, height = 9)
    ggsave(file.path(outfig_dir, "GO_dotplot.png"), p_go, width = 10, height = 9, dpi = 300)
  } else {
    cat(">>> No significant GO terms detected (p.adjust < 0.05)\n")
  }

  if (!is.null(kegg) && nrow(as.data.frame(kegg)) > 0) {
    cat(">>> Significant KEGG terms found, generating plots...\n")
    write.csv(as.data.frame(kegg), file.path(outdata_dir, "KEGG_results.csv"))

    p_kegg <- dotplot(kegg, showCategory = 15)
    ggsave(file.path(outfig_dir, "KEGG_dotplot.pdf"), p_kegg, width = 9, height = 8)
    ggsave(file.path(outfig_dir, "KEGG_dotplot.png"), p_kegg, width = 9, height = 8, dpi = 300)
  } else {
    cat(">>> No significant KEGG terms detected (p.adjust < 0.05)\n")
  }
}
if (exists("go_bp") && !is.null(go_bp) && nrow(as.data.frame(go_bp)) > 0) {
  print(dotplot(go_bp, showCategory = 15, label_format = 50))
}
if (exists("kegg") && !is.null(kegg) && nrow(as.data.frame(kegg)) > 0) {
  print(dotplot(kegg, showCategory = 15))
}

cat(">>> [GSEA] Running full ranked gene set enrichment for ", cellline, " ...\n")

rank_table <- if (skip_legacy_enrichment) res_unique[0, , drop = FALSE] else res_unique %>%
  filter(!is.na(ENTREZID), nzchar(as.character(ENTREZID)),
         is.finite(log2FoldChange)) %>%
  group_by(ENTREZID) %>%
  slice_max(abs(log2FoldChange), n = 1, with_ties = FALSE) %>%
  ungroup()
geneList <- rank_table$log2FoldChange
names(geneList) <- rank_table$ENTREZID
geneList <- sort(geneList, decreasing = TRUE)

if (skip_legacy_enrichment) {
  cat(">>> Legacy DEG enrichment skipped; Enrichment_v2 will be generated by rerun_enrichment_from_results.R.\n")
  gsea_go <- NULL
  gsea_kegg <- NULL
} else if (length(geneList) >= 100) {
  gsea_go <- tryCatch(
    gseGO(
      geneList = geneList,
      OrgDb = org_db,
      ont = "BP",
      pvalueCutoff = 0.05,
      verbose = FALSE
    ),
    error = function(e) {
      warning("GO GSEA failed: ", conditionMessage(e))
      NULL
    }
  )
  gsea_kegg <- tryCatch(
    gseKEGG(
      geneList = geneList,
      organism = kegg_organism,
      pvalueCutoff = 0.05
    ),
    error = function(e) {
      warning("KEGG GSEA failed: ", conditionMessage(e))
      NULL
    }
  )
} else {
  warning("Fewer than 100 ranked Entrez genes; GO/KEGG GSEA skipped.")
  gsea_go <- NULL
  gsea_kegg <- NULL
}

if (!is.null(gsea_go) && nrow(as.data.frame(gsea_go)) > 0) {
  cat(">>> GSEA GO returned significant terms, generating plots...\n")
  write.csv(as.data.frame(gsea_go), file.path(outdata_dir, "GSEA_GO_results.csv"))

  p_gsea_go <- dotplot(gsea_go, showCategory = 15, split = ".sign", label_format = 60) +
    facet_grid(. ~ .sign)
  ggsave(file.path(outfig_dir, "GSEA_GO_dotplot.png"), p_gsea_go, width = 12, height = 12, dpi = 300)

  library(enrichplot)
  p_ridge_go <- ridgeplot(gsea_go, showCategory = 15) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 9, lineheight = 0.8)) +
    labs(title = "GSEA GO Distribution")
  ggsave(file.path(outfig_dir, "GSEA_GO_ridgeplot.png"), p_ridge_go, width = 10, height = 8, dpi = 300)
}

if (!is.null(gsea_kegg) && nrow(as.data.frame(gsea_kegg)) > 0) {
  cat(">>> GSEA KEGG returned significant terms, generating plots...\n")
  write.csv(as.data.frame(gsea_kegg), file.path(outdata_dir, "GSEA_KEGG_results.csv"))

  p_gsea_kegg <- dotplot(gsea_kegg, showCategory = 15, split = ".sign", label_format = 50) +
    facet_grid(. ~ .sign)
  ggsave(file.path(outfig_dir, "GSEA_KEGG_dotplot.png"), p_gsea_kegg, width = 11, height = 10, dpi = 300)

  p_ridge_kegg <- ridgeplot(gsea_kegg, showCategory = 15) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 9, lineheight = 0.8)) +
    labs(title = "GSEA KEGG Distribution")
  ggsave(file.path(outfig_dir, "GSEA_KEGG_ridgeplot.png"), p_ridge_kegg, width = 10, height = 10, dpi = 300)
}

if (exists("p_gsea_go")) print(p_gsea_go)
if (exists("p_ridge_go")) print(p_ridge_go)
if (exists("p_gsea_kegg")) print(p_gsea_kegg)
if (exists("p_ridge_kegg")) print(p_ridge_kegg)

gene_module_map <- data.frame()
if (run_wgcna) {
suppressPackageStartupMessages({
  library(WGCNA)
  library(FactoMineR)
  library(factoextra)
  library(tidyverse)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(pheatmap)
  library(gridExtra)
})

disableWGCNAThreads()

wgcna_dir <- file.path(cell_dir, "WGCNA_Analysis_nobatch")
if (!dir.exists(wgcna_dir)) dir.create(wgcna_dir, recursive = TRUE)
setwd(wgcna_dir)

cat(">>> [WGCNA] Preparing input data...\n")

keep_matrix_ids <- intersect(res_unique$matrix_id, rownames(network_log_expression))



if (identical(dataset_id, "GSE311775") && length(keep_matrix_ids) > 5000L) {
  gene_variance <- apply(
    network_log_expression[keep_matrix_ids, , drop = FALSE], 1, var, na.rm = TRUE
  )
  keep_matrix_ids <- names(sort(gene_variance, decreasing = TRUE))[seq_len(5000L)]
  cat(">>> [WGCNA] GSE311775: top 5000 variable mapped genes across all study samples.\n")
}
datExpr_all <- as.data.frame(t(network_log_expression[keep_matrix_ids, , drop = FALSE]))
colnames(datExpr_all) <- res_unique$SYMBOL[match(keep_matrix_ids, res_unique$matrix_id)]

datTraits <- network_sample_info[rownames(datExpr_all), , drop = FALSE] %>%
  select(group) %>%
  mutate(groupNo = as.numeric(factor(group)))

wgcna_min_valid_samples <- min(4L, nrow(datExpr_all))
if (wgcna_min_valid_samples < 4L) {
  warning(
    "WGCNA is being calculated from only ", nrow(datExpr_all),
    " study profiles. The network and downstream GRN are exploratory; ",
    "goodSamplesGenes(minNSamples = ", wgcna_min_valid_samples, ") is used."
  )
}
gsg <- goodSamplesGenes(
  datExpr_all,
  minNSamples = wgcna_min_valid_samples,
  verbose = 3
)
if (!gsg$allOK) {
  datExpr_all <- datExpr_all[gsg$goodSamples, gsg$goodGenes]
  datTraits <- datTraits[gsg$goodSamples, , drop = FALSE]
}
if (nrow(datExpr_all) < 3L) {
  stop("Fewer than three valid study profiles remain after WGCNA quality control.")
}

sampleTree <- hclust(dist(datExpr_all), method = "average")
traitColors <- labels2colors(datTraits$group)

pdf("Step1_Sample_Dendrogram_and_Trait.pdf", width = 8, height = 6)
plotDendroAndColors(sampleTree, traitColors, groupLabels = "", main = "Sample dendrogram and trait heatmap")
dev.off()
png("Step1_Sample_Dendrogram_and_Trait.png", width = 8, height = 6, units = "in", res = 300)
plotDendroAndColors(sampleTree, traitColors, groupLabels = "", main = "Sample dendrogram and trait heatmap")
dev.off()

dat.pca <- PCA(datExpr_all, graph = FALSE)
network_palette <- scales::hue_pal()(nlevels(factor(datTraits$group)))
pca_plot <- fviz_pca_ind(
  dat.pca,
  title = "WGCNA Input PCA Analysis",
  habillage = datTraits$group,
  palette = network_palette,
  geom = c("point", "text"),
  repel = TRUE
) + theme_minimal()
pca_plot
ggsave("Step1_Sample_PCA_Analysis.pdf", pca_plot, width = 7, height = 7)
ggsave("Step1_Sample_PCA_Analysis.png", pca_plot, width = 7, height = 7, dpi = 300)

cat(">>> [WGCNA] Selecting soft threshold power...\n")
powers <- c(seq(1, 10, by = 1), seq(12, 20, by = 2))
sft <- tryCatch(
  pickSoftThreshold(
    datExpr_all,
    powerVector = powers,
    networkType = "unsigned",
    verbose = 5
  ),
  error = function(e) {
    warning("Soft-threshold estimation failed; using power 6: ", conditionMessage(e))
    NULL
  }
)

if (!is.null(sft) && !is.null(sft$fitIndices) && nrow(sft$fitIndices)) {
  png("Step2_Power_Selection.png", width = 10, height = 5, units = "in", res = 300)
  par(mfrow = c(1, 2))
  plot(
    sft$fitIndices[, 1],
    -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
    xlab = "Soft Threshold (power)",
    ylab = "Scale Free Topology Model Fit, signed R^2",
    type = "n",
    main = "Scale independence"
  )
  text(
    sft$fitIndices[, 1],
    -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
    labels = sft$fitIndices[, 1],
    col = "red"
  )
  abline(h = 0.85, col = "red")
  plot(
    sft$fitIndices[, 1],
    sft$fitIndices[, 5],
    xlab = "Soft Threshold (power)",
    ylab = "Mean Connectivity",
    type = "n",
    main = "Mean connectivity"
  )
  text(
    sft$fitIndices[, 1],
    sft$fitIndices[, 5],
    labels = sft$fitIndices[, 1],
    col = "red"
  )
  dev.off()
}

softPower <- if (!is.null(sft)) sft$powerEstimate else NA_real_
if (!is.finite(softPower)) softPower <- 6
softPower

cat(">>> [WGCNA] Building network and modules...\n")
net <- blockwiseModules(
  datExpr_all,
  checkMissingData = FALSE,
  power = softPower,
  networkType = "unsigned",
  TOMType = "unsigned",
  minModuleSize = 30,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs = FALSE,
  verbose = 3
)

moduleColors <- labels2colors(net$colors)
cat("Module distribution:\n")
print(table(moduleColors))

if (!exists("TOM")) {
  cat(">>> Calculating global TOM matrix for overall dendrogram...\n")
  TOM <- TOMsimilarityFromExpr(datExpr_all, power = softPower)
}
dissTOM <- 1 - TOM
geneTree <- hclust(as.dist(dissTOM), method = "average")
dynamicMods <- cutreeDynamic(
  dendro = geneTree,
  distM = dissTOM,
  deepSplit = 2,
  pamRespectsDendro = FALSE,
  minClusterSize = 30
)
dynamicColors <- labels2colors(dynamicMods)

dendro_width <- 24
dendro_height <- 18

pdf("Step3_Gene_Module_Dendrogram.pdf", width = dendro_width, height = dendro_height)
plotDendroAndColors(
  geneTree,
  cbind(dynamicColors, moduleColors),
  c("Dynamic Tree Cut", "Merged module colors"),
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = "Gene dendrogram and module colors"
)
dev.off()

png("Step3_Gene_Module_Dendrogram.png", width = dendro_width, height = dendro_height, units = "in", res = 300)
plotDendroAndColors(
  geneTree,
  cbind(dynamicColors, moduleColors),
  c("Dynamic Tree Cut", "Merged module colors"),
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = "Gene dendrogram and module colors"
)
dev.off()

cat(">>> [WGCNA] Estimating pairwise module effects...\n")
nGenes <- ncol(datExpr_all)
nNetworkSamples <- nrow(datExpr_all)

MEs0 <- moduleEigengenes(datExpr_all, moduleColors)$eigengenes
MEs <- orderMEs(MEs0)





association_group <- if ("group_id" %in% colnames(network_sample_info)) {
  as.character(network_sample_info[rownames(MEs), "group_id"])
} else {
  as.character(network_sample_info[rownames(MEs), "group"])
}
module_numerator_group <- if (configured_dataset) {
  as.character(contrast_record$numerator_group[1])
} else {
  "EXP"
}
module_denominator_group <- if (configured_dataset) {
  as.character(contrast_record$denominator_group[1])
} else {
  "CK"
}
module_pair_keep <- association_group %in% c(
  module_denominator_group, module_numerator_group
)
module_pair_group <- factor(
  association_group[module_pair_keep],
  levels = c(module_denominator_group, module_numerator_group)
)
module_pair_MEs <- MEs[module_pair_keep, , drop = FALSE]
module_pair_meta <- network_sample_info[
  rownames(MEs)[module_pair_keep], , drop = FALSE
]
module_pair_counts <- table(module_pair_group)
if (
  length(module_pair_counts) != 2L || any(module_pair_counts == 0L) ||
    nrow(module_pair_MEs) < 2L
) {
  stop(
    "Module association requires both registered contrast groups and at least ",
    "two pairwise samples. Found: ",
    paste(names(module_pair_counts), module_pair_counts, sep = "=", collapse = "; ")
  )
}

module_pair_indicator <- as.numeric(module_pair_group == module_numerator_group)
module_correlation <- vapply(
  MEs,
  function(x) suppressWarnings(cor(
    x[module_pair_keep], module_pair_indicator,
    use = "pairwise.complete.obs"
  )),
  numeric(1)
)

module_effect_size <- colMeans(
  module_pair_MEs[module_pair_group == module_numerator_group, , drop = FALSE],
  na.rm = TRUE
) - colMeans(
  module_pair_MEs[module_pair_group == module_denominator_group, , drop = FALSE],
  na.rm = TRUE
)
names(module_effect_size) <- colnames(MEs)
module_pvalue <- setNames(rep(NA_real_, ncol(MEs)), colnames(MEs))

module_pair_design <- model.matrix(~ module_pair_group)
module_batch_adjusted <- FALSE
if (
  "batch" %in% colnames(module_pair_meta) &&
    nlevels(droplevels(factor(module_pair_meta$batch))) > 1L
) {
  module_batch <- droplevels(factor(module_pair_meta$batch))
  candidate_module_design <- model.matrix(
    ~ module_batch + module_pair_group
  )
  if (
    qr(candidate_module_design)$rank == ncol(candidate_module_design) &&
      nrow(candidate_module_design) > ncol(candidate_module_design)
  ) {
    module_pair_design <- candidate_module_design
    module_batch_adjusted <- TRUE
  } else {
    warning(
      "Module association batch is confounded or leaves no residual degrees ",
      "of freedom; using the pairwise treatment-only model."
    )
  }
}
module_pair_coef <- grep(
  "^module_pair_group", colnames(module_pair_design), value = TRUE
)
if (length(module_pair_coef) != 1L) {
  stop("Cannot identify the pairwise treatment coefficient for module association.")
}
module_association_inferential <- (
  nrow(module_pair_design) > ncol(module_pair_design)
)
if (module_association_inferential) {
  module_pair_fit <- eBayes(lmFit(t(module_pair_MEs), module_pair_design))
  module_pair_test <- topTable(
    module_pair_fit,
    coef = module_pair_coef,
    number = Inf,
    sort.by = "none"
  )
  module_pair_test <- module_pair_test[colnames(MEs), , drop = FALSE]
  module_effect_size <- module_pair_test$logFC
  names(module_effect_size) <- rownames(module_pair_test)
  module_pvalue <- module_pair_test$P.Value
  names(module_pvalue) <- rownames(module_pair_test)
} else {
  warning(
    "The pairwise module contrast has no residual degrees of freedom. ",
    "Effect sizes are descriptive; module P values/FDR are NA and selection ",
    "will use exploratory_fallback."
  )
}




module_FDR <- setNames(rep(NA_real_, length(module_pvalue)), names(module_pvalue))
biological_modules_for_fdr <- setdiff(
  intersect(colnames(MEs), names(module_pvalue)),
  "MEgrey"
)
biological_modules_for_fdr <- biological_modules_for_fdr[
  is.finite(module_pvalue[biological_modules_for_fdr])
]
module_FDR[biological_modules_for_fdr] <- p.adjust(
  module_pvalue[biological_modules_for_fdr],
  method = "BH"
)

module_trait_summary <- data.frame(
  module = colnames(MEs),
  contrast_id = contrast_id,
  numerator_group = module_numerator_group,
  denominator_group = module_denominator_group,
  n_numerator = unname(module_pair_counts[module_numerator_group]),
  n_denominator = unname(module_pair_counts[module_denominator_group]),
  batch_adjusted = module_batch_adjusted,
  association_inferential = module_association_inferential,
  effect_size = as.numeric(module_effect_size[colnames(MEs)]),
  correlation = as.numeric(module_correlation[colnames(MEs)]),
  pvalue = as.numeric(module_pvalue[colnames(MEs)]),
  module_FDR = as.numeric(module_FDR[colnames(MEs)]),
  module_selection = "not_selected",
  evidence_level = "not_selected",
  stringsAsFactors = FALSE
)

selection_candidates <- module_trait_summary %>%
  filter(module != "MEgrey", is.finite(effect_size)) %>%
  arrange(desc(abs(effect_size)), module_FDR, pvalue, desc(abs(correlation)))
fdr_modules <- selection_candidates %>%
  filter(is.finite(module_FDR), module_FDR < 0.10)
if (nrow(fdr_modules) > 0L) {
  relevant_mods <- fdr_modules$module
  module_selection_rule <- "FDR_lt_0.10"
  module_evidence_level <- "FDR_supported"
} else {
  if (!nrow(selection_candidates)) {
    stop("No non-grey WGCNA module has a finite pairwise effect size.")
  }

  relevant_mods <- selection_candidates$module[1]
  module_selection_rule <- "exploratory_fallback"
  module_evidence_level <- "exploratory"
}
module_trait_summary$module_selection[
  module_trait_summary$module %in% relevant_mods
] <- module_selection_rule
module_trait_summary$evidence_level[
  module_trait_summary$module %in% relevant_mods
] <- module_evidence_level
module_trait_summary <- module_trait_summary %>%
  arrange(
    desc(module_selection != "not_selected"), module_FDR,
    desc(abs(effect_size)), pvalue
  )
write.csv(
  module_trait_summary,
  "Step4_Module_Trait_Relationship_Table.csv",
  row.names = FALSE
)



moduleTraitCor <- matrix(
  module_correlation[colnames(MEs)], ncol = 1,
  dimnames = list(colnames(MEs), contrast_id)
)
moduleTraitEffect <- matrix(
  module_effect_size[colnames(MEs)], ncol = 1,
  dimnames = list(colnames(MEs), contrast_id)
)
moduleTraitPvalue <- matrix(
  module_pvalue[colnames(MEs)], ncol = 1,
  dimnames = list(colnames(MEs), contrast_id)
)
moduleTraitFDR <- matrix(
  module_FDR[colnames(MEs)], ncol = 1,
  dimnames = list(colnames(MEs), contrast_id)
)

textMatrix <- paste0(
  "effect=", signif(moduleTraitEffect, 2),
  "\nFDR=", signif(moduleTraitFDR, 2)
)
dim(textMatrix) <- dim(moduleTraitEffect)

heatmap_width <- max(9, 5 + ncol(moduleTraitEffect) * 2)
heatmap_height <- max(8, 3 + nrow(moduleTraitEffect) * 0.4)
heatmap_cex <- max(0.55, min(0.9, 16 / nrow(moduleTraitEffect)))
left_margin <- max(
  10, ceiling(max(nchar(rownames(moduleTraitEffect))) * 0.7)
)
effect_limit <- max(abs(moduleTraitEffect), na.rm = TRUE)
if (!is.finite(effect_limit) || effect_limit == 0) effect_limit <- 1

pdf(
  "Step4_Module_Trait_Relationship_Heatmap.pdf",
  width = heatmap_width, height = heatmap_height
)
par(mar = c(8, left_margin, 3, 6))
labeledHeatmap(
  Matrix = moduleTraitEffect,
  xLabels = colnames(moduleTraitEffect),
  yLabels = names(MEs),
  ySymbols = names(MEs),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = heatmap_cex,
  zlim = c(-effect_limit, effect_limit),
  main = "Pairwise module effects (treatment vs matched control)"
)
dev.off()

png(
  "Step4_Module_Trait_Relationship_Heatmap.png",
  width = heatmap_width, height = heatmap_height, units = "in", res = 300
)
par(mar = c(8, left_margin, 3, 6))
labeledHeatmap(
  Matrix = moduleTraitEffect,
  xLabels = colnames(moduleTraitEffect),
  yLabels = names(MEs),
  ySymbols = names(MEs),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = heatmap_cex,
  zlim = c(-effect_limit, effect_limit),
  main = "Pairwise module effects (treatment vs matched control)"
)
dev.off()

relevant_modules <- gsub("ME", "", relevant_mods)
selected_module <- relevant_modules[1]
cat(">>> [WGCNA] Running GO enrichment for selected modules...\n")
cat(">>> Module selection:", module_selection_rule, "\n")
cat(">>> Selected modules:", paste(relevant_modules, collapse = ", "), "\n")
cat(">>> Default summary module:", selected_module, "\n")

module_annotation_all <- module_trait_summary %>%
  transmute(
    module = gsub("^ME", "", module),
    module_effect_size = effect_size,
    module_correlation = correlation,
    module_pvalue = pvalue,
    module_FDR = module_FDR,
    module_selection = module_selection,
    evidence_level = evidence_level
  )
selected_module_annotation <- module_annotation_all %>%
  filter(module %in% relevant_modules)

gene_module_map <- data.frame(
  gene_symbol = colnames(datExpr_all),
  module = moduleColors,
  stringsAsFactors = FALSE
)





gene_entrez <- res_unique %>%
  select(SYMBOL, ENTREZID, any_of("species_symbol")) %>%
  filter(!is.na(SYMBOL), nzchar(SYMBOL), !is.na(ENTREZID), nzchar(ENTREZID)) %>%
  distinct(SYMBOL, .keep_all = TRUE)
gene_module_entrez <- gene_module_map %>%
  inner_join(gene_entrez, by = c("gene_symbol" = "SYMBOL")) %>%
  transmute(
    SYMBOL = gene_symbol,
    ENTREZID = as.character(ENTREZID),
    module = module
  ) %>%
  filter(module %in% relevant_modules) %>%
  distinct(ENTREZID, module, .keep_all = TRUE)

wgcna_go_status <- data.frame(
  mapped_module_genes = nrow(gene_module_entrez),
  relevant_modules = paste(relevant_modules, collapse = ";"),
  module_FDR = paste(
    signif(selected_module_annotation$module_FDR, 6),
    collapse = ";"
  ),
  module_selection = module_selection_rule,
  evidence_level = module_evidence_level,
  enriched_terms = 0L,
  status = "not_run",
  note = "",
  stringsAsFactors = FALSE
)
formula_res <- NULL
if (skip_legacy_enrichment) {
  wgcna_go_status$status <- "skipped_for_enrichment_v2"
  wgcna_go_status$note <- paste(
    "Legacy WGCNA module GO was skipped.",
    "rerun_enrichment_from_results.R regenerates it under Enrichment_v2."
  )
} else if (nrow(gene_module_entrez) > 0L) {
  formula_res <- tryCatch(
    compareCluster(
      ENTREZID ~ module,
      data = gene_module_entrez,
      fun = "enrichGO",
      OrgDb = org_db,
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05
    ),
    error = function(e) {
      wgcna_go_status$status <<- "failed"
      wgcna_go_status$note <<- conditionMessage(e)
      warning("WGCNA module GO enrichment failed; continuing: ", conditionMessage(e))
      NULL
    }
  )
} else {
  wgcna_go_status$status <- "skipped"
  wgcna_go_status$note <- "No annotated ENTREZID remained in the selected modules."
  warning("WGCNA module GO enrichment skipped: ", wgcna_go_status$note)
}

formula_df <- if (!is.null(formula_res)) as.data.frame(formula_res) else data.frame()
if (nrow(formula_df) > 0L) {
  wgcna_go_status$status <- "completed"
  wgcna_go_status$enriched_terms <- nrow(formula_df)
  wgcna_go_status$note <- "Significant module GO terms were exported."
  dotp <- dotplot(formula_res, showCategory = 10, label_format = 60)
  ggsave("Step6_Relevant_Modules_GO_Enrichment.pdf", dotp, width = 10, height = 12)
  ggsave("Step6_Relevant_Modules_GO_Enrichment.png", dotp, width = 10, height = 12, dpi = 300)
} else if (wgcna_go_status$status == "not_run") {
  wgcna_go_status$status <- "completed_no_terms"
  wgcna_go_status$note <- "No significant GO enrichment was found in the selected modules."
  cat(">>> No significant GO enrichment found for the selected WGCNA modules; continuing.\n")
}
write.csv(
  wgcna_go_status,
  "Step6_Relevant_Modules_GO_Enrichment_Status.csv",
  row.names = FALSE
)

cat(">>> [WGCNA] Exporting a focused primary-module network...\n")

export_full_wgcna_network <- FALSE
wgcna_focus_top_deg <- 80
wgcna_focus_top_hubs <- 60
wgcna_focus_min_nodes <- 40
wgcna_focus_max_nodes <- 150
wgcna_focus_edge_quantile <- 0.995
wgcna_focus_min_edges_per_node <- 2
wgcna_focus_target_edges_per_node <- 4
wgcna_focus_max_edges <- 1500

classify_cytoscape_node_type <- function(node_vec, tf_vec = character()) {
  case_when(
    grepl("^Pathway:", node_vec) ~ "Pathway",
    node_vec %in% tf_vec ~ "TranscriptionFactor",
    TRUE ~ "Gene"
  )
}

build_cytoscape_node_table <- function(node_names, module_name, network_name,
                                       deg_table = NULL, tf_vec = character(),
                                       extra_cols = NULL) {
  node_tbl <- data.frame(
    name = as.character(node_names),
    shared_name = as.character(node_names),
    node_name = as.character(node_names),
    display_name = as.character(node_names),
    module = module_name,
    network = network_name,
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      node_type = classify_cytoscape_node_type(node_name, tf_vec),
      is_tf = node_type == "TranscriptionFactor",
      is_pathway = node_type == "Pathway"
    )
  if (!is.null(deg_table) && nrow(deg_table) > 0) {
    node_tbl <- node_tbl %>%
      left_join(
        deg_table %>% select(SYMBOL, log2FoldChange, padj, regulation),
        by = c("node_name" = "SYMBOL")
      )
  }
  if (!is.null(extra_cols) && nrow(extra_cols) > 0) {
    node_tbl <- node_tbl %>%
      left_join(extra_cols, by = "node_name")
  }
  node_tbl
}

build_cytoscape_edge_table <- function(edge_df, module_name, network_name,
                                       tf_vec = character(),
                                       source_col = "Source",
                                       target_col = "Target",
                                       weight_col = "Weight",
                                       interaction_col = "Interaction",
                                       direction_value = "directed") {
  edge_tbl <- data.frame(
    source = as.character(edge_df[[source_col]]),
    target = as.character(edge_df[[target_col]]),
    weight = as.numeric(edge_df[[weight_col]]),
    stringsAsFactors = FALSE
  )
  if (interaction_col %in% colnames(edge_df)) {
    edge_tbl$interaction <- as.character(edge_df[[interaction_col]])
  } else {
    edge_tbl$interaction <- "coexpression"
  }
  edge_tbl %>%
    mutate(
      name = paste(source, interaction, target, sep = " "),
      shared_name = paste(source, interaction, target, sep = " "),
      direction = direction_value,
      module = module_name,
      network = network_name,
      source_type = classify_cytoscape_node_type(source, tf_vec),
      target_type = classify_cytoscape_node_type(target, tf_vec)
    )
}

select_wgcna_focus_nodes <- function(modTOM, modNames, deg_table,
                                     top_deg = 80, top_hubs = 60, min_nodes = 40, max_nodes = 150) {
  hub_tbl <- data.frame(
    node_name = modNames,
    intramodular_connectivity = rowSums(modTOM, na.rm = TRUE) - 1,
    stringsAsFactors = FALSE
  ) %>%
    arrange(desc(intramodular_connectivity), node_name)

  deg_ranked <- deg_table %>%
    filter(SYMBOL %in% modNames, regulation %in% c("Up", "Down")) %>%
    mutate(abs_lfc = abs(log2FoldChange)) %>%
    arrange(padj, desc(abs_lfc), SYMBOL)

  deg_nodes <- head(deg_ranked$SYMBOL, top_deg)
  hub_nodes <- head(hub_tbl$node_name, top_hubs)
  focus_nodes <- unique(c(deg_nodes, hub_nodes))

  if (length(focus_nodes) < min_nodes) {
    focus_nodes <- unique(c(focus_nodes, head(hub_tbl$node_name, min_nodes)))
  }
  if (length(focus_nodes) > max_nodes) {
    deg_keep <- head(deg_nodes, min(length(deg_nodes), ceiling(max_nodes * 0.6)))
    hub_fill <- head(setdiff(hub_tbl$node_name, deg_keep), max_nodes - length(deg_keep))
    focus_nodes <- unique(c(deg_keep, hub_fill))
  }

  list(
    focus_nodes = focus_nodes,
    hub_tbl = hub_tbl,
    deg_ranked = deg_ranked
  )
}

build_wgcna_focus_edges <- function(modTOM, focus_nodes, edge_quantile = 0.995,
                                    min_edges_per_node = 2,
                                    target_edges_per_node = 4,
                                    max_edges = 1500) {
  if (length(focus_nodes) < 2) {
    return(data.frame(Source = character(), Target = character(), Weight = numeric(), Interaction = character()))
  }

  subTOM <- modTOM[focus_nodes, focus_nodes, drop = FALSE]
  upper_idx <- which(upper.tri(subTOM, diag = FALSE), arr.ind = TRUE)
  edge_tbl <- data.frame(
    Source = rownames(subTOM)[upper_idx[, 1]],
    Target = colnames(subTOM)[upper_idx[, 2]],
    Weight = subTOM[upper_idx],
    stringsAsFactors = FALSE
  ) %>%
    filter(is.finite(Weight)) %>%
    arrange(desc(Weight))

  if (nrow(edge_tbl) == 0) {
    return(mutate(edge_tbl, Interaction = "coexpression"))
  }

  edge_tbl <- edge_tbl %>%
    mutate(PairKey = paste(pmin(Source, Target), pmax(Source, Target), sep = "\r"))
  weight_cutoff <- suppressWarnings(quantile(edge_tbl$Weight, probs = edge_quantile, na.rm = TRUE, type = 8))
  if (!is.finite(weight_cutoff)) {
    weight_cutoff <- edge_tbl$Weight[min(nrow(edge_tbl), max_edges)]
  }




  incident_edges <- bind_rows(
    edge_tbl %>% transmute(Node = Source, PairKey, Weight),
    edge_tbl %>% transmute(Node = Target, PairKey, Weight)
  ) %>%
    group_by(Node) %>%
    arrange(desc(Weight), PairKey, .by_group = TRUE) %>%
    slice_head(n = max(1L, as.integer(min_edges_per_node))) %>%
    ungroup()

  backbone_keys <- unique(incident_edges$PairKey)
  quantile_keys <- edge_tbl$PairKey[edge_tbl$Weight >= weight_cutoff]
  target_edge_n <- min(
    as.integer(max_edges),
    nrow(edge_tbl),
    max(
      length(focus_nodes) - 1L,
      ceiling(length(focus_nodes) * target_edges_per_node)
    )
  )
  strongest_keys <- head(edge_tbl$PairKey, target_edge_n)

  edge_pool <- edge_tbl %>%
    filter(PairKey %in% unique(c(backbone_keys, quantile_keys, strongest_keys))) %>%
    arrange(desc(Weight), PairKey)
  backbone_edges <- edge_pool %>%
    filter(PairKey %in% backbone_keys)
  additional_edge_n <- max(0L, as.integer(max_edges) - nrow(backbone_edges))
  additional_edges <- edge_pool %>%
    filter(!(PairKey %in% backbone_keys)) %>%
    slice_head(n = additional_edge_n)
  edge_focus <- bind_rows(backbone_edges, additional_edges) %>%
    distinct(PairKey, .keep_all = TRUE) %>%
    arrange(desc(Weight), PairKey) %>%
    select(-PairKey)

  edge_focus %>%
    mutate(Interaction = "coexpression")
}

network_node_info <- data.frame(
  nodeName = colnames(datExpr_all),
  module = moduleColors,
  stringsAsFactors = FALSE
) %>%
  left_join(
    res_unique %>% select(SYMBOL, log2FoldChange, padj, regulation),
    by = c("nodeName" = "SYMBOL")
  ) %>%
  left_join(module_annotation_all, by = "module") %>%
  mutate(wgcna_color = module)

dimnames(TOM) <- list(colnames(datExpr_all), colnames(datExpr_all))
if (!isTRUE(export_full_wgcna_network)) {
  focus_edge_tables <- list()
  focus_node_tables <- list()
  focus_status_tables <- list()
  export_modules <- intersect(selected_module, unique(moduleColors))
  if (!length(export_modules)) {
    fallback_modules <- setdiff(unique(moduleColors), "grey")
    if (!length(fallback_modules)) {
      stop("WGCNA produced no non-grey module; a meaningful network cannot be exported.")
    }
    export_modules <- fallback_modules[1]
    warning(
      "The selected WGCNA module was unavailable at export time; using module ",
      export_modules, " as a non-grey fallback."
    )
  }

  for (target_module in export_modules) {
    mod_names <- colnames(datExpr_all)[moduleColors == target_module]
    mod_tom <- TOM[mod_names, mod_names, drop = FALSE]
    focus_selection <- select_wgcna_focus_nodes(
      modTOM = mod_tom,
      modNames = mod_names,
      deg_table = res_unique,
      top_deg = wgcna_focus_top_deg,
      top_hubs = wgcna_focus_top_hubs,
      min_nodes = wgcna_focus_min_nodes,
      max_nodes = wgcna_focus_max_nodes
    )
    focus_nodes <- focus_selection$focus_nodes
    focus_edges <- build_wgcna_focus_edges(
      modTOM = mod_tom,
      focus_nodes = focus_nodes,
      edge_quantile = wgcna_focus_edge_quantile,
      min_edges_per_node = wgcna_focus_min_edges_per_node,
      target_edges_per_node = wgcna_focus_target_edges_per_node,
      max_edges = wgcna_focus_max_edges
    )
    deg_nodes <- intersect(focus_nodes, focus_selection$deg_ranked$SYMBOL)
    hub_nodes <- intersect(
      focus_nodes,
      head(focus_selection$hub_tbl$node_name, wgcna_focus_top_hubs)
    )

    focus_edge_tables[[target_module]] <- focus_edges %>%
      transmute(
        source = Source,
        target = Target,
        weight = Weight,
        interaction = Interaction,
        module = target_module,
        source_module = target_module,
        target_module = target_module,
        module_FDR = selected_module_annotation$module_FDR[
          match(target_module, selected_module_annotation$module)
        ],
        module_selection = selected_module_annotation$module_selection[
          match(target_module, selected_module_annotation$module)
        ],
        evidence_level = selected_module_annotation$evidence_level[
          match(target_module, selected_module_annotation$module)
        ]
      )

    focus_node_tables[[target_module]] <- network_node_info %>%
      filter(nodeName %in% focus_nodes) %>%
      transmute(
        Id = nodeName,
        Label = nodeName,
        module = module,
        log2FoldChange = log2FoldChange,
        padj = padj,
        regulation = regulation,
        wgcna_color = wgcna_color,
        module_effect_size = module_effect_size,
        module_correlation = module_correlation,
        module_pvalue = module_pvalue,
        module_FDR = module_FDR,
        module_selection = module_selection,
        evidence_level = evidence_level,
        intramodular_connectivity = focus_selection$hub_tbl$intramodular_connectivity[
          match(nodeName, focus_selection$hub_tbl$node_name)
        ],
        focus_reason = case_when(
          nodeName %in% deg_nodes & nodeName %in% hub_nodes ~ "DEG;hub",
          nodeName %in% deg_nodes ~ "DEG",
          nodeName %in% hub_nodes ~ "hub",
          TRUE ~ "connectivity_fill"
        ),
        node_type = "Gene",
        is_tf = FALSE,
        is_pathway = FALSE
      )

    focus_status_tables[[target_module]] <- data.frame(
      module = target_module,
      module_gene_n = length(mod_names),
      selected_node_n = length(focus_nodes),
      selected_deg_n = length(deg_nodes),
      exported_edge_n = nrow(focus_edges),
      isolated_node_n = sum(!focus_nodes %in% unique(c(focus_edges$Source, focus_edges$Target))),
      module_effect_size = selected_module_annotation$module_effect_size[
        match(target_module, selected_module_annotation$module)
      ],
      module_correlation = selected_module_annotation$module_correlation[
        match(target_module, selected_module_annotation$module)
      ],
      module_pvalue = selected_module_annotation$module_pvalue[
        match(target_module, selected_module_annotation$module)
      ],
      module_FDR = selected_module_annotation$module_FDR[
        match(target_module, selected_module_annotation$module)
      ],
      module_selection = selected_module_annotation$module_selection[
        match(target_module, selected_module_annotation$module)
      ],
      evidence_level = selected_module_annotation$evidence_level[
        match(target_module, selected_module_annotation$module)
      ],
      export_mode = "focused_primary_module_DEG_hub_TOM",
      stringsAsFactors = FALSE
    )
  }

  network_edge_info <- bind_rows(focus_edge_tables)
  network_node_export <- bind_rows(focus_node_tables) %>% distinct(Id, .keep_all = TRUE)
  wgcna_export_status <- bind_rows(focus_status_tables)
} else {
  gephi_export <- exportNetworkToCytoscape(
    TOM,
    weighted = TRUE,
    threshold = 0.5,
    nodeNames = colnames(datExpr_all),
    nodeAttr = moduleColors
  )

  network_edge_info <- gephi_export$edgeData %>%
    rename(
      source = fromNode,
      target = toNode,
      weight = weight
    ) %>%
    select(-any_of(c("fromAltName", "toAltName"))) %>%
    mutate(
      interaction = "coexpression",
      source_module = moduleColors[match(source, colnames(datExpr_all))],
      target_module = moduleColors[match(target, colnames(datExpr_all))]
    )

  network_node_export <- gephi_export$nodeData %>%
    rename(Id = nodeName) %>%
    left_join(network_node_info, by = c("Id" = "nodeName")) %>%
    mutate(
      Label = Id,
      node_type = "Gene",
      is_tf = FALSE,
      is_pathway = FALSE
    ) %>%
    select(
      Id, Label, module, log2FoldChange, padj, regulation, wgcna_color,
      module_effect_size, module_correlation, module_pvalue, module_FDR,
      module_selection, evidence_level, node_type, is_tf, is_pathway
    )

  wgcna_export_status <- data.frame(
    module = "all",
    module_gene_n = ncol(datExpr_all),
    selected_node_n = nrow(network_node_export),
    selected_deg_n = sum(network_node_export$regulation %in% c("Up", "Down"), na.rm = TRUE),
    exported_edge_n = nrow(network_edge_info),
    isolated_node_n = sum(
      !network_node_export$Id %in%
        unique(c(network_edge_info$source, network_edge_info$target))
    ),
    module_effect_size = NA_real_,
    module_correlation = NA_real_,
    module_pvalue = NA_real_,
    module_FDR = NA_real_,
    module_selection = "all_modules_unfiltered",
    evidence_level = "descriptive_full_export",
    export_mode = "full_threshold_0.5",
    stringsAsFactors = FALSE
  )
}

write.csv(
  network_edge_info,
  file.path(wgcna_dir, "Step8_WGCNA_Network_Edges.csv"),
  row.names = FALSE
)
write.csv(
  network_node_export,
  file.path(wgcna_dir, "Step8_WGCNA_Network_Nodes.csv"),
  row.names = FALSE
)
write.csv(
  wgcna_export_status,
  file.path(wgcna_dir, "Step8_WGCNA_Network_Export_Status.csv"),
  row.names = FALSE
)
primary_module_for_assignment <- if (!isTRUE(export_full_wgcna_network)) export_modules else selected_module
write.csv(
  network_node_info %>%
    transmute(
      Id = nodeName,
      Label = nodeName,
      module,
      log2FoldChange,
      padj,
      regulation,
      wgcna_color,
      module_effect_size,
      module_correlation,
      module_pvalue,
      module_FDR,
      module_selection,
      evidence_level,
      is_primary_module = module %in% primary_module_for_assignment,
      is_exported_focus_node = nodeName %in% network_node_export$Id
    ),
  file.path(wgcna_dir, "Step8_WGCNA_Full_Gene_Module_Assignment.csv"),
  row.names = FALSE
)

cat(">>> [WGCNA] Network CSV export completed: ",
    nrow(network_node_export), " nodes, ", nrow(network_edge_info), " edges.\n",
    sep = "")
} else {
  cat(">>> [WGCNA] Skipped by contrast design (small n or non-network evidence tier).\n")
}

grn_edge_export <- data.frame()
grn_node_export <- data.frame()
if (run_grn) {
cat(">>> [GRN] Building gene regulatory network...\n")
grn_edges_per_module <- 500L
grn_max_export_edges <- 3000L

tf_file <- file.path(
  result_root,
  if (identical(organism_name, "Mus musculus")) {
    "Mus_musculus_TF.txt"
  } else {
    "Homo_sapiens_TF.txt"
  }
)

if (file.exists(tf_file)) {
  tf_df <- read.delim(tf_file, header = TRUE, stringsAsFactors = FALSE)
  col_idx <- grep("symbol", colnames(tf_df), ignore.case = TRUE)
  if (length(col_idx) > 0) {
    tf_all <- unique(tf_df[, col_idx[1]])
    cat(">>> Loaded local TF list with", length(tf_all), "TFs.\n")
  } else {
    stop("TF file does not contain a Symbol column.")
  }
} else {
  cat(
    ">>> Species-specific TF file not found (", basename(tf_file),
    "). Falling back to GO:0003700 annotation from the active OrgDb.\n",
    sep = ""
  )
  tf_entrez <- AnnotationDbi::select(
    org_db,
    keys = "GO:0003700",
    keytype = "GO",
    columns = "ENTREZID"
  )$ENTREZID
  tf_all <- bitr(tf_entrez, fromType = "ENTREZID", toType = "SYMBOL", OrgDb = org_db)$SYMBOL
}
tf_all <- unique(trimws(as.character(tf_all)))
tf_all <- tf_all[!is.na(tf_all) & nzchar(tf_all)]
if (identical(organism_name, "Mus musculus")) tf_all <- toupper(tf_all)





expressed_tf_all <- intersect(tf_all, colnames(datExpr_all))
tf_variance <- if (length(expressed_tf_all)) {
  apply(datExpr_all[, expressed_tf_all, drop = FALSE], 2, var, na.rm = TRUE)
} else {
  numeric()
}
tf_variance <- sort(tf_variance[is.finite(tf_variance)], decreasing = TRUE)
ranked_expressed_tfs <- names(tf_variance)

grn_min_regulator_n <- suppressWarnings(as.integer(
  Sys.getenv("GENIE3_MIN_REGULATORS", unset = "15")
))
if (!is.finite(grn_min_regulator_n)) grn_min_regulator_n <- 15L
grn_min_regulator_n <- max(10L, min(20L, grn_min_regulator_n))

contrast_tf_stats <- data.frame(
  TF = expressed_tf_all,
  contrast_effect = NA_real_,
  contrast_pvalue = NA_real_,
  stringsAsFactors = FALSE
)
if (length(expressed_tf_all)) {
  tf_pair_expression <- datExpr_all[
    module_pair_keep, expressed_tf_all, drop = FALSE
  ]
  contrast_tf_stats$contrast_effect <- colMeans(
    tf_pair_expression[
      module_pair_group == module_numerator_group, , drop = FALSE
    ],
    na.rm = TRUE
  ) - colMeans(
    tf_pair_expression[
      module_pair_group == module_denominator_group, , drop = FALSE
    ],
    na.rm = TRUE
  )
  if (module_association_inferential) {
    tf_pair_fit <- eBayes(lmFit(
      t(tf_pair_expression),
      module_pair_design
    ))
    tf_pair_test <- topTable(
      tf_pair_fit,
      coef = module_pair_coef,
      number = Inf,
      sort.by = "none"
    )
    tf_pair_test <- tf_pair_test[expressed_tf_all, , drop = FALSE]
    contrast_tf_stats$contrast_effect <- tf_pair_test$logFC
    contrast_tf_stats$contrast_pvalue <- tf_pair_test$P.Value
  }
}
grn_edge_tables <- list()
grn_node_tables <- list()
grn_module_status_tables <- list()
for (target_module in relevant_modules) {
  cat("\n>>> Processing significant module [", target_module, "] ...\n")

  mod_genes_symbols <- colnames(datExpr_all)[moduleColors == target_module]

  tf_in_module <- intersect(expressed_tf_all, mod_genes_symbols)
  regulators_for_genie3 <- tf_in_module
  regulator_source_map <- data.frame(
    TF = tf_in_module,
    TF_source = rep("module_internal", length(tf_in_module)),
    stringsAsFactors = FALSE
  )

  additional_tf_n <- max(
    0L, grn_min_regulator_n - length(regulators_for_genie3)
  )
  external_tfs <- setdiff(expressed_tf_all, regulators_for_genie3)
  associated_tf_candidates <- data.frame()
  if (additional_tf_n > 0L && length(external_tfs)) {
    module_me_name <- paste0("ME", target_module)
    module_me <- MEs[[module_me_name]]
    me_cor <- vapply(
      external_tfs,
      function(tf) suppressWarnings(cor(
        datExpr_all[, tf], module_me,
        use = "pairwise.complete.obs"
      )),
      numeric(1)
    )
    associated_tf_candidates <- data.frame(
      TF = external_tfs,
      module_eigengene_correlation = as.numeric(me_cor),
      stringsAsFactors = FALSE
    ) %>%
      left_join(contrast_tf_stats, by = "TF") %>%
      mutate(
        me_rank = rank(
          -abs(module_eigengene_correlation),
          ties.method = "min", na.last = "keep"
        ),
        contrast_rank = rank(
          -abs(contrast_effect),
          ties.method = "min", na.last = "keep"
        ),
        best_rank = pmin(
          ifelse(is.finite(me_rank), me_rank, Inf),
          ifelse(is.finite(contrast_rank), contrast_rank, Inf)
        ),
        joint_rank = ifelse(
          is.finite(me_rank), me_rank, length(external_tfs) + 1
        ) + ifelse(
          is.finite(contrast_rank), contrast_rank, length(external_tfs) + 1
        ),
        TF_source = case_when(
          is.finite(me_rank) &
            (!is.finite(contrast_rank) | me_rank <= contrast_rank) ~
            "module_eigengene_associated",
          is.finite(contrast_rank) ~ "contrast_associated",
          TRUE ~ NA_character_
        )
      ) %>%
      filter(is.finite(best_rank), !is.na(TF_source)) %>%
      arrange(best_rank, joint_rank, contrast_pvalue, TF) %>%
      slice_head(n = additional_tf_n)

    regulators_for_genie3 <- unique(c(
      regulators_for_genie3,
      associated_tf_candidates$TF
    ))
    regulator_source_map <- bind_rows(
      regulator_source_map,
      associated_tf_candidates %>% select(TF, TF_source)
    )
  }

  remaining_tf_n <- max(
    0L, grn_min_regulator_n - length(regulators_for_genie3)
  )
  if (remaining_tf_n > 0L) {
    study_fallback_tfs <- head(
      setdiff(ranked_expressed_tfs, regulators_for_genie3),
      remaining_tf_n
    )
    regulators_for_genie3 <- unique(c(
      regulators_for_genie3, study_fallback_tfs
    ))
    regulator_source_map <- bind_rows(
      regulator_source_map,
      data.frame(
        TF = study_fallback_tfs,
        TF_source = rep("study_level_variance", length(study_fallback_tfs)),
        stringsAsFactors = FALSE
      )
    )
  }
  regulator_source_map <- regulator_source_map %>%
    distinct(TF, .keep_all = TRUE) %>%
    filter(TF %in% regulators_for_genie3)

  module_grn_annotation <- selected_module_annotation %>%
    filter(module == target_module)
  if (nrow(module_grn_annotation) != 1L) {
    stop("Missing module-selection annotation for GRN module ", target_module)
  }
  tf_source_counts <- regulator_source_map %>%
    count(TF_source, name = "n") %>%
    arrange(match(
      TF_source,
      c(
        "module_internal", "module_eigengene_associated",
        "contrast_associated", "study_level_variance"
      )
    ))
  TF_source_summary <- paste(
    tf_source_counts$TF_source, tf_source_counts$n,
    sep = ":", collapse = ";"
  )
  regulator_scope <- paste(unique(regulator_source_map$TF_source), collapse = "+")
  TF_coverage <- if (length(regulators_for_genie3)) {
    length(tf_in_module) / length(regulators_for_genie3)
  } else {
    0
  }
  grn_evidence_level <- if (
    identical(module_grn_annotation$module_selection, "exploratory_fallback")
  ) {
    "exploratory"
  } else if (length(tf_in_module) < length(regulators_for_genie3)) {
    "FDR_supported_TF_supplemented"
  } else {
    "FDR_supported"
  }

  cat(
    ">>> TF candidates: internal=", length(tf_in_module),
    "; total=", length(regulators_for_genie3),
    "; sources=", TF_source_summary, ".\n",
    sep = ""
  )
  if (length(mod_genes_symbols) == 0L || length(regulators_for_genie3) < 2L) {
    reason <- if (length(mod_genes_symbols) == 0L) {
      "No genes remain in the focal module."
    } else {
      paste0(
        "Only ", length(regulators_for_genie3),
        " expressed TF candidate(s) are available; GENIE3 requires at least two."
      )
    }
    warning("Skipping GENIE3 module ", target_module, ": ", reason)
    grn_module_status_tables[[target_module]] <- data.frame(
      module = target_module,
      module_gene_n = length(mod_genes_symbols),
      module_tf_n = length(tf_in_module),
      n_module_TF = length(tf_in_module),
      regulator_n = length(regulators_for_genie3),
      regulator_scope = regulator_scope,
      TF_source = TF_source_summary,
      TF_coverage = TF_coverage,
      module_effect_size = module_grn_annotation$module_effect_size,
      module_correlation = module_grn_annotation$module_correlation,
      module_pvalue = module_grn_annotation$module_pvalue,
      module_FDR = module_grn_annotation$module_FDR,
      module_selection = module_grn_annotation$module_selection,
      evidence_level = grn_evidence_level,
      status = "skipped",
      note = reason,
      stringsAsFactors = FALSE
    )
    next
  }

  grn_input_genes <- unique(c(mod_genes_symbols, regulators_for_genie3))
  grn_expr_final <- t(datExpr_all[, grn_input_genes, drop = FALSE])
  set.seed(123)
  genie3_error <- NULL
  weight_matrix <- tryCatch(
    GENIE3(
      exprMatrix = as.matrix(grn_expr_final),
      regulators = regulators_for_genie3,
      nTrees = 1000,
      nCores = 1
    ),
    error = function(e) {
      genie3_error <<- conditionMessage(e)
      NULL
    }
  )
  if (is.null(weight_matrix)) {
    warning("Skipping GENIE3 module ", target_module, ": ", genie3_error)
    grn_module_status_tables[[target_module]] <- data.frame(
      module = target_module,
      module_gene_n = length(mod_genes_symbols),
      module_tf_n = length(tf_in_module),
      n_module_TF = length(tf_in_module),
      regulator_n = length(regulators_for_genie3),
      regulator_scope = regulator_scope,
      TF_source = TF_source_summary,
      TF_coverage = TF_coverage,
      module_effect_size = module_grn_annotation$module_effect_size,
      module_correlation = module_grn_annotation$module_correlation,
      module_pvalue = module_grn_annotation$module_pvalue,
      module_FDR = module_grn_annotation$module_FDR,
      module_selection = module_grn_annotation$module_selection,
      evidence_level = grn_evidence_level,
      status = "failed",
      note = genie3_error,
      stringsAsFactors = FALSE
    )
    next
  }

  link_list <- getLinkList(weight_matrix)
  colnames(link_list) <- c("Source", "Target", "Weight")
  grn_edges <- link_list %>%
    filter(
      Source %in% regulators_for_genie3,
      Target %in% mod_genes_symbols
    ) %>%
    arrange(desc(Weight)) %>%
    head(grn_edges_per_module) %>%
    mutate(Interaction = "TF-Target")
  grn_module_status_tables[[target_module]] <- data.frame(
    module = target_module,
    module_gene_n = length(mod_genes_symbols),
    module_tf_n = length(tf_in_module),
    n_module_TF = length(tf_in_module),
    regulator_n = length(regulators_for_genie3),
    regulator_scope = regulator_scope,
    TF_source = TF_source_summary,
    TF_coverage = TF_coverage,
    module_effect_size = module_grn_annotation$module_effect_size,
    module_correlation = module_grn_annotation$module_correlation,
    module_pvalue = module_grn_annotation$module_pvalue,
    module_FDR = module_grn_annotation$module_FDR,
    module_selection = module_grn_annotation$module_selection,
    evidence_level = grn_evidence_level,
    status = "completed",
    note = paste0(nrow(grn_edges), " retained TF-to-module edges."),
    stringsAsFactors = FALSE
  )

  network_edges_kegg <- data.frame()
  if (exists("kegg") && !is.null(kegg)) {
    kegg_df <- as.data.frame(kegg)
    if (nrow(kegg_df) > 0) {
      sig_kegg <- kegg_df %>% filter(p.adjust < 0.05) %>% head(5)
      deg_symbols <- res_unique %>% filter(regulation != "NotSig") %>% pull(SYMBOL)

      for (i in seq_len(nrow(sig_kegg))) {
        pathway_symbols <- suppressMessages(
          bitr(
            strsplit(sig_kegg$geneID[i], "/")[[1]],
            fromType = "ENTREZID",
            toType = "SYMBOL",
            OrgDb = org_db
          )$SYMBOL
        )
        common_genes <- intersect(pathway_symbols, deg_symbols)
        if (length(common_genes) > 0) {
          temp_df <- data.frame(
            Source = common_genes,
            Target = paste0("Pathway: ", sig_kegg$Description[i]),
            Weight = 1,
            Interaction = "Gene-Pathway"
          )
          network_edges_kegg <- rbind(network_edges_kegg, temp_df)
        }
      }
    }
  }

  final_edges <- rbind(grn_edges, network_edges_kegg)
  final_edges <- final_edges %>%
    mutate(
      module = target_module,
      source_module = moduleColors[match(Source, colnames(datExpr_all))],
      target_module = ifelse(
        grepl("^Pathway:", Target),
        "Pathway",
        moduleColors[match(Target, colnames(datExpr_all))]
      ),
      TF_source = regulator_source_map$TF_source[
        match(Source, regulator_source_map$TF)
      ],
      n_module_TF = length(tf_in_module),
      TF_coverage = TF_coverage,
      module_effect_size = module_grn_annotation$module_effect_size,
      module_FDR = module_grn_annotation$module_FDR,
      module_selection = module_grn_annotation$module_selection,
      evidence_level = grn_evidence_level
    )
  grn_edge_tables[[target_module]] <- final_edges

  all_nodes_in_mod <- unique(c(as.character(final_edges$Source), as.character(final_edges$Target)))
  node_attr <- data.frame(Node = all_nodes_in_mod) %>%
    mutate(Type = case_when(
      Node %in% tf_all ~ "TranscriptionFactor",
      grepl("^Pathway:", Node) ~ "Pathway",
      TRUE ~ "TargetGene"
    )) %>%
    mutate(
      Module = target_module,
      nodeName = Node
    )

  deg_info <- res_unique %>% select(SYMBOL, log2FoldChange, regulation)
  node_attr <- left_join(node_attr, deg_info, by = c("Node" = "SYMBOL")) %>%
    mutate(
      is_tf = Type == "TranscriptionFactor",
      is_pathway = Type == "Pathway",
      TF_source = regulator_source_map$TF_source[
        match(Node, regulator_source_map$TF)
      ],
      n_module_TF = length(tf_in_module),
      TF_coverage = TF_coverage,
      module_effect_size = module_grn_annotation$module_effect_size,
      module_FDR = module_grn_annotation$module_FDR,
      module_selection = module_grn_annotation$module_selection,
      evidence_level = grn_evidence_level
    )
  grn_node_tables[[target_module]] <- node_attr
}

balance_grn_edge_export <- function(edge_candidates, per_module_cap = 500L,
                                    max_edges = 3000L) {
  if (!nrow(edge_candidates)) {
    return(edge_candidates)
  }

  edge_candidates <- edge_candidates %>%
    distinct(Source, Target, Interaction, module, .keep_all = TRUE) %>%
    arrange(desc(Weight), Source, Target)

  if (nrow(edge_candidates) <= max_edges) {
    return(edge_candidates)
  }

  context_edges <- edge_candidates %>% filter(Interaction != "TF-Target")
  regulatory_edges <- edge_candidates %>% filter(Interaction == "TF-Target")
  available_regulatory_n <- max(0L, as.integer(max_edges) - nrow(context_edges))
  if (!available_regulatory_n) {
    return(context_edges %>% slice_head(n = as.integer(max_edges)))
  }

  module_n <- max(1L, n_distinct(regulatory_edges$module))
  balanced_cap <- max(
    1L,
    min(
      as.integer(per_module_cap),
      floor(available_regulatory_n / module_n)
    )
  )
  base_edges <- regulatory_edges %>%
    group_by(module) %>%
    arrange(desc(Weight), Source, Target, .by_group = TRUE) %>%
    slice_head(n = balanced_cap) %>%
    ungroup()

  remaining_n <- max(0L, available_regulatory_n - nrow(base_edges))
  if (remaining_n > 0L) {
    fill_edges <- regulatory_edges %>%
      anti_join(
        base_edges,
        by = c("Source", "Target", "Interaction", "module")
      ) %>%
      arrange(desc(Weight), Source, Target) %>%
      slice_head(n = remaining_n)
  } else {
    fill_edges <- regulatory_edges[0, , drop = FALSE]
  }

  bind_rows(context_edges, base_edges, fill_edges) %>%
    distinct(Source, Target, Interaction, module, .keep_all = TRUE) %>%
    arrange(desc(Weight), Source, Target) %>%
    slice_head(n = as.integer(max_edges))
}

grn_module_status <- bind_rows(grn_module_status_tables)
if (length(grn_edge_tables)) {
  grn_edge_candidates <- bind_rows(grn_edge_tables) %>%
    distinct(Source, Target, Interaction, module, .keep_all = TRUE)
  grn_edge_export <- balance_grn_edge_export(
    grn_edge_candidates,
    per_module_cap = grn_edges_per_module,
    max_edges = grn_max_export_edges
  )
} else {
  grn_edge_candidates <- data.frame(
    Source = character(), Target = character(), Weight = numeric(),
    Interaction = character(), module = character(),
    source_module = character(), target_module = character(),
    TF_source = character(), n_module_TF = integer(), TF_coverage = numeric(),
    module_effect_size = numeric(), module_FDR = numeric(),
    module_selection = character(), evidence_level = character(),
    stringsAsFactors = FALSE
  )
  grn_edge_export <- grn_edge_candidates
}
module_export_counts <- grn_edge_export %>%
  count(module, name = "exported_edge_n")
grn_module_status <- grn_module_status %>%
  left_join(module_export_counts, by = "module") %>%
  mutate(exported_edge_n = replace_na(exported_edge_n, 0L))

retained_node_modules <- bind_rows(
  grn_edge_export %>% transmute(Node = Source, Module = module),
  grn_edge_export %>% transmute(Node = Target, Module = module)
) %>%
  distinct()

if (length(grn_node_tables)) {
  first_non_missing <- function(x, default = NA) {
    x <- x[!is.na(x)]
    if (length(x)) x[1] else default
  }
  grn_node_export <- bind_rows(grn_node_tables) %>%
    inner_join(retained_node_modules, by = c("Node", "Module")) %>%
    group_by(Node) %>%
    summarise(
      Type = dplyr::first(Type),
      Module = paste(sort(unique(Module)), collapse = ";"),
      log2FoldChange = first_non_missing(log2FoldChange, NA_real_),
      regulation = first_non_missing(regulation, NA_character_),
      is_tf = any(is_tf, na.rm = TRUE),
      is_pathway = any(is_pathway, na.rm = TRUE),
      TF_source = paste(
        sort(unique(TF_source[!is.na(TF_source) & nzchar(TF_source)])),
        collapse = ";"
      ),
      n_module_TF = max(n_module_TF, na.rm = TRUE),
      TF_coverage = max(TF_coverage, na.rm = TRUE),
      module_effect_size = first_non_missing(module_effect_size, NA_real_),
      module_FDR = first_non_missing(module_FDR, NA_real_),
      module_selection = first_non_missing(module_selection, NA_character_),
      evidence_level = first_non_missing(evidence_level, NA_character_),
      .groups = "drop"
    ) %>%
    mutate(
      Id = Node,
      Label = Node
    ) %>%
    select(
      Id, Label, Type, Module, log2FoldChange, regulation, is_tf, is_pathway,
      TF_source, n_module_TF, TF_coverage, module_effect_size, module_FDR,
      module_selection, evidence_level
    )
} else {
  grn_node_export <- data.frame(
    Id = character(), Label = character(), Type = character(),
    Module = character(), log2FoldChange = numeric(),
    regulation = character(), is_tf = logical(), is_pathway = logical(),
    TF_source = character(), n_module_TF = integer(), TF_coverage = numeric(),
    module_effect_size = numeric(), module_FDR = numeric(),
    module_selection = character(), evidence_level = character(),
    stringsAsFactors = FALSE
  )
}
grn_export_status <- data.frame(
  relevant_module_n = length(unique(grn_edge_candidates$module)),
  candidate_edge_n = nrow(grn_edge_candidates),
  exported_edge_n = nrow(grn_edge_export),
  exported_node_n = nrow(grn_node_export),
  per_module_edge_cap = grn_edges_per_module,
  total_edge_cap = grn_max_export_edges,
  min_regulator_target = grn_min_regulator_n,
  module_selection = module_selection_rule,
  evidence_level = module_evidence_level,
  TF_source = paste(sort(unique(grn_module_status$TF_source)), collapse = ";"),
  stringsAsFactors = FALSE
)

write.csv(
  grn_edge_export,
  file.path(outdata_dir, "GRN_Network_Edges.csv"),
  row.names = FALSE,
  quote = FALSE
)
write.csv(
  grn_node_export,
  file.path(outdata_dir, "GRN_Network_Nodes.csv"),
  row.names = FALSE
)
write.csv(
  grn_module_status,
  file.path(outdata_dir, "GRN_Module_Status.csv"),
  row.names = FALSE
)
write.csv(
  grn_export_status,
  file.path(outdata_dir, "GRN_Export_Status.csv"),
  row.names = FALSE
)

cat("\n>>> [GRN] Combined CSV export completed: ",
    nrow(grn_node_export), " nodes, ", nrow(grn_edge_export), " edges.\n", sep = "")
} else {
  cat(">>> [GRN] Skipped by contrast design (small n or non-network evidence tier).\n")
}

setwd(outdata_dir)
compact_rdata_candidates <- c(
  "dataset_id", "contrast_id", "cellline", "organism_name", "matrix_kind",
  "analysis_backend", "feature_id_type", "dataset_record", "contrast_record",
  "sample_info", "network_sample_info", "network_scope_label",
  "logCPM_analysis", "network_log_expression", "datExpr_all", "res_unique",
  "go_bp", "kegg", "gsea_go", "gsea_kegg",
  "moduleColors", "MEs", "moduleTraitCor", "moduleTraitEffect",
  "moduleTraitPvalue", "moduleTraitFDR", "module_trait_summary",
  "module_annotation_all", "selected_module_annotation", "gene_module_map",
  "relevant_modules", "selected_module", "module_selection_rule",
  "module_evidence_level", "wgcna_export_status", "network_node_export",
  "network_edge_info", "grn_node_export", "grn_edge_export",
  "grn_module_status", "grn_export_status"
)
compact_rdata_objects <- intersect(compact_rdata_candidates, ls(envir = environment()))
analysis_session_info <- sessionInfo()
compact_rdata_manifest <- data.frame(
  object = compact_rdata_objects,
  size_mb = vapply(
    compact_rdata_objects,
    function(nm) as.numeric(object.size(get(nm, envir = environment()))) / 1024^2,
    numeric(1)
  ),
  stringsAsFactors = FALSE
)
write.csv(
  compact_rdata_manifest,
  file.path(outdata_dir, "Analysis_RData_Contents.csv"),
  row.names = FALSE
)
save(
  list = c(compact_rdata_objects, "analysis_session_info", "compact_rdata_manifest"),
  file = file.path(outdata_dir, paste0(cellline, "_analysis_no_batch.RData")),
  envir = environment(),
  compress = "xz"
)

cat(">>> Cell line ", cellline, " analysis finished.\n")






















suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(pheatmap)
})

options(stringsAsFactors = FALSE)

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

result_root <- if (exists("result_root")) result_root else file.path(project_root, "result")
cellline <- if (exists("cellline")) cellline else Sys.getenv("CELLLINE", unset = "")

if (!nzchar(cellline)) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args)) cellline <- args[1]
}
if (!nzchar(cellline)) {
  stop("Set CELLLINE or pass a cell-line name, e.g. Rscript final_analysis.R GSE273287 LFch_MM1R_vs_control")
}

if (!exists("cell_dir") || !length(cell_dir) || !nzchar(cell_dir)) {
  cell_dir <- if (
    exists("dataset_id") && nzchar(dataset_id) &&
      exists("contrast_id") && nzchar(contrast_id)
  ) {
    file.path(result_root, dataset_id, "contrasts", contrast_id)
  } else {
    file.path(result_root, cellline)
  }
}
atlas_root <- file.path(cell_dir, "Atlas_Final")
table_dir <- file.path(atlas_root, "tables")
figure_dir <- file.path(atlas_root, "figures")
source_dir <- file.path(atlas_root, "source_data")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
atlas_dataset_id <- if (exists("dataset_id") && nzchar(dataset_id)) dataset_id else cellline
atlas_contrast_id <- if (exists("contrast_id") && nzchar(contrast_id)) contrast_id else cellline
atlas_model_label <- if (
  exists("sample_info") && "model" %in% colnames(sample_info)
) {
  paste(sort(unique(as.character(sample_info$model))), collapse = ";")
} else {
  cellline
}
atlas_context_id <- cellline
perturbation_values <- character()
if (
  exists("sample_info") &&
    all(c("group", "treatment") %in% colnames(sample_info))
) {
  perturbation_values <- unique(trimws(as.character(
    sample_info$treatment[as.character(sample_info$group) == "EXP"]
  )))
  perturbation_values <- perturbation_values[
    !is.na(perturbation_values) & nzchar(perturbation_values)
  ]
}
if (!length(perturbation_values) && exists("contrast_record")) {
  perturbation_values <- as.character(contrast_record$numerator_group[1])
}
if (!length(perturbation_values) || !nzchar(perturbation_values[1])) {
  perturbation_values <- atlas_contrast_id
}
perturbation_label <- paste(unique(perturbation_values), collapse = " + ")
perturbation_key <- iconv(perturbation_label, to = "ASCII//TRANSLIT")
if (is.na(perturbation_key) || !nzchar(perturbation_key)) {
  perturbation_key <- atlas_contrast_id
}
perturbation_key <- gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", perturbation_key))
perturbation_node_id <- paste0("Perturbation:", perturbation_key)
write.csv(
  data.frame(
    dataset_id = atlas_dataset_id,
    contrast_id = atlas_contrast_id,
    perturbation_id = perturbation_node_id,
    perturbation_label = perturbation_label,
    cellline = atlas_model_label,
    atlas_context_id = atlas_context_id,
    module_selection = if (run_wgcna) module_selection_rule else NA_character_,
    selected_modules = if (run_wgcna) {
      paste(relevant_modules, collapse = ";")
    } else {
      NA_character_
    },
    evidence_level = if (run_wgcna) module_evidence_level else NA_character_,
    atlas_directory = normalizePath(atlas_root, winslash = "/", mustWork = FALSE),
    stringsAsFactors = FALSE
  ),
  file.path(atlas_root, "Atlas_Output_Metadata.csv"),
  row.names = FALSE
)


required_objects <- c("res_unique", "logCPM_analysis", "sample_info")
if (!all(vapply(required_objects, exists, logical(1), inherits = TRUE))) {
  missing_objects <- required_objects[
    !vapply(required_objects, exists, logical(1), inherits = TRUE)
  ]
  stop(
    "Part I did not create required in-memory objects: ",
    paste(missing_objects, collapse = ", ")
  )
}

palette_contract <- c(
  neutral_dark = "#272727",
  neutral_mid = "#767676",
  neutral_light = "#D8D8D8",
  signal_blue = "#3182BD",
  signal_teal = "#33B5A5",
  accent_red = "#D24B40",
  accent_orange = "#E28E2C",
  accent_rose = "#C96B8E"
)

theme_nature_contract <- function(base_size = 6.8, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.text = element_text(colour = "black"),
      strip.background = element_rect(fill = "#F2F2F2", colour = NA),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = base_size + 0.7),
      plot.subtitle = element_text(colour = "#4D4D4D", size = base_size - 0.2),
      plot.tag = element_text(face = "bold", size = base_size + 1),
      panel.grid = element_blank(),
      legend.key = element_blank()
    )
}
theme_set(theme_nature_contract())

save_pub_plot <- function(plot_obj, filename, width_mm = 183, height_mm = 120, dpi = 600) {
  base <- file.path(figure_dir, filename)
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(paste0(base, ".svg"), width = w, height = h)
    print(plot_obj)
    dev.off()
  }
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(paste0(base, ".pdf"), width = w, height = h, family = "Arial")
  } else {
    grDevices::pdf(paste0(base, ".pdf"), width = w, height = h)
  }
  print(plot_obj)
  dev.off()
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_tiff(paste0(base, ".tiff"), width = w, height = h, units = "in", res = dpi)
    print(plot_obj)
    dev.off()
  }
  ggsave(paste0(base, ".png"), plot_obj, width = w, height = h, dpi = 300, bg = "white")
}

safe_z <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

safe_t_p <- function(x, group) {
  a <- x[group == "CK"]
  b <- x[group == "EXP"]
  a <- a[is.finite(a)]
  b <- b[is.finite(b)]
  if (length(a) < 2 || length(b) < 2) return(NA_real_)
  sa <- sd(a)
  sb <- sd(b)
  if ((!is.finite(sa) || sa == 0) && (!is.finite(sb) || sb == 0)) return(NA_real_)
  tryCatch(t.test(b, a)$p.value, error = function(e) NA_real_)
}




expr_ensembl <- as.matrix(logCPM_analysis)
mapping <- res_unique %>%
  select(any_of(c("matrix_id", "SYMBOL"))) %>%
  filter(!is.na(matrix_id), !is.na(SYMBOL), nzchar(SYMBOL)) %>%
  distinct(matrix_id, .keep_all = TRUE)

common_ensembl <- intersect(rownames(expr_ensembl), mapping$matrix_id)
if (length(common_ensembl) < 100) {
  stop("Too few genes could be mapped from the expression matrix to SYMBOL.")
}

expr_long <- data.frame(
  matrix_id = rownames(expr_ensembl),
  expr_ensembl,
  check.names = FALSE
) %>%
  filter(matrix_id %in% common_ensembl) %>%
  left_join(mapping, by = "matrix_id") %>%
  select(-matrix_id) %>%
  group_by(SYMBOL) %>%
  summarise(across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

expr_symbol <- as.matrix(expr_long[, -1, drop = FALSE])
rownames(expr_symbol) <- expr_long$SYMBOL
sample_info <- sample_info[colnames(expr_symbol), , drop = FALSE]
group_chr <- as.character(sample_info$group)

write.csv(
  data.frame(SYMBOL = rownames(expr_symbol), expr_symbol, check.names = FALSE),
  file.path(table_dir, "expression_logCPM_SYMBOL.csv"),
  row.names = FALSE
)




sample_cor <- cor(expr_symbol, method = "spearman", use = "pairwise.complete.obs")
sample_qc <- data.frame(
  dataset_id = dataset_id,
  contrast_id = contrast_id,
  sample = colnames(expr_symbol),
  group = group_chr,
  model = as.character(sample_info$model),
  treatment = as.character(sample_info$treatment),
  time = as.character(sample_info$time),
  context = as.character(sample_info$context),
  library_size = if (exists("analysis_counts")) colSums(analysis_counts)[colnames(expr_symbol)] else NA_real_,
  detected_genes = colSums(expr_symbol > 1, na.rm = TRUE),
  median_sample_correlation = apply(sample_cor, 2, median, na.rm = TRUE),
  stringsAsFactors = FALSE
)
write.csv(sample_qc, file.path(table_dir, "sample_qc_atlas.csv"), row.names = FALSE)
write.csv(data.frame(sample = rownames(sample_cor), sample_cor, check.names = FALSE),
          file.path(table_dir, "sample_spearman_correlation.csv"), row.names = FALSE)

pca_atlas <- prcomp(t(expr_symbol), scale. = TRUE)
pca_var <- pca_atlas$sdev^2 / sum(pca_atlas$sdev^2)
pca_scores <- data.frame(
  dataset_id = dataset_id,
  contrast_id = contrast_id,
  sample = rownames(pca_atlas$x),
  PC1 = pca_atlas$x[, 1],
  PC2 = pca_atlas$x[, 2],
  group = group_chr,
  model = as.character(sample_info$model),
  treatment = as.character(sample_info$treatment),
  time = as.character(sample_info$time),
  context = as.character(sample_info$context)
)
write.csv(pca_scores, file.path(table_dir, "sample_pca_scores.csv"), row.names = FALSE)




ck_samples <- rownames(sample_info)[group_chr == "CK"]
exp_samples <- rownames(sample_info)[group_chr == "EXP"]
pair_grid <- expand.grid(EXP = exp_samples, CK = ck_samples, stringsAsFactors = FALSE)
pair_effect <- vapply(seq_len(nrow(pair_grid)), function(i) {
  expr_symbol[, pair_grid$EXP[i]] - expr_symbol[, pair_grid$CK[i]]
}, numeric(nrow(expr_symbol)))
if (is.null(dim(pair_effect))) pair_effect <- matrix(pair_effect, ncol = 1)
rownames(pair_effect) <- rownames(expr_symbol)
colnames(pair_effect) <- paste(pair_grid$EXP, pair_grid$CK, sep = "_vs_")

robustness <- data.frame(
  SYMBOL = rownames(pair_effect),
  pairwise_median_delta = apply(pair_effect, 1, median, na.rm = TRUE),
  pairwise_mean_delta = rowMeans(pair_effect, na.rm = TRUE),
  pairwise_IQR = apply(pair_effect, 1, IQR, na.rm = TRUE),
  positive_fraction = rowMeans(pair_effect > 0, na.rm = TRUE),
  negative_fraction = rowMeans(pair_effect < 0, na.rm = TRUE),
  stringsAsFactors = FALSE
) %>%
  mutate(
    pairwise_sign_consistency = pmax(positive_fraction, negative_fraction),
    robust_direction = case_when(
      positive_fraction >= 0.8 ~ "Up",
      negative_fraction >= 0.8 ~ "Down",
      TRUE ~ "Unstable"
    )
  )
write.csv(robustness, file.path(table_dir, "gene_pairwise_robustness.csv"), row.names = FALSE)




gene_atlas <- res_unique %>%
  select(any_of(c("SYMBOL", "ensembl", "ENTREZID", "baseMean",
                  "log2FoldChange", "lfcSE", "stat", "pvalue",
                  "padj", "regulation"))) %>%
  left_join(robustness, by = "SYMBOL") %>%
  mutate(
    padj_safe = pmax(ifelse(is.na(padj), 1, padj), .Machine$double.xmin),
    signed_evidence = sign(log2FoldChange) * abs(log2FoldChange) * -log10(padj_safe),
    effect_precision = abs(log2FoldChange) / pmax(ifelse(is.na(lfcSE), 1, lfcSE), 0.05),
    stability_weight = pairwise_sign_consistency / (1 + pairwise_IQR),
    atlas_gene_score = signed_evidence * stability_weight,
    evidence_tier = case_when(
      padj < 0.01 & abs(log2FoldChange) >= 1 & pairwise_sign_consistency >= 0.8 ~ "A",
      padj < 0.05 & abs(log2FoldChange) >= 0.5 & pairwise_sign_consistency >= 0.7 ~ "B",
      padj < 0.10 | pairwise_sign_consistency >= 0.8 ~ "C",
      TRUE ~ "D"
    )
  ) %>%
  arrange(desc(abs(atlas_gene_score)))
write.csv(gene_atlas, file.path(table_dir, "gene_response_atlas.csv"), row.names = FALSE)





state_sets <- list(
  "Proliferation" = c("MKI67","PCNA","MCM2","MCM3","MCM4","MCM5","MCM6","MCM7","CDC45","CDK1","CCNB1","TOP2A"),
  "G1_S_transition" = c("E2F1","E2F2","E2F3","CCNE1","CCNE2","CDK2","CDC6","ORC1","RRM2","TYMS"),
  "G2_M_transition" = c("CDK1","CCNB1","CCNB2","CDC20","PLK1","AURKA","AURKB","BUB1","BUB1B","CENPF"),
  "DNA_replication" = c("MCM2","MCM3","MCM4","MCM5","MCM6","MCM7","PCNA","POLA1","POLD1","POLE","RFC4","RPA1"),
  "Replication_stress" = c("ATR","CHEK1","CLSPN","TIMELESS","TIPIN","RPA1","RPA2","WEE1","HUS1","RAD9A"),
  "DNA_damage_p53" = c("TP53","CDKN1A","GADD45A","MDM2","BBC3","PMAIP1","DDB2","SESN1","RRM2B"),
  "Apoptosis" = c("BAX","BAK1","BBC3","PMAIP1","BCL2L11","CASP3","CASP7","CASP8","CASP9","APAF1"),
  "Senescence_SASP" = c("CDKN1A","CDKN2A","GLB1","SERPINE1","IL6","CXCL8","CXCL1","MMP3","IGFBP7"),
  "Autophagy" = c("BECN1","ATG3","ATG5","ATG7","ATG12","MAP1LC3B","SQSTM1","ULK1","TFEB"),
  "Ferroptosis" = c("ACSL4","TFRC","SAT1","ALOX15","SLC7A11","GPX4","FTH1","NCOA4","HMOX1"),
  "Oxidative_stress" = c("NFE2L2","HMOX1","NQO1","GCLC","GCLM","TXNRD1","SOD2","SRXN1","KEAP1"),
  "ER_stress_UPR" = c("HSPA5","ATF4","ATF6","XBP1","DDIT3","ERN1","EIF2AK3","PPP1R15A","DNAJB9"),
  "Hypoxia" = c("HIF1A","VEGFA","CA9","SLC2A1","LDHA","PGK1","BNIP3","P4HA1","EGLN3"),
  "Glycolysis" = c("HK2","GPI","PFKP","ALDOA","GAPDH","PGK1","ENO1","PKM","LDHA","SLC2A1"),
  "Oxidative_phosphorylation" = c("NDUFS1","NDUFS2","SDHA","UQCRC1","COX4I1","ATP5F1A","ATP5F1B","TFAM","PPARGC1A"),
  "Interferon_response" = c("STAT1","STAT2","IRF1","IRF7","ISG15","IFIT1","IFIT2","IFIT3","MX1","OAS1"),
  "NFkB_inflammation" = c("NFKB1","RELA","NFKBIA","TNFAIP3","IL6","CXCL8","CCL2","ICAM1","BIRC3"),
  "EMT" = c("VIM","SNAI1","SNAI2","ZEB1","ZEB2","TWIST1","FN1","CDH2","MMP2","MMP9"),
  "Epithelial_identity" = c("EPCAM","CDH1","KRT8","KRT18","KRT19","MUC1","DSP","TJP1","CLDN3","CLDN4"),
  "ECM_remodeling" = c("COL1A1","COL1A2","COL3A1","FN1","SPARC","MMP2","MMP9","TIMP1","ITGA5","LOX"),
  "Stemness" = c("SOX2","NANOG","POU5F1","KLF4","MYC","PROM1","ALDH1A1","BMI1"),
  "Neuroendocrine_state" = c("ASCL1","NEUROD1","INSM1","CHGA","CHGB","SYP","NCAM1","DLL3","ENO2"),
  "Antigen_presentation" = c("B2M","HLA-A","HLA-B","HLA-C","TAP1","TAP2","PSMB8","PSMB9","NLRC5")
)

rank_expr <- apply(expr_symbol, 2, function(x) rank(x, ties.method = "average", na.last = "keep") / sum(!is.na(x)))
rownames(rank_expr) <- rownames(expr_symbol)

score_one_set <- function(genes) {
  present <- intersect(genes, rownames(rank_expr))
  if (length(present) < 3) return(rep(NA_real_, ncol(rank_expr)))
  2 * (colMeans(rank_expr[present, , drop = FALSE], na.rm = TRUE) - 0.5)
}

state_score_mat <- t(vapply(state_sets, score_one_set, numeric(ncol(rank_expr))))
colnames(state_score_mat) <- colnames(rank_expr)

state_sample <- data.frame(
  program = rep(rownames(state_score_mat), times = ncol(state_score_mat)),
  sample = rep(colnames(state_score_mat), each = nrow(state_score_mat)),
  score = as.vector(state_score_mat),
  stringsAsFactors = FALSE
) %>%
  mutate(
    dataset_id = dataset_id,
    contrast_id = contrast_id,
    group = group_chr[match(sample, rownames(sample_info))],
    model = as.character(sample_info$model[match(sample, rownames(sample_info))]),
    treatment = as.character(sample_info$treatment[match(sample, rownames(sample_info))]),
    time = as.character(sample_info$time[match(sample, rownames(sample_info))]),
    context = as.character(sample_info$context[match(sample, rownames(sample_info))])
  )

state_diff <- state_sample %>%
  group_by(program) %>%
  summarise(
    n_genes = length(intersect(state_sets[[first(program)]], rownames(expr_symbol))),
    CK_mean = mean(score[group == "CK"], na.rm = TRUE),
    EXP_mean = mean(score[group == "EXP"], na.rm = TRUE),
    delta_score = EXP_mean - CK_mean,
    pvalue = safe_t_p(score, group),
    .groups = "drop"
  ) %>%
  mutate(
    padj = p.adjust(pvalue, method = "BH"),
    direction = ifelse(delta_score >= 0, "Activated", "Suppressed"),
    evidence_note = "Rank-based expression program; small-n inference is exploratory"
  ) %>%
  arrange(desc(abs(delta_score)))

write.csv(state_sample, file.path(table_dir, "cell_state_scores_by_sample.csv"), row.names = FALSE)
write.csv(state_diff, file.path(table_dir, "cell_state_differential.csv"), row.names = FALSE)

state_membership <- bind_rows(lapply(names(state_sets), function(nm) {
  data.frame(program = nm, SYMBOL = state_sets[[nm]], stringsAsFactors = FALSE)
})) %>%
  mutate(detected = SYMBOL %in% rownames(expr_symbol))
write.csv(state_membership, file.path(table_dir, "cell_state_gene_membership.csv"), row.names = FALSE)




program_pairs <- expand.grid(
  program_1 = names(state_sets),
  program_2 = names(state_sets),
  stringsAsFactors = FALSE
) %>%
  rowwise() %>%
  mutate(
    intersection_n = length(intersect(state_sets[[program_1]], state_sets[[program_2]])),
    union_n = length(union(state_sets[[program_1]], state_sets[[program_2]])),
    jaccard = ifelse(union_n > 0, intersection_n / union_n, 0),
    shared_genes = paste(intersect(state_sets[[program_1]], state_sets[[program_2]]), collapse = ";")
  ) %>%
  ungroup()
write.csv(program_pairs, file.path(table_dir, "cell_state_program_overlap.csv"), row.names = FALSE)




module_response <- data.frame()
if (exists("gene_module_map") && nrow(gene_module_map) > 0 &&
    all(c("gene_symbol", "module") %in% colnames(gene_module_map))) {
  expr_gene_z <- t(scale(t(expr_symbol)))
  expr_gene_z[!is.finite(expr_gene_z)] <- 0
  module_long <- gene_module_map %>%
    filter(gene_symbol %in% rownames(expr_symbol), module != "grey") %>%
    left_join(
      data.frame(SYMBOL = rownames(expr_gene_z), expr_gene_z, check.names = FALSE),
      by = c("gene_symbol" = "SYMBOL")
    ) %>%
    pivot_longer(cols = all_of(colnames(expr_symbol)), names_to = "sample", values_to = "expression") %>%
    group_by(module, sample) %>%
    summarise(module_score = mean(expression, na.rm = TRUE),
              n_genes = n_distinct(gene_symbol), .groups = "drop") %>%
    mutate(
      dataset_id = dataset_id,
      contrast_id = contrast_id,
      group = group_chr[match(sample, rownames(sample_info))],
      model = as.character(sample_info$model[match(sample, rownames(sample_info))]),
      treatment = as.character(sample_info$treatment[match(sample, rownames(sample_info))]),
      time = as.character(sample_info$time[match(sample, rownames(sample_info))]),
      context = as.character(sample_info$context[match(sample, rownames(sample_info))])
    )

  module_response <- module_long %>%
    group_by(module) %>%
    summarise(
      n_genes = first(n_genes),
      CK_mean = mean(module_score[group == "CK"], na.rm = TRUE),
      EXP_mean = mean(module_score[group == "EXP"], na.rm = TRUE),
      delta_score = EXP_mean - CK_mean,
      pvalue = safe_t_p(module_score, group),
      .groups = "drop"
    ) %>%
    mutate(padj = p.adjust(pvalue, method = "BH")) %>%
    left_join(module_annotation_all, by = "module") %>%
    arrange(desc(abs(delta_score)))

  write.csv(module_long, file.path(table_dir, "wgcna_module_scores_by_sample.csv"), row.names = FALSE)
  write.csv(module_response, file.path(table_dir, "wgcna_module_response.csv"), row.names = FALSE)
}





tf_activity <- data.frame()
if (exists("grn_edge_export") && nrow(grn_edge_export) > 0) {
  edge_source <- grn_edge_export
} else {
  edge_path <- file.path(cell_dir, "R_results_nobatch", "GRN_Network_Edges.csv")
  edge_source <- if (file.exists(edge_path)) read.csv(edge_path, check.names = FALSE) else data.frame()
}

if (nrow(edge_source) > 0 && all(c("Source", "Target") %in% colnames(edge_source))) {
  edge_annotation_defaults <- list(
    TF_source = NA_character_,
    n_module_TF = NA_integer_,
    TF_coverage = NA_real_,
    module_effect_size = NA_real_,
    module_FDR = NA_real_,
    module_selection = NA_character_,
    evidence_level = NA_character_
  )
  for (nm in names(edge_annotation_defaults)) {
    if (!nm %in% colnames(edge_source)) {
      edge_source[[nm]] <- edge_annotation_defaults[[nm]]
    }
  }
  tf_activity <- edge_source %>%
    filter(!grepl("^Pathway:", Target)) %>%
    select(
      Source, Target,
      any_of(c(
        "Weight", "module", "TF_source", "n_module_TF", "TF_coverage",
        "module_effect_size", "module_FDR", "module_selection",
        "evidence_level"
      ))
    ) %>%
    distinct(Source, Target, .keep_all = TRUE) %>%
    left_join(
      gene_atlas %>% select(SYMBOL, log2FoldChange, atlas_gene_score,
                            pairwise_sign_consistency, padj),
      by = c("Target" = "SYMBOL")
    ) %>%
    group_by(TF = Source) %>%
    summarise(
      target_n = sum(!is.na(log2FoldChange)),
      regulon_mean_log2FC = mean(log2FoldChange, na.rm = TRUE),
      regulon_median_log2FC = median(log2FoldChange, na.rm = TRUE),
      regulon_mean_atlas_score = mean(atlas_gene_score, na.rm = TRUE),
      target_sign_consistency = mean(pairwise_sign_consistency, na.rm = TRUE),
      regulated_targets = paste(sort(unique(Target[!is.na(log2FoldChange)])), collapse = ";"),
      TF_source = paste(
        sort(unique(TF_source[!is.na(TF_source) & nzchar(TF_source)])),
        collapse = ";"
      ),
      n_module_TF = if (all(is.na(n_module_TF))) {
        NA_integer_
      } else {
        max(n_module_TF, na.rm = TRUE)
      },
      TF_coverage = if (all(is.na(TF_coverage))) {
        NA_real_
      } else {
        max(TF_coverage, na.rm = TRUE)
      },
      module_effect_size = if (all(is.na(module_effect_size))) {
        NA_real_
      } else {
        module_effect_size[which.max(abs(module_effect_size))]
      },
      module_FDR = if (all(is.na(module_FDR))) {
        NA_real_
      } else {
        min(module_FDR, na.rm = TRUE)
      },
      module_selection = paste(
        sort(unique(module_selection[!is.na(module_selection)])),
        collapse = ";"
      ),
      evidence_level = paste(
        sort(unique(evidence_level[!is.na(evidence_level)])),
        collapse = ";"
      ),
      .groups = "drop"
    ) %>%
    filter(target_n >= 3) %>%
    mutate(
      tf_activity_score = regulon_mean_atlas_score * sqrt(target_n),
      interpretation = ifelse(tf_activity_score >= 0,
                              "Targets collectively induced",
                              "Targets collectively suppressed"),
      caution = "GENIE3 edge direction is regulatory, but activation/repression sign is not known"
    ) %>%
    arrange(desc(abs(tf_activity_score)))
  write.csv(tf_activity, file.path(table_dir, "tf_regulon_activity.csv"), row.names = FALSE)
}




extract_leading_edge <- function(obj, source_label) {
  if (is.null(obj)) return(data.frame())
  df <- tryCatch(as.data.frame(obj), error = function(e) data.frame())
  if (!nrow(df) || !"core_enrichment" %in% colnames(df)) return(data.frame())
  bind_rows(lapply(seq_len(nrow(df)), function(i) {
    ids <- strsplit(as.character(df$core_enrichment[i]), "/", fixed = TRUE)[[1]]
    data.frame(
      source = source_label,
      pathway_id = df$ID[i],
      pathway = df$Description[i],
      NES = df$NES[i],
      padj = df$p.adjust[i],
      ENTREZID = ids,
      stringsAsFactors = FALSE
    )
  }))
}

leading_edge <- bind_rows(
  if (exists("gsea_go")) extract_leading_edge(gsea_go, "GO_BP") else data.frame(),
  if (exists("gsea_kegg")) extract_leading_edge(gsea_kegg, "KEGG") else data.frame()
)
if (nrow(leading_edge)) {
  leading_edge <- leading_edge %>%
    left_join(res_unique %>%
                select(any_of(c("ENTREZID", "SYMBOL", "log2FoldChange", "padj"))) %>%
                rename(gene_padj = padj),
              by = "ENTREZID") %>%
    arrange(padj, desc(abs(NES)))
}

if (nrow(leading_edge)) {
  write.csv(leading_edge, file.path(table_dir, "gsea_leading_edge_genes.csv"), row.names = FALSE)
}




gene_state_support <- state_membership %>%
  filter(detected) %>%
  group_by(SYMBOL) %>%
  summarise(
    state_program_n = n_distinct(program),
    state_programs = paste(sort(unique(program)), collapse = ";"),
    .groups = "drop"
  )

gene_module_support <- if (exists("gene_module_map") && nrow(gene_module_map) > 0 &&
                           all(c("gene_symbol", "module") %in% colnames(gene_module_map))) {
  gene_module_map %>%
    transmute(SYMBOL = gene_symbol, wgcna_module = module) %>%
    distinct(SYMBOL, .keep_all = TRUE)
} else data.frame(SYMBOL = character(), wgcna_module = character())

gene_tf_support <- if (nrow(edge_source) && all(c("Source", "Target") %in% colnames(edge_source))) {
  edge_source %>%
    filter(!grepl("^Pathway:", Target)) %>%
    group_by(SYMBOL = Target) %>%
    summarise(
      regulator_n = n_distinct(Source),
      regulators = paste(sort(unique(Source)), collapse = ";"),
      .groups = "drop"
    )
} else data.frame(SYMBOL = character(), regulator_n = integer(), regulators = character())

gene_le_support <- if (nrow(leading_edge)) {
  leading_edge %>%
    filter(!is.na(SYMBOL)) %>%
    group_by(SYMBOL) %>%
    summarise(
      leading_edge_pathway_n = n_distinct(pathway),
      leading_edge_pathways = paste(sort(unique(pathway)), collapse = ";"),
      .groups = "drop"
    )
} else data.frame(SYMBOL = character(), leading_edge_pathway_n = integer(),
                  leading_edge_pathways = character())

unified_gene_evidence <- gene_atlas %>%
  left_join(gene_state_support, by = "SYMBOL") %>%
  left_join(gene_module_support, by = "SYMBOL") %>%
  left_join(gene_tf_support, by = "SYMBOL") %>%
  left_join(gene_le_support, by = "SYMBOL") %>%
  mutate(
    across(c(state_program_n, regulator_n, leading_edge_pathway_n), ~ replace_na(.x, 0)),
    multi_layer_support = (regulation != "NotSig") +
      (pairwise_sign_consistency >= 0.8) +
      (state_program_n > 0) +
      (regulator_n > 0) +
      (leading_edge_pathway_n > 0) +
      (!is.na(wgcna_module) & wgcna_module != "grey"),
    atlas_priority_score = abs(atlas_gene_score) *
      (1 + log1p(multi_layer_support)) *
      (1 + log1p(leading_edge_pathway_n)),
    atlas_priority_direction = ifelse(atlas_gene_score >= 0, "Up", "Down")
  ) %>%
  arrange(desc(atlas_priority_score))
write.csv(unified_gene_evidence, file.path(table_dir, "unified_gene_evidence.csv"), row.names = FALSE)




rna_regulation_script <- file.path(project_root, "rna_regulation_extension.R")
if (file.exists(rna_regulation_script)) {
  source(rna_regulation_script, local = globalenv(), chdir = FALSE)
} else {
  warning("RNA-regulation extension script not found: ", rna_regulation_script)
}




gephi_dir <- file.path(atlas_root, "network")
dir.create(gephi_dir, recursive = TRUE, showWarnings = FALSE)

rescale_safe <- function(x, to = c(0, 1), default = mean(to)) {
  x <- as.numeric(x)
  ok <- is.finite(x)
  out <- rep(default, length(x))
  if (!any(ok)) return(out)
  rng <- range(x[ok], na.rm = TRUE)
  if (diff(rng) == 0) {
    out[ok] <- mean(to)
  } else {
    out[ok] <- to[1] + (x[ok] - rng[1]) / diff(rng) * diff(to)
  }
  out
}

node_palette_gephi <- c(
  Perturbation = "#6A51A3",
  Gene_up = "#D73027",
  Gene_down = "#2166AC",
  Gene_neutral = "#BDBDBD",
  Cell_state = "#1B9E77",
  WGCNA_module = "#E69F00",
  TF_regulon = "#7B3294",
  Pathway = "#DDAA33"
)
edge_palette_gephi <- c(
  perturbation_gene = "#A67BC5",
  perturbation_program = "#5E3C99",
  tf_target = "#8073AC",
  gene_state = "#5AB4AC",
  gene_module = "#E6AB02",
  gene_pathway = "#C49A00"
)


gephi_gene_tbl <- unified_gene_evidence %>%
  filter(!is.na(SYMBOL), nzchar(SYMBOL), is.finite(atlas_priority_score)) %>%
  arrange(desc(atlas_priority_score)) %>%
  mutate(
    include_gephi = regulation != "NotSig" |
      multi_layer_support >= 2 |
      pairwise_sign_consistency >= 0.8
  ) %>%
  filter(include_gephi) %>%
  slice_head(n = 800) %>%
  mutate(
    Id = paste0("Gene:", SYMBOL),
    Label = SYMBOL,
    node_type = "Gene",
    response_direction = case_when(
      log2FoldChange > 0 ~ "Up",
      log2FoldChange < 0 ~ "Down",
      TRUE ~ "Neutral"
    ),
    color_hex = case_when(
      response_direction == "Up" ~ node_palette_gephi["Gene_up"],
      response_direction == "Down" ~ node_palette_gephi["Gene_down"],
      TRUE ~ node_palette_gephi["Gene_neutral"]
    ),
    size = 5 + rescale_safe(log1p(atlas_priority_score), c(0, 15)),
    perturbation_response = atlas_gene_score,
    evidence_layers = multi_layer_support
  )
gephi_genes <- gephi_gene_tbl$SYMBOL

perturbation_node <- data.frame(
  Id = perturbation_node_id, Label = perturbation_label, node_type = "Perturbation",
  response_direction = "Perturbation",
  color_hex = node_palette_gephi["Perturbation"], size = 28,
  stringsAsFactors = FALSE
)

state_nodes <- state_diff %>%
  mutate(
    Id = paste0("State:", program),
    Label = gsub("_", " ", program),
    node_type = "Cell_state",
    response_direction = direction,
    color_hex = node_palette_gephi["Cell_state"],
    size = 9 + rescale_safe(abs(delta_score), c(0, 10)),
    perturbation_response = delta_score,
    evidence_layers = 1
  )

module_nodes <- if (nrow(module_response)) {
  module_response %>%
    mutate(
      Id = paste0("Module:", module),
      Label = paste("WGCNA", module),
      node_type = "WGCNA_module",
      response_direction = ifelse(delta_score >= 0, "Activated", "Suppressed"),
      color_hex = node_palette_gephi["WGCNA_module"],
      size = 8 + rescale_safe(abs(delta_score), c(0, 9)),
      perturbation_response = delta_score,
      evidence_layers = 1
    )
} else data.frame()

tf_nodes <- if (nrow(tf_activity)) {
  tf_activity %>%
    arrange(desc(abs(tf_activity_score))) %>%
    slice_head(n = 120) %>%
    mutate(
      Id = paste0("TF:", TF),
      Label = TF,
      node_type = "TF_regulon",
      response_direction = ifelse(tf_activity_score >= 0,
                                  "Targets_induced", "Targets_suppressed"),
      color_hex = node_palette_gephi["TF_regulon"],
      size = 7 + rescale_safe(abs(tf_activity_score), c(0, 10)),
      perturbation_response = tf_activity_score,
      evidence_layers = 1
    )
} else data.frame()

pathway_nodes <- if (nrow(leading_edge)) {
  leading_edge %>%
    filter(!is.na(pathway), nzchar(pathway)) %>%
    group_by(source, pathway_id, pathway) %>%
    summarise(
      NES = dplyr::first(NES),
      padj = min(padj, na.rm = TRUE),
      leading_gene_n = n_distinct(SYMBOL),
      .groups = "drop"
    ) %>%
    arrange(padj, desc(abs(NES))) %>%
    slice_head(n = 120) %>%
    mutate(
      Id = paste0("Pathway:", source, ":", pathway_id),
      Label = pathway,
      node_type = "Pathway",
      response_direction = ifelse(NES >= 0, "Activated", "Suppressed"),
      color_hex = node_palette_gephi["Pathway"],
      size = 7 + rescale_safe(abs(NES) * log1p(leading_gene_n), c(0, 10)),
      perturbation_response = NES,
      evidence_layers = 1
    )
} else data.frame()

node_common <- c(
  "Id", "Label", "node_type", "response_direction", "color_hex", "size",
  "perturbation_response", "evidence_layers", "module_effect_size",
  "module_FDR", "module_selection", "n_module_TF", "TF_source",
  "TF_coverage", "evidence_level"
)
select_node_common <- function(x) {
  if (!nrow(x)) return(data.frame())
  missing <- setdiff(node_common, colnames(x))
  for (nm in missing) x[[nm]] <- NA
  x[, node_common, drop = FALSE]
}

gephi_nodes <- bind_rows(
  select_node_common(perturbation_node),
  select_node_common(gephi_gene_tbl),
  select_node_common(state_nodes),
  select_node_common(module_nodes),
  select_node_common(tf_nodes),
  select_node_common(pathway_nodes)
) %>%
  distinct(Id, .keep_all = TRUE) %>%
  left_join(
    gephi_gene_tbl %>%
      select(
        Id, gene_symbol = SYMBOL, log2FoldChange, padj, evidence_tier,
        pairwise_sign_consistency, atlas_priority_score, wgcna_module,
        state_programs, regulators, leading_edge_pathways
      ),
    by = "Id"
  ) %>%
  mutate(
    dataset_id = atlas_dataset_id,
    contrast_id = atlas_contrast_id,
    perturbation_id = perturbation_node_id,
    perturbation_label = perturbation_label,
    cellline = atlas_model_label,
    atlas_context_id = atlas_context_id,
    gephi_partition = node_type,
    gephi_rank = size
  )

make_perturbation_edges <- function(nodes, interaction_name, effect_col,
                            edge_color, max_edges = Inf) {
  if (!nrow(nodes)) return(data.frame())
  ranked_nodes <- nodes %>%
    filter(Id != perturbation_node_id) %>%
    arrange(desc(abs(.data[[effect_col]])))
  if (is.finite(max_edges)) {
    ranked_nodes <- ranked_nodes %>% slice_head(n = max_edges)
  }
  ranked_nodes %>%
    transmute(
      Source = perturbation_node_id,
      Target = Id,
      Type = "Directed",
      interaction = interaction_name,
      Weight = pmax(rescale_safe(abs(.data[[effect_col]]), c(0.2, 5)), 0.2),
      effect = .data[[effect_col]],
      direction = ifelse(.data[[effect_col]] >= 0, "Activated", "Suppressed"),
      color_hex = edge_color
    )
}

perturbation_gene_edges <- gephi_gene_tbl %>%
  arrange(desc(atlas_priority_score)) %>%
  slice_head(n = 250) %>%
  transmute(
    Source = perturbation_node_id, Target = Id, Type = "Directed",
    interaction = "perturbation_response_gene",
    Weight = pmax(rescale_safe(atlas_priority_score, c(0.2, 5)), 0.2),
    effect = atlas_gene_score,
    direction = response_direction,
    color_hex = edge_palette_gephi["perturbation_gene"]
  )
perturbation_state_edges <- make_perturbation_edges(
  state_nodes, "perturbation_response_state", "perturbation_response",
  edge_palette_gephi["perturbation_program"]
)
perturbation_module_edges <- make_perturbation_edges(
  module_nodes, "perturbation_response_module", "perturbation_response",
  edge_palette_gephi["perturbation_program"]
)
perturbation_tf_edges <- make_perturbation_edges(
  tf_nodes,
  "perturbation_response_regulon",
  "perturbation_response",
  edge_palette_gephi["perturbation_program"]
)
perturbation_pathway_edges <- make_perturbation_edges(
  pathway_nodes,
  "perturbation_response_pathway",
  "perturbation_response",
  edge_palette_gephi["perturbation_program"]
)

gene_state_edges <- state_membership %>%
  filter(detected, SYMBOL %in% gephi_genes) %>%
  transmute(
    Source = paste0("Gene:", SYMBOL),
    Target = paste0("State:", program),
    Type = "Directed", interaction = "gene_to_cell_state",
    Weight = 1, effect = NA_real_, direction = "membership",
    color_hex = edge_palette_gephi["gene_state"]
  )

gene_module_edges <- if (exists("gene_module_map") && nrow(gene_module_map) > 0 &&
                         all(c("gene_symbol", "module") %in% colnames(gene_module_map))) {
  gene_module_map %>%
    filter(gene_symbol %in% gephi_genes, module != "grey") %>%
    transmute(
      Source = paste0("Gene:", gene_symbol),
      Target = paste0("Module:", module),
      Type = "Directed", interaction = "gene_to_WGCNA_module",
      Weight = 1, effect = NA_real_, direction = "membership",
      color_hex = edge_palette_gephi["gene_module"]
    )
} else data.frame()

edge_source_gephi <- edge_source
if (nrow(edge_source_gephi) && !"Weight" %in% colnames(edge_source_gephi)) {
  edge_source_gephi$Weight <- 1
}
tf_target_edges <- if (nrow(edge_source_gephi) &&
                       all(c("Source", "Target", "Weight") %in% colnames(edge_source_gephi))) {
  edge_source_gephi %>%
    filter(
      Source %in% tf_nodes$TF,
      Target %in% gephi_genes,
      !grepl("^Pathway:", Target)
    ) %>%
    distinct(Source, Target, .keep_all = TRUE) %>%
    group_by(Source) %>%
    slice_max(order_by = Weight, n = 40, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(
      Source = paste0("TF:", Source),
      Target = paste0("Gene:", Target),
      Type = "Directed", interaction = "TF_to_target_unsigned",
      Weight = as.numeric(Weight),
      effect = NA_real_, direction = "unsigned_inference",
      color_hex = edge_palette_gephi["tf_target"]
    )
} else data.frame()

gene_pathway_edges <- if (nrow(leading_edge) && nrow(pathway_nodes)) {
  leading_edge %>%
    filter(!is.na(SYMBOL), SYMBOL %in% gephi_genes) %>%
    mutate(pathway_node = paste0("Pathway:", source, ":", pathway_id)) %>%
    filter(pathway_node %in% pathway_nodes$Id) %>%
    distinct(SYMBOL, pathway_node, .keep_all = TRUE) %>%
    transmute(
      Source = paste0("Gene:", SYMBOL),
      Target = pathway_node,
      Type = "Directed", interaction = "leading_edge_gene_to_pathway",
      Weight = 1, effect = log2FoldChange,
      direction = ifelse(log2FoldChange >= 0, "Up", "Down"),
      color_hex = edge_palette_gephi["gene_pathway"]
    )
} else data.frame()

gephi_edges <- bind_rows(
  perturbation_gene_edges, perturbation_state_edges, perturbation_module_edges, perturbation_tf_edges,
  perturbation_pathway_edges, gene_state_edges, gene_module_edges,
  tf_target_edges, gene_pathway_edges
) %>%
  filter(Source %in% gephi_nodes$Id, Target %in% gephi_nodes$Id) %>%
  distinct(Source, Target, interaction, .keep_all = TRUE) %>%
  mutate(
    Id = paste0("E", row_number()),
    Label = interaction,
    dataset_id = atlas_dataset_id,
    contrast_id = atlas_contrast_id,
    perturbation_id = perturbation_node_id,
    perturbation_label = perturbation_label,
    cellline = atlas_model_label,
    atlas_context_id = atlas_context_id
  ) %>%
  select(Id, Source, Target, Type, Label, interaction, Weight,
         effect, direction, color_hex, dataset_id, contrast_id,
         perturbation_id, perturbation_label, cellline, atlas_context_id)

write.csv(
  gephi_nodes, file.path(gephi_dir, "Atlas_Gephi_Nodes.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  gephi_edges, file.path(gephi_dir, "Atlas_Gephi_Edges.csv"),
  row.names = FALSE, na = ""
)

if (requireNamespace("igraph", quietly = TRUE) && nrow(gephi_edges)) {
  gephi_graph <- igraph::graph_from_data_frame(
    gephi_edges %>%
      transmute(
        from = Source, to = Target, interaction, weight = Weight,
        effect, direction, edge_color = color_hex
      ),
    directed = TRUE,
    vertices = gephi_nodes %>%
      rename(name = Id)
  )
  igraph::write_graph(
    gephi_graph,
    file.path(gephi_dir, "Atlas_Gephi_Network.graphml"),
    format = "graphml"
  )
}

gephi_guide <- c(
  paste0("=== ", cellline, " [", perturbation_label, "] Atlas Gephi import guide ==="),
  "",
  "Recommended import:",
  "1. Import Atlas_Gephi_Edges.csv as an edges table (Directed).",
  "2. Import Atlas_Gephi_Nodes.csv as a nodes table and append to the workspace.",
  "3. Appearance > Nodes > Partition: node_type.",
  "4. Appearance > Nodes > Ranking: size.",
  "5. Appearance > Edges > Partition: interaction, or use color_hex.",
  "6. Filter by interaction to show perturbation-response, TF-target, state, module or pathway layers.",
  "",
  "Recommended layout:",
  "ForceAtlas2; LinLog mode ON; Prevent overlap ON; Barnes-Hut ON.",
  "Run Noverlap after ForceAtlas2 and label only Perturbation, Cell_state, TF_regulon and Pathway nodes.",
  "",
  "Important interpretation:",
  "Perturbation-to-gene edges encode transcriptomic response, not direct physical binding.",
  "TF-target edges are unsigned GENIE3 inference.",
  "Gene-state/module/pathway edges encode membership or leading-edge evidence."
)
writeLines(gephi_guide, file.path(gephi_dir, "Gephi_Import_Guide.txt"))




p_pca <- ggplot(pca_scores, aes(PC1, PC2, colour = group, label = sample)) +
  geom_point(size = 2.8) +
  geom_text_repel(size = 2.2, show.legend = FALSE) +
  scale_colour_manual(values = c(CK = palette_contract[["signal_blue"]],
                                 EXP = palette_contract[["accent_red"]])) +
  labs(
    title = paste(perturbation_label, "exposure is the dominant sample-level contrast"),
    x = sprintf("PC1 (%.1f%%)", 100 * pca_var[1]),
    y = sprintf("PC2 (%.1f%%)", 100 * pca_var[2]),
    colour = NULL
  )

state_plot_df <- state_diff %>%
  slice_max(abs(delta_score), n = 18, with_ties = FALSE) %>%
  mutate(program = factor(program, levels = program[order(delta_score)]))
p_state <- ggplot(state_plot_df, aes(delta_score, program, fill = direction)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c(Activated = palette_contract[["accent_red"]],
                               Suppressed = palette_contract[["signal_blue"]])) +
  labs(
    title = "Cell-state programs summarize the functional response",
    subtitle = "Rank-based EXP minus CK score; inferential P values are exploratory",
    x = "Change in program score",
    y = NULL,
    fill = NULL
  )

top_gene_plot <- unified_gene_evidence %>%
  filter(is.finite(atlas_priority_score)) %>%
  slice_max(atlas_priority_score, n = 24, with_ties = FALSE) %>%
  mutate(SYMBOL = factor(SYMBOL, levels = SYMBOL[order(atlas_gene_score)]))
p_gene <- ggplot(top_gene_plot, aes(atlas_gene_score, SYMBOL, colour = atlas_priority_direction,
                                    size = multi_layer_support)) +
  geom_point(alpha = 0.9) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_colour_manual(values = c(Up = palette_contract[["accent_red"]],
                                 Down = palette_contract[["signal_blue"]])) +
  scale_size_continuous(range = c(1.5, 4.5)) +
  labs(
    title = "Multi-layer evidence prioritizes robust response genes",
    x = "Signed gene evidence score",
    y = NULL,
    colour = NULL,
    size = "Evidence layers"
  )

atlas_overview <- (p_pca | p_state) / p_gene +
  plot_layout(heights = c(1, 1.25)) +
  plot_annotation(
    title = paste0(cellline, " transcriptomic response Atlas"),
    subtitle = "Sample separation, cellular programs and multi-layer gene evidence",
    tag_levels = "a"
  )
save_pub_plot(atlas_overview, "Atlas_Figure1_Response_overview", 183, 180)

write.csv(pca_scores, file.path(source_dir, "Atlas_Figure1a_source_data.csv"), row.names = FALSE)
write.csv(state_plot_df, file.path(source_dir, "Atlas_Figure1b_source_data.csv"), row.names = FALSE)
write.csv(top_gene_plot, file.path(source_dir, "Atlas_Figure1c_source_data.csv"), row.names = FALSE)

if (nrow(tf_activity) >= 3 || nrow(module_response) >= 3) {
  panels <- list()
  if (nrow(tf_activity) >= 3) {
    tf_plot_df <- tf_activity %>%
      slice_max(abs(tf_activity_score), n = 18, with_ties = FALSE) %>%
      mutate(TF = factor(TF, levels = TF[order(tf_activity_score)]))
    panels[[length(panels) + 1]] <- ggplot(tf_plot_df, aes(tf_activity_score, TF)) +
      geom_segment(aes(x = 0, xend = tf_activity_score, yend = TF),
                   colour = palette_contract[["neutral_light"]]) +
      geom_point(aes(size = target_n, colour = tf_activity_score > 0)) +
      scale_colour_manual(values = c(`TRUE` = palette_contract[["accent_red"]],
                                     `FALSE` = palette_contract[["signal_blue"]]), guide = "none") +
      labs(title = "TF regulon response", x = "Regulon activity score", y = NULL,
           size = "Targets")
    write.csv(tf_plot_df, file.path(source_dir, "Atlas_Figure2_TF_source_data.csv"), row.names = FALSE)
  }
  if (nrow(module_response) >= 3) {
    module_plot_df <- module_response %>%
      slice_max(abs(delta_score), n = 18, with_ties = FALSE) %>%
      mutate(module = factor(module, levels = module[order(delta_score)]))
    panels[[length(panels) + 1]] <- ggplot(module_plot_df, aes(delta_score, module)) +
      geom_col(aes(fill = delta_score > 0), width = 0.7) +
      scale_fill_manual(values = c(`TRUE` = palette_contract[["accent_red"]],
                                   `FALSE` = palette_contract[["signal_blue"]]), guide = "none") +
      labs(title = "WGCNA module response", x = "EXP minus CK module score", y = NULL)
    write.csv(module_plot_df, file.path(source_dir, "Atlas_Figure2_WGCNA_source_data.csv"), row.names = FALSE)
  }
  regulatory_figure <- wrap_plots(panels, nrow = 1) +
    plot_annotation(
      title = paste0(cellline, " regulatory-program Atlas"),
      subtitle = "Regulon and module scores connect genes to higher-order mechanisms",
      tag_levels = "a"
    )
  save_pub_plot(regulatory_figure, "Atlas_Figure2_Regulatory_programs", 183, 120)
}




manifest <- data.frame(
  table = c(
    "sample_qc_atlas.csv", "sample_spearman_correlation.csv", "sample_pca_scores.csv",
    "gene_pairwise_robustness.csv", "gene_response_atlas.csv",
    "cell_state_scores_by_sample.csv", "cell_state_differential.csv",
    "cell_state_gene_membership.csv", "cell_state_program_overlap.csv",
    "wgcna_module_response.csv", "tf_regulon_activity.csv",
    "gsea_leading_edge_genes.csv", "unified_gene_evidence.csv",
    "ensembl_gene_biotype_annotation.csv", "lncrna_differential_expression.csv",
    "pseudogene_differential_expression.csv", "splicing_factor_differential_expression.csv",
    "rbp_differential_expression.csv", "rna_program_differential.csv",
    "rbp_activity_proxy.csv", "splicing_wgcna_module_enrichment.csv",
    "../network/Atlas_Gephi_Nodes.csv", "../network/Atlas_Gephi_Edges.csv"
  ),
  atlas_level = c(
    "sample", "sample", "sample", "gene", "gene",
    "cell_state", "cell_state", "cell_state", "cell_state",
    "module", "regulatory", "pathway_gene", "gene",
    "annotation", "ncRNA", "ncRNA", "RNA_splicing",
    "RNA_binding", "RNA_program",
    "RNA_binding", "module", "network", "network"
  ),
  interpretation = c(
    "Per-sample quality summary", "Sample similarity", "Sample embedding",
    "All EXP-CK pair robustness", "Continuous response evidence",
    "Per-sample program score", "Treatment-associated state change",
    "Program definitions", "Program crosstalk",
    "Coexpression-module response", "Unsigned regulon target response",
    "GSEA core genes", "Unified multi-layer prioritization",
    "Automatic Ensembl biotype annotation", "lncRNA response",
    "Pseudogene response", "Annotated splicing-factor response",
    "Annotated RBP response",
    "Splicing and RNA-processing program scores",
    "Expression-based RBP activity proxy", "Splicing-related WGCNA modules",
    "Gephi-ready multi-layer nodes", "Gephi-ready multi-layer edges"
  ),
  stringsAsFactors = FALSE
)
manifest$available <- file.exists(file.path(table_dir, manifest$table))
write.csv(manifest, file.path(atlas_root, "atlas_manifest.csv"), row.names = FALSE)

summary_lines <- c(
  paste0("=== ", cellline, " transcriptomic Atlas extension ==="),
  paste("Dataset:", dataset_id),
  paste("Contrast:", contrast_id),
  paste("Perturbation:", perturbation_label),
  paste("Analysis mode:", analysis_mode),
  paste("Differential-expression backend:", analysis_backend),
  paste("Samples:", ncol(expr_symbol), "(CK =", length(ck_samples), "; EXP =", length(exp_samples), ")"),
  paste(
    "WGCNA/GRN sample scope:",
    network_scope_label, "-", ncol(network_log_expression), "profiles"
  ),
  if (run_wgcna) paste(
    "Module association:",
    module_numerator_group, "vs", module_denominator_group,
    "; selection =", module_selection_rule,
    "; selected =", paste(relevant_modules, collapse = ";")
  ) else "Module association: disabled",
  paste("Mapped genes:", nrow(expr_symbol)),
  paste("Significant DEGs:", sum(gene_atlas$regulation != "NotSig", na.rm = TRUE)),
  paste("Tier A response genes:", sum(gene_atlas$evidence_tier == "A", na.rm = TRUE)),
  paste("Cell-state programs scored:", nrow(state_diff)),
  paste("WGCNA modules summarized:", nrow(module_response)),
  paste("TF regulons summarized:", nrow(tf_activity)),
  paste("Leading-edge records:", nrow(leading_edge)),
  "",
  "Cautions:",
  "1. Cell-state and regulon scores are transcriptomic proxies, not direct phenotype/protein measurements.",
  paste0(
    "2. Group sizes are CK=", length(ck_samples), " and EXP=", length(exp_samples),
    "; small-sample inferential and network results are exploratory."
  ),
  "3. Pairwise EXP-CK sign consistency is used to emphasize robustness without inventing extra replicates.",
  paste0(
    "4. WGCNA=", ifelse(run_wgcna, "enabled", "disabled"),
    "; GRN=", ifelse(run_grn, "enabled", "disabled"),
    "; network construction uses all usable profiles in the matched model/study stratum, while module association uses only the registered pairwise contrast."
  ),
  "5. External mutation, dependency, drug-sensitivity and patient evidence must be added as separate evidence layers."
)
writeLines(summary_lines, file.path(atlas_root, "summary_report.txt"))

save(
  expr_symbol, sample_qc, pca_scores, robustness, gene_atlas,
  state_sets, state_sample, state_diff, program_pairs,
  module_response, tf_activity, leading_edge, unified_gene_evidence,
  file = file.path(atlas_root, paste0(cellline, "_additional_atlas.RData")),
  compress = "xz"
)

cat(paste(summary_lines, collapse = "\n"), "\n")
