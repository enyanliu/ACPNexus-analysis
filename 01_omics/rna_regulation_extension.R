cat("\n>>> [RNA regulation] Annotating Ensembl biotypes and RNA programs...\n")



legacy_lnc_mrna_network <- file.path(table_dir, "lncrna_mrna_network_edges.csv")
if (file.exists(legacy_lnc_mrna_network)) {
  unlink(legacy_lnc_mrna_network)
  cat(">>> [RNA regulation] Removed legacy lncRNA-mRNA network export.\n")
}

if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
    !exists("org_db", inherits = TRUE) ||
    (exists("feature_id_type", inherits = TRUE) && feature_id_type != "ENSEMBL")) {
  warning(
    "RNA-regulation extension skipped: it requires an Ensembl gene-level matrix ",
    "and a species-matched OrgDb object."
  )
} else {

org_db_label <- if (exists("organism_name", inherits = TRUE) &&
                    identical(organism_name, "Mus musculus")) {
  "org.Mm.eg.db"
} else {
  "org.Hs.eg.db"
}

strip_ensembl_version <- function(x) sub("^(ENS[A-Z0-9]*G[0-9]+)\\.[0-9]+$", "\\1", as.character(x))

extract_gtf_attribute <- function(x, key) {
  pattern <- paste0("(?:^|;[[:space:]]*)", key, "[[:space:]]+\"([^\"]+)\"")
  hit <- regexec(pattern, x, perl = TRUE)
  pieces <- regmatches(x, hit)
  vapply(pieces, function(z) if (length(z) >= 2) z[2] else NA_character_, character(1))
}

locate_optional_gtf <- function() {
  env_gtf <- Sys.getenv("GTF_FILE", unset = "")
  candidates <- unique(c(
    env_gtf,
    file.path(project_root, "reference", "genes.gtf"),
    file.path(project_root, "reference", "gencode.gtf"),
    file.path(project_root, "ref", "genes.gtf"),
    file.path(project_root, "result", "genes.gtf")
  ))
  candidates <- candidates[nzchar(candidates) & file.exists(candidates)]
  if (length(candidates)) candidates[1] else NA_character_
}

read_gtf_gene_annotation <- function(path) {
  if (is.na(path) || !file.exists(path)) return(data.frame())
  cat(">>> [RNA regulation] Using local GTF biotypes: ", path, "\n", sep = "")
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- lines[!startsWith(lines, "#")]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  is_gene <- lengths(fields) >= 9 & vapply(fields, function(z) z[3] == "gene", logical(1))
  fields <- fields[is_gene]
  if (!length(fields)) return(data.frame())
  attr <- vapply(fields, `[`, character(1), 9)
  gene_id <- extract_gtf_attribute(attr, "gene_id")
  gene_name <- extract_gtf_attribute(attr, "gene_name")
  gene_type <- extract_gtf_attribute(attr, "gene_type")
  missing_type <- is.na(gene_type)
  if (any(missing_type)) {
    gene_type[missing_type] <- extract_gtf_attribute(attr[missing_type], "gene_biotype")
  }
  data.frame(
    ENSEMBL = strip_ensembl_version(gene_id),
    GTF_SYMBOL = gene_name,
    GTF_GENETYPE = gene_type,
    stringsAsFactors = FALSE
  ) %>%
    filter(!is.na(ENSEMBL), nzchar(ENSEMBL)) %>%
    distinct(ENSEMBL, .keep_all = TRUE)
}

classify_biotype <- function(gene_type) {
  gt <- tolower(ifelse(is.na(gene_type), "", gene_type))
  case_when(
    gt %in% c("protein_coding", "protein-coding", "protein coding") ~ "protein_coding",
    (gt == "pseudo" | grepl("pseudogene", gt)) ~ "pseudogene",
    grepl("lncrna|linc_rna|long non.?coding|antisense|sense_intronic|sense_overlapping|macro_lncRNA|bidirectional_promoter_lncRNA|3prime_overlapping_ncrna", gt,
          ignore.case = TRUE) ~ "lncRNA",
    grepl("mirna", gt) ~ "miRNA_gene",
    grepl("snorna", gt) ~ "snoRNA",
    grepl("snrna", gt) ~ "snRNA",
    grepl("rrna", gt) ~ "rRNA",
    grepl("trna", gt) ~ "tRNA",
    grepl("ncrna|non.?coding|misc_rna|processed_transcript|vault_rna|ribozyme|scarna", gt,
          ignore.case = TRUE) ~ "other_ncRNA",
    gt == "" ~ "unannotated",
    TRUE ~ "other"
  )
}


expr_all_ensembl <- as.matrix(logCPM_analysis)
rownames(expr_all_ensembl) <- strip_ensembl_version(rownames(expr_all_ensembl))
expr_all_ensembl <- expr_all_ensembl[!duplicated(rownames(expr_all_ensembl)), , drop = FALSE]
all_ensembl <- rownames(expr_all_ensembl)

org_columns <- AnnotationDbi::columns(org_db)
wanted_columns <- intersect(c("SYMBOL", "ENTREZID", "GENETYPE"), org_columns)
org_annotation <- suppressMessages(
  AnnotationDbi::select(
    org_db,
    keys = all_ensembl,
    keytype = "ENSEMBL",
    columns = wanted_columns
  )
) %>% as.data.frame()
if (!"GENETYPE" %in% colnames(org_annotation)) org_annotation$GENETYPE <- NA_character_
if (!"SYMBOL" %in% colnames(org_annotation)) org_annotation$SYMBOL <- NA_character_
if (!"ENTREZID" %in% colnames(org_annotation)) org_annotation$ENTREZID <- NA_character_
org_annotation <- org_annotation %>%
  mutate(ENSEMBL = strip_ensembl_version(ENSEMBL)) %>%
  arrange(ENSEMBL, desc(!is.na(SYMBOL)), desc(!is.na(GENETYPE))) %>%
  distinct(ENSEMBL, .keep_all = TRUE)
if (exists("organism_name", inherits = TRUE) &&
    identical(organism_name, "Mus musculus")) {
  org_annotation$SYMBOL <- toupper(org_annotation$SYMBOL)
}

gtf_path <- locate_optional_gtf()
gtf_annotation <- read_gtf_gene_annotation(gtf_path)

biotype_annotation <- data.frame(ENSEMBL = all_ensembl, stringsAsFactors = FALSE) %>%
  left_join(org_annotation, by = "ENSEMBL")

if (nrow(gtf_annotation)) {
  biotype_annotation <- biotype_annotation %>%
    left_join(gtf_annotation, by = "ENSEMBL") %>%
    mutate(
      SYMBOL = coalesce(GTF_SYMBOL, SYMBOL),
      GENETYPE = coalesce(GTF_GENETYPE, GENETYPE),
      annotation_source = case_when(
        !is.na(GTF_GENETYPE) ~ "local_GTF",
        !is.na(GENETYPE) ~ org_db_label,
        TRUE ~ "unannotated"
      )
    ) %>%
    select(-GTF_SYMBOL, -GTF_GENETYPE)
} else {
  biotype_annotation <- biotype_annotation %>%
    mutate(annotation_source = ifelse(!is.na(GENETYPE), org_db_label, "unannotated"))
}

biotype_annotation <- biotype_annotation %>%
  mutate(
    SYMBOL = if (exists("organism_name", inherits = TRUE) &&
                 identical(organism_name, "Mus musculus")) toupper(SYMBOL) else SYMBOL,
    gene_class = classify_biotype(GENETYPE),
    annotation_confidence = case_when(
      annotation_source == "local_GTF" & gene_class != "unannotated" ~ "high",
      annotation_source == org_db_label & gene_class != "unannotated" ~ "moderate",
      TRUE ~ "unknown"
    )
  )
write.csv(biotype_annotation,
          file.path(table_dir, "ensembl_gene_biotype_annotation.csv"), row.names = FALSE)

annotation_qc <- biotype_annotation %>%
  count(annotation_source, annotation_confidence, gene_class, name = "gene_n") %>%
  arrange(annotation_source, desc(gene_n))
write.csv(annotation_qc, file.path(table_dir, "gene_biotype_annotation_qc.csv"), row.names = FALSE)


if (exists("res_raw_df")) {
  all_gene_de <- res_raw_df %>%
    mutate(ENSEMBL = strip_ensembl_version(ensembl)) %>%
    select(-any_of("ensembl")) %>%
    left_join(biotype_annotation, by = "ENSEMBL") %>%
    mutate(
      regulation = case_when(
        !is.na(padj) & padj < 0.05 & log2FoldChange > 1 ~ "Up",
        !is.na(padj) & padj < 0.05 & log2FoldChange < -1 ~ "Down",
        TRUE ~ "NotSig"
      ),
      response_score = sign(log2FoldChange) * abs(log2FoldChange) *
        -log10(pmax(ifelse(is.na(padj), 1, padj), .Machine$double.xmin))
    )
} else {
  warning("res_raw_df is unavailable; ncRNA differential-expression tables cannot be built.")
  all_gene_de <- data.frame()
}

lncrna_de <- if (nrow(all_gene_de)) {
  all_gene_de %>%
    filter(gene_class == "lncRNA") %>%
    arrange(padj, desc(abs(log2FoldChange)))
} else data.frame()

pseudogene_de <- if (nrow(all_gene_de)) {
  all_gene_de %>%
    filter(gene_class == "pseudogene") %>%
    arrange(padj, desc(abs(log2FoldChange)))
} else data.frame()

write.csv(lncrna_de, file.path(table_dir, "lncrna_differential_expression.csv"), row.names = FALSE)
write.csv(pseudogene_de, file.path(table_dir, "pseudogene_differential_expression.csv"), row.names = FALSE)




entrez_detected <- unique(na.omit(biotype_annotation$ENTREZID))

go_descendants <- function(go_id, ontology = c("BP", "MF")) {
  ontology <- match.arg(ontology)
  if (!requireNamespace("GO.db", quietly = TRUE)) return(go_id)
  env <- if (ontology == "BP") GO.db::GOBPOFFSPRING else GO.db::GOMFOFFSPRING
  descendants <- tryCatch(get(go_id, envir = env), error = function(e) character())
  unique(c(go_id, descendants))
}

splicing_go <- unique(c(
  go_descendants("GO:0008380", "BP"),
  go_descendants("GO:0006397", "BP"),
  go_descendants("GO:0000398", "BP")
))
rbp_go <- go_descendants("GO:0003723", "MF")

go_map <- suppressMessages(
  AnnotationDbi::select(
    org_db,
    keys = entrez_detected,
    keytype = "ENTREZID",
    columns = intersect(c("SYMBOL", "GOALL", "ONTOLOGYALL"), org_columns)
  )
) %>%
  as.data.frame()

if (!"GOALL" %in% colnames(go_map)) go_map$GOALL <- NA_character_
if (!"ONTOLOGYALL" %in% colnames(go_map)) go_map$ONTOLOGYALL <- NA_character_

splicing_genes <- unique(na.omit(go_map$SYMBOL[go_map$GOALL %in% splicing_go]))
rbp_genes <- unique(na.omit(go_map$SYMBOL[go_map$GOALL %in% rbp_go]))


splicing_core <- c(
  "SF3B1","SF3A1","SRSF1","SRSF2","SRSF3","SRSF5","SRSF6","SRSF7",
  "HNRNPA1","HNRNPA2B1","HNRNPC","HNRNPK","HNRNPL","U2AF1","U2AF2",
  "PRPF8","PRPF19","PRPF31","DDX5","DDX17","DHX15","RBM10","RBM17",
  "RBM39","TRA2A","TRA2B","PTBP1","PTBP2","QKI","ESRP1","ESRP2",
  "SNRNP70","SNRPA","SNRPB","SNRPD1","SNRPD2","SNRPD3"
)
rbp_core <- c(
  splicing_core, "ELAVL1","IGF2BP1","IGF2BP2","IGF2BP3","LIN28A","LIN28B",
  "PUM1","PUM2","FMR1","FXR1","YTHDF1","YTHDF2","YTHDF3","YTHDC1",
  "METTL3","METTL14","WTAP","ALKBH5","FTO","AGO1","AGO2","DICER1",
  "DGCR8","TARBP2","TIA1","TIAL1","ZFP36","ZFP36L1","CPEB1","CPEB4"
)
splicing_genes <- sort(unique(c(splicing_genes, splicing_core)))
rbp_genes <- sort(unique(c(rbp_genes, rbp_core)))

write.csv(data.frame(SYMBOL = splicing_genes),
          file.path(table_dir, "annotated_splicing_gene_set.csv"), row.names = FALSE)
write.csv(data.frame(SYMBOL = rbp_genes),
          file.path(table_dir, "annotated_rbp_gene_set.csv"), row.names = FALSE)

symbol_de <- if (nrow(all_gene_de)) {
  all_gene_de %>%
    filter(!is.na(SYMBOL), nzchar(SYMBOL)) %>%
    arrange(padj) %>%
    distinct(SYMBOL, .keep_all = TRUE)
} else data.frame()

splicing_de <- symbol_de %>%
  filter(SYMBOL %in% splicing_genes) %>%
  mutate(annotation = ifelse(SYMBOL %in% splicing_core, "curated_core", "GO_supported")) %>%
  arrange(padj, desc(abs(log2FoldChange)))

rbp_de <- symbol_de %>%
  filter(SYMBOL %in% rbp_genes) %>%
  mutate(
    annotation = case_when(
      SYMBOL %in% rbp_core ~ "curated_core",
      TRUE ~ "GO_supported"
    )
  ) %>%
  arrange(padj, desc(abs(log2FoldChange)))

write.csv(splicing_de,
          file.path(table_dir, "splicing_factor_differential_expression.csv"), row.names = FALSE)
write.csv(rbp_de, file.path(table_dir, "rbp_differential_expression.csv"), row.names = FALSE)




rna_program_sets <- list(
  "RNA_splicing" = splicing_genes,
  "RNA_binding" = rbp_genes,
  "Core_spliceosome" = splicing_core,
  "m6A_regulation" = c("METTL3","METTL14","WTAP","VIRMA","RBM15","RBM15B",
                       "FTO","ALKBH5","YTHDF1","YTHDF2","YTHDF3","YTHDC1","YTHDC2"),
  "RNA_decay" = c("XRN1","XRN2","DIS3","DIS3L2","EXOSC2","EXOSC3","EXOSC4",
                  "UPF1","UPF2","UPF3A","UPF3B","SMG1","SMG5","SMG6","SMG7"),
  "miRNA_processing" = c("DROSHA","DGCR8","DICER1","TARBP2","AGO1","AGO2",
                         "AGO3","AGO4","XPO5"),
  "RNA_transport" = c("NXF1","NXT1","XPO1","XPO5","ALYREF","THOC1","THOC2",
                      "THOC5","DDX39B","RAN")
)

symbol_rank_expr <- rank_expr
score_rna_program <- function(genes) {
  present <- intersect(genes, rownames(symbol_rank_expr))
  if (length(present) < 3) return(rep(NA_real_, ncol(symbol_rank_expr)))
  2 * (colMeans(symbol_rank_expr[present, , drop = FALSE], na.rm = TRUE) - 0.5)
}
rna_program_mat <- t(vapply(rna_program_sets, score_rna_program,
                            numeric(ncol(symbol_rank_expr))))
colnames(rna_program_mat) <- colnames(symbol_rank_expr)

rna_program_sample <- data.frame(
  program = rep(rownames(rna_program_mat), times = ncol(rna_program_mat)),
  sample = rep(colnames(rna_program_mat), each = nrow(rna_program_mat)),
  score = as.vector(rna_program_mat),
  stringsAsFactors = FALSE
) %>%
  mutate(group = group_chr[match(sample, rownames(sample_info))])

rna_program_diff <- rna_program_sample %>%
  group_by(program) %>%
  summarise(
    detected_gene_n = length(intersect(rna_program_sets[[first(program)]],
                                       rownames(symbol_rank_expr))),
    CK_mean = mean(score[group == "CK"], na.rm = TRUE),
    EXP_mean = mean(score[group == "EXP"], na.rm = TRUE),
    delta_score = EXP_mean - CK_mean,
    pvalue = safe_t_p(score, group),
    .groups = "drop"
  ) %>%
  mutate(
    padj = p.adjust(pvalue, "BH"),
    direction = ifelse(delta_score >= 0, "Activated", "Suppressed"),
    evidence_note = "Transcriptomic program proxy; not a direct splicing-event measurement"
  ) %>%
  arrange(desc(abs(delta_score)))

write.csv(rna_program_sample,
          file.path(table_dir, "rna_program_scores_by_sample.csv"), row.names = FALSE)
write.csv(rna_program_diff,
          file.path(table_dir, "rna_program_differential.csv"), row.names = FALSE)






expr_symbol_z <- t(scale(t(expr_symbol)))
expr_symbol_z[!is.finite(expr_symbol_z)] <- 0
global_rna_score <- colMeans(
  rna_program_mat[intersect(c("RNA_splicing","RNA_binding","Core_spliceosome"),
                            rownames(rna_program_mat)), , drop = FALSE],
  na.rm = TRUE
)

rbp_present <- intersect(rbp_genes, rownames(expr_symbol))
if (length(rbp_present)) {
  rbp_activity_proxy <- bind_rows(lapply(rbp_present, function(gene) {
    x <- as.numeric(expr_symbol[gene, ])
    data.frame(
      SYMBOL = gene,
      expression_delta = mean(x[group_chr == "EXP"], na.rm = TRUE) -
        mean(x[group_chr == "CK"], na.rm = TRUE),
      program_correlation = suppressWarnings(cor(x, global_rna_score,
                                                 method = "spearman",
                                                 use = "pairwise.complete.obs")),
      stringsAsFactors = FALSE
    )
  })) %>%
    left_join(rbp_de %>% select(any_of(c("SYMBOL","log2FoldChange","padj","regulation","annotation"))),
              by = "SYMBOL") %>%
    mutate(
      rbp_proxy_score = log2FoldChange * abs(program_correlation) *
        -log10(pmax(ifelse(is.na(padj), 1, padj), 1e-12)),
      caution = "Expression-based proxy only; no CLIP-seq or direct RBP-target evidence"
    ) %>%
    arrange(desc(abs(rbp_proxy_score)))
} else {
  rbp_activity_proxy <- data.frame()
}
write.csv(rbp_activity_proxy, file.path(table_dir, "rbp_activity_proxy.csv"), row.names = FALSE)




splicing_module_enrichment <- data.frame()
if (exists("gene_module_map") && nrow(gene_module_map)) {
  universe <- unique(gene_module_map$gene_symbol)
  splicing_in_universe <- intersect(splicing_genes, universe)
  rbp_in_universe <- intersect(rbp_genes, universe)
  modules <- setdiff(unique(gene_module_map$module), "grey")

  enrichment_one <- function(module, set_genes, set_name) {
    module_genes <- unique(gene_module_map$gene_symbol[gene_module_map$module == module])
    a <- length(intersect(module_genes, set_genes))
    b <- length(setdiff(module_genes, set_genes))
    c <- length(setdiff(set_genes, module_genes))
    d <- length(setdiff(universe, union(module_genes, set_genes)))
    ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2))
    data.frame(
      module = module,
      gene_set = set_name,
      module_gene_n = length(module_genes),
      overlap_n = a,
      odds_ratio = unname(ft$estimate),
      pvalue = ft$p.value,
      overlap_genes = paste(sort(intersect(module_genes, set_genes)), collapse = ";"),
      stringsAsFactors = FALSE
    )
  }

  splicing_module_enrichment <- bind_rows(
    lapply(modules, enrichment_one, set_genes = splicing_in_universe,
           set_name = "RNA_splicing"),
    lapply(modules, enrichment_one, set_genes = rbp_in_universe,
           set_name = "RNA_binding")
  ) %>%
    group_by(gene_set) %>%
    mutate(padj = p.adjust(pvalue, "BH")) %>%
    ungroup() %>%
    arrange(padj, desc(odds_ratio))
  if (nrow(module_response) && "module" %in% colnames(module_response)) {
    splicing_module_enrichment <- splicing_module_enrichment %>%
      left_join(module_response %>% select(module, module_delta = delta_score,
                                           module_padj = padj),
                by = "module")
  }
}
write.csv(splicing_module_enrichment,
          file.path(table_dir, "splicing_wgcna_module_enrichment.csv"), row.names = FALSE)




rna_panels <- list()
if (nrow(rna_program_diff)) {
  rna_plot_df <- rna_program_diff %>%
    mutate(program = factor(program, levels = program[order(delta_score)]))
  rna_panels[[length(rna_panels) + 1]] <- ggplot(
    rna_plot_df, aes(delta_score, program, fill = direction)
  ) +
    geom_col(width = 0.72) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = c(
      Activated = palette_contract[["accent_red"]],
      Suppressed = palette_contract[["signal_blue"]]
    )) +
    labs(title = "RNA-processing programs", x = "EXP minus CK score",
         y = NULL, fill = NULL)
  write.csv(rna_plot_df,
            file.path(source_dir, "Atlas_Figure3a_RNA_program_source_data.csv"),
            row.names = FALSE)
}
if (nrow(rbp_activity_proxy)) {
  rbp_plot_df <- rbp_activity_proxy %>%
    filter(is.finite(rbp_proxy_score)) %>%
    slice_max(abs(rbp_proxy_score), n = 18, with_ties = FALSE) %>%
    mutate(SYMBOL = factor(SYMBOL, levels = SYMBOL[order(rbp_proxy_score)]))
  rna_panels[[length(rna_panels) + 1]] <- ggplot(
    rbp_plot_df, aes(rbp_proxy_score, SYMBOL)
  ) +
    geom_segment(aes(x = 0, xend = rbp_proxy_score, yend = SYMBOL),
                 colour = palette_contract[["neutral_light"]]) +
    geom_point(aes(colour = rbp_proxy_score > 0), size = 2) +
    scale_colour_manual(values = c(
      `TRUE` = palette_contract[["accent_red"]],
      `FALSE` = palette_contract[["signal_blue"]]
    ), guide = "none") +
    labs(title = "RBP expression/activity proxies", x = "Proxy score", y = NULL)
  write.csv(rbp_plot_df,
            file.path(source_dir, "Atlas_Figure3b_RBP_source_data.csv"),
            row.names = FALSE)
}
if (length(rna_panels)) {
  rna_figure <- wrap_plots(rna_panels, nrow = 1) +
    plot_annotation(
      title = paste0(cellline, " RNA-regulation Atlas"),
      subtitle = "Gene-level RNA evidence; no claim of differential splice events or direct RBP binding",
      tag_levels = "a"
    )
  save_pub_plot(rna_figure, "Atlas_Figure3_RNA_regulation", 183, 125)
}

rna_detection_report <- c(
  paste0("=== ", cellline, " ncRNA / RNA-regulation detection report ==="),
  paste("Expression Ensembl IDs:", length(all_ensembl)),
  paste("Annotated from local GTF:", sum(biotype_annotation$annotation_source == "local_GTF")),
  paste0("Annotated from ", org_db_label, ": ",
         sum(biotype_annotation$annotation_source == org_db_label)),
  paste("Unannotated:", sum(biotype_annotation$annotation_source == "unannotated")),
  paste("Detected lncRNAs:", nrow(lncrna_de)),
  paste("Significant lncRNAs:", sum(lncrna_de$regulation != "NotSig", na.rm = TRUE)),
  paste("Detected pseudogenes:", nrow(pseudogene_de)),
  paste("Significant pseudogenes:", sum(pseudogene_de$regulation != "NotSig", na.rm = TRUE)),
  paste("Annotated splicing genes detected:", nrow(splicing_de)),
  paste("Annotated RBPs detected:", nrow(rbp_de)),
  paste("Splicing/RBP-enriched WGCNA records:", nrow(splicing_module_enrichment)),
  "",
  "Interpretation limits:",
  "1. lncRNA/pseudogene analysis is valid only for biotypes represented in the original count annotation.",
  "2. A local matching GTF gives the most reliable biotype classification.",
  "3. Gene-level counts cannot identify individual alternative-splicing events.",
  "4. RBP activity is an expression/program proxy, not direct binding or biochemical activity."
)
writeLines(rna_detection_report,
           file.path(atlas_root, "rna_regulation_detection_report.txt"))
cat(paste(rna_detection_report, collapse = "\n"), "\n")

}
