options(stringsAsFactors = FALSE)

script_version <- "2.0.0"
args <- commandArgs(trailingOnly = TRUE)

usage <- function(status = 1L) {
  cat(
    "Usage:\n",
    "  Rscript rerun_enrichment_from_results.R DATASET_ID [CONTRAST_ID] [options]\n\n",
    "Examples:\n",
    "  Rscript rerun_enrichment_from_results.R GSE228172\n",
    "  Rscript rerun_enrichment_from_results.R GSE228172 HL60_CIGB300_30m_vs_control\n",
    "  Rscript rerun_enrichment_from_results.R GSE228172 --dry-run\n",
    sep = ""
  )
  quit(save = "no", status = status)
}

if (!length(args) || any(args %in% c("-h", "--help"))) usage(ifelse(length(args), 0L, 1L))

flag_value <- function(prefix, default = NA_character_) {
  hit <- grep(paste0("^", prefix, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^", prefix, "="), "", hit[length(hit)])
}

positional <- args[!grepl("^--", args)]
if (!length(positional)) usage()

dataset_id <- positional[1]
contrast_requested <- if (length(positional) >= 2L) positional[2] else NA_character_
dry_run <- "--dry-run" %in% args
skip_kegg <- "--skip-kegg" %in% args
make_plots <- !"--no-plots" %in% args
rank_by_requested <- flag_value("--rank-by", "stat")
gsea_seed <- suppressWarnings(as.integer(flag_value("--seed", "123")))
result_root_override <- flag_value("--result-root", "")

if (!rank_by_requested %in% c("stat", "log2FoldChange")) {
  stop("--rank-by must be stat or log2FoldChange.")
}
if (!is.finite(gsea_seed)) stop("--seed must be an integer.")

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
config_file <- file.path(project_root, "atlas_dataset_config.R")
if (!file.exists(config_file)) stop("Cannot find ", config_file)
source(config_file, local = TRUE, chdir = FALSE)

result_root <- if (nzchar(result_root_override)) {
  normalizePath(result_root_override, winslash = "/", mustWork = TRUE)
} else {
  file.path(project_root, "result")
}
dataset_root <- file.path(result_root, dataset_id)
if (!dir.exists(dataset_root)) stop("Dataset result directory does not exist: ", dataset_root)

dataset_registry <- atlas_dataset_registry()
registry_id <- if (identical(dataset_id, "SRP392963_Q7")) "SRP392963" else dataset_id
dataset_record <- dataset_registry[dataset_registry$dataset_id == registry_id, , drop = FALSE]
if (nrow(dataset_record) != 1L) stop("Dataset is not uniquely registered: ", dataset_id)
organism_name <- dataset_record$organism[1]
if (!organism_name %in% c("Homo sapiens", "Mus musculus")) {
  stop("Unsupported organism for enrichment v2: ", organism_name)
}

deg_relpath <- file.path("R_results_nobatch", "DEGs_Final_Unique.csv")
contrasts_root <- file.path(dataset_root, "contrasts")
if (!is.na(contrast_requested) && nzchar(contrast_requested)) {
  contrast_dirs <- file.path(contrasts_root, contrast_requested)
} else if (dir.exists(contrasts_root)) {
  contrast_dirs <- list.dirs(contrasts_root, recursive = FALSE, full.names = TRUE)
  contrast_dirs <- contrast_dirs[file.exists(file.path(contrast_dirs, deg_relpath))]
} else if (file.exists(file.path(dataset_root, deg_relpath))) {
  contrast_dirs <- dataset_root
} else {
  contrast_dirs <- character()
}

if (!length(contrast_dirs)) stop("No completed contrast with ", deg_relpath, " was found.")
missing_requested <- contrast_dirs[!dir.exists(contrast_dirs)]
if (length(missing_requested)) stop("Contrast directory does not exist: ", missing_requested[1])

module_map_relpath <- file.path(
  "WGCNA_Analysis_nobatch", "Step8_WGCNA_Full_Gene_Module_Assignment.csv"
)
module_selection_relpath <- file.path(
  "WGCNA_Analysis_nobatch", "Step4_Module_Trait_Relationship_Table.csv"
)

nonempty_id <- function(x) !is.na(x) & nzchar(trimws(as.character(x)))
safe_numeric <- function(x) suppressWarnings(as.numeric(x))
safe_version <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) return(NA_character_)
  as.character(utils::packageVersion(pkg))
}

validate_contrast <- function(contrast_dir) {
  deg_file <- file.path(contrast_dir, deg_relpath)
  if (!file.exists(deg_file)) stop("Missing DE table: ", deg_file)
  de <- read.csv(deg_file, check.names = FALSE)
  required <- c("SYMBOL", "ENTREZID", "log2FoldChange", "padj")
  missing <- setdiff(required, colnames(de))
  if (length(missing)) stop("DE table is missing columns: ", paste(missing, collapse = ", "))
  if (!nrow(de)) stop("DE table is empty: ", deg_file)
  mapped_n <- length(unique(as.character(de$ENTREZID[nonempty_id(de$ENTREZID)])))
  if (mapped_n < 100L) stop("Fewer than 100 mapped Entrez genes in ", deg_file)
  data.frame(
    dataset_id = dataset_id,
    contrast_directory = basename(contrast_dir),
    de_rows = nrow(de),
    mapped_entrez = mapped_n,
    module_map_exists = file.exists(file.path(contrast_dir, module_map_relpath)),
    module_selection_exists = file.exists(file.path(contrast_dir, module_selection_relpath)),
    stringsAsFactors = FALSE
  )
}

validation <- do.call(rbind, lapply(contrast_dirs, validate_contrast))
print(validation, row.names = FALSE)
if (dry_run) {
  cat("Dry-run validation completed; no files were written.\n")
  quit(save = "no", status = 0L)
}


required_packages <- c("clusterProfiler", "AnnotationDbi", "ggplot2")
orgdb_package <- if (organism_name == "Mus musculus") "org.Mm.eg.db" else "org.Hs.eg.db"
required_packages <- c(required_packages, orgdb_package)
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
}

org_db <- getExportedValue(orgdb_package, orgdb_package)
kegg_organism <- if (organism_name == "Mus musculus") "mmu" else "hsa"

write_result <- function(x, path) {
  if (is.null(x)) x <- data.frame()
  write.csv(x, path, row.names = FALSE, na = "")
}

significant_fdr <- function(x, cutoff = 0.05) {
  if (!nrow(x) || !"p.adjust" %in% colnames(x)) return(x[0, , drop = FALSE])
  x[is.finite(safe_numeric(x$p.adjust)) & safe_numeric(x$p.adjust) < cutoff, , drop = FALSE]
}

parse_gene_ratio <- function(x) {
  parts <- strsplit(as.character(x), "/", fixed = TRUE)
  vapply(parts, function(z) {
    if (length(z) != 2L) return(NA_real_)
    as.numeric(z[1]) / as.numeric(z[2])
  }, numeric(1))
}

save_enrichment_plot <- function(df, output_base, mode = c("ora", "gsea"), group_col = NULL) {
  mode <- match.arg(mode)
  if (!make_plots || !nrow(df)) return(invisible(FALSE))
  plot_df <- df
  if (!is.null(group_col) && group_col %in% colnames(plot_df)) {
    split_df <- split(plot_df, plot_df[[group_col]])
    plot_df <- do.call(rbind, lapply(split_df, function(z) {
      z <- z[order(safe_numeric(z$p.adjust), na.last = TRUE), , drop = FALSE]
      head(z, 15L)
    }))
  } else {
    plot_df <- head(plot_df[order(safe_numeric(plot_df$p.adjust), na.last = TRUE), , drop = FALSE], 20L)
  }
  plot_df$plot_label <- substr(as.character(plot_df$Description), 1L, 75L)
  plot_df$plot_label <- factor(plot_df$plot_label, levels = rev(unique(plot_df$plot_label)))
  if (mode == "ora") {
    plot_df$plot_x <- parse_gene_ratio(plot_df$GeneRatio)
    plot_df$plot_size <- safe_numeric(plot_df$Count)
    x_label <- "Gene ratio"
  } else {
    plot_df$plot_x <- safe_numeric(plot_df$NES)
    plot_df$plot_size <- safe_numeric(plot_df$setSize)
    x_label <- "Normalized enrichment score"
  }
  plot_df$plot_fdr <- pmax(safe_numeric(plot_df$p.adjust), .Machine$double.xmin)
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = plot_x, y = plot_label, size = plot_size, colour = -log10(plot_fdr))
  ) +
    ggplot2::geom_point(alpha = 0.9) +
    ggplot2::scale_colour_viridis_c(option = "C") +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::labs(x = x_label, y = NULL, size = "Set size", colour = "-log10(FDR)")
  if (!is.null(group_col) && group_col %in% colnames(plot_df)) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", group_col)), scales = "free_y")
  }
  ggplot2::ggsave(paste0(output_base, ".png"), p, width = 10, height = 8, dpi = 300)
  ggplot2::ggsave(paste0(output_base, ".pdf"), p, width = 10, height = 8)
  invisible(TRUE)
}

run_one_contrast <- function(contrast_dir) {
  contrast_dir <- normalizePath(contrast_dir, winslash = "/", mustWork = TRUE)
  deg_file <- file.path(contrast_dir, deg_relpath)
  module_map_file <- file.path(contrast_dir, module_map_relpath)
  module_selection_file <- file.path(contrast_dir, module_selection_relpath)
  de <- read.csv(deg_file, check.names = FALSE)
  de$ENTREZID <- as.character(de$ENTREZID)
  de$SYMBOL <- as.character(de$SYMBOL)
  de$log2FoldChange <- safe_numeric(de$log2FoldChange)
  de$padj <- safe_numeric(de$padj)
  if ("stat" %in% colnames(de)) de$stat <- safe_numeric(de$stat)

  contrast_id <- if ("contrast_id" %in% colnames(de) && any(nonempty_id(de$contrast_id))) {
    unique(as.character(de$contrast_id[nonempty_id(de$contrast_id)]))[1]
  } else {
    basename(contrast_dir)
  }
  run_id <- format(Sys.time(), "%Y%m%dT%H%M%S")
  output_dir <- file.path(contrast_dir, "Enrichment_v2")
  staging_dir <- file.path(contrast_dir, paste0(".Enrichment_v2_staging_", run_id, "_", Sys.getpid()))
  if (dir.exists(staging_dir)) stop("Staging directory already exists: ", staging_dir)
  dir.create(file.path(staging_dir, "tables"), recursive = TRUE)
  dir.create(file.path(staging_dir, "figures"), recursive = TRUE)
  tables_dir <- file.path(staging_dir, "tables")
  figures_dir <- file.path(staging_dir, "figures")

  status_rows <- list()
  add_status <- function(analysis, direction, input_n, universe_n, total_terms,
                         significant_terms, status, note = "") {
    status_rows[[length(status_rows) + 1L]] <<- data.frame(
      analysis = analysis,
      direction = direction,
      input_genes = input_n,
      universe_genes = universe_n,
      total_terms = total_terms,
      significant_FDR005_terms = significant_terms,
      status = status,
      note = note,
      stringsAsFactors = FALSE
    )
  }

  tested <- de[nonempty_id(de$ENTREZID) & is.finite(de$log2FoldChange), , drop = FALSE]
  tested <- tested[!duplicated(tested$ENTREZID), , drop = FALSE]
  tested_universe <- unique(tested$ENTREZID)
  is_sig <- is.finite(de$padj) & de$padj < 0.05 & is.finite(de$log2FoldChange) & abs(de$log2FoldChange) > 1
  ora_lists <- list(
    All_DEG = unique(de$ENTREZID[is_sig & nonempty_id(de$ENTREZID)]),
    Up = unique(de$ENTREZID[is_sig & de$log2FoldChange > 1 & nonempty_id(de$ENTREZID)]),
    Down = unique(de$ENTREZID[is_sig & de$log2FoldChange < -1 & nonempty_id(de$ENTREZID)])
  )

  run_ora <- function(database = c("GO_BP", "KEGG"), direction, genes) {
    database <- match.arg(database)
    analysis_name <- paste0("ORA_", database)
    full_file <- file.path(tables_dir, paste0(analysis_name, "_", direction, "_all.csv"))
    sig_file <- file.path(tables_dir, paste0(analysis_name, "_", direction, "_FDR005.csv"))
    if (length(genes) < 3L) {
      write_result(data.frame(), full_file)
      write_result(data.frame(), sig_file)
      add_status(analysis_name, direction, length(genes), length(tested_universe), 0L, 0L,
                 "skipped", "Fewer than three mapped input genes.")
      return(NULL)
    }
    if (database == "KEGG" && skip_kegg) {
      write_result(data.frame(), full_file)
      write_result(data.frame(), sig_file)
      add_status(analysis_name, direction, length(genes), length(tested_universe), 0L, 0L,
                 "skipped", "Skipped by --skip-kegg.")
      return(NULL)
    }
    error_message <- NA_character_
    obj <- tryCatch({
      if (database == "GO_BP") {
        clusterProfiler::enrichGO(
          gene = genes, universe = tested_universe, OrgDb = org_db,
          keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
          pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 10,
          maxGSSize = 500, readable = TRUE
        )
      } else {
        clusterProfiler::enrichKEGG(
          gene = genes, universe = tested_universe, organism = kegg_organism,
          keyType = "ncbi-geneid", pAdjustMethod = "BH", pvalueCutoff = 1,
          qvalueCutoff = 1, minGSSize = 10, maxGSSize = 500,
          use_internal_data = FALSE
        )
      }
    }, error = function(e) {
      error_message <<- conditionMessage(e)
      NULL
    })
    full <- if (is.null(obj)) data.frame() else as.data.frame(obj)
    sig <- significant_fdr(full)
    write_result(full, full_file)
    write_result(sig, sig_file)
    add_status(
      analysis_name, direction, length(genes), length(tested_universe), nrow(full), nrow(sig),
      if (!is.na(error_message)) "failed" else if (nrow(sig)) "completed" else "completed_no_terms",
      if (!is.na(error_message)) error_message else if (is.null(obj)) "No mapped or testable terms; enrichment returned NULL without an error." else "Explicit tested-gene universe; BH FDR < 0.05."
    )
    if (nrow(sig)) {
      save_enrichment_plot(
        sig, file.path(figures_dir, paste0(analysis_name, "_", direction, "_FDR005")), "ora"
      )
    }
    obj
  }

  for (direction in names(ora_lists)) {
    run_ora("GO_BP", direction, ora_lists[[direction]])
    run_ora("KEGG", direction, ora_lists[[direction]])
  }

  rank_metric <- rank_by_requested
  if (rank_metric == "stat" && (!"stat" %in% colnames(de) || sum(is.finite(de$stat)) < 100L)) {
    rank_metric <- "log2FoldChange"
  }
  rank_value <- safe_numeric(de[[rank_metric]])
  rank_df <- data.frame(
    ENTREZID = de$ENTREZID,
    rank_value = rank_value,
    padj = de$padj,
    stringsAsFactors = FALSE
  )
  rank_df <- rank_df[nonempty_id(rank_df$ENTREZID) & is.finite(rank_df$rank_value), , drop = FALSE]
  rank_df <- rank_df[order(rank_df$ENTREZID, -abs(rank_df$rank_value), rank_df$padj, na.last = TRUE), , drop = FALSE]
  rank_df <- rank_df[!duplicated(rank_df$ENTREZID), , drop = FALSE]
  gene_list <- rank_df$rank_value
  names(gene_list) <- rank_df$ENTREZID
  gene_list <- sort(gene_list, decreasing = TRUE)

  run_gsea <- function(database = c("GO_BP", "KEGG")) {
    database <- match.arg(database)
    analysis_name <- paste0("GSEA_", database)
    full_file <- file.path(tables_dir, paste0(analysis_name, "_all.csv"))
    sig_file <- file.path(tables_dir, paste0(analysis_name, "_FDR005.csv"))
    if (length(gene_list) < 100L) {
      write_result(data.frame(), full_file)
      write_result(data.frame(), sig_file)
      add_status(analysis_name, "ranked", length(gene_list), length(gene_list), 0L, 0L,
                 "skipped", "Fewer than 100 ranked Entrez genes.")
      return(NULL)
    }
    if (database == "KEGG" && skip_kegg) {
      write_result(data.frame(), full_file)
      write_result(data.frame(), sig_file)
      add_status(analysis_name, "ranked", length(gene_list), length(gene_list), 0L, 0L,
                 "skipped", "Skipped by --skip-kegg.")
      return(NULL)
    }
    set.seed(gsea_seed)
    error_message <- NA_character_
    obj <- tryCatch({
      if (database == "GO_BP") {
        clusterProfiler::gseGO(
          geneList = gene_list, OrgDb = org_db, keyType = "ENTREZID",
          ont = "BP", minGSSize = 10, maxGSSize = 500, eps = 1e-10,
          pvalueCutoff = 1, pAdjustMethod = "BH", verbose = FALSE,
          seed = TRUE, by = "fgsea"
        )
      } else {
        clusterProfiler::gseKEGG(
          geneList = gene_list, organism = kegg_organism,
          keyType = "ncbi-geneid", minGSSize = 10, maxGSSize = 500,
          eps = 1e-10, pvalueCutoff = 1, pAdjustMethod = "BH",
          verbose = FALSE, seed = TRUE, by = "fgsea",
          use_internal_data = FALSE
        )
      }
    }, error = function(e) {
      error_message <<- conditionMessage(e)
      NULL
    })
    full <- if (is.null(obj)) data.frame() else as.data.frame(obj)
    sig <- significant_fdr(full)
    write_result(full, full_file)
    write_result(sig, sig_file)
    add_status(
      analysis_name, "ranked", length(gene_list), length(gene_list), nrow(full), nrow(sig),
      if (is.null(obj)) "failed" else if (nrow(sig)) "completed" else "completed_no_terms",
      if (is.null(obj)) error_message else paste0("Ranked by ", rank_metric, "; BH FDR < 0.05.")
    )
    if (nrow(sig)) {
      save_enrichment_plot(sig, file.path(figures_dir, paste0(analysis_name, "_FDR005")), "gsea")
    }
    obj
  }

  run_gsea("GO_BP")
  run_gsea("KEGG")

  module_status_note <- ""
  module_go_all <- data.frame()
  if (!file.exists(module_map_file) || !file.exists(module_selection_file)) {
    module_status_note <- "Module mapping or module selection table is absent."
    add_status("WGCNA_Selected_Module_GO_BP", "selected_modules", 0L, 0L, 0L, 0L,
               "skipped", module_status_note)
  } else {
    module_map <- read.csv(module_map_file, check.names = FALSE)
    module_selection <- read.csv(module_selection_file, check.names = FALSE)
    map_symbol_col <- if ("Id" %in% colnames(module_map)) "Id" else if ("gene_symbol" %in% colnames(module_map)) "gene_symbol" else NA_character_
    if (is.na(map_symbol_col) || !"module" %in% colnames(module_map) ||
        !all(c("module", "module_selection") %in% colnames(module_selection))) {
      module_status_note <- "Module tables do not contain the required symbol/module/selection columns."
      add_status("WGCNA_Selected_Module_GO_BP", "selected_modules", 0L, 0L, 0L, 0L,
                 "failed", module_status_note)
    } else {
      selected_modules <- unique(as.character(
        module_selection$module[module_selection$module_selection != "not_selected" &
                                  module_selection$module != "MEgrey"]
      ))
      selected_modules <- sub("^ME", "", selected_modules)
      module_map$gene_symbol <- as.character(module_map[[map_symbol_col]])
      module_map$module <- sub("^ME", "", as.character(module_map$module))
      module_map$ENTREZID <- de$ENTREZID[match(module_map$gene_symbol, de$SYMBOL)]
      module_map <- module_map[
        module_map$module != "grey" & nonempty_id(module_map$ENTREZID),
        c("gene_symbol", "ENTREZID", "module"), drop = FALSE
      ]
      module_map <- module_map[!duplicated(module_map[, c("ENTREZID", "module")]), , drop = FALSE]
      wgcna_universe <- unique(module_map$ENTREZID)
      for (module_name in selected_modules) {
        genes <- unique(module_map$ENTREZID[module_map$module == module_name])
        if (length(genes) < 3L) next
        module_obj <- tryCatch(
          clusterProfiler::enrichGO(
            gene = genes, universe = wgcna_universe, OrgDb = org_db,
            keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
            pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 10,
            maxGSSize = 500, readable = TRUE
          ),
          error = function(e) {
            module_status_note <<- paste(module_status_note, module_name, conditionMessage(e), sep = "; ")
            NULL
          }
        )
        module_df <- if (is.null(module_obj)) data.frame() else as.data.frame(module_obj)
        if (nrow(module_df)) {
          module_df$module <- module_name
          module_go_all <- rbind(module_go_all, module_df)
        }
      }
      module_go_sig <- significant_fdr(module_go_all)
      write_result(module_go_all, file.path(tables_dir, "WGCNA_Selected_Module_GO_BP_all.csv"))
      write_result(module_go_sig, file.path(tables_dir, "WGCNA_Selected_Module_GO_BP_FDR005.csv"))
      add_status(
        "WGCNA_Selected_Module_GO_BP", "selected_modules",
        sum(module_map$module %in% selected_modules), length(wgcna_universe),
        nrow(module_go_all), nrow(module_go_sig),
        if (nrow(module_go_sig)) "completed" else "completed_no_terms",
        paste0("Selected modules: ", paste(selected_modules, collapse = ";"),
               ". Explicit WGCNA-gene universe.", module_status_note)
      )
      if (nrow(module_go_sig)) {
        save_enrichment_plot(
          module_go_sig,
          file.path(figures_dir, "WGCNA_Selected_Module_GO_BP_FDR005"),
          "ora", "module"
        )
      }
    }
  }
  if (!file.exists(file.path(tables_dir, "WGCNA_Selected_Module_GO_BP_all.csv"))) {
    write_result(module_go_all, file.path(tables_dir, "WGCNA_Selected_Module_GO_BP_all.csv"))
    write_result(data.frame(), file.path(tables_dir, "WGCNA_Selected_Module_GO_BP_FDR005.csv"))
  }

  status_table <- do.call(rbind, status_rows)
  write_result(status_table, file.path(staging_dir, "Enrichment_v2_Status.csv"))
  input_qc <- data.frame(
    dataset_id = dataset_id,
    contrast_id = contrast_id,
    organism = organism_name,
    de_rows = nrow(de),
    tested_entrez_universe = length(tested_universe),
    significant_DEG = sum(is_sig, na.rm = TRUE),
    significant_up = sum(is_sig & de$log2FoldChange > 1, na.rm = TRUE),
    significant_down = sum(is_sig & de$log2FoldChange < -1, na.rm = TRUE),
    ranked_entrez = length(gene_list),
    rank_metric = rank_metric,
    module_map_available = file.exists(module_map_file),
    module_selection_available = file.exists(module_selection_file),
    stringsAsFactors = FALSE
  )
  write_result(input_qc, file.path(staging_dir, "Enrichment_v2_Input_QC.csv"))

  metadata <- data.frame(
    script = "rerun_enrichment_from_results.R",
    script_version = script_version,
    run_id = run_id,
    run_time = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"),
    dataset_id = dataset_id,
    contrast_id = contrast_id,
    organism = organism_name,
    source_DE_file = normalizePath(deg_file, winslash = "/"),
    source_module_map = if (file.exists(module_map_file)) normalizePath(module_map_file, winslash = "/") else NA_character_,
    source_module_selection = if (file.exists(module_selection_file)) normalizePath(module_selection_file, winslash = "/") else NA_character_,
    ora_DE_definition = "padj < 0.05 and abs(log2FoldChange) > 1",
    ora_universe = "All tested genes with a unique mapped ENTREZID",
    gsea_rank_metric = rank_metric,
    gsea_seed = gsea_seed,
    gsea_engine = "fgsea",
    gsea_minGSSize = 10L,
    gsea_maxGSSize = 500L,
    gsea_eps = 1e-10,
    significance_rule = "BH p.adjust < 0.05",
    kegg_skipped = skip_kegg,
    R_version = R.version.string,
    clusterProfiler_version = safe_version("clusterProfiler"),
    fgsea_version = safe_version("fgsea"),
    AnnotationDbi_version = safe_version("AnnotationDbi"),
    OrgDb_package = orgdb_package,
    OrgDb_version = safe_version(orgdb_package),
    GO_db_version = safe_version("GO.db"),
    stringsAsFactors = FALSE
  )
  write_result(metadata, file.path(staging_dir, "Enrichment_v2_Metadata.csv"))
  writeLines(capture.output(utils::sessionInfo()), file.path(staging_dir, "Enrichment_v2_Session_Info.txt"))
  writeLines(
    c(
      paste0("Enrichment v2 for ", dataset_id, " / ", contrast_id),
      "",
      "This directory was regenerated from completed DE and WGCNA result tables.",
      "No differential-expression, WGCNA network, or GENIE3 model was rerun.",
      "",
      "Formal significance: BH-adjusted P value < 0.05.",
      "ORA uses the tested/mapped genes as its explicit background.",
      paste0("GSEA rank metric: ", rank_metric, "; seed: ", gsea_seed, "."),
      "All-term and FDR005 tables are kept separately under tables/."
    ),
    file.path(staging_dir, "README.txt")
  )

  archived_dir <- NA_character_
  if (dir.exists(output_dir)) {
    archived_dir <- file.path(contrast_dir, paste0("Enrichment_v2_archive_", run_id))
    if (dir.exists(archived_dir) || !file.rename(output_dir, archived_dir)) {
      stop("Cannot archive the existing Enrichment_v2 directory: ", output_dir)
    }
  }
  if (!file.rename(staging_dir, output_dir)) {
    if (!is.na(archived_dir) && dir.exists(archived_dir) && !dir.exists(output_dir)) {
      file.rename(archived_dir, output_dir)
    }
    stop("Cannot promote the staging directory to ", output_dir)
  }

  data.frame(
    dataset_id = dataset_id,
    contrast_id = contrast_id,
    status = if (any(status_table$status == "failed")) {
      "completed_with_warnings"
    } else "completed",
    failed_analyses = paste(
      status_table$analysis[status_table$status == "failed"],
      collapse = ";"
    ),
    output_directory = normalizePath(output_dir, winslash = "/"),
    archived_previous_output = archived_dir,
    stringsAsFactors = FALSE
  )
}

run_summaries <- lapply(contrast_dirs, function(contrast_dir) {
  tryCatch(
    run_one_contrast(contrast_dir),
    error = function(e) data.frame(
      dataset_id = dataset_id,
      contrast_id = basename(contrast_dir),
      status = "failed",
      failed_analyses = conditionMessage(e),
      output_directory = NA_character_,
      archived_previous_output = NA_character_,
      stringsAsFactors = FALSE
    )
  )
})
run_summary <- do.call(rbind, run_summaries)
summary_file <- file.path(dataset_root, "Enrichment_v2_Run_Summary.csv")
write_result(run_summary, summary_file)
print(run_summary, row.names = FALSE)
cat("Run summary: ", normalizePath(summary_file, winslash = "/"), "\n", sep = "")

if (any(run_summary$status == "failed")) quit(save = "no", status = 1L)
