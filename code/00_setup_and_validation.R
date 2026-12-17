# -----------------------------------------------------------------------------------------------------------------------#
# Script: 00_setup_and_validation.R
# Descripción: RNA-seq downstream analysis template - Setup and Validation
# Autor: Andrés Arroyo Barea
# Fecha: 2026-11-23
# -----------------------------------------------------------------------------------------------------------------------#

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(RNAseqQC)
  library(dplyr)
  library(tidyverse)
  library(openxlsx)
  library(reshape2)
  library(variancePartition)
  library(PCAtools)
  library(glmpca)
  library(magrittr)
  library(RColorBrewer)
  library(pheatmap)
  library(patchwork)
  library(PoiClaClu)
  library(ggbeeswarm)
  library(EnhancedVolcano)
  library(ggpubr)
  library(clusterProfiler)
  library(msigdbr)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ReactomePA)
  library(purrr)
  library(here)
  library(pkgload)
  library(roxygen2)
  library(tidyr)
  library(cli)
})


# Load rna-seq-utils until a package was created
utils_path <- normalizePath("../rna_seq_utils", mustWork = FALSE)

# 1. Cargar sin ocultar mensajes ni errores
pkgload::load_all(path = utils_path, quiet = FALSE)

# 2. Comprobar qué nombre de paquete cargó y qué objetos expone
pkg_name <- read.dcf(file.path(utils_path, "DESCRIPTION"), fields = "Package")[1, 1]
ls(paste0("package:", pkg_name))

# 3. Import excel styles
excel_styles <- make_excel_styles(font_family = "Calibri")

# -----------------------------------------------------------------------------#
# --------------- 1. Locate and load project YAML configuration ---------------#
# -----------------------------------------------------------------------------
config_path <- Sys.getenv(
  "RNASEQ_CONFIG_FILE",
  unset = "config/project_config.yml"
)

if (!file.exists(config_path)) {
  fallback_path <- "config/project_config.yml"
  if (file.exists(fallback_path)) {
    cli::cli_warn(
      "Config file {.path {config_path}} not found; falling back to {.path {fallback_path}}."
    )
    config_path <- fallback_path
  } else {
    cli::cli_abort("No configuration YAML found at {.path {config_path}}.")
  }
}

cli::cli_inform("Loading configuration from {.path {config_path}}...")
cfg <- yaml::read_yaml(config_path)
cli::cli_alert_success("Configuration YAML loaded.")

# TODO: Validate all sections.
required_sections <- c("project", "paths", "design", "contrasts", "gene_filtering", "eda", "de", "gsea", "plots")
missing_sections <- setdiff(required_sections, names(cfg))
if (length(missing_sections) > 0) {
  cli::cli_abort(
    "Configuration is missing required section(s): {.val {missing_sections}}."
  )
} else {
  cli::cli_alert_success("Configuration YAML contained all required sections.")
}



# -----------------------------------------------------------------------------#
# --------------------- 2. Validate input file paths --------------------------#
# -----------------------------------------------------------------------------
input_keys <- c("counts_file", "metadata_file", "gene_annotation_file")
for (k in input_keys) {
  fpath <- cfg$paths[[k]]
  if (is.null(fpath) || !nzchar(fpath) || !file.exists(fpath)) {
    cli::cli_abort(
      "Missing or invalid path for {.field paths.{k}}: {.path {fpath %||% '<empty>'}}."
    )
  }
}
# -----------------------------------------------------------------------------#
# ------------- 3. Load metadata, counts, gene annotation ---------------------#
# -----------------------------------------------------------------------------
cli::cli_inform("Reading sample metadata, count matrix, and gene annotation...")

meta_df <- utils::read.delim(
  cfg$paths$metadata_file,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

counts_raw <- utils::read.delim(
  cfg$paths$counts_file,
  sep = "\t",
  stringsAsFactors = FALSE,
  comment.char = "#",
  check.names = FALSE
)

gene_info <- utils::read.delim(
  cfg$paths$gene_annotation_file,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cli::cli_alert_success("Metadata, count matrix, and gene annotation loaded.")

# -------------------------------------------------------------------------------------------------------#
# ------------- 4. Standardize metadata, count matrix column names, and annotations ---------------------#
# -------------------------------------------------------------------------------------------------------
sample_id_col <- cfg$inputs$sample_id_col %||% "sample_id"
gene_id_col   <- cfg$inputs$count_gene_id_col %||% "Geneid"
bam_suffix    <- cfg$inputs$bam_suffix_pattern %||% "_Aligned.sortedByCoord.out.bam$"
annot_id_col  <- cfg$inputs$annotation_id_col %||% "ENSEMBL_ID"

if (!sample_id_col %in% colnames(meta_df)) {
  cli::cli_abort("Sample ID column {.val {sample_id_col}} not found in metadata.")
}
if (!gene_id_col %in% colnames(counts_raw)) {
  cli::cli_abort("Gene ID column {.val {gene_id_col}} not found in count matrix.")
}

sample_ids <- as.character(meta_df[[sample_id_col]])
if (anyDuplicated(sample_ids) > 0) {
  cli::cli_abort("Duplicate sample IDs found in metadata column {.val {sample_id_col}}.")
}

# Clean featureCounts / STAR BAM paths and normalize hyphens to underscores
clean_cols <- gsub(bam_suffix, "", basename(colnames(counts_raw)))
clean_cols <- gsub("-", "_", clean_cols, fixed = TRUE)
colnames(counts_raw) <- clean_cols

# Keep only target gene ID column and metadata samples in exact order
missing_in_counts <- setdiff(sample_ids, colnames(counts_raw))
if (length(missing_in_counts) > 0) {
  cli::cli_abort(
    "Sample(s) in metadata missing from count matrix after cleaning names: {.val {missing_in_counts}}."
  )
}

# Prepare counts data
count_mat <- counts_raw %>%
  dplyr::select(dplyr::all_of(c(gene_id_col, sample_ids))) %>%
  tibble::column_to_rownames(var = gene_id_col) %>%
  as.matrix()

storage.mode(count_mat) <- "integer"

# Prepare metadata
meta_df <- meta_df %>% tibble::column_to_rownames(var = sample_id_col)

factor_specs <- cfg$design$factor_cols %||% list()

for (col_name in names(factor_specs)) {
  if (!col_name %in% colnames(meta_df)) {
    cli::cli_abort("Factor column {.val {col_name}} not found in sample metadata.")
  }
  
  spec <- factor_specs[[col_name]] %||% list()
  raw_vals <- as.character(meta_df[[col_name]])
  present_vals <- unique(raw_vals[!is.na(raw_vals)])
  
  if (!is.null(spec$levels) && length(spec$levels) > 0) {
    declared_lvls <- as.character(spec$levels)
    missing_lvls <- setdiff(present_vals, declared_lvls)
    if (length(missing_lvls) > 0) {
      cli::cli_abort(
        "Metadata column {.val {col_name}} has value(s) missing from declared levels: {.val {missing_lvls}}."
      )
    }
    f <- factor(raw_vals, levels = declared_lvls)
  } else {
    f <- factor(raw_vals)
  }
  
  ref_lvl <- spec$ref
  if (identical(col_name, cfg$design$condition_col) && (is.null(ref_lvl) || !nzchar(ref_lvl))) {
    ref_lvl <- cfg$design$reference_level
  }
  
  if (!is.null(ref_lvl) && nzchar(ref_lvl)) {
    if (!ref_lvl %in% levels(f)) {
      cli::cli_abort(
        "Reference level {.val {ref_lvl}} is not a valid level of {.val {col_name}}."
      )
    }
    f <- stats::relevel(f, ref = ref_lvl)
  }
  
  meta_df[[col_name]] <- f
}


# Prepare gene annotation data.
if (annot_id_col %in% colnames(gene_info)) {
  if (anyDuplicated(gene_info[[annot_id_col]]) == 0) {
    gene_info <- gene_info %>%
      tibble::column_to_rownames(var = annot_id_col)
  } else {
    cli::cli_warn(
      "Column {.val {annot_id_col}} in gene annotation has duplicates; keeping as standard column."
    )
  }
}

cli::cli_alert_success("Data cleaning and standardization completed.")

# -----------------------------------------------------------------------------#
# ---------- 5. Apply explicit sample exclusions if declared in YAML ----------#
# -----------------------------------------------------------------------------
excluded <- cfg$design$excluded_samples %||% character(0)
if (length(excluded) > 0) {
  cli::cli_alert_info("Excluding {length(excluded)} sample(s) declared in config: {.val {excluded}}")
  meta_df <- meta_df[!rownames(meta_df) %in% excluded, , drop = FALSE]
  count_mat <- count_mat[, !colnames(count_mat) %in% excluded, drop = FALSE]
} else {
  cli::cli_alert_info("No samples excluded.")
}

if (nrow(meta_df) < 2 || ncol(count_mat) < 2) {
  cli::cli_abort("Too few samples remaining after exclusions ({nrow(meta_df)}).")
}


# -----------------------------------------------------------------------------#
# ---------- 6. Optional deduplication of gene symbols by median counts --------#
# -----------------------------------------------------------------------------#
dedup_cfg <-  cfg$gene_filtering$deduplicate_symbols %||% TRUE
symbol_col <- cfg$gene_filtering$symbol_col %||% "SYMBOL"

if (!isTRUE(dedup_cfg)) {
  cli::cli_alert_info("Skipping gene symbol deduplication (disabled in configuration).")
} else if (!symbol_col %in% colnames(gene_info)) {
  cli::cli_alert_warning(
    "Symbol column {.val {symbol_col}} not found in {.field gene_info}; skipping symbol deduplication."
  )
} else {
  # Align gene_info to count_mat rows before evaluating duplicates
  common_genes <- intersect(rownames(count_mat), rownames(gene_info))
  if (length(common_genes) == 0L) {
    cli::cli_abort("No overlapping gene IDs between count matrix and gene annotation.")
  }
  
  count_mat <- count_mat[common_genes, , drop = FALSE]
  gene_info <- gene_info[common_genes, , drop = FALSE]
  
  gene_ids <- rownames(count_mat)
  symbols   <- as.character(gene_info[[symbol_col]])
  has_sym   <- !is.na(symbols) & nzchar(trimws(symbols))
  
  # Compute per-gene median counts across retained samples
  gene_medians <- matrixStats::rowMedians(
    as.matrix(count_mat),
    na.rm = TRUE
  )
  
  # Identify symbols mapped by more than one gene ID
  dup_symbols <- names(which(table(symbols[has_sym]) > 1L))
  
  if (length(dup_symbols) == 0L) {
    cli::cli_alert_info("No duplicate gene symbols found in {.field {symbol_col}}.")
  } else {
    annot_tbl <- tibble::tibble(
      gene_id  = gene_ids,
      symbol   = symbols,
      med_expr = gene_medians
    )
    
    # Pick one representative per duplicated symbol: highest median, then lowest gene_id
    selected_dup_ids <- annot_tbl %>%
      dplyr::filter(!is.na(.data$symbol), .data$symbol %in% dup_symbols) %>%
      dplyr::arrange(dplyr::desc(.data$med_expr), .data$gene_id) %>%
      dplyr::group_by(.data$symbol) %>%
      dplyr::slice_head(n = 1L) %>%
      dplyr::ungroup() %>%
      dplyr::pull(.data$gene_id)
    
    all_dup_ids <- annot_tbl %>%
      dplyr::filter(!is.na(.data$symbol), .data$symbol %in% dup_symbols) %>%
      dplyr::pull(.data$gene_id)
    
    remove_ids <- setdiff(all_dup_ids, selected_dup_ids)
    keep_ids   <- setdiff(gene_ids, remove_ids)
    
    # Preserve original row order of count_mat
    keep_ids <- gene_ids[gene_ids %in% keep_ids]
    
    count_mat <- count_mat[keep_ids, , drop = FALSE]
    gene_info <- gene_info[keep_ids, , drop = FALSE]
    
    cli::cli_alert_info(
      "Deduplicated {length(dup_symbols)} symbol(s): removed {length(remove_ids)} lower-median gene ID(s), retained {nrow(count_mat)} genes."
    )
  }
}

# -----------------------------------------------------------------------------#
# ----- 7. Validate sample alignment, count integrity, and design factors -----#
# -----------------------------------------------------------------------------
common_samples <- intersect(rownames(meta_df), colnames(count_mat))
if (length(common_samples) != nrow(meta_df) || length(common_samples) != ncol(count_mat)) {
  cli::cli_abort(
    "Sample mismatch between metadata ({nrow(meta_df)}) and count matrix ({ncol(count_mat)})."
  )
} else {
  cli::cli_alert_success("Samples matched between metadata and count matrix")
}

# Align count matrix columns to metadata row order
count_mat <- count_mat[, rownames(meta_df), drop = FALSE]

if (anyNA(count_mat) || any(count_mat < 0L)) {
  cli::cli_abort("Count matrix contains NA or negative values.")
} else {
  cli::cli_alert_success("Count matrix do not contain NA or negative values")
}

cond_col <- cfg$design$condition_col
if (is.null(cond_col) || !cond_col %in% colnames(meta_df)) {
  cli::cli_abort("Design condition column {.val {cond_col}} not found in metadata.")
} else {
  cli::cli_alert_success("Condition variable found in metadata.")
}

meta_df[[cond_col]] <- factor(meta_df[[cond_col]])

ref_level <- cfg$design$reference_level
if (!is.null(ref_level) && nzchar(ref_level)) {
  cli::cli_alert_success("Reference level found in {.field {cond_col}}: {.val {ref_level}}")
  if (!ref_level %in% levels(meta_df[[cond_col]])) {
    cli::cli_abort(
      "Reference level {.val {ref_level}} not found in {.field {cond_col}} ({.val {levels(meta_df[[cond_col]])}})."
    )
  }
  meta_df[[cond_col]] <- stats::relevel(meta_df[[cond_col]], ref = ref_level)
}

# Validate contrasts against metadata columns and factor levels
for (nm in names(cfg$contrasts)) {
  ctr <- cfg$contrasts[[nm]]
  if (length(ctr) != 3) {
    cli::cli_abort("Contrast {.val {nm}} must have 3 elements: c(column, numerator, denominator).")
  }
  col_name <- ctr[[1]]
  num_lvl  <- ctr[[2]]
  den_lvl  <- ctr[[3]]
  
  if (!col_name %in% colnames(meta_df)) {
    cli::cli_abort("Contrast {.val {nm}} references missing metadata column {.val {col_name}}.")
  }
  valid_lvls <- unique(as.character(meta_df[[col_name]]))
  missing_lvls <- setdiff(c(num_lvl, den_lvl), valid_lvls)
  if (length(missing_lvls) > 0) {
    cli::cli_abort(
      "Contrast {.val {nm}} references level(s) not present in {.field {col_name}}: {.val {missing_lvls}}."
    )
  }
  cli::cli_alert_info("Next contrast will be performed for {.val {ctr[1]}}: {.val {num_lvl}} vs {.val {den_lvl}}")
}



# -----------------------------------------------------------------------------#
# ----------- 8. Build initial DESeqDataSet and persist setup bundle ----------#
# -----------------------------------------------------------------------------
design_formula <- stats::as.formula(cfg$design$formula %||% paste("~", cond_col))

if (!all(colnames(count_mat) == rownames(meta_df))) {
  cli::cli_abort(
    "Sample order mismatch between metadata and count matrix."
  )
} else {
  cli::cli_alert_success("Samples order matched between metadata and count matrix")
}

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = meta_df,
  rowData = gene_info,
  design = design_formula
)

cli::cli_alert_success("DDS object created")
inter_dir <- cfg$paths$intermediate_dir %||% "results/intermediate"
dir.create(inter_dir, recursive = TRUE, showWarnings = FALSE)

setup_bundle <- list(
  cfg = cfg,
  dds = dds,
  n_samples = ncol(dds),
  n_genes = nrow(dds),
  excluded_samples = excluded,
  created_at = Sys.time()
)
cli::cli_alert_success("Setup bundle generation completed.")

bundle_path <- file.path(inter_dir, "00_setup_bundle.rds")
saveRDS(
  setup_bundle, 
  file = bundle_path,
  compress = "xz")


cli::cli_alert_success(
  "Setup validated ({ncol(dds)} samples x {nrow(dds)} genes). Saved {.path {bundle_path}}."
)

