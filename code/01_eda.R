# -----------------------------------------------------------------------------------------------------------------------#
# Script: eda.R
# Descripción: RNA-seq exploratory data analysis
# Autor: Andrés Arroyo Barea
# Fecha: 2026-11-30
# -----------------------------------------------------------------------------------------------------------------------#


#-----------------------------------------------------------------------------------------------#
# ------------------------------ 0. DATA IMPORTING ---------------------------------------------#
#-----------------------------------------------------------------------------------------------
# Import setup bundle and extract raw dds
setup_bundle <- readRDS(cfg$paths$setup_bundle)
dds_raw <- setup_bundle$dds

if (!inherits(dds_raw, "DESeqDataSet")) {
  cli::cli_abort("{.field setup_bundle$dds} must be a {.cls DESeqDataSet}.")
}

# Import thresholds used in EDA.
# Overall
fill_col    <- cfg$eda$color_by %||% NULL
order_size  <- isTRUE(cfg$eda$order_by_size)
expected_levels <- cfg$design$factor_cols[[fill_col]]$levels %||% NULL
grp_palette <- get_cfg_palette(cfg, col_name = fill_col, levels = expected_levels)
exclude_samples <- as.character(cfg$design$exclude_samples %||% character(0))

# QC raw
count_thres <- cfg$eda$raw_detection_threshold %||% 10L

# Gene prefiltering
filt_cfg <- cfg$eda$gene_filtering %||% list()
run_filter <- isTRUE(filt_cfg$enabled %||% TRUE)
biotype_col <- filt_cfg$biotype_col %||% "gene_biotype"
min_biotype_genes <- cfg$eda$gene_filtering$min_biotype_genes %||% 50L

# Normalization and post-normalization QC
norm_cfg    <- cfg$eda$normalization %||% list()
pca_cfg     <- cfg$eda$pca %||% list()
clust_cfg   <- cfg$eda$clustering %||% list()
norm_method <- norm_cfg$method %||% "vst"
blind_flag  <- isTRUE(norm_cfg$blind %||% TRUE)
vst_nsub    <- as.integer(norm_cfg$nsub %||% 1000L)
shape_var <- pca_cfg$shape_by %||% NULL
lab_var   <- pca_cfg$label_by %||% NULL
x_pc      <- pca_cfg$x %||% "PC1"
y_pc      <- pca_cfg$y %||% "PC2"
sym_col <- cfg$annotations$symbol_col %||% "gene_symbol"
pc_pairs  <- pca_cfg$pairs %||% list(
  c(pca_cfg$x %||% "PC1", pca_cfg$y %||% "PC2"),
  c("PC1", "PC3")
)
pairs_cfg <- pca_cfg$pairsplot %||% list()
load_cfg <- pca_cfg$loadings %||% list()
ecor_cfg <- pca_cfg$eigencor %||% list()
strip_prefix    <- clust_cfg$strip_prefix %||% ""
dist_method     <- clust_cfg$dist_method %||% "euclidean"
dist_palette    <- clust_cfg$dist_palette %||% "Blues"
heat_colors <- grDevices::colorRampPalette(
  rev(RColorBrewer::brewer.pal(9L, dist_palette))
)(255L)


# Create eda results dirs
# 0. QC raw dir
qc_raw_dir <- here(cfg$paths$results_dir %||% "results", "01_eda", "raw_qc")
dir.create(qc_raw_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Create gene prefiltering raw dir
qc_filt_dir <- here(cfg$paths$results_dir %||% "results", "01_eda", "gene_filtering")
dir.create(qc_filt_dir, recursive = TRUE, showWarnings = FALSE)

# 2. QC norm dir
qc_norm_dir <- here(cfg$paths$results_dir %||% "results", "01_eda", "norm_qc")
dir.create(qc_norm_dir, recursive = TRUE, showWarnings = FALSE)


#-----------------------------------------------------------------------------------------------#
# ------------------------------ 1. QC ON RAW DATA ---------------------------------------------#
#-----------------------------------------------------------------------------------------------

# Extract raw counts
raw_counts <- SummarizedExperiment::assay(dds_raw, "counts")

# 1. Library size
p_lib_size <- plot_library_size(
  dds_raw,
  fill_col = fill_col,
  order_by_size = order_size,
  palette = grp_palette
)

# 2. Library complexity (RNAseqQC). 
# TODO: Añadir colores por grupo.
p_complexity <- RNAseqQC::plot_library_complexity(
  dds_raw
  )

# 3.1 Gene detection barplot (thresholded).
p_det_bar <- barplot_gene_detection(
  dds_raw,
  count_thres = count_thres,
  fill_col = fill_col,
  palette = grp_palette
)

# 3.2 Gene detection curve across thresholds (RNAseqQC) 
# TODO: Añadir colores por grupo
p_det_line <- RNAseqQC::plot_gene_detection(
  dds_raw
  )

# Save plots
ggplot2::ggsave(file.path(qc_raw_dir, "01_library_size.png"), p_lib_size, width = 8, height = 5, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(qc_raw_dir, "02_library_complexity.png"), p_complexity, width = 7, height = 5, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(qc_raw_dir, "03a_gene_detection_barplot.png"), p_det_bar, width = 8, height = 5, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(qc_raw_dir, "03b_gene_detection_curve.png"), p_det_line, width = 7, height = 5, dpi = 300, bg = "white")


# Summary and Export per-sample raw QC table for auditability
raw_qc_tbl <- tibble::tibble(
  sample_id = colnames(raw_counts),
  library_size = colSums(raw_counts),
  detected_gt0 = colSums(raw_counts > 0L),
  detected_ge_thres = colSums(raw_counts >= count_thres)
) 

readr::write_tsv(raw_qc_tbl, file.path(qc_raw_dir, "raw_qc_summary.tsv"))

cli::cli_alert_success("QC on raw data completed.")

# -----------------------------------------------------------------------------#
# ------------------------- 2. GENE PREFILTERING ------------------------------#
# -----------------------------------------------------------------------------#
# 1. Prefiltering step
n_genes_before <- nrow(dds_raw)

if (run_filter) {
  filt_formula_str <- filt_cfg$design_formula %||% cfg$design$formula
  if (is.null(filt_formula_str) || !nzchar(filt_formula_str)) {
    cli::cli_abort("No design formula available for {.fn edgeR::filterByExpr}.")
  }
  
  col_df <- as.data.frame(SummarizedExperiment::colData(dds_raw))
  design_mat <- stats::model.matrix(stats::as.formula(filt_formula_str), data = col_df)
  
  # Filtering parameters
  min_count       <- filt_cfg$min_count %||% 10
  min_total_count <- filt_cfg$min_total_count %||% 15
  min_prop        <- filt_cfg$min_prop %||% 0.7
  
  # Gene prefiltering by filterByExpr
  keep_genes <- edgeR::filterByExpr(
    y = SummarizedExperiment::assay(dds_raw, "counts"),
    design = design_mat,
    min.count = min_count,
    min.total.count = min_total_count,
    min.prop = min_prop
  )
  
  keep_genes <- as.logical(keep_genes)
  keep_genes[is.na(keep_genes)] <- FALSE

  } else {
  cli::cli_inform("Gene prefiltering disabled by configuration; keeping all {n_genes_before} genes.")
  keep_genes <- rep(TRUE, n_genes_before)
}

# Genes retained after filtering
n_genes_after <- sum(keep_genes)
pct_retained <- round(100 * n_genes_after / max(n_genes_before, 1L), 2)

# Genes removed after filtering.
n_genes_removed <- n_genes_before - n_genes_after

# 1. Gene-Prefiltering QC visualizations

# QC gene filtering by gene biotype
row_df <- as.data.frame(SummarizedExperiment::rowData(dds_raw))

if (biotype_col %in% colnames(row_df)) {
  biotype_audit_tbl <- tibble::tibble(
    gene_id = rownames(dds_raw),
    biotype = as.character(row_df[[biotype_col]]),
    kept = keep_genes
  ) %>%
    dplyr::mutate(biotype = dplyr::if_else(is.na(.data$biotype) | !nzchar(.data$biotype), "Unknown", .data$biotype)) %>%
    dplyr::group_by(.data$biotype) %>%
    dplyr::summarise(
      n_initial = dplyr::n(),
      n_retained = sum(.data$kept),
      n_removed = sum(!.data$kept),
      pct_retained = round(100 * .data$n_retained / dplyr::n(), 2),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(.data$n_initial)) 
  
  biotype_audit_total <- biotype_audit_tbl |>
    dplyr::summarise(
      biotype = "Total",
      n_initial = sum(.data$n_initial, na.rm = TRUE),
      n_retained = sum(.data$n_retained, na.rm = TRUE),
      n_removed = sum(.data$n_removed, na.rm = TRUE),
      pct_retained = round(100 * .data$n_retained / dplyr::na_if(.data$n_initial, 0), 2)
    )
  
  biotype_audit_out <- dplyr::bind_rows(biotype_audit_tbl, biotype_audit_total)
  
  readr::write_tsv(
    biotype_audit_out,
    file.path(qc_filt_dir, "filterByExpr_biotype_summary.tsv")
  )
}

# Visualization
plot_df <- biotype_audit_out %>%
  dplyr::mutate(
    biotype_grp = dplyr::if_else(
      .data$n_initial >= min_biotype_genes,
      .data$biotype,
      "Other (low count)"
    )
  ) %>%
  dplyr::group_by(.data$biotype_grp) %>%
  dplyr::summarise(
    n_retained = sum(.data$n_retained),
    n_removed = sum(.data$n_removed),
    n_initial = sum(.data$n_initial),
    .groups = "drop"
  ) %>%
  dplyr::arrange(.data$n_initial) %>%
  dplyr::mutate(biotype_grp = factor(.data$biotype_grp, levels = .data$biotype_grp)) %>%
  tidyr::pivot_longer(
    cols = c("n_retained", "n_removed"),
    names_to = "status",
    values_to = "n_genes"
  ) %>%
  dplyr::mutate(
    status = dplyr::recode(
      .data$status,
      n_retained = "Retained",
      n_removed = "Removed"
    ),
    status = factor(.data$status, levels = c("Retained", "Removed"))
  )

p_filt_biotype <- ggplot2::ggplot(
  plot_df,
  ggplot2::aes(x = .data$biotype_grp, y = .data$n_genes, fill = .data$status)
) +
  ggplot2::geom_col(width = 0.72) +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(
    values = c("Retained" = "#2B8CBEFF", "Removed" = "#D9D9D9")
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::label_number(scale_cut = scales::cut_short_scale()),
    expand = ggplot2::expansion(mult = c(0, 0.05))
  ) +
  ggplot2::labs(
    x = NULL,
    y = "Number of genes",
    fill = "Prefilter status",
    title = "Genes retained vs. removed by biotype (filterByExpr)",
    subtitle = paste0("Categories with < ", min_biotype_genes, " initial genes grouped in 'Other (low count)'")
  ) +
  cowplot::theme_cowplot()

ggplot2::ggsave(file.path(qc_filt_dir, "01_gene_filtering.png"), p_filt_biotype, width = 11, height = 7, dpi = 300, bg = "white")

cli::cli_alert_success("Gene prefiltering completed.")
cli::cli_alert_info(
  "Gene prefiltering: retained {n_genes_after} / {n_genes_before} ({pct_retained}%) genes; removed {n_genes_removed}."
)

# Filter DESeqDataSet to retain filtered genes.
dds_filt <- dds_raw[keep_genes, ]
cli::cli_alert_success("DDS filtered object created")

# -----------------------------------------------------------------------------#
# --------------- 3. NORMALIZATION & POST-NORMALIZATION QC --------------------#
# -----------------------------------------------------------------------------

# 3.1 Estimate size factors in filtered counts
dds_filt <- DESeq2::estimateSizeFactors(dds_filt)
sf_vec   <- DESeq2::sizeFactors(dds_filt)
meta_df  <- as.data.frame(SummarizedExperiment::colData(dds_filt))

if (is.null(rownames(meta_df)) || !any(nzchar(rownames(meta_df)))) {
  rownames(meta_df) <- colnames(dds_filt)
}

# Size factors summary file and export
sf_summary_tbl <- tibble::tibble(
  sample_id     = names(sf_vec),
  size_factor   = as.numeric(sf_vec),
  lib_size_filt = as.numeric(colSums(SummarizedExperiment::assay(dds_filt, "counts")))
) 

readr::write_tsv(
  sf_summary_tbl,
  file.path(qc_norm_dir, "size_factors_summary.tsv")
)

cli::cli_alert_success("Size factors summary completed.")


# 3.2 VST
# Run vst transformation
if (identical(tolower(norm_method), "rlog")) {
  vsd_eda <- DESeq2::rlog(dds_filt, blind = blind_flag)
} else {
  vsd_eda <- DESeq2::vst(
    dds_filt,
    blind = blind_flag,
    nsub = min(vst_nsub, nrow(dds_filt))
  )
}

# Extract vst matrix
mat_vst <- SummarizedExperiment::assay(vsd_eda)

# Extract metadata from vst object
meta_vsd <- as.data.frame(SummarizedExperiment::colData(vsd_eda))

# Format vst data and metadata
if (is.null(rownames(meta_vsd)) || !any(nzchar(rownames(meta_vsd)))) {
  rownames(meta_vsd) <- colnames(mat_vst)
}
meta_vsd <- meta_vsd[colnames(mat_vst), , drop = FALSE]
cli::cli_alert_success("VST transformation completed.")


# 3.0 Plot gene biotypes
p_gene_biotypes <- plot_gene_biotypes(dds)
ggplot2::ggsave(file.path(qc_norm_dir, "00_plot_gene_biotypes.png"), p_gene_biotypes, width = 10, height = 7, dpi = 300, bg = "white")

cli::cli_alert_success("Plot gene biotypes completed.")

# 3.3 PCA 
# Gene variance
gene_vars <- matrixStats::rowVars(mat_vst)
names(gene_vars) <- rownames(mat_vst)

# Top N gene with highest variance - Data, metadata and gene info.
pca_top_n <- min(as.integer(cfg$eda$pca_top %||% 2000L), nrow(mat_vst))
top_pca_genes <- names(sort(gene_vars, decreasing = TRUE))[seq_len(pca_top_n)]
mat_pca_input <- mat_vst[top_pca_genes, , drop = FALSE]
row_annot <- as.data.frame(SummarizedExperiment::rowData(vsd_eda))[top_pca_genes, , drop = FALSE]

# Use gene symbol when exists in PCA.
if (!is.null(sym_col) && sym_col %in% colnames(row_annot)) {
  raw_syms <- as.character(row_annot[[sym_col]])
  missing_sym <- is.na(raw_syms) | !nzchar(trimws(raw_syms))
  raw_syms[missing_sym] <- top_pca_genes[missing_sym]
  rownames(mat_pca_input) <- make.unique(raw_syms, sep = "_")
}

# Colors
default_col_var <- if (ncol(meta_vsd) > 0L) colnames(meta_vsd)[1L] else NULL
col_var   <- pca_cfg$col_by %||% cfg$eda$color_by %||% default_col_var

# Run PCA
pca_analysis <- PCAtools::pca(
  mat = mat_pca_input,
  metadata = meta_vsd,
  removeVar = 0.0,
  center = TRUE,
  scale = FALSE
)

# Visualization settings. Move to other script
col_arg <- if (!is.null(col_var) && col_var %in% colnames(pca_analysis$metadata)) col_var else NULL
shape_arg <- if (!is.null(shape_var) && shape_var %in% colnames(pca_analysis$metadata)) shape_var else NULL
col_key <- if (!is.null(col_arg)) {
  resolve_discrete_palette(cfg, col_arg, unique(as.character(pca_analysis$metadata[[col_arg]])))
} else {
  NULL
}

lab_vec <- if (!is.null(lab_var) && lab_var %in% colnames(pca_analysis$metadata)) {
  as.character(pca_analysis$metadata[[lab_var]])
} else {
  rownames(pca_analysis$metadata)
}

pca_theme <- ggplot2::theme_bw() +
  ggplot2::theme(
    legend.position = "right",
    title = ggplot2::element_text(size = 18),
    legend.text = ggplot2::element_text(size = 15),
    axis.text = ggplot2::element_text(size = 18),
    axis.text.y = ggplot2::element_text(size = 18, colour = "black"),
    axis.text.x = ggplot2::element_text(size = 18, colour = "black", face = "plain"),
    axis.title.x = ggplot2::element_text(size = 18, colour = "black", face = "plain", margin = ggplot2::margin(t = 10)),
    axis.title.y = ggplot2::element_text(size = 18, colour = "black", face = "plain", margin = ggplot2::margin(t = 10)),
    strip.text = ggplot2::element_text(size = 18)
  )


# -- PCA screeplot --
p_scree <- PCAtools::screeplot(
  pca_analysis,
  axisLabSize = 18,
  titleLabSize = 22,
  title = paste0("Screeplot PCA (top ", pca_top_n, " genes)")
) + pca_theme

ggplot2::ggsave(file.path(qc_norm_dir, "01_screeplot.png"), p_scree, width = 11, height = 7, dpi = 300, bg = "white")

# -- PCA Biplots -- 
avail_pcs <- pca_analysis$components

plot_idx <- 2L
for (pair in pc_pairs) {
  pair <- as.character(unlist(pair))
  if (length(pair) == 2L && all(pair %in% avail_pcs)) {
    p_bi <- suppressMessages(PCAtools::biplot(
      pca_analysis,
      x = pair[1L],
      y = pair[2L],
      colby = col_arg,
      shape = shape_arg,
      colkey = col_key,
      colLegendTitle = "",
      lab = lab_vec,
      labSize = 4.5,
      pointSize = 4.5,
      hline = 0,
      vline = 0,
      legendPosition = "right",
      legendLabSize = 14,
      legendIconSize = 5.0,
      encircleFill = FALSE,
      showLoadings = FALSE
    ) + pca_theme)
    
    ggplot2::ggsave(
      filename = file.path(
        qc_norm_dir,
        paste0(
          sprintf("%02d", plot_idx),
          "_biplot_",
          tolower(pair[1L]),
          "_",
          tolower(pair[2L]),
          "_",
          tolower(norm_method),
          ".png"
        )
      ),
      plot = p_bi,
      width = 12,
      height = 7,
      dpi = 300,
      bg = "white"
    )
    plot_idx <- plot_idx + 1L
  }
}

# -- PCA Pairsplot multipanel --
if (isTRUE(pairs_cfg$enabled %||% TRUE) && length(avail_pcs) >= 2L) {
  n_pairs_pcs   <- min(as.integer(pairs_cfg$n_pcs %||% 4L), length(avail_pcs))
  pcs_for_pairs <- PCAtools::getComponents(pca_analysis, seq_len(n_pairs_pcs))
  
  p_pairs <-  suppressWarnings(PCAtools::pairsplot(
    pca_analysis,
    components = pcs_for_pairs,
    colby = col_arg,
    shape = shape_arg,
    colkey = col_key,
    pointSize = 2.2,
    hline = 0,
    vline = 0
  ))
  
  save_grid_plot_png(
    plot_expr = p_pairs,
    filename = file.path(
      qc_norm_dir,
      paste0(sprintf("%02d", plot_idx), "_pairsplot_top", n_pairs_pcs, "pcs_", tolower(norm_method), ".png")
    ),
    width = 12,
    height = 10,
    res = 300
  )
  plot_idx <- plot_idx + 1L
}

# -- PCA: Loadings plot per PC --
if (isTRUE(load_cfg$enabled %||% TRUE)) {
  load_pcs <- intersect(as.character(load_cfg$components %||% c("PC1", "PC2", "PC3")), avail_pcs)
  if (length(load_pcs) > 0L) {
    range_ret <- as.numeric(load_cfg$range_retain %||% 0.01)
    
    p_load <- PCAtools::plotloadings(
      pca_analysis,
      components = load_pcs,
      rangeRetain = range_ret,
      labSize = 4,
      title = paste0("Top gene loadings (", paste(load_pcs, collapse = ", "), ")"),
      subtitle = paste0("rangeRetain = ", range_ret),
      caption = "",
      shape = 24,
      col = c("navy", "white", "firebrick3"),
      legendPosition = "top"
    )
    
    save_grid_plot_png(
      plot_expr = p_load,
      filename = file.path(
        qc_norm_dir,
        paste0(sprintf("%02d", plot_idx), "_loadings_", tolower(norm_method), ".png")
      ),
      width = 11,
      height = 8.5,
      res = 300
    )
    plot_idx <- plot_idx + 1L
  }
}

# -- PCA: Eigencorplot (Association between PC and metadata) --
if (isTRUE(ecor_cfg$enabled %||% TRUE) && ncol(meta_vsd) > 0L && length(avail_pcs) >= 2L) {
  n_ecor_pcs <- min(as.integer(ecor_cfg$n_pcs %||% 10L), length(avail_pcs))
  pcs_ecor   <- PCAtools::getComponents(pca_analysis, seq_len(n_ecor_pcs))
  
  # Informative variables by default (excluding sample id)
  auto_metavars <- names(meta_vsd)[vapply(meta_vsd, function(x) {
    n_u <- length(unique(stats::na.omit(x)))
    n_u >= 2L && n_u < nrow(meta_vsd)
  }, logical(1L))]
  
  # Requested variables in template config.
  requested_vars <- ecor_cfg$vars %||% auto_metavars
  requested_vars <- as.character(unlist(requested_vars))
  
  # Retain only requested variables with more than 2 levels
  meta_vars <- intersect(requested_vars, colnames(meta_vsd))
  meta_vars <- meta_vars[vapply(meta_vars, function(col) {
    length(unique(stats::na.omit(meta_vsd[[col]]))) >= 2L
  }, logical(1L))]
  
  if (length(meta_vars) > 0L) {
    p_ecor <- suppressWarnings(PCAtools::eigencorplot(
      pca_analysis,
      components = pcs_ecor,
      metavars = meta_vars,
      col = grDevices::colorRampPalette(c("navy", "white", "firebrick3"))(30),
      cexCorval = 0.85,
      fontCorval = 2,
      posLab = "all",
      rotLabX = 45,
      scale = TRUE,
      main = "PC - Metadata Associations",
      plotRsquared = FALSE
    ))
    
    save_grid_plot_png(
      plot_expr = p_ecor,
      filename = file.path(
        qc_norm_dir,
        paste0(sprintf("%02d", plot_idx), "_eigencorplot_", tolower(norm_method), ".png")
      ),
      width = 11,
      height = 7.5,
      res = 300
    )
    plot_idx <- plot_idx + 1L
  }
}

cli::cli_alert_success("PCA analysis and visualizations completed.")


# 3.4 Sample-Sample distances: Clustering
n_top_clust     <- min(as.integer(clust_cfg$top_n %||% pca_top_n), nrow(mat_vst))
top_clust_genes <- names(sort(gene_vars, decreasing = TRUE))[seq_len(n_top_clust)]
keep_samples    <- setdiff(colnames(mat_vst), exclude_samples)

if (length(keep_samples) < 2L) {
  stop("At least 2 samples are required for clustering analysis.", call. = FALSE)
}

# Extract top N genes and samples included in the analysis.
mat_clust  <- mat_vst[top_clust_genes, keep_samples, drop = FALSE]
meta_clust <- meta_vsd[keep_samples, , drop = FALSE]

# Clustering calculation.
sample_dist     <- stats::dist(t(mat_clust), method = dist_method)
sample_dist_mat <- as.matrix(sample_dist)

# Variables to annotate the columns in the heatmap
annot_cols <- clust_cfg$annotation_cols %||% colnames(meta_clust)
annot_cols <- intersect(as.character(annot_cols), colnames(meta_clust))

# Manage annotation colors
ann_col_df      <- NULL
ann_colors_list <- NA

if (length(annot_cols) > 0L) {
  ann_col_df <- meta_clust[, annot_cols, drop = FALSE]
  colors_tmp <- list()
  
  for (col_nm in annot_cols) {
    vals <- ann_col_df[[col_nm]]
    if (!is.factor(vals)) {
      vals <- factor(vals)
      ann_col_df[[col_nm]] <- vals
    }
    colors_tmp[[col_nm]] <- resolve_discrete_palette(cfg, col_nm, levels(vals))
  }
  
  if (length(colors_tmp) > 0L) {
    ann_colors_list <- colors_tmp
  }
}

# Labels for samples
display_ids <- clean_sample_ids(rownames(sample_dist_mat), strip_prefix)
rownames(sample_dist_mat) <- display_ids
colnames(sample_dist_mat) <- display_ids

if (!is.null(ann_col_df)) {
  stopifnot(identical(rownames(sample_dist_mat), rownames(ann_col_df)))
  rownames(ann_col_df) <- display_ids
}

# Heatmap visualization and exporting.
save_pheatmap_png(
  mat = sample_dist_mat,
  filename = file.path(
    qc_norm_dir,
    paste0(
      sprintf("%02d", plot_idx),
      "_sample_distance_heatmap_top",
      n_top_clust,
      "_",
      tolower(norm_method),
      ".png"
    )
  ),
  width = 10.5,
  height = 8.5,
  res = 300,
  clustering_distance_rows = sample_dist,
  clustering_distance_cols = sample_dist,
  annotation_col = if (!is.null(ann_col_df) && ncol(ann_col_df) > 0L) ann_col_df else NA,
  annotation_colors = ann_colors_list,
  color = heat_colors,
  fontsize = 14,
  main = paste0("Sample-to-sample distances (top ", n_top_clust, " genes, ", toupper(norm_method), ")")
)

cli::cli_alert_success("Clustering analysis and visualizations completed.")


# 3.5 Normalization assessment.
norm_counts_mat <- DESeq2::counts(dds_filt, normalized = TRUE)
raw_filt_mat    <- SummarizedExperiment::assay(dds_filt, "counts")

# Data preprocessing (raw and normalized with log2 + 1)
long_counts_df <- dplyr::bind_rows(
  as.data.frame(raw_filt_mat) |>
    tibble::rownames_to_column("gene_id") |>
    tidyr::pivot_longer(
      cols = -dplyr::all_of("gene_id"),
      names_to = "sample_id",
      values_to = "count"
    ) |>
    dplyr::mutate(
      stage = "Raw (filtered)",
      log2_val = log2(.data$count + 1)
    ),
  as.data.frame(norm_counts_mat) |>
    tibble::rownames_to_column("gene_id") |>
    tidyr::pivot_longer(
      cols = -dplyr::all_of("gene_id"),
      names_to = "sample_id",
      values_to = "count"
    ) |>
    dplyr::mutate(
      stage = "DESeq2 normalized",
      log2_val = log2(.data$count + 1)
    )
) |>
  dplyr::mutate(
    stage = factor(.data$stage, levels = c("Raw (filtered)", "DESeq2 normalized"))
  )

# Colors
if (!is.null(fill_col) && fill_col %in% colnames(meta_df)) {
  annot_lookup <- tibble::tibble(
    sample_id = rownames(meta_df),
    grp = as.character(meta_df[[fill_col]])
  )
  long_counts_df <- dplyr::left_join(long_counts_df, annot_lookup, by = "sample_id")
}

# Normalization boxplot
p_norm_box <- ggplot2::ggplot(
  long_counts_df,
  ggplot2::aes(
    x = .data$sample_id,
    y = .data$log2_val,
    fill = if ("grp" %in% names(long_counts_df)) .data$grp else .data$stage
  )
) +
  ggplot2::geom_boxplot(outlier.size = 0.4, outlier.alpha = 0.25, linewidth = 0.35) +
  ggplot2::facet_wrap(~ .data$stage, ncol = 1, scales = "free_y") +
  ggplot2::labs(
    x = NULL,
    y = expression(log[2](count + 1)),
    fill = if ("grp" %in% names(long_counts_df)) fill_col else "Stage",
    title = "Count distribution before and after normalization"
  ) +
  cowplot::theme_cowplot() +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    strip.background = ggplot2::element_rect(fill = "grey95", colour = NA)
  )

# Color scale
if ("grp" %in% names(long_counts_df) && !is.null(grp_palette)) {
  p_norm_box <- p_norm_box + ggplot2::scale_fill_manual(values = grp_palette)
}

ggplot2::ggsave(
  filename = file.path(qc_norm_dir, "08_normalization_boxplot_raw_vs_norm.png"),
  plot = p_norm_box,
  width = max(8, 0.35 * ncol(dds_filt) + 3),
  height = 10,
  dpi = 300,
  bg = "white"
)

cli::cli_alert_success("Normalization assesment completed.")


# -----------------------------------------------------------------------------#
# --------------- 4. BUNDLE INTERMEDIATE EXPORTING ----------------------------#
# -----------------------------------------------------------------------------#
# EDA bundle
eda_bundle <- list(
  dds_filt     = dds_filt,
  vsd_eda      = vsd_eda,
  norm_counts  = DESeq2::counts(dds_filt, normalized = TRUE),
  pca_analysis = pca_analysis,
  meta = list(
    n_genes_raw           = nrow(dds_raw),
    n_genes_filt          = nrow(dds_filt),
    norm_method           = norm_method,
    blind                 = blind_flag,
    pca_top               = pca_top_n,
    clust_top             = n_top_clust,
    excluded_dist_samples = exclude_samples,
    created_at            = Sys.time()
  )
)

saveRDS(
  eda_bundle,
  file = cfg$paths$eda_bundle,
  compress = "xz"
)

cli::cli_alert_success(
  "EDA bundle validated ({ncol(dds_filt)} samples x {nrow(dds_filt)} genes). Saved {.path {cfg$paths$eda_bundle}}."
)
cli::cli_alert_success(
  "EDA finished."
)


