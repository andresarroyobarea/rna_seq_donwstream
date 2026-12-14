# -----------------------------------------------------------------------------------------------------------------------#
# Script: eda.R
# Descripción: RNA-seq exploratory data analysis
# Autor: Andrés Arroyo Barea
# Fecha: 2026-11-30
# -----------------------------------------------------------------------------------------------------------------------#

#-----------------------------------------------------------------------------------------------#
# ------------------------------ 0. DATA IMPORTING ---------------------------------------------#
#-----------------------------------------------------------------------------------------------
setup_bundle <- readRDS(cfg$paths$setup_bundle)
dds_raw <- setup_bundle$dds

if (!inherits(dds_raw, "DESeqDataSet")) {
  cli::cli_abort("{.field setup_bundle$dds} must be a {.cls DESeqDataSet}.")
}

qc_raw_dir <- file.path(cfg$paths$results_dir %||% "results", "01_eda", "raw_qc")
dir.create(qc_raw_dir, recursive = TRUE, showWarnings = FALSE)

count_thres <- cfg$eda$raw_detection_threshold %||% 10L
fill_col    <- cfg$eda$color_by %||% "cell_status"
order_size  <- isTRUE(cfg$eda$order_by_size)

expected_levels <- cfg$design$factor_cols[[fill_col]]$levels %||% NULL
grp_palette <- get_cfg_palette(cfg, col_name = fill_col, levels = expected_levels)

raw_counts <- SummarizedExperiment::assay(dds_raw, "counts")

#-----------------------------------------------------------------------------------------------#
# ------------------------------ 1. QC ON RAW DATA ---------------------------------------------#
#-----------------------------------------------------------------------------------------------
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


# Export per-sample raw QC table for auditability
meta_raw <- as.data.frame(SummarizedExperiment::colData(dds_raw))
raw_qc_tbl <- tibble::tibble(
  sample_id = colnames(raw_counts),
  library_size = colSums(raw_counts),
  detected_gt0 = colSums(raw_counts > 0L),
  detected_ge_thres = colSums(raw_counts >= count_thres)
) %>%
  dplyr::bind_cols(tibble::as_tibble(meta_raw)) %>%
  dplyr::select(sample_id:detected_ge_thres)

readr::write_tsv(raw_qc_tbl, file.path(qc_raw_dir, "raw_qc_summary.tsv"))

cli::cli_alert_success("QC on raw data completed.")

# -----------------------------------------------------------------------------#
# ------------------------- 2. GENE PREFILTERING ------------------------------#
# -----------------------------------------------------------------------------#

# TODO: Crear funciones auxiliares para plots y summaries.

filt_cfg <- cfg$eda$gene_filtering %||% list()
run_filter <- isTRUE(filt_cfg$enabled %||% TRUE)

qc_filt_dir <- file.path(cfg$paths$results_dir %||% "results", "01_eda", "gene_filtering")
dir.create(qc_filt_dir, recursive = TRUE, showWarnings = FALSE)

n_genes_before <- nrow(dds_raw)

if (run_filter) {
  filt_formula_str <- filt_cfg$design_formula %||% cfg$design$formula
  if (is.null(filt_formula_str) || !nzchar(filt_formula_str)) {
    cli::cli_abort("No design formula available for {.fn edgeR::filterByExpr}.")
  }
  
  col_df <- as.data.frame(SummarizedExperiment::colData(dds_raw))
  design_mat <- stats::model.matrix(stats::as.formula(filt_formula_str), data = col_df)
  
  min_count       <- filt_cfg$min_count %||% 10
  min_total_count <- filt_cfg$min_total_count %||% 15
  min_prop        <- filt_cfg$min_prop %||% 0.7
  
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
n_genes_after <- sum(keep_genes)
n_genes_removed <- n_genes_before - n_genes_after
pct_retained <- round(100 * n_genes_after / max(n_genes_before, 1L), 2)

cli::cli_alert_success("Gene prefiltering completed.")
cli::cli_alert_info(
  "Gene prefiltering: retained {n_genes_after} / {n_genes_before} ({pct_retained}%) genes; removed {n_genes_removed}."
)

# QC gene filtering by gene biotype
biotype_col <- filt_cfg$biotype_col %||% "gene_biotype"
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
  
  readr::write_tsv(
    biotype_audit_tbl,
    file.path(qc_filt_dir, "filterByExpr_biotype_summary.tsv")
  )
}

min_biotype_genes <- cfg$eda$gene_filtering$min_biotype_genes %||% 50L

plot_df <- biotype_audit_tbl %>%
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

# Filter DESeqDataSet to retain filtered genes.
dds_filt <- dds_raw[keep_genes, ]

estimateSizeFactors(dds_filt)






# TODO: AQUI? # Vst normalization for each subset.
vst_global <- vst(dds_global, blind = F)

# QC NORMALIZED DATA

# 1. Gene biotypes(Modified version of RNAseqQC function)
plot_gene_biotypes(setup_bundle$dds)


# TODO: 2. Boxplot on raw data and normalized data.

# ---- Normalization assesment - Raw counts vst normalized ---
raw_counts_melt <- counts(dds_global, normalized = F) %>% 
  data.frame() %>% melt() %>%
  rename(sample = variable, expression = value) %>% 
  mutate(expression = log2(expression+1))

norm_counts_melt <- counts(dds_global, normalized = TRUE) %>% 
  data.frame() %>% melt() %>%
  rename(sample = variable, expression = value) %>% 
  mutate(expression = log2(expression+1))

ggplot(raw_counts_melt, aes(x = sample, y = expression)) +
  geom_boxplot(outlier.colour = "red", outlier.shape = 1) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("Non-normalized read counts distribution") +
  ylab("Raw gene expression (log2)") +
  xlab("") +
  theme(
    legend.position = "none",
    title = element_text(size = 18),
    axis.text = element_text(size = 9 ),
    axis.text.y = element_text(size = 15, colour = "black"),
    axis.text.x = element_text(size = 15, colour = "black", face = "plain"),
    axis.title.x = element_text(size = 17, colour = "black", face = "plain", margin = margin(t = 10)),
    axis.title.y = element_text(size = 17, colour = "black", face = "plain", margin = margin(t = 10)),
    strip.text = element_text(size = 15)
  ) 

ggplot(norm_counts_melt, aes(x = sample, y = expression)) +
  geom_boxplot(outlier.colour = "red", outlier.shape = 1) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("Normalized read counts distribution") +
  ylab("Normalized gene expression (log2)") +
  xlab("") +
  theme(
    legend.position = "none",
    title = element_text(size = 18),
    axis.text = element_text(size = 9 ),
    axis.text.y = element_text(size = 15, colour = "black"),
    axis.text.x = element_text(size = 15, colour = "black", face = "plain"),
    axis.title.x = element_text(size = 17, colour = "black", face = "plain", margin = margin(t = 10)),
    axis.title.y = element_text(size = 17, colour = "black", face = "plain", margin = margin(t = 10)),
    strip.text = element_text(size = 15)
  ) 








# TODO: 3. PCA
# Select the top 2000 variables genes for PCA.
vars <- apply(assay(vst_global), 1, var)
top_genes <- names(sort(vars, decreasing = TRUE))[1:1000]

# PCA tools
pca_analysis <- pca(assay(vst_global) %>% as.data.frame() %>% filter(rownames(.) %in% top_genes),
                    metadata = metadata, removeVar = 0.0, center = T, scale = F)


# Screeplot - As expected, large cell lines differences.
screeplot(pca_analysis, axisLabSize = 18, titleLabSize = 22, title = "Screeplot PCA")

# Full data was used here
pca_global <- biplot(pca_analysis,
                     x = "PC1", y = "PC3",
                     colby = 'genotype',
                     shape = "harvest_batch",
                     colkey = c(
                       "WT" = "#4C72B0",
                       "TP53_KO" = "#DD8452",
                       "MGA_KO" = "green4",
                       "Double_KO" = "gold3"
                     ),
                     colLegendTitle = '',
                     #lab = NULL,
                     lab = pca_analysis$metadata$clone,
                     labSize = 5,
                     pointSize = 5,
                     hline = 0, vline = 0, 
                     legendPosition = 'right', 
                     legendLabSize = 14, 
                     legendIconSize = 5.0,
                     #title = "PCA all samples - Filtered genes",
                     #encircle = T,
                     encircleFill = F,
                     showLoadings = F,
                     encircleLineSize = 4, 
                     encircleAlpha = 1/5,
                     encircleLineCol = "black",
                     sizeLoadingsNames = 2)


pca_global + theme_bw() +
  theme(
    legend.position = "right",
    title = element_text(size = 18),
    legend.text = element_text(size = 15),
    axis.text = element_text(size = 18 ),
    axis.text.y = element_text(size = 18, colour = "black"),
    axis.text.x = element_text(size = 18, colour = "black", face = "plain"),
    axis.title.x = element_text(size = 18, colour = "black", face = "plain", margin = margin(t = 10)),
    axis.title.y = element_text(size = 18, colour = "black", face = "plain", margin = margin(t = 10)),
    strip.text = element_text(size = 18)
  )

# TODO: Es necesario añadir GLM-PCA o VariancePartition?



# TODO: 4. Clustering analysis

# Col dataframe
ann_col_df_global <- data.frame(genotype = metadata$genotype, harvest_batch = metadata$harvest_batch) %>% set_rownames(., value = rownames(metadata))

ann_col_df_global <- ann_col_df_global %>% dplyr::slice(-c(2, 8))

# Create a named vector of colors for the gruops.
grupo_colors_global <- list(genotype = c("WT" = "#4C72B0",
                                         "TP53_KO" = "#DD8452",
                                         "MGA_KO" = "green4",
                                         "Double_KO"= "gold3"),
                            harvest_batch = c("H1" =  "skyblue",
                                              "H2" = "salmon",
                                              "H3" = "grey70"))

# Create a list of annotation row colors
ann_row_col_global <- list(genotype = grupo_colors_global)

# Color palette
heat.colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

# ----------- Select Top 2000 most variable genes ---

# Calcular varianza de cada gen
gene_vars_global <- apply(assay(vst_global), 1, var)
# Seleccionar los genes más variables
top_var_genes_global <- head(order(gene_vars_global, decreasing = TRUE), 2000)


# ----- Euclidean distances on top 2000 -------- #
# Global
vst_global <- vst_global[, !colnames(vst_global) %in% c("PGA1_MGA_KO_S19", "PGA1_WT_S2")]
vst_global_top2000 <- assay(vst_global)[top_var_genes_global, ]
global_sample_dist <-dist(t(vst_global_top2000))
global_sample_dist_matrix <- as.matrix(global_sample_dist)


# ------------- heatmap --------------- #
rownames(global_sample_dist_matrix) <- sub("^PGA1_", "", rownames(global_sample_dist_matrix))
colnames(global_sample_dist_matrix) <- sub("^PGA1_", "", colnames(global_sample_dist_matrix))
rownames(ann_col_df_global) <- sub("^PGA1_", "", rownames(ann_col_df_global))

# GLOBAL
pheatmap(global_sample_dist_matrix,
         clustering_distance_cols = global_sample_dist,
         clustering_distance_rows = global_sample_dist,
         annotation_col = ann_col_df_global,
         annotation_colors = grupo_colors_global,
         color = heat.colors,
         fontsize = 15)



# TODO: 5. Think about additional EDA. 

eda_bundle <- list(
  dds_filt    = dds_filt,
  vsd_blind   = vsd_blind,
  norm_counts = DESeq2::counts(dds_filt, normalized = TRUE),
  meta = list(
    n_genes_raw  = nrow(dds_raw),
    n_genes_filt = nrow(dds_filt),
    created_at   = Sys.time()
  )
)

saveRDS(
  eda_bundle,
  file = file.path(cfg$paths$intermediate_dir, "01_eda_bundle.rds"),
  compress = "xz"
)