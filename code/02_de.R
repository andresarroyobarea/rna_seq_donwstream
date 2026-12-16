# -----------------------------------------------------------------------------------------------------------------------#
# Script: 02_de.R
# Descripción: RNA-seq downstream analysis template - Differential expression analysis (DESeq2 + shrinkage + formatting)
# Autor: Andrés Arroyo Barea
# Fecha: 2026-11-23
# -----------------------------------------------------------------------------------------------------------------------#

#-----------------------------------------------------------------------------------------------#
# ------------------------------ 0. DATA IMPORTING ---------------------------------------------#
#-----------------------------------------------------------------------------------------------
# Import eda bundle and extract filtered dds
eda_bundle <- readRDS(cfg$paths$eda_bundle)
dds_filt <- eda_bundle$dds

# Create dirs
de_dir <- here("results", "02_de")
dir.create(de_dir, recursive = TRUE, showWarnings = FALSE)

# --------------------------------------------------------#
# ------------ 1. Validate objects and params ------------#
# --------------------------------------------------------
required_objs <- c("cfg", "dds_filt", "gene_info")
missing_objs <- setdiff(required_objs, ls())
if (length(missing_objs) > 0) {
  cli::cli_abort(
    "Missing required objects in environment: {.val {missing_objs}}. Run 00_setup first."
  )
}

if (!inherits(dds_filt, "DESeqDataSet")) {
  cli::cli_abort("{.arg dds} must be a valid {.cls DESeqDataSet} object.")
}

contrasts_list <- cfg$contrasts
if (length(contrasts_list) == 0) {
  cli::cli_abort("No contrasts defined under {.field contrasts} in project config.")
}

contrasts_list <- purrr::imap(contrasts_list, \(vec, nm) {
  if (is.null(nm) || !nzchar(nm)) {
    cli::cli_abort("All contrast entries must have a non-empty name.")
  }
  if (!is.character(vec) || length(vec) != 3) {
    cli::cli_abort(
      "Contrast {.val {nm}} must be a character vector of length 3: c(factor, numerator, denominator)."
    )
  }
  vec
})

# ------------------------------------------------------------------------------#
# ----------------------- 2. Fitting DESeq2 model ------------------------------#
# ------------------------------------------------------------------------------
cli::cli_alert_info("Fitting DESeq2 model...")

dds_filt <- DESeq2::DESeq(
  object = dds_filt,
  betaPrior = isTRUE(cfg$de$beta_prior),
  parallel = isTRUE(cfg$de$parallel)
)

cli::cli_alert_success("DESeq2 model fitting completed.")

# ------------------------------------------------------------------------------#
# -------------------- 3. Extract Deseq2 results by contrast -------------------#
# ------------------------------------------------------------------------------
cli::cli_alert_info("Extracting DESeq2 results for {length(contrasts_list)} contrast(s)...")

de_res_raw <- purrr::imap(
  contrasts_list,
  \(contrast_vec, contrast_name) {
    cli::cli_bullets(c("*" = "Contrast: {.val {contrast_name}}"))
    DESeq2::results(
      object = dds_filt,
      contrast = contrast_vec,
      alpha = cfg$de$alpha,
      lfcThreshold = cfg$de$lfc_threshold,
      altHypothesis = cfg$de$alt_hypothesis,
      pAdjustMethod = cfg$de$p_adjust_method,
      independentFiltering = cfg$de$independent_filtering,
      parallel = isTRUE(cfg$de$parallel)
    )
  }
)

# ------------------------------------------------------------------------------#
# ------------------------- 4. Apply LFC shrinkage -----------------------------#
# ------------------------------------------------------------------------------
cli::cli_alert_info("Applying LFC shrinkage ({.val {cfg$de$shrink_type}})...")

de_res_shrunk <- purrr::imap(
  de_res_raw,
  \(res_obj, contrast_name) {
    DESeq2::lfcShrink(
      dds = dds_filt,
      contrast = contrasts_list[[contrast_name]],
      res = res_obj,
      type = cfg$de$shrink_type,
      quiet = TRUE
    )
  }
)

# Check list before combine.
stopifnot(
  length(de_res_raw) == length(de_res_shrunk),
  identical(names(de_res_raw), names(de_res_shrunk))
)

cli::cli_alert_success("LFC shrinkage completed.")

# ------------------------------------------------------------------------------#
# --- 4. Processing and standardize tablas mediante `rna.seq.utils` ------------#
# ------------------------------------------------------------------------------
cli::cli_alert_info("Processing DE tables with {.pkg rna.seq.utils}...")

de_res_processed <- purrr::imap(
  de_res_raw,
  \(res_obj, contrast_name) {
    df <- process_DE_results(
      res = res_obj,
      res_shrink = de_res_shrunk[[contrast_name]],
      gene_metadata = gene_info,
      lfc_threshold = cfg$de$lfc_threshold,
      padj_threshold = cfg$de$alpha
    )
    dplyr::mutate(df, contrast = contrast_name, .before = 1)
  }
)
cli::cli_alert_success("DE tables processing completed.")


# ------------------------------------------------------------------------------#
# ----------------- 5. Save intermediate and final results ---------------------#
# ------------------------------------------------------------------------------
cli::cli_alert_info("Creating DE bundle...")

de_bundle <- list(
  raw = de_res_raw,
  shrunk = de_res_shrunk,
  processed = de_res_processed,
  parameters = cfg$de,
  contrasts = contrasts_list,
  timestamp = Sys.time()
)

rds_out <- file.path(here(cfg$paths$intermediate_dir, "02_de_bundle.rds"))
saveRDS(de_bundle, file = rds_out)
cli::cli_alert_success("Saved DE bundle to {.path {rds_out}}")

# Export standardized table by por contrast in TSV format.
purrr::iwalk(
  de_res_processed,
  \(tbl, contrast_name) {
    out_file <- file.path(de_dir, paste0("DE_", contrast_name, ".tsv"))
    utils::write.table(tbl, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE)
    cli::cli_alert_success("Exported {length(de_res_processed)} DE table(s) to {.path {out_file}}")
  }
)
