# -----------------------------------------------------------------------------------------------------------------------#
# Script: 03_gsea.R
# Descripción: RNA-seq downstream analysis template - Gene Set Enrichement Analysis
# Autor: Andrés Arroyo Barea
# Fecha: 2026-11-23
# -----------------------------------------------------------------------------------------------------------------------#

# ------------------------------------------------------------------------------#
# ----------------------- 1. Input importing and validation  -------------------#
# ------------------------------------------------------------------------------
# Import eda bundle and extract filtered dds
de_bundle <- readRDS(cfg$paths$de_bundle)
species <- cfg$project$species %||% "Homo sapiens"

required_objs <- c("cfg", "de_res_processed")
missing_objs <- setdiff(required_objs, ls())
if (length(missing_objs) > 0) {
  cli::cli_abort(
    "Missing required objects: {.val {missing_objs}}. Run earlier pipeline stages first."
  )
}

cli::cli_alert_success("Inputs needed for GSEA loaded and validated.")

# Create dirs
gsea_dir <- here("results", "03_gsea")
dir.create(gsea_dir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------------------------#
# -------------------2. Load and standardize MSigDB gene sets ------------------#
# ------------------------------------------------------------------------------
cli::cli_alert_info("Loading MSigDB gene sets for {.val {species}}...")

msig_tbl <- msigdbr::msigdbr(species = species)

cli::cli_alert_success("MSigDB gene sets loaded.")

# Map each pathway set label to its MSigDB filter rule
pathway_filters <- list(
  H     = \(df) dplyr::filter(df, gs_collection == "H"),
  GOBP         = \(df) dplyr::filter(df, gs_subcollection == "GO:BP"),
  GOMF         = \(df) dplyr::filter(df, gs_subcollection == "GO:MF"),
  GOCC         = \(df) dplyr::filter(df, gs_subcollection == "GO:CC"),
  REACTOME     = \(df) dplyr::filter(df, gs_subcollection == "CP:REACTOME"),
  KEGG         = \(df) dplyr::filter(df, gs_subcollection == "CP:KEGG_LEGACY"),
  KEGG_MEDICUS = \(df) dplyr::filter(df, gs_subcollection == "CP:KEGG_MEDICUS"),
  WP           = \(df) dplyr::filter(df, gs_subcollection == "CP:WIKIPATHWAYS")
)

# Filter only selected ontologies
selected_onts <- unique(as.character(cfg$gsea$ont %||% character(0)))

if (length(selected_onts) == 0L) {
  cli::cli_abort("No GSEA ontologies specified in {.field cfg$gsea$ont}.")
}

unknown_onts <- setdiff(selected_onts, names(pathway_filters))
if (length(unknown_onts) > 0L) {
  cli::cli_abort(
    "Unknown GSEA ontolog{?y/ies} in {.field cfg$gsea$ont}: {.val {unknown_onts}}. Available: {.val {names(pathway_filters)}}."
  )
}

cli::cli_alert_info("Filtering MSigDB gene sets for selected ontologies...")
pathway_filters <- pathway_filters[selected_onts]

pathways_list <- purrr::map(
  pathway_filters,
  \(filter_fn) {
    filter_fn(msig_tbl) %>%
      dplyr::transmute(
        term = as.character(gs_name),
        gene = as.character(db_ncbi_gene)
      ) %>%
      dplyr::filter(!is.na(term), nzchar(term), !is.na(gene), nzchar(gene)) %>%
      dplyr::distinct()
  }
)

cli::cli_alert_success(
  "MSigDB gene sets filtered. GSEA will run on: {.val {names(pathway_filters)}}."
)

pathway_summary <- purrr::imap_dfr(
  pathways_list,
  \(tbl, name) {
    tibble(
      pathway_set = name,
      n_terms = dplyr::n_distinct(tbl$term),
      n_genes = dplyr::n_distinct(tbl$gene)
    )
  }
)

cli::cli_alert_info("Gene set summary by collection:")
purrr::pwalk(
  pathway_summary,
  \(pathway_set, n_terms, n_genes) {
    cli::cli_bullets(c(
      "*" = "{.val {pathway_set}}: {n_terms} terms, {n_genes} unique genes"
    ))
  }
)

# ------------------------------------------------------------------------------#
# ------------------------3. Build gene rankings per contrast ------------------#
# ------------------------------------------------------------------------------
cli::cli_alert_info("Building ranked gene lists...")

# TODO: Codificar un rank que sea combinacion de variables variables.
rankings <- make_gsea_rankings(
  de_res_list = de_res_processed,
  OrgDb = cfg$gsea$organism %||% org.Hs.eg.db,
  gene_type = cfg$gsea$gene_type %||% "ENSEMBL",
  gene_type_col = cfg$gsea$gene_type_col %||% "ENSEMBL_ID",
  rank_col = cfg$gsea$rank_col %||% "stat"
)

cli::cli_alert_success(
  "GSEA rankings created using {.val {cfg$gsea$rank_col}}."
)


# ------------------------------------------------------------------------------#
# ------------------------4. Run GSEA across contrasts x pathway sets ----------#
# ------------------------------------------------------------------------------
cli::cli_alert_info(
  "Running GSEA across {length(rankings)} contrast(s) and {length(pathways_list)} pathway set(s)..."
)

gsea_grid <- tidyr::expand_grid(
  comparison = names(rankings),
  pathway_set = names(pathways_list)
) %>%
  dplyr::mutate(
    analysis_id = paste(comparison, pathway_set, sep = "__"),
    rank = purrr::map(comparison, \(comp) rankings[[comp]]),
    pathways = purrr::map(pathway_set, \(pset) pathways_list[[pset]]),
    result = purrr::pmap(
      list(rank, pathways),
      \(rk, pw) {
        run_gsea(
          rank = rk,
          pathway_set = pw,
          min_gs_size = cfg$gsea$min_gs_size %||% 15,
          max_gs_size = cfg$gsea$max_gs_size %||% 500,
          pvalue_cutoff = cfg$gsea$pvalue_cutoff %||% 1,
          p_adjust_method = cfg$gsea$p_adjust_method %||% "BH",
          seed = isTRUE(cfg$gsea$seed %||% TRUE)
        )
      }
    )
  ) %>%
  dplyr::relocate(analysis_id, comparison, pathway_set)

cli::cli_alert_success(
  "GSEA completed."
)

cli::cli_alert_info(
  "Running GSEA results processing..."
)
gsea_grid <- gsea_grid %>%
  dplyr::mutate(
    result_processed = purrr::pmap(
      list(comparison, pathway_set),
      \(comp, pset) {
        process_GSEA_results(
          gsea_grid = gsea_grid,
          comparison = comp,
          pathway_set = pset,
          OrgDb = cfg$gsea$organism,
          nes_threshold = cfg$gsea$nes_threshold %||% 1,
          padj_threshold = cfg$gsea$padj_threshold %||% 0.25,
          set_gene_symbol = isTRUE(cfg$gsea$set_gene_symbol %||% TRUE)
        )
      }
    )
  )

cli::cli_alert_success(
  "GSEA results processing completed."
)

# ------------------------------------------------------------------------------#
# ----------------- 5. Save intermediate and final results ---------------------#
# ------------------------------------------------------------------------------

rds_path <- file.path(inter_dir, "03_gsea_grid.rds")
saveRDS(gsea_grid, file = rds_path)
cli::cli_alert_success("Saved GSEA grid to {.path {rds_path}}")

# --- 1. Parámetros y estilos ---
padj_cut <- cfg$gsea$padj_threshold %||% 0.05
nes_cut  <- cfg$gsea$nes_threshold %||% 0

# --- 3. Generar un Excel profesional por comparación ---
export_gsea_workbooks(
  gsea_grid = gsea_grid,
  out_dir = gsea_dir,
  padj_cut = padj_cut,
  nes_cut = nes_cut,
  styles = excel_styles
)
