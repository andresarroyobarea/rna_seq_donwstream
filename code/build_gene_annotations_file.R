# -----------------------------------------------------------------------------------------------------------------------#
# Script: build_gene_annotations_file.R
# Descripción: Script to build gene annotations file from a GFT/BED file
# Autor: Andrés Arroyo Barea
# Fecha: 2026-11-30
# -----------------------------------------------------------------------------------------------------------------------#

suppressPackageStartupMessages({
  library(rtracklayer)
  library(dplyr)
})

gtf_path <- "resources/annotations/Homo_sapiens.GRCh38.111.gtf"
out_tsv  <- "resources/annotations/gene_annotation.tsv"

# Import GTF and keep gene-level records only
gtf_gr <- rtracklayer::import(gtf_path)
genes_df <- as.data.frame(gtf_gr[gtf_gr$type == "gene"])

# Extract core fields (column names vary slightly across Ensembl vs GENCODE GTFs)
gene_annot <- genes_df %>%
  dplyr::transmute(
    ENSEMBL_ID = as.character(gene_id),
    GENE_VERSION = if ("gene_version" %in% colnames(.)) as.character(gene_version) else NA_character_,
    SYMBOL = if ("gene_name" %in% colnames(.)) as.character(gene_name) else NA_character_,
    BIOTYPE = if ("gene_biotype" %in% colnames(.)) as.character(gene_biotype) else NA_character_,
    CHR = as.character(seqnames),
    START = as.integer(start),
    END = as.integer(end),
    WIDTH = as.integer(width),
    STRAND = as.character(strand)
  ) %>%
  dplyr::filter(!is.na(ENSEMBL_ID), nzchar(ENSEMBL_ID)) %>%
  dplyr::distinct(ENSEMBL_ID, .keep_all = TRUE)

# Save processed file
utils::write.table(
  gene_annot,
  file = out_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
