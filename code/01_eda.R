# -----------------------------------------------------------------------------------------------------------------------#
# Script: eda.R
# Descripción: RNA-seq exploratory data analysis
# Autor: Andrés Arroyo Barea
# Fecha: 2026-11-30
# -----------------------------------------------------------------------------------------------------------------------#

# QC RAW DATA
# Read rds
setup_bundle <- readRDS(cfg$paths$setup_bundle)

#-----------------------------------------------------------------------------------------------#
# -------------------------- 1 LIBRARY SIZE AND GENE DETECTION ---------------------------------#
#-----------------------------------------------------------------------------------------------
# 1. Library size
plot_library_size(setup_bundle$dds, fill_col = c("cell_status"), order_by_size = F)

# 2. Library complexity (Use RNAseqQC as reference)
plot_library_complexity(setup_bundle$dds)

# 3.2 Gene detection barplot 
barplot_gene_detection(setup_bundle$dds, count_thres = 10, fill_col = "cell_status")

# 3.2 Gene detection line (Use RNAseqQC as reference)
plot_gene_detection(setup_bundle$dds)


# TODO:
# GENE PREFILTERING
global_mat <- model.matrix(~0 + genotype, data = metadata)

# Apply filterbyExpress
keep_global <- filterByExpr(data, global_mat)

# 13093 (21.2%) out of 61617 genes were retained
sum(keep_global)

# Filter count table and gene id table according to remaining genes.
data <- data[keep_global, ]
gene_info_global <- gene_info %>% dplyr::filter(rownames(.) %in% rownames(data))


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