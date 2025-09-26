# Differential Gene Expression Analysis

# This script uses the MAST algorithm for differential gene expression
# Control is compared to treatment 1 (parasite infection) and treatment 2 (salmonella infection)

# Load required libraries
library(Seurat)
library(dplyr)
library(ggplot2)
library(EnhancedVolcano)
library(pheatmap)
library(MAST)

# Set Seurat v5 options
options(Seurat.object.assay.version = "v5")

# ============================================================================
# DATA PREPARATION -----
# ============================================================================

# Load your data (adjust file paths as needed)
expression_matrix <- readRDS("atlas_tpm_norm.rds")

# Create Seurat object (v5 syntax)
seurat_obj <- CreateSeuratObject(
  counts = expression_matrix,
  min.cells = 3,        # Include genes expressed in at least 3 cells
  min.features = 200,   # Include cells with at least 200 genes
  assay = "RNA"
)

# Add condition information to metadata
seurat_obj$condition <- case_when(
  seurat_obj$orig.ident == "B1" | seurat_obj$orig.ident == "B2" |
    seurat_obj$orig.ident == "B3" | seurat_obj$orig.ident == "B4" ~ 0,
  seurat_obj$orig.ident == "B5" | seurat_obj$orig.ident == "B6" |
    seurat_obj$orig.ident == "B7" | seurat_obj$orig.ident == "B8" ~ 1,
  seurat_obj$orig.ident == "B9" | seurat_obj$orig.ident == "B10" ~ 2
)

# ============================================================================
# SUBSET DATA FOR CONTROL vs TREATMENT 1 -----
# ============================================================================

# Subset to only control and treatment 1 cells
seurat_subset1 <- subset(seurat_obj, subset = condition %in% c("0", "1"))

# Check the number of cells per condition
table(seurat_subset1$condition)

# Set the normalized data
LayerData(seurat_subset1, assay = "RNA", layer = "data") <- as.matrix(expression_matrix[, colnames(seurat_subset)])

# Join layers if you have multiple layers (v5 feature)
seurat_subset1[["RNA"]] <- JoinLayers(seurat_subset1[["RNA"]])

# ============================================================================
# SUBSET DATA FOR CONTROL vs TREATMENT 2 -----
# ============================================================================

# Subset to only control and treatment 1 cells
seurat_subset2 <- subset(seurat_obj, subset = condition %in% c("0", "2"))

# Check the number of cells per condition
table(seurat_subset2$condition)

# Set the normalized data
LayerData(seurat_subset2, assay = "RNA", layer = "data") <- as.matrix(expression_matrix[, colnames(seurat_subset)])

# Join layers if you have multiple layers (v5 feature)
seurat_subset2[["RNA"]] <- JoinLayers(seurat_subset2[["RNA"]])

# ============================================================================
# MAST DIFFERENTIAL GENE EXPRESSION ANALYSIS TREATMENT 1 -----
# ============================================================================

# Set the identity for comparison
Idents(seurat_subset1) <- seurat_subset1$condition

# Run MAST FindMarkers
dge_mast1 <- FindMarkers(
  seurat_subset1,
  ident.1 = "1",
  ident.2 = "0",
  test.use = "MAST",
  logfc.threshold = 0.1,
  min.pct = 0.1,
  only.pos = FALSE,
  layer = "data"
)

dge_mast1$gene <- rownames(dge_mast1)

# ============================================================================
# MAST DIFFERENTIAL GENE EXPRESSION ANALYSIS TREATMENT 2 -----
# ============================================================================

# Set the identity for comparison
Idents(seurat_subset2) <- seurat_subset2$condition

# Run MAST FindMarkers
dge_mast2 <- FindMarkers(
  seurat_subset2,
  ident.1 = "2",
  ident.2 = "0",
  test.use = "MAST",
  logfc.threshold = 0.1,
  min.pct = 0.1,
  only.pos = FALSE,
  layer = "data"
)

dge_mast2$gene <- rownames(dge_mast2)

# ============================================================================
# FILTER AND RANK RESULTS TREATMENT 1 -----
# ============================================================================

# Filter significant genes
significant_genes1 <- dge_mast1[dge_mast1$p_val_adj < 0.05 & abs(dge_mast1$avg_log2FC) > 0.5, ]

# Sort by adjusted p-value
significant_genes1 <- significant_genes1[order(significant_genes1$p_val_adj), ]

# ============================================================================
# FILTER AND RANK RESULTS TREATMENT 2 -----
# ============================================================================

# Filter significant genes
significant_genes2 <- dge_mast2[dge_mast2$p_val_adj < 0.05 & abs(dge_mast2$avg_log2FC) > 0.5, ]

# Sort by adjusted p-value
significant_genes2 <- significant_genes2[order(significant_genes2$p_val_adj), ]

# ============================================================================
# VISUALIZATION TREATMENT 1
# ============================================================================

# 1. Volcano plot
volcano_plot1 <- EnhancedVolcano(
  dge_mast1,
  lab = rownames(dge_mast1),
  x = 'avg_log2FC',
  y = 'p_val_adj',
  title = 'Treatment2 vs Control',
  pCutoff = 0.05,
  FCcutoff = 0.5,
  pointSize = 2.0,
  labSize = 4.0,
  colAlpha = 0.5,
  legendPosition = 'right',
  legendLabSize = 12,
  legendIconSize = 4.0
)

# 2. MA plot
ma_plot1 <- ggplot(dge_mast1, aes(x = (pct.1 + pct.2)/2, y = avg_log2FC)) +
  geom_point(aes(color = p_val_adj < 0.05), alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey", "TRUE" = "red")) +
  labs(
    title = "MA Plot: Treatment2 vs Control",
    x = "Average Expression (%)",
    y = "Log2 Fold Change",
    color = "Significant (p < 0.05)"
  ) +
  theme_minimal()

# ============================================================================
# VISUALIZATION TREATMENT 2
# ============================================================================

# 1. Volcano plot
volcano_plot2 <- EnhancedVolcano(
  dge_mast2,
  lab = rownames(dge_mast2),
  x = 'avg_log2FC',
  y = 'p_val_adj',
  title = 'Treatment2 vs Control',
  pCutoff = 0.05,
  FCcutoff = 0.5,
  pointSize = 2.0,
  labSize = 4.0,
  colAlpha = 0.5,
  legendPosition = 'right',
  legendLabSize = 12,
  legendIconSize = 4.0
)

# 2. MA plot
ma_plot2 <- ggplot(dge_mast2, aes(x = (pct.1 + pct.2)/2, y = avg_log2FC)) +
  geom_point(aes(color = p_val_adj < 0.05), alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey", "TRUE" = "red")) +
  labs(
    title = "MA Plot: Treatment2 vs Control",
    x = "Average Expression (%)",
    y = "Log2 Fold Change",
    color = "Significant (p < 0.05)"
  ) +
  theme_minimal()

# ============================================================================
# SAVE RESULTS
# ============================================================================

# Save all results
write.csv(dge_mast1, "dge_treatment1_vs_control_mast.csv", row.names = TRUE)
write.csv(dge_mast2, "dge_treatment2_vs_control_mast.csv", row.names = TRUE)

# Save significant genes only
write.csv(significant_genes1, "MAST_significant_genes_treatment1_vs_control.csv", row.names = TRUE)
write.csv(significant_genes2, "MAST_significant_genes_treatment2_vs_control.csv", row.names = TRUE)

# Save plots
ggsave("MAST_volcano_plot_treatment1_vs_control.pdf", volcano_plot1, width = 10, height = 8)
ggsave("MAST_volcano_plot_treatment2_vs_control.pdf", volcano_plot2, width = 10, height = 8)
ggsave("MAST_ma_plot_treatment1_vs_control.pdf", ma_plot1, width = 10, height = 8)
ggsave("MAST_ma_plot_treatment2_vs_control.pdf", ma_plot2, width = 10, height = 8)
