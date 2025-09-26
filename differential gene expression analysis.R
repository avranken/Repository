# Single Cell Differential Gene Expression Analysis
# Control vs Treatment 1 - Seurat v5.0.0 Compatible

# Load required libraries
library(Seurat)
library(dplyr)
library(ggplot2)
library(EnhancedVolcano)
library(pheatmap)

# Set Seurat v5 options
options(Seurat.object.assay.version = "v5")

# Assuming your data structure:
# - expression_matrix: 15000 genes (rows) x 7500 cells (columns)
# - cell_metadata: data frame with cell IDs and condition information

# ============================================================================
# DATA PREPARATION
# ============================================================================

# Load your data (adjust file paths as needed)
expression_matrix <- readRDS("atlas_tpm_norm.rds")
# cell_metadata <- read.csv("cell_metadata.csv", row.names = 1)

# Create Seurat object (v5 syntax)
seurat_obj <- CreateSeuratObject(
  counts = expression_matrix,
  min.cells = 3,        # Include genes expressed in at least 3 cells
  min.features = 200,   # Include cells with at least 200 genes
  assay = "RNA"
)


# Add condition information to metadata (if not already present)
# Assuming you have a 'condition' column in your metadata
seurat_obj$condition <- case_when(
  seurat_obj$orig.ident == "B1" | seurat_obj$orig.ident == "B2" |
    seurat_obj$orig.ident == "B3" | seurat_obj$orig.ident == "B4" ~ 0,
  seurat_obj$orig.ident == "B5" | seurat_obj$orig.ident == "B6" |
    seurat_obj$orig.ident == "B7" | seurat_obj$orig.ident == "B8" ~ 1,
  seurat_obj$orig.ident == "B9" | seurat_obj$orig.ident == "B10" ~ 2
)

# Add condition information to metadata (if not already present)
# Assuming you have a 'condition' column in your metadata
# seurat_obj$condition <- cell_metadata$condition

# ============================================================================
# SUBSET DATA FOR CONTROL vs TREATMENT 1
# ============================================================================

# Subset to only control and treatment 1 cells
seurat_subset <- subset(seurat_obj, subset = condition %in% c("0", "2"))

# Check the number of cells per condition
table(seurat_subset$condition)

# ============================================================================
# PREPROCESSING (if needed - you mentioned data is already batch normalized)
# ============================================================================

# If your data needs additional normalization/scaling:
# seurat_subset <- NormalizeData(seurat_subset)
# seurat_subset <- ScaleData(seurat_subset)

# Since your data is already batch normalized, set the normalized data
# In Seurat v5, use LayerData instead of slot access
LayerData(seurat_subset, assay = "RNA", layer = "data") <- as.matrix(expression_matrix[, colnames(seurat_subset)])

# Join layers if you have multiple layers (v5 feature)
seurat_subset[["RNA"]] <- JoinLayers(seurat_subset[["RNA"]])

# ============================================================================
# DIFFERENTIAL GENE EXPRESSION ANALYSIS
# ============================================================================

# Set the identity for comparison
Idents(seurat_subset) <- seurat_subset$condition

# # Method 1: Using Seurat's FindMarkers (Wilcoxon rank sum test - default)
# dge_wilcox <- FindMarkers(
#   seurat_subset,
#   ident.1 = "2",      # Group of interest
#   ident.2 = "0",         # Reference group
#   test.use = "wilcox",         # Wilcoxon rank sum test
#   logfc.threshold = 0.1,       # Minimum log fold change
#   min.pct = 0.1,              # Minimum percentage of cells expressing the gene
#   only.pos = FALSE,            # Include both up and down regulated genes
#   layer = "data"              # Specify layer for v5
# )

# # Add gene symbols as a column
# dge_wilcox$gene <- rownames(dge_wilcox)

# # Method 2: Using DESeq2-like approach (negative binomial test)
# dge_negbinom <- FindMarkers(
#   seurat_subset,
#   ident.1 = "1",
#   ident.2 = "0",
#   test.use = "negbinom",
#   logfc.threshold = 0.1,
#   min.pct = 0.1,
#   only.pos = FALSE,
#   layer = "counts"            # Use counts layer for negbinom test
# )

# dge_negbinom$gene <- rownames(dge_negbinom)

# Method 3: Using MAST (for single-cell data)
# Install MAST if not already installed: BiocManager::install("MAST")
library(MAST)

dge_mast <- FindMarkers(
  seurat_subset,
  ident.1 = "2",
  ident.2 = "0",
  test.use = "MAST",
  logfc.threshold = 0.1,
  min.pct = 0.1,
  only.pos = FALSE,
  layer = "data"              # Specify layer for v5
)

dge_mast$gene <- rownames(dge_mast)

# ============================================================================
# FILTER AND RANK RESULTS
# ============================================================================

# Filter significant genes (using Wilcoxon results as example)
significant_genes <- dge_mast[dge_mast$p_val_adj < 0.05 & abs(dge_mast$avg_log2FC) > 0.5, ]

# Sort by adjusted p-value
significant_genes <- significant_genes[order(significant_genes$p_val_adj), ]

# # Display top 20 upregulated genes
# top_up <- head(significant_genes[significant_genes$avg_log2FC > 0, ], 20)
# print("Top 20 upregulated genes in treatment1 vs control:")
# print(top_up[, c("gene", "avg_log2FC", "p_val_adj")])

# # Display top 20 downregulated genes
# top_down <- head(significant_genes[significant_genes$avg_log2FC < 0, ], 20)
# print("Top 20 downregulated genes in treatment1 vs control:")
# print(top_down[, c("gene", "avg_log2FC", "p_val_adj")])

# ============================================================================
# VISUALIZATION
# ============================================================================

# 1. Volcano plot
volcano_plot <- EnhancedVolcano(
  dge_mast,
  lab = rownames(dge_mast),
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

print(volcano_plot)

# 2. MA plot
ma_plot <- ggplot(dge_mast, aes(x = (pct.1 + pct.2)/2, y = avg_log2FC)) +
  geom_point(aes(color = p_val_adj < 0.05), alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey", "TRUE" = "red")) +
  labs(
    title = "MA Plot: Treatment2 vs Control",
    x = "Average Expression (%)",
    y = "Log2 Fold Change",
    color = "Significant (p < 0.05)"
  ) +
  theme_minimal()

print(ma_plot)

# # 3. Heatmap of top differentially expressed genes
# top_genes <- c(
#   head(rownames(significant_genes[significant_genes$avg_log2FC > 0, ]), 10),
#   head(rownames(significant_genes[significant_genes$avg_log2FC < 0, ]), 10)
# )

# # Extract expression data for heatmap (v5 syntax)
# heatmap_data <- LayerData(seurat_subset, assay = "RNA", layer = "data")[top_genes, ]

# # Create annotation for cells
# cell_annotation <- data.frame(
#   Condition = seurat_subset$condition,
#   row.names = colnames(seurat_subset)
# )

# # Plot heatmap
# pheatmap(
#   heatmap_data,
#   annotation_col = cell_annotation,
#   scale = "row",
#   clustering_distance_rows = "correlation",
#   clustering_distance_cols = "correlation",
#   show_colnames = FALSE,
#   main = "Top 20 Differentially Expressed Genes"
# )

# ============================================================================
# SAVE RESULTS
# ============================================================================

# Save all results
write.csv(dge_wilcox, "dge_treatment1_vs_control_wilcox.csv", row.names = TRUE)
write.csv(dge_negbinom, "dge_treatment1_vs_control_negbinom.csv", row.names = TRUE)
write.csv(dge_mast, "dge_treatment2_vs_control_mast.csv", row.names = TRUE)

# Save significant genes only
write.csv(significant_genes, "MAST_significant_genes_treatment2_vs_control.csv", row.names = TRUE)

# Save plots
ggsave("MAST_volcano_plot_treatment2_vs_control.pdf", volcano_plot, width = 10, height = 8)
ggsave("MAST_ma_plot_treatment2_vs_control.pdf", ma_plot, width = 10, height = 8)

# ============================================================================
# SUMMARY STATISTICS
# ============================================================================

cat("Summary of Differential Gene Expression Analysis:\n")
cat("Total genes tested:", nrow(dge_wilcox), "\n")
cat("Significant genes (p_adj < 0.05):", sum(dge_wilcox$p_val_adj < 0.05), "\n")
cat("Upregulated genes (FC > 1.5, p_adj < 0.05):", 
    sum(dge_wilcox$p_val_adj < 0.05 & dge_wilcox$avg_log2FC > log2(1.5)), "\n")
cat("Downregulated genes (FC < -1.5, p_adj < 0.05):", 
    sum(dge_wilcox$p_val_adj < 0.05 & dge_wilcox$avg_log2FC < -log2(1.5)), "\n")

# ============================================================================
# FUNCTIONAL ENRICHMENT ANALYSIS (Optional)
# ============================================================================

# If you want to perform pathway analysis
# library(clusterProfiler)
# library(org.Mm.eg.db)  # Mouse annotation package

# # Convert gene symbols to Entrez IDs
# upregulated_genes <- rownames(significant_genes[significant_genes$avg_log2FC > 0, ])
# downregulated_genes <- rownames(significant_genes[significant_genes$avg_log2FC < 0, ])

# # GO enrichment for upregulated genes
# go_up <- enrichGO(gene = upregulated_genes,
#                   OrgDb = org.Mm.eg.db,
#                   keyType = 'SYMBOL',
#                   ont = "BP",
#                   pAdjustMethod = "BH",
#                   pvalueCutoff = 0.05,
#                   qvalueCutoff = 0.2)

# print(head(go_up@result))