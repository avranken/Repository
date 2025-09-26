# Cell-specific DGE
# Single Cell Differential Gene Expression Analysis
# Control vs Treatment 1 - Seurat v5.0.0 Compatible
# Cell-type specific analysis: Endocrine and Tuft cells

# Load required libraries
library(Seurat)
library(dplyr)
library(ggplot2)
library(EnhancedVolcano)
library(pheatmap)
library(MAST)

# Set Seurat v5 options
options(Seurat.object.assay.version = "v5")

# Assuming your data structure:
# - expression_matrix: 15000 genes (rows) x 7500 cells (columns)
# - cell_metadata: data frame with cell IDs and condition information
# - Column names format: B1_AACACGTGCAACCA_Endocrine

# ============================================================================
# DATA PREPARATION
# ============================================================================

# Load your data (adjust file paths as needed)
# expression_matrix <- read.csv("expression_data.csv", row.names = 1)
# cell_metadata <- read.csv("cell_metadata.csv", row.names = 1)

# Extract cell type information from column names
# Format: B1_AACACGTGCAACCA_Endocrine
cell_names <- colnames(expression_matrix)
cell_type <- sapply(strsplit(cell_names, "_"), function(x) x[3])
batch <- sapply(strsplit(cell_names, "_"), function(x) x[1])

# Create metadata data frame
if (!exists("cell_metadata")) {
    cell_metadata <- data.frame(
        cell_id = cell_names,
        cell_type = cell_type,
        batch = batch,
        row.names = cell_names,
        stringsAsFactors = FALSE
    )
}

# Add cell type to metadata if not already present
if (!"cell_type" %in% colnames(cell_metadata)) {
    cell_metadata$cell_type <- cell_type
}

# Create Seurat object (v5 syntax)
seurat_obj <- CreateSeuratObject(
    counts = expression_matrix,
    meta.data = cell_metadata,
    min.cells = 3,        # Include genes expressed in at least 3 cells
    min.features = 200,   # Include cells with at least 200 genes
    assay = "RNA"
)

# Add condition information to metadata (if not already present)
# You'll need to specify how conditions map to your samples
# Example mapping based on batch or other identifier:
seurat_obj$condition <- ifelse(seurat_obj$batch %in% c("B1", "B2", "B3", "B4"), "control",
                              ifelse(seurat_obj$batch %in% c("B5", "B6", "B7", "B8"), "treatment1", "treatment2"))

# Alternatively, if you have a separate condition mapping:
# seurat_obj$condition <- cell_metadata$condition

# ============================================================================
# SUBSET DATA FOR SPECIFIC CELL TYPES AND CONDITIONS
# ============================================================================

# Filter for endocrine and tuft cells only
target_celltypes <- c("Endocrine", "Tuft")
seurat_subset <- subset(seurat_obj, subset = cell_type %in% target_celltypes)

# Further subset to only control and treatment 1 cells
seurat_subset <- subset(seurat_subset, subset = condition %in% c("control", "treatment1"))

# Check the number of cells per condition and cell type
cat("Cell counts by condition and cell type:\n")
print(table(seurat_subset$condition, seurat_subset$cell_type))

# Check if we have enough cells for analysis
cell_counts <- table(seurat_subset$condition, seurat_subset$cell_type)
if (any(cell_counts < 10)) {
    warning("Some condition-celltype combinations have very few cells (<10). Results may not be reliable.")
    print(cell_counts)
} else {print("There are enough cells")}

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
# DIFFERENTIAL GENE EXPRESSION ANALYSIS - CELL TYPE SPECIFIC MAST
# ============================================================================

# Set the identity for comparison
Idents(seurat_subset) <- seurat_subset$condition

# Initialize list to store results for each cell type
dge_results <- list()
significant_results <- list()

# Perform MAST analysis for each cell type separately
for (celltype in target_celltypes) {
    cat(paste0("\nAnalyzing ", celltype, " cells...\n"))
    
    # Subset to specific cell type
    celltype_subset <- subset(seurat_subset, subset = cell_type == celltype)
    
    # Check if we have enough cells
    condition_counts <- table(celltype_subset$condition)
    cat(paste("Cell counts for", celltype, ":\n"))
    print(condition_counts)
    
    if (all(condition_counts >= 5)) {  # Minimum 5 cells per condition
        
        # Set identities for this subset
        Idents(celltype_subset) <- celltype_subset$condition
        
        # Run MAST differential expression analysis
        tryCatch({
            dge_mast <- FindMarkers(
                celltype_subset,
                ident.1 = "treatment1",      # Group of interest
                ident.2 = "control",         # Reference group
                test.use = "MAST",
                logfc.threshold = 0.1,       # Minimum log fold change
                min.pct = 0.1,              # Minimum percentage of cells expressing the gene
                only.pos = FALSE,            # Include both up and down regulated genes
                layer = "data",              # Specify layer for v5
                verbose = TRUE
            )
            
            # Add gene symbols and cell type information
            dge_mast$gene <- rownames(dge_mast)
            dge_mast$cell_type <- celltype
            
            # Store results
            dge_results[[celltype]] <- dge_mast
            
            # Filter significant genes
            significant_genes <- dge_mast[dge_mast$p_val_adj < 0.05 & abs(dge_mast$avg_log2FC) > 0.5, ]
            significant_results[[celltype]] <- significant_genes
            
            cat(paste("Total genes tested for", celltype, ":", nrow(dge_mast), "\n"))
            cat(paste("Significant genes for", celltype, ":", nrow(significant_genes), "\n"))
            
        }, error = function(e) {
            cat(paste("Error analyzing", celltype, ":", e$message, "\n"))
            dge_results[[celltype]] <- NULL
            significant_results[[celltype]] <- NULL
        })
        
    } else {
        cat(paste("Insufficient cells for", celltype, "analysis. Skipping...\n"))
        dge_results[[celltype]] <- NULL
        significant_results[[celltype]] <- NULL
    }
}

# ============================================================================
# FILTER AND RANK RESULTS
# ============================================================================

# Filter significant genes (using Wilcoxon results as example)
significant_genes_endocrine <- dge_results$Endocrine[dge_results$Endocrine$p_val_adj < 0.05 & abs(dge_results$Endocrine$avg_log2FC) > 0.5, ]
significant_genes_tuft <- dge_results$Tuft[dge_results$Tuft$p_val_adj < 0.05 & abs(dge_results$Tuft$avg_log2FC) > 0.5, ]

# Sort by adjusted p-value
significant_genes_endocrine <- significant_genes_endocrine[order(significant_genes_endocrine$p_val_adj), ]
significant_genes_tuft <- significant_genes_tuft[order(significant_genes_tuft$p_val_adj), ]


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
    dge_results$Tuft,
    lab = rownames(dge_results$Tuft),
    x = 'avg_log2FC',
    y = 'p_val_adj',
    title = 'Treatment1 vs Control',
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
ma_plot <- ggplot(dge_results$Tuft, aes(x = (pct.1 + pct.2)/2, y = avg_log2FC)) +
    geom_point(aes(color = p_val_adj < 0.05), alpha = 0.6) +
    scale_color_manual(values = c("FALSE" = "grey", "TRUE" = "red")) +
    labs(
        title = "MA Plot: Treatment1 vs Control",
        x = "Average Expression (%)",
        y = "Log2 Fold Change",
        color = "Significant (p < 0.05)"
    ) +
    theme_minimal()

print(ma_plot)

# # 3. Heatmap of top differentially expressed genes
# top_genes <- c(
#     head(rownames(significant_genes[significant_genes$avg_log2FC > 0, ]), 10),
#     head(rownames(significant_genes[significant_genes$avg_log2FC < 0, ]), 10)
# )

# # Extract expression data for heatmap (v5 syntax)
# heatmap_data <- LayerData(seurat_subset, assay = "RNA", layer = "data")[top_genes, ]

# # Create annotation for cells
# cell_annotation <- data.frame(
#     Condition = seurat_subset$condition,
#     row.names = colnames(seurat_subset)
# )

# # Plot heatmap
# pheatmap(
#     heatmap_data,
#     annotation_col = cell_annotation,
#     scale = "row",
#     clustering_distance_rows = "correlation",
#     clustering_distance_cols = "correlation",
#     show_colnames = FALSE,
#     main = "Top 20 Differentially Expressed Genes"
# )

# ============================================================================
# SAVE RESULTS
# ============================================================================

# Save all results
write.csv(dge_wilcox, "dge_treatment1_vs_control_wilcox.csv", row.names = TRUE)
write.csv(dge_negbinom, "dge_treatment1_vs_control_negbinom.csv", row.names = TRUE)
write.csv(dge_results$Endocrine, "dge_treatment2_vs_control_mast_endocrine.csv", row.names = TRUE)
write.csv(row.names(dge_results$Endocrine), "dge_treatment2_vs_control_mast_endocrine_genes.csv", row.names = TRUE)
write.csv(row.names(dge_results$Tuft), "dge_treatment1_vs_control_mast_tuft_genes.csv", row.names = TRUE)

# Save significant genes only
write.csv(significant_genes_endocrine, "significant_genes_treatment1_vs_control_endocrine.csv", row.names = TRUE)
write.csv(significant_genes_tuft, "significant_genes_treatment1_vs_control_tuft.csv", row.names = TRUE)

# Save plots
ggsave("volcano_plot_treatment1_vs_control_tuft.pdf", volcano_plot, width = 10, height = 8)
ggsave("ma_plot_treatment1_vs_control_tuft.pdf", ma_plot, width = 10, height = 8)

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