# Cell-specific DGE
# Cell-types: Endocrine and Tuft cells

# Load required libraries
library(Seurat)
library(dplyr)
library(ggplot2)
library(EnhancedVolcano)
library(pheatmap)
library(MAST)

# Set Seurat v5 options
options(Seurat.object.assay.version = "v5")

############################################################
# DATA PREPARATION -----

# Load your data (adjust file paths as needed)
expression_matrix <- readRDS("atlas_tpm_norm.rds")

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
    min.cells = 3,      
    min.features = 200,  
    assay = "RNA"
)

# Add condition information to metadata
seurat_obj$condition <- ifelse(seurat_obj$batch %in% c("B1", "B2", "B3", "B4"), "control",
                              ifelse(seurat_obj$batch %in% c("B5", "B6", "B7", "B8"), "treatment1", "treatment2"))

############################################################
# SUBSET DATA FOR SPECIFIC CELL TYPES AND CONDITIONS TREATMENT 1 -----
############################################################

# Filter for endocrine and tuft cells only
target_celltypes1 <- c("Endocrine", "Tuft")
seurat_subset <- subset(seurat_obj, subset = cell_type %in% target_celltypes1)

# Further subset to only control and treatment 1 cells
seurat_subset1 <- subset(seurat_subset, subset = condition %in% c("control", "treatment1"))

# Check the number of cells per condition and cell type
cat("Cell counts by condition and cell type:\n")
print(table(seurat_subset1$condition, seurat_subset1$cell_type))

# Check if we have enough cells for analysis
cell_counts1 <- table(seurat_subset1$condition, seurat_subset1$cell_type)
if (any(cell_counts1 < 10)) {
    warning("Some condition-celltype combinations have very few cells (<10). Results may not be reliable.")
    print(cell_counts1)
} else {print("There are enough cells")}

# Set the normalized data
LayerData(seurat_subset1, assay = "RNA", layer = "data") <- as.matrix(expression_matrix[, colnames(seurat_subset1)])

# Join layers if you have multiple layers (v5 feature)
seurat_subset1[["RNA"]] <- JoinLayers(seurat_subset1[["RNA"]])


############################################################
# SUBSET DATA FOR SPECIFIC CELL TYPES AND CONDITIONS TREATMENT 2 -----
############################################################

# Filter for endocrine and tuft cells only
target_celltypes2 <- c("Endocrine")
seurat_subset <- subset(seurat_obj, subset = cell_type %in% target_celltypes2)

# Further subset to only control and treatment 1 cells
seurat_subset2 <- subset(seurat_subset, subset = condition %in% c("control", "treatment2"))

# Check the number of cells per condition and cell type
cat("Cell counts by condition and cell type:\n")
print(table(seurat_subset2$condition, seurat_subset2$cell_type))

# Check if we have enough cells for analysis
cell_counts2 <- table(seurat_subset2$condition, seurat_subset2$cell_type)
if (any(cell_counts2 < 10)) {
    warning("Some condition-celltype combinations have very few cells (<10). Results may not be reliable.")
    print(cell_counts2)
} else {print("There are enough cells")}

# Set the normalized data
LayerData(seurat_subset2, assay = "RNA", layer = "data") <- as.matrix(expression_matrix[, colnames(seurat_subset2)])

# Join layers if you have multiple layers (v5 feature)
seurat_subset2[["RNA"]] <- JoinLayers(seurat_subset2[["RNA"]])


############################################################
# DIFFERENTIAL GENE EXPRESSION ANALYSIS - CELL TYPE SPECIFIC MAST TREATMENT 1 -----
############################################################

# Set the identity for comparison
Idents(seurat_subset1) <- seurat_subset1$condition

# Initialize list to store results for each cell type
dge_results1 <- list()
significant_results1 <- list()

# Perform MAST analysis for each cell type separately
for (celltype in target_celltypes1) {
    cat(paste0("\nAnalyzing ", celltype, " cells...\n"))
    
    # Subset to specific cell type
    celltype_subset <- subset(seurat_subset1, subset = cell_type == celltype)
    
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
            dge_results1[[celltype]] <- dge_mast
            
            # Filter significant genes
            significant_genes <- dge_mast[dge_mast$p_val_adj < 0.05 & abs(dge_mast$avg_log2FC) > 0.5, ]
            significant_results[[celltype]] <- significant_genes
            
            cat(paste("Total genes tested for", celltype, ":", nrow(dge_mast), "\n"))
            cat(paste("Significant genes for", celltype, ":", nrow(significant_genes), "\n"))
            
        }, error = function(e) {
            cat(paste("Error analyzing", celltype, ":", e$message, "\n"))
            dge_results1[[celltype]] <- NULL
            significant_results[[celltype]] <- NULL
        })
        
    } else {
        cat(paste("Insufficient cells for", celltype, "analysis. Skipping...\n"))
        dge_results1[[celltype]] <- NULL
        significant_results1[[celltype]] <- NULL
    }
}

# ============================================================================
# FILTER AND RANK RESULTS TREATMENT 1 -----
# ============================================================================

# Filter significant genes (using Wilcoxon results as example)
significant_genes_endocrine1 <- dge_results1$Endocrine[dge_results1$Endocrine$p_val_adj < 0.05 & abs(dge_results1$Endocrine$avg_log2FC) > 0.5, ]
significant_genes_tuft1 <- dge_results1$Tuft[dge_results1$Tuft$p_val_adj < 0.05 & abs(dge_results1$Tuft$avg_log2FC) > 0.5, ]

# Sort by adjusted p-value
significant_genes_endocrine1 <- significant_genes_endocrine[order(significant_genes_endocrine$p_val_adj), ]
significant_genes_tuft1 <- significant_genes_tuft[order(significant_genes_tuft$p_val_adj), ]


# ============================================================================
# VISUALIZATION TREATMENT 1 -----
# ============================================================================

# 1. Volcano plot
volcano_plot1 <- EnhancedVolcano(
    dge_results1$Tuft,
    lab = rownames(dge_results1$Tuft),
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

# 2. MA plot
ma_plot1 <- ggplot(dge_results1$Tuft, aes(x = (pct.1 + pct.2)/2, y = avg_log2FC)) +
    geom_point(aes(color = p_val_adj < 0.05), alpha = 0.6) +
    scale_color_manual(values = c("FALSE" = "grey", "TRUE" = "red")) +
    labs(
        title = "MA Plot: Treatment1 vs Control",
        x = "Average Expression (%)",
        y = "Log2 Fold Change",
        color = "Significant (p < 0.05)"
    ) +
    theme_minimal()

# ============================================================================
# SAVE RESULTS TREATMENT 1 -----
# ============================================================================

# Save all results
write.csv(dge_results1$Endocrine, "dge_treatment1_vs_control_mast_endocrine.csv", row.names = TRUE)

# Save significant genes only
write.csv(significant_genes_endocrine1, "significant_genes_treatment1_vs_control_endocrine.csv", row.names = TRUE)
write.csv(significant_genes_tuft1, "significant_genes_treatment1_vs_control_tuft.csv", row.names = TRUE)

# Save plots
ggsave("volcano_plot_treatment1_vs_control_tuft.pdf", volcano_plot1, width = 10, height = 8)
ggsave("ma_plot_treatment1_vs_control_tuft.pdf", ma_plot1, width = 10, height = 8)



############################################################
# DIFFERENTIAL GENE EXPRESSION ANALYSIS - CELL TYPE SPECIFIC MAST TREATMENT 2 -----
############################################################

# Set the identity for comparison
Idents(seurat_subset2) <- seurat_subset2$condition

# Initialize list to store results for each cell type
dge_results2 <- list()
significant_results2 <- list()

# Perform MAST analysis for each cell type separately
for (celltype in target_celltypes2) {
    cat(paste0("\nAnalyzing ", celltype, " cells...\n"))
    
    # Subset to specific cell type
    celltype_subset <- subset(seurat_subset2, subset = cell_type == celltype)
    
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
                ident.1 = "treatment2",      # Group of interest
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
            dge_results2[[celltype]] <- dge_mast
            
            # Filter significant genes
            significant_genes <- dge_mast[dge_mast$p_val_adj < 0.05 & abs(dge_mast$avg_log2FC) > 0.5, ]
            significant_results[[celltype]] <- significant_genes
            
            cat(paste("Total genes tested for", celltype, ":", nrow(dge_mast), "\n"))
            cat(paste("Significant genes for", celltype, ":", nrow(significant_genes), "\n"))
            
        }, error = function(e) {
            cat(paste("Error analyzing", celltype, ":", e$message, "\n"))
            dge_results2[[celltype]] <- NULL
            significant_results[[celltype]] <- NULL
        })
        
    } else {
        cat(paste("Insufficient cells for", celltype, "analysis. Skipping...\n"))
        dge_results2[[celltype]] <- NULL
        significant_results2[[celltype]] <- NULL
    }
}

# ============================================================================
# FILTER AND RANK RESULTS TREATMENT 2 -----
# ============================================================================

# Filter significant genes (using Wilcoxon results as example)
significant_genes_endocrine2 <- dge_results2$Endocrine[dge_results2$Endocrine$p_val_adj < 0.05 & abs(dge_results2$Endocrine$avg_log2FC) > 0.5, ]
significant_genes_tuft2 <- dge_results2$Tuft[dge_results2$Tuft$p_val_adj < 0.05 & abs(dge_results2$Tuft$avg_log2FC) > 0.5, ]

# Sort by adjusted p-value
significant_genes_endocrine2 <- significant_genes_endocrine[order(significant_genes_endocrine$p_val_adj), ]
significant_genes_tuft2 <- significant_genes_tuft[order(significant_genes_tuft$p_val_adj), ]


# ============================================================================
# VISUALIZATION TREATMENT 2 -----
# ============================================================================

# 1. Volcano plot
volcano_plot2 <- EnhancedVolcano(
    dge_results2$Tuft,
    lab = rownames(dge_results2$Tuft),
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
ma_plot2 <- ggplot(dge_results2$Tuft, aes(x = (pct.1 + pct.2)/2, y = avg_log2FC)) +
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
# SAVE RESULTS TREATMENT 2 -----
# ============================================================================

# Save all results
write.csv(dge_results2$Endocrine, "dge_treatment2_vs_control_mast_endocrine.csv", row.names = TRUE)

# Save significant genes only
write.csv(significant_genes_endocrine2, "significant_genes_treatment2_vs_control_endocrine.csv", row.names = TRUE)
write.csv(significant_genes_tuft2, "significant_genes_treatment2_vs_control_tuft.csv", row.names = TRUE)

# Save plots
ggsave("volcano_plot_treatment2_vs_control_tuft.pdf", volcano_plot2, width = 10, height = 8)
ggsave("ma_plot_treatment2_vs_control_tuft.pdf", ma_plot2, width = 10, height = 8)

