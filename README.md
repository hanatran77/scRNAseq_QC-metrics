# scRNAseq_QC-metrics
# Install libraries
remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')

# ── 1. LOAD REQUIRED LIBRARIES ────────────────────────────────────────────────
library(Seurat)
library(SeuratObject)
library(SoupX)
library(ggplot2)
library(DoubletFinder)
library(SoupX)
library(patchwork)
library(glmGamPoi)
library(clustree)
library(ggraph)
library(leidenbase)
library(dplyr)
library(stats)
library(base)
library(MAST)
library(Matrix)
library(S4Vectors)
library(SingleCellExperiment)
library(loupeR)
library(devtools)
library(usethis)
library(harmony)
library(Rcpp)

# ── Q2.1: LOAD CELL RANGER MATRIX AND EVALUATE QC DISTRIBUTIONS ──────────────
# Step 1: Extract the tar.gz archive if it hasn't been done manually
#untar("C:/Users/Hana/Desktop/Screening/data_scRNA/demo_feature_bc_matrix_filtered.tar.gz", exdir = "filtered_matrix")

# Step 2: Load sparse matrix files into R
raw_matrix <- Read10X(data.dir = "C:/Users/Hana/Desktop/Screening/data_scRNA/New folder/filtered_feature_bc_matrix/")

# Step 3: Initialize Seurat object
seurat_obj <- CreateSeuratObject(
  counts = raw_matrix, 
  project = "demo_scRNA", 
  min.cells = 3, 
  min.features = 200
)

# Step 4: Calculate Mitochondrial Content Percentage
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

# Step 5: Evaluate Distributions (Visualizing QC Metrics)
VlnPlot(
  seurat_obj, 
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
  ncol = 3, 
  pt.size = 0.1
)

#=========================================================================
# ── Q2.2: REMOVE CELL DEBRIS VIA DISTRIBUTION THRESHOLDS ────────────────────
seurat_obj <- subset(
  seurat_obj, 
  subset = nFeature_RNA > 200 & 
    nFeature_RNA < 2500 & 
    percent.mt < 10
)

# Generate scatter plot to confirm debris removal
FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "percent.mt")

# Force convert all metadata columns to flat atomic vectors (characters/numerics)
for(col_name in colnames(seurat_obj@meta.data)) {
  if (is.data.frame(seurat_obj@meta.data[[col_name]])) {
    # If a column is a nested data frame, extract its first column as a flat vector
    seurat_obj@meta.data[[col_name]] <- seurat_obj@meta.data[[col_name]][, 1]
  } else {
    # Flatten any list structures or complex attributes
    seurat_obj@meta.data[[col_name]] <- as.vector(seurat_obj@meta.data[[col_name]])
  }
}

#=========================================================================
# ── Q2.3: APPLY DOUBLETFINDER TO FLAGG MULTIPLETS ───────────────────────────
# Step 1: Pre-process Seurat Object (Required for DoubletFinder)
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:10)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
seurat_obj <- RunUMAP(seurat_obj, dims = 1:10)

# Step 2: pK Identification using modern Seurat-compatible functions
# Change 'paramSweep_v5' to 'paramSweep_v3' if you are using an older Seurat v4 layout
sweep.res.list <- paramSweep(seurat_obj, PCs = 1:10, sct = FALSE)
sweep.stats    <- summarizeSweep(sweep.res.list, GT = FALSE)
bcmvn          <- find.pK(sweep.stats)

# Extract the optimal pK value
optimal_pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))

# Step 3: Calculate Expected Doublet Rate (Assuming ~5% multiplet formation)
nExp_poi <- round(0.05 * nrow(seurat_obj@meta.data))

# Execute the main classification engine
seurat_obj <- doubletFinder(
  seurat_obj, 
  PCs = 1:10, 
  pN = 0.25, 
  pK = optimal_pK, 
  nExp = nExp_poi, 
  sct = FALSE,
  reuse.pANN = NULL  # <<< FIXED CRITICAL BUG HYPER-PARAMETER HERE
)

# ── EXTRACT RESULTS AND SUBSET ─────────────────────────────────────────────
# Grab the dynamically named classifications vector from your cell metadata
df_col <- grep("DF.classifications", colnames(seurat_obj@meta.data), value = TRUE)
print(table(seurat_obj@meta.data[[df_col]]))

# Retain the single cell fractions
seurat_obj <- subset(seurat_obj, cells = rownames(seurat_obj@meta.data[seurat_obj@meta.data[[df_col]] == "Singlet", ]))

#=========================================================================
# ── Q2.4: SOUPX PIPELINE (MANUAL CONTAMINATION FIX FOR SMALL ARRAYS) ─────────

# 1. Reload the pristine SoupX container layout
soup_parent_dir <- "C:/Users/Hana/Desktop/Screening/data_scRNA/New folder/"
sc_soup         <- load10X(soup_parent_dir)

# 2. Synchronize your Seurat clusters with the raw matrix labels
seurat_cells <- colnames(seurat_obj)
cluster_vals <- as.character(seurat_obj$seurat_clusters)
soup_cells   <- colnames(sc_soup$toc)

names(cluster_vals) <- seurat_cells

if (!all(soup_cells %in% seurat_cells)) {
  clean_soup_names <- gsub("-[0-9]+$", "", soup_cells)
  matched_idx <- match(clean_soup_names, seurat_cells)
  cluster_assignments <- cluster_vals[matched_idx]
  names(cluster_assignments) <- soup_cells
} else {
  cluster_assignments <- cluster_vals[match(soup_cells, seurat_cells)]
  names(cluster_assignments) <- soup_cells
}

cluster_assignments[is.na(cluster_assignments)] <- "Filtered_Or_Debris"
sc_soup <- setClusters(sc_soup, cluster_assignments)

# ── 3. MANUAL RHO OVERRIDE (BYPASSES DYNAMIC ARRAY ERROR) ───────────────────
# Manually sets ambient contamination to a standard 5% background rate
sc_soup <- setContaminationFraction(sc_soup, 0.05)

# 4. Clean the count matrix (subtract background soup molecules)
corrected_matrix <- adjustCounts(sc_soup, roundToInt = TRUE)

# 5. Extract and load the ambient-corrected matrix back into Seurat
surviving_cells <- intersect(colnames(seurat_obj), colnames(corrected_matrix))
seurat_obj      <- subset(seurat_obj, cells = surviving_cells)

corrected_assay <- CreateAssayObject(counts = corrected_matrix[, surviving_cells])
seurat_obj[["SoupX_Corrected"]] <- corrected_assay

# 6. Verify multi-assay structure
print("--- Final Verified Assays inside Seurat ---")
print(Assays(seurat_obj))

# 7. UMAP Plotting
# 1. Setup a 1-row, 2-column side-by-side plot area
par(mfrow = c(1, 2))

# 2. Plot Expression in the Raw Data Slot
DefaultAssay(seurat_obj) <- "RNA"
p1 <- FeaturePlot(seurat_obj, features = "ADIPOQ") + ggtitle("Expressed ADIPOQ in Raw Data (Ambient Noise)")

# 3. Plot Expression in the Cleaned SoupX Slot
DefaultAssay(seurat_obj) <- "SoupX_Corrected"
p2 <- FeaturePlot(seurat_obj, features = "ADIPOQ") + ggtitle("Expressed ADIPOQ in SoupX Cleaned")

# 4. Display them together
p1 + p2

#=========================================================================
# ── Q2.5: APPLY log-norm and SCT AND EVALUATE CORRELATION ────────────────────────

# 1. Compute Standard Log-Normalization
seurat_obj <- NormalizeData(seurat_obj, assay = "RNA", normalization.method = "LogNormalize")

# 2. Compute SCT Normalization (Saves results into a new 'SCT' assay slot)
seurat_obj <- SCTransform(seurat_obj, assay = "RNA", verbose = FALSE)

# 3. Extract matching expression matrices for common variable genes
common_genes <- intersect(VariableFeatures(seurat_obj, assay = "RNA"), 
                          VariableFeatures(seurat_obj, assay = "SCT"))

log_mat <- as.matrix(GetAssayData(seurat_obj, assay = "RNA", layer = "data")[common_genes, ])
sct_mat <- as.matrix(GetAssayData(seurat_obj, assay = "SCT", layer = "data")[common_genes, ])

# 4. Calculate cell-wise Spearman correlation coefficient
cell_correlations <- sapply(1:ncol(seurat_obj), function(i) {
  cor(log_mat[, i], sct_mat[, i], method = "spearman")
})

print(paste("Median Spearman Correlation between Log and SCT:", round(median(cell_correlations), 4)))

# Calculate mean and variance for Log-Normalized Data
log_means <- rowMeans(log_mat)
log_vars  <- apply(log_mat, 1, var)
df_log    <- data.frame(Mean = log_means, Variance = log_vars, Method = "Log-Normalized")

# Calculate mean and variance for SCTransform Residual Data
sct_means <- rowMeans(sct_mat)
sct_vars  <- apply(sct_mat, 1, var)
df_sct    <- data.frame(Mean = sct_means, Variance = sct_vars, Method = "SCTransform")

# Plot A: Log-Normalized show a heavy technical dependency curve
p1 <- ggplot(df_log, aes(x = Mean, y = Variance)) +
  geom_point(col = "deepskyblue3", alpha = 0.5) +
  geom_smooth(method = "gam", col = "red") +
  theme_minimal() + 
  ggtitle("Log-Normalized: Variance Depends on Mean")

# Plot B: SCTransform flattens the curve (variance is stabilized around 1)
p2 <- ggplot(df_sct, aes(x = Mean, y = Variance)) +
  geom_point(col = "darkorchid3", alpha = 0.5) +
  geom_smooth(method = "gam", col = "red") +
  theme_minimal() + 
  ggtitle("SCTransform: Variance Stabilized (Pearson Residuals)")

# Display side-by-side variance stabilization plots
print(p1 + p2)

#=========================================================================
# ── Q2.6: RUN PCA AND EVALUATE PC OPTIMIZATION ((Elbow plot & Cumulative variance) COMPARISON) ──────

# --- ASSAY 1: Run PCA independently for Log-Normalized Data ---
DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
seurat_obj <- ScaleData(seurat_obj, verbose = FALSE)
seurat_obj <- RunPCA(seurat_obj, reduction.name = "pca.rna", verbose = FALSE)

# --- ASSAY 2: Run PCA independently for SCTransform Data ---
DefaultAssay(seurat_obj) <- "SCT"
seurat_obj <- RunPCA(seurat_obj, reduction.name = "pca.sct", verbose = FALSE)

# ── EXTRACT DATA AND MATHEMATICALLY COMPUTE OVERROUNDS ───────────────────────

# RNA Calculations
stdevs_rna <- seurat_obj[["pca.rna"]]@stdev
pct_var_rna <- (stdevs_rna^2 / sum(stdevs_rna^2)) * 100
cum_var_rna <- cumsum(pct_var_rna)
optimal_pc_rna <- which(cum_var_rna >= 85)[1]

# SCT Calculations
stdevs_sct <- seurat_obj[["pca.sct"]]@stdev
pct_var_sct <- (stdevs_sct^2 / sum(stdevs_sct^2)) * 100
cum_var_sct <- cumsum(pct_var_sct)
optimal_pc_sct <- which(cum_var_sct >= 85)[1]

# ── GENERATE COMPARATIVE PLOTS ────────────────────────────────────────────────

df_plot <- data.frame(
  PC = rep(1:30, 2),
  Pct_Variance = c(pct_var_rna[1:30], pct_var_sct[1:30]),
  Cumulative_Variance = c(cum_var_rna[1:30], cum_var_sct[1:30]),
  Normalization = rep(c("Log-Normalized (RNA)", "SCTransform (SCT)"), each = 30)
)

# ── GENERATE COMPARATIVE PLOTS ────────────────────────────────────────────────

# Plot 1: Elbow Plot comparison
p_elbow_comp <- ggplot(df_plot, aes(x = PC, y = Pct_Variance, color = Normalization, group = Normalization)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_color_manual(values = c("deepskyblue3", "darkorchid3")) +
  labs(title = "Elbow Plot Comparison", x = "PC", y = "Variance Explained (%)") +
  theme_minimal() + theme(legend.position = "top")

# Plot 2: Cumulative variance comparison with threshold lines
p_cum_comp <- ggplot(df_plot, aes(x = PC, y = Cumulative_Variance, color = Normalization, group = Normalization)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  geom_hline(yintercept = 85, linetype = "dashed", color = "darkred") +
  geom_vline(xintercept = optimal_pc_rna, linetype = "dotted", color = "deepskyblue4", linewidth = 0.8) +
  geom_vline(xintercept = optimal_pc_sct, linetype = "dotted", color = "darkorchid4", linewidth = 0.8) +
  scale_color_manual(values = c("deepskyblue3", "darkorchid3")) +
  labs(title = "Cumulative Variance (85% Cutoff)", x = "PC", y = "Cumulative Variance (%)") +
  theme_minimal() + theme(legend.position = "top")

# Display the final optimization dashboard
print(p_elbow_comp + p_cum_comp)

# Final terminal summary report
cat(sprintf("Log-Normalized (RNA Assay) reaches 85%% variance at: PC %d\n", optimal_pc_rna))
cat(sprintf("SCTransform (SCT Assay) reaches 85%% variance at:    PC %d\n", optimal_pc_sct))

# ── Q2.6: RUN JACKSTRAW PERMUTATION STATISTICAL SIGNIFCANCE TEST ON LOG-NORM ─────────────

# 1. Force the active assay layer back to standard log-normalized data
DefaultAssay(seurat_obj) <- "RNA"

# 2. Re-scale the RNA layer explicitly to regenerate the missing scale.data matrix
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
seurat_obj <- ScaleData(seurat_obj, verbose = FALSE)

# 3. Compute default PCA reduction (overwriting the slot to satisfy the function check)
seurat_obj <- RunPCA(seurat_obj, reduction.name = "pca", verbose = FALSE)

# 4. Run the permutation simulation loop
seurat_obj <- JackStraw(
  seurat_obj, 
  num.replicate = 100, 
  dims = 15, 
  reduction = "pca", 
  verbose = FALSE
)

# 5. Score the permutations against the data matrix
seurat_obj <- ScoreJackStraw(seurat_obj, dims = 1:15, reduction = "pca")

# Generate your final statistical significance chart
JackStrawPlot(seurat_obj, dims = 1:15, reduction = "pca") +
  ggtitle("Strategy 2: JackStraw Statistical Significance Test on Log-Norm") +
  theme_minimal()

#=========================================================================
# ── Q2.7: RUN NON-LINEAR EMBDEDDINGS ON LOG-NORMALIZED (RNA) DATA ────────────

# 1. Force ensure the active assay is set to your log-normalized RNA slot
DefaultAssay(seurat_obj) <- "RNA"

# 2. Re-verify your default "pca" slot is using the RNA coordinates
# (This ensures RunTSNE and RunUMAP pull from log-normalized metrics)
seurat_obj <- RunPCA(seurat_obj, assay = "RNA", verbose = FALSE)

# 3. Define the optimized dimensions
optimized_dims <- 1:15

# 4. Compute t-SNE based on Log-Normalized PCA
seurat_obj <- RunTSNE(
  seurat_obj, 
  dims = optimized_dims, 
  reduction = "pca", 
  check_duplicates = FALSE
)

# 5. Compute UMAP based on Log-Normalized PCA
seurat_obj <- RunUMAP(
  seurat_obj, 
  dims = optimized_dims, 
  reduction = "pca", 
  verbose = FALSE
)

# ── 6. GENERATE VISUAL DASHBOARD ─────────────────────────────────────────────
p_tsne_log <- DimPlot(seurat_obj, reduction = "tsne", label = TRUE, label.size = 4) + 
  ggtitle("RNA (Log-Norm) ── t-SNE") +
  theme_minimal() + 
  theme(legend.position = "none")

p_umap_log <- DimPlot(seurat_obj, reduction = "umap", label = TRUE, label.size = 4) + 
  ggtitle("RNA (Log-Norm) ── UMAP") +
  theme_minimal()

# Print dashboard side-by-side
p_tsne_log + p_umap_log

# ── Q2.7:switch to SCT assay─────────────────────────────────────────────
# 1. Flip default switch to SCT assay
DefaultAssay(seurat_obj) <- "SCT"
seurat_obj <- RunPCA(seurat_obj, assay = "SCT", verbose = FALSE)

# 2. Run embeddings on the SCT layer
seurat_obj <- RunTSNE(seurat_obj, dims = 1:15, reduction = "pca", check_duplicates = FALSE)
seurat_obj <- RunUMAP(seurat_obj, dims = 1:15, reduction = "pca", verbose = FALSE)

# 3. Plot your new SCT layout
p_tsne_SCT <- DimPlot(seurat_obj, reduction = "tsne", label = TRUE, label.size = 4) + 
  ggtitle("SCT (SCTransform) ── t-SNE") +
  theme_minimal() + 
  theme(legend.position = "none")

p_umap_SCT <- DimPlot(seurat_obj, reduction = "umap", label = TRUE, label.size = 4) + 
  ggtitle("SCT (SCTransform) ── UMAP") +
  theme_minimal()

# Print dashboard side-by-side
p_tsne_SCT + p_umap_SCT

#=================================================================
# ── Q2.8: RESOLUTION SWEEP & CLUSTREE WORKFLOW ──────────────────────────────
# 1. Ensure your default assay is explicitly locked to your target normalization layer
# (You can use "RNA" or "SCT" depending on your preferred pipeline)
DefaultAssay(seurat_obj) <- "RNA"

# 2. Build the Shared Nearest Neighbor (SNN) graph using your optimized 15 PCs
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:15, verbose = FALSE)

# 3. Execute the Leiden Algorithm across a stepped gradient of resolutions
# Note: 'algorithm = 4' explicitly forces Seurat to use the Leiden method
seurat_obj <- FindClusters(
  seurat_obj, 
  resolution = seq(0.1, 1.2, by = 0.2), 
  algorithm = 4, 
  verbose = FALSE
)

# 4. Generate the Clustree Visualization
# This tracks exactly how individual cells split or shuffle as resolution increases
clustree(seurat_obj, prefix = "RNA_snn_res.") +
  ggtitle("Leiden Clustering Resolution Optimization Tree (LogNorm)")

# # ── Q2.8: Simply flip the default assay switch to SCT
DefaultAssay(seurat_obj) <- "SCT"

# 2. Re-run PCA on the SCT slot to make sure the active "pca" reduction is SCT-based
seurat_obj <- RunPCA(seurat_obj, assay = "SCT", verbose = FALSE)

# 3. Build the network graph using SCT coordinates
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:15, verbose = FALSE)

# 4. Run the clustering sweep (algorithm = 4 ensures Leiden)
seurat_obj <- FindClusters(
  seurat_obj, 
  resolution = seq(0.1, 1.2, by = 0.2), 
  algorithm = 4, 
  verbose = FALSE
)

# 5. Plot the tree using the SCT prefix flag
clustree(seurat_obj, prefix = "SCT_snn_res.") +
  ggtitle("Leiden Clustering Optimization Tree (SCTransform)")

# 3. Plot your new SCT/RNA layout
clutree_SCT <- clustree(seurat_obj, prefix = "SCT_snn_res.") + 
  ggtitle("SCTransform ── Clustree") +
  theme_minimal() + 
  theme(legend.position = "none")

clustree_log <- clustree(seurat_obj, prefix = "RNA_snn_res.") + 
  ggtitle("LogNorm ── Clustree") +
  theme_minimal()

# Print dashboard side-by-side
clutree_SCT + clustree_log

#===============================================================================
# ── Q2.9: DIFFERENTIAL MARKER IDENTIFICATION VIA MAST ────────────────────────

# 1. Force ensure your active assay environment is log-normalized RNA
DefaultAssay(seurat_obj) <- "RNA"

# 2. Lock in your optimized cell identities (Using your resolution 0.5 communities)
Idents(seurat_obj) <- seurat_obj$RNA_snn_res.0.5

# 3. Execute FindAllMarkers using the MAST Hurdle GLM engine
mast_cluster_markers <- FindAllMarkers(
  seurat_obj,
  assay = "RNA",            # MAST mathematically requires log-normalized input data
  only.pos = TRUE,          # Isolate only upregulated markers
  min.pct = 0.25,           # Minimum cellular detection threshold rate
  logfc.threshold = 0.25,   # Minimum log-fold scale threshold
  test.use = "MAST",        # can switch wilcox, t, MAST or bimod for different algorithms
  verbose = FALSE
  )

# ── 4. EXTRACT HIGHEST-CONFIDENCE TARGETS ────────────────────────────────────
# Group by cluster and extract the top 10 markers based on MAST fold change
top10_mast_markers <- mast_cluster_markers %>% 
  group_by(cluster) %>% 
  top_n(n = 10, wt = avg_log2FC)

print(top10_mast_markers[, c("cluster", "gene", "avg_log2FC", "p_val_adj")])

# ── FIX STEP A: EXTRACT THE PURE TEXT VECTOR FOR PLOTTING ───────────────────
# Pull out just the 'gene' text column and discard duplicates
genes_for_heatmap <- unique(top10_mast_markers$gene)

# 5. Mandatory Step: Scale ONLY your top marker genes in the RNA assay
seurat_obj <- ScaleData(seurat_obj, features = genes_for_heatmap, verbose = FALSE)

# 6. Generate the Leiden-based Heatmap
# Replaced 'orig' with 'features' and passed the clean text vector
DoHeatmap(
  object = seurat_obj, 
  features = genes_for_heatmap, # <<< CORRECT PARAMETER AND VARIABLE
  assay = "RNA",
  slot = "scale.data", 
  size = 3,            # Font size slightly smaller so 10 genes per cluster fit nicely
  angle = 45           
) + 
  scale_fill_gradientn(colors = c("blue", "white", "red")) + 
  ggtitle("Leiden Cluster Diagnostic Marker Expression Profiles")

#===============================================================================
# ── Q2.10: File conversions ────────────────────────MEX files

# 1. Create a dedicated output subdirectory folder on your machine
export_dir <- "C:/Users/Hana/Desktop/Screening/data_scRNA/MEX_Export_Output/"
if(!dir.exists(export_dir)) dir.create(export_dir, recursive = TRUE)

# 2. Extract the raw or normalized count data layers from Seurat
counts_matrix <- GetAssayData(seurat_obj, assay = "RNA", layer = "counts")

# 3. Write out the primary matrix file in Matrix Market (.mtx) format
writeMM(obj = counts_matrix, file = paste0(export_dir, "matrix.mtx"))

# 4. Write out the matching barcode identifiers (Columns)
write.table(
  data.frame(Barcode = colnames(seurat_obj)), 
  file = paste0(export_dir, "barcodes.tsv"), 
  col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t"
)

# 5. Write out the matching gene features (Rows)
write.table(
  data.frame(Ensembl = rownames(seurat_obj), Symbol = rownames(seurat_obj)), 
  file = paste0(export_dir, "features.tsv"), 
  col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t"
)
print(paste("MEX Files successfully generated inside:", export_dir))

# ── Q2.10: EXPORT FORMAT 2: BIOCONDUCTOR SINGLECELLEXPERIMENT CONTAINER ─────────────

# Seamlessly convert and re-map the Seurat structures to Bioconductor layout
sce_object <- as.SingleCellExperiment(seurat_obj, assay = "RNA")
# Verify the object structure prints cleanly to the terminal
print(sce_object)
# Permanently save the object as a physical file on disk
saveRDS(sce_object, file = "C:/Users/Hana/Desktop/Screening/data_scRNA/demo_SingleCellExperiment.rds")

# ── EXPORT FORMAT 3: 10X GENOMICS LOUPE BROWSER INTERACTIVE FILE ─────────────

# Generate the physical .cloupe binary session file
# This converts your active UMAP coordinates and clusters into Loupe layers
create_loupe_from_seurat(
  obj = seurat_obj, 
  output_dir = "C:/Users/Hana/Desktop/Screening/data_scRNA/",
  output_name = "demo_interactive_loupe_session"
)

#===============================================================================
# ── Q3.2: CELL CYCLE ASSESSMENT ON SCTRANSFORM OBJECT ────────────────────────

# 1. Force your default assay back to RNA to calculate raw baseline cell cycle scores
# (CellCycleScoring mathematically prefers raw or log-normalized values over Pearson residuals)
DefaultAssay(seurat_obj) <- "RNA"

# Load the gene arrays
s_genes   <- cc.genes.updated.2019$s.genes
g2m_genes <- cc.genes.updated.2019$g2m.genes

# 2. Run the scoring step on the RNA layer
seurat_obj <- CellCycleScoring(
  object = seurat_obj, 
  s.features = s_genes, 
  g2m.features = g2m_genes, 
  assay = "RNA"
)
print("--- Baseline Cell Cycle Phase Counts ---")
print(table(seurat_obj$Phase))

# 3. FIXED: Re-run SCTransform on the RNA assay and inject regression models
# (This saves the cycle-cleared Pearson residuals back into a clean SCT assay)
seurat_obj <- SCTransform(
  object = seurat_obj, 
  assay = "RNA",
  vars.to.regress = c("S.Score", "G2M.Score"),
  verbose = FALSE
)

# 4. FIXED: Set default assay explicitly to SCT so PCA pulls from the new residuals
DefaultAssay(seurat_obj) <- "SCT"

# 5. FIXED: Recalculate PCA with an explicit unique reduction key to avoid name collisions
seurat_obj <- RunPCA(
  object = seurat_obj, 
  assay = "SCT",
  reduction.name = "pca.sct_cc_clean",
  reduction.key = "pcasctcc_",        # <<< FIXES THE LOOKUP KEY COLLISION WARNING
  verbose = FALSE
)

# 6. Plot the fully corrected visual coordinates
DimPlot(
  object = seurat_obj, 
  reduction = "pca.sct_cc_clean", 
  group.by = "Phase"
) + 
  ggtitle("SCTransform PCA: Cell Cycle Bias Erased") +
  theme_minimal()



