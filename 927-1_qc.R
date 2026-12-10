# Libraries needed for this work flow

library(dplyr)
library(Seurat)
library(patchwork)
library(scDblFinder)
library(SingleCellExperiment)

# --- 1. Upload files into r ---
# Load the h5 file that you downloaded from CellRanger using the file directory

raw <- Read10X_h5(
  "/Users/RARICH5/seema_rna_seq/sample_data/927-1/cell_ranger/filtered_feature_bc_matrix.h5" #edit dir
  )

# Initialize the Seurat object with the raw (non-normalized data)

raw <- CreateSeuratObject(counts = raw, 
                            project = "seema_rna_seq",  #edit this
                            min.cells = 3, min.features = 200)

# Add sample identifier to meta data

raw$sample <- "927-1" 
raw$strain <- "1"
head(raw@meta.data, 5)

# --- 2. Data QC ---
# Calculate the percent of mitochondrial RNA was in the sample before you start the QC  

raw[["percent.mt"]] <- PercentageFeatureSet(raw, pattern = "^mt-")
head(raw@meta.data, 5)

# Visualize your pre-QC data in a violin plot to inform your QC decisions and data quality

v_f <- VlnPlot(raw, features = "nFeature_RNA") + NoLegend()
v_c <- VlnPlot(raw, features = "nCount_RNA", log = TRUE) + NoLegend()
v_mt <- VlnPlot(raw, features = "percent.mt", y.max = 30) + NoLegend()
v_f + v_c + v_mt #save as "v_raw.pdf"

# Visualization of feature-feature relationships in a scatterplot
# nCount_RNA and nFeature_RNA should be linear

raw1 <- FeatureScatter(raw, feature1 = "nCount_RNA", feature2 = "percent.mt") + NoLegend()
raw2 <- FeatureScatter(raw, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + NoLegend()
raw1 + raw2 #save as "f_raw.pdf" 

# Subset with nFeature_RNA to remove empty droplets and % MT < 5-15% to remove dying cells

qc <- subset(raw, subset = nFeature_RNA > 200 &
               percent.mt < 10) # adjust these based on Vln and Feature Plots
sub1 <- FeatureScatter(qc, feature1 = "nFeature_RNA", feature2 = "percent.mt") + NoLegend()
sub2 <- FeatureScatter(qc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + NoLegend()
sub1 + sub2 #save as "f_sub.pdf"

# Remove doublet droplets from the data set

sce <- as.SingleCellExperiment(raw)
sce <- scDblFinder(sce)
qc$doublet_class <- sce$scDblFinder.class
qc <- subset(qc, subset = doublet_class == "singlet")

dbl1 <- FeatureScatter(qc, feature1 = "nFeature_RNA", feature2 = "percent.mt") + NoLegend()
dbl2 <- FeatureScatter(qc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + NoLegend()
dbl1 + dbl2 #save as "f_dbl.pdf"

# Convert your obj to a unique sample name
s2 <- qc  #edit the sample name

#Save file
saveRDS(s2, file = "/Users/RARICH5/seema_rna_seq/sample_data/927-1/qc/s2.rds")
