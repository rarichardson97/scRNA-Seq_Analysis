# Libraries needed for this work flow

library(dplyr)
library(Seurat)
library(patchwork)
library(loupeR)
library(scDblFinder)
library(SingleCellExperiment)

# - A. File upload and QC *per mouse* -

# --- A1. Upload files into r ---
# Load the h5 file that you downloaded from CellRanger using the file directory

raw <- Read10X_h5( #edit: Path name for raw .h5 file
                  )

# Initialize the Seurat object with the raw (non-normalized data)

raw <- CreateSeuratObject(counts = raw, 
                          project = #unique identifier,
                          min.cells = 3, min.features = 200)

# Add sample identifier to meta data

raw$sample <- #mouse number 
raw$strain <- #strain identifier
head(raw@meta.data, 5) #check

# --- A2. Raw Data Visualization ---
# Calculate the percent of mitochondrial RNA was in the sample before you start the QC  
  
raw[["percent.mt"]] <- PercentageFeatureSet(raw, pattern = "^mt-")
head(raw@meta.data, 5)

# Visualize your pre-QC data in a violin plot to inform your QC decisions and data quality

v_f <- VlnPlot(raw, features = "nFeature_RNA") + NoLegend()
v_c <- VlnPlot(raw, features = "nCount_RNA", log = TRUE) + NoLegend()
v_mt <- VlnPlot(raw, features = "percent.mt", y.max = 30) + NoLegend()
v_f + v_c + v_mt #save as "v_raw.pdf"

# Visualization of feature-feature relationships in a scatterplot
# nCount_RNA is exponential and nFeature_RNA is linear

raw1 <- FeatureScatter(raw, feature1 = "nFeature_RNA", 
                            feature2 = "percent.mt") 
                            + NoLegend()
raw2 <- FeatureScatter(raw, feature1 = "nCount_RNA", 
                            feature2 = "nFeature_RNA") 
                            + NoLegend()

raw1 + raw2 #save as "f_raw.pdf" 

# --- A3. QC Feature Subset ---
# Subset with nFeature_RNA to remove empty droplets and % MT < 5-15% to remove dying cells

qc <- subset(raw, subset = nFeature_RNA > 200 &
                           percent.mt < 10) # adjust these based on Vln and Feature Plots

sub1 <- FeatureScatter(qc, feature1 = "nFeature_RNA", 
                           feature2 = "percent.mt") 
                           + NoLegend()
sub2 <- FeatureScatter(qc, feature1 = "nCount_RNA", 
                           feature2 = "nFeature_RNA") 
                           + NoLegend()

sub1 + sub2 #save as "f_sub.pdf"

# --- A4. Doublet Removal ---
# Remove doublet droplets from the data set

sce <- as.SingleCellExperiment(raw)
sce <- scDblFinder(sce)
qc$doublet_class <- sce$scDblFinder.class
qc <- subset(qc, subset = doublet_class == "singlet")

dbl1 <- FeatureScatter(qc, feature1 = "nFeature_RNA", 
                           feature2 = "percent.mt") 
                           + NoLegend()
dbl2 <- FeatureScatter(qc, feature1 = "nCount_RNA", 
                           feature2 = "nFeature_RNA") 
                           + NoLegend()

dbl1 + dbl2 #save as "f_dbl.pdf"

# --- A5. Saving of Processed data ---

saveRDS(qc, file = #Edit: Unique path name for each sample
          )

#-------------------------------------------------------------------------------

# - B. Data Processing, Visualization, and Annotation *per strain* -

# --- B1. Marge Samples ---
s1 <- readRDS( #Edit: Path name for 1st sample
              )
sn <- readRDS( #Edit: do this for all sample that needed merged 
              )

sample_list <- c(s1, sn #do this for all samples
                 )
ms <- merge(sample_list[[1]], y = sample_list[-1], 
            project = #unique project identifier
              )

# --- B3. Normalization ---
# After completing the QC in Seurat you will need to normalize your data to remove 
# sequence depth variance errors.

ms <- NormalizeData(ms)

# Identify the top 2000 most variable features in the data set and visualize 

ms <- FindVariableFeatures(ms, selection.method = "vst", nfeature = 2000)
top10 <- head(VariableFeatures(ms), 10)
vf1 <- VariableFeaturePlot(ms)
vf2 <- LabelPoints(plot = vf1, points = top10, repel = TRUE)
vf1 + vf2 #save as "vf.pdf"

# Scale data gene expression through a linear reduction so the downstream clustering is primarily driven
# by highly expressed genes

ms <- ScaleData(ms)

# --- B4. Dimensional Reduction (PCA) ---
# This will help with the devolution of your overall data. PCA will compress the 
# large number gene expression to a set of "summary variables" that maximizes
# the standard deviation of between each cell in total population.

ms <- RunPCA(ms, features = VariableFeatures(object = ms))
                
# To visualize how much the the top genes apply to the PCA scoring of the cell

VizDimLoadings(ms, dim = 1:10, reduction = "pca")

# This visualizes how each cell fits along 2 PCA axis

DimPlot(ms, dim = c(1,2), reduction = "pca") + NoLegend()

# This visualized how each cell expresses the two sides of the loaded gene axis 

DimHeatmap(ms, dim = 1:8, cells = 500, balanced = TRUE)

# This visual will help you find which PCAs have the highest variance

elb <- ElbowPlot(ms, ndims = 30) #save as "elb30.pdf" 
elb #save as "elb30.pdf" 

# --- B5. Clustering ---
# After you make your PCA and have identified which ones to use for down stream 
# analysis, You need to cluster your cells based on closest neighbor in
# gene expression profile.

# Define the the K-nearest neighbor (KNN) in Euclidean distance of the PCA space.
# Then, find the shared nearest neighbor (SNN) to strength the relationships between
# the cells. The function below does both these steps.

ms <- FindNeighbors(ms, dim = 1:20)

# Cluster cells based on the KNN and weights applied by the SNN

ms <- FindClusters(ms, resolution = 0.5)
head(Idents(ms), 5)


# --- B6. UMAP ---
# After you complete your clustering, your data is processed enough to start
# visualization.
# UMAP will allow you to visibly identify clusters and similarity in gene 
# expression between clusters.

ms <- RunUMAP(ms, dim = 1:20)
umap <- DimPlot(ms, reduction = "umap", label = TRUE) + NoLegend()
umap #save as "umap.pdf"

mcl1 <- FeatureScatter(ms, feature1 = "nFeature_RNA", feature2 = "percent.mt") + NoLegend()
mcl2 <- FeatureScatter(ms, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + NoLegend()
mcl1 + mcl2 #save as "f_mcl.pdf"

# --- B7. Save file and Convert into Loupe ---
# Save file 

saveRDS(ms, file = #Edit: Unique path name for each merged data set
          )

# Convert Seurat Object to Loupe File

ms.jl <- JoinLayers(ms, assay = "RNA") #need to do this with merged samples before you create the Loupe
create_loupe_from_seurat(ms.jl, output_dir = #edit path
                              , output_name = #sample name
                               )

# Need to added the genes used for annotation for reference here

# --- B8. Adding Cell Identities ---
# After cell annotation in Loupe Browser:
# Add annotations into the seurat object

anno <- read.csv( #Edit: Path to your annotation file from Loupe Browser
                  )
ms <- readRDS( #Edit: Path name to previous saved merged file
                  )

ms$cell.type <- anno$anno[match(colnames(ms), anno$Barcode)]
head(ms@meta.data, 5) #check

umap <- DimPlot(ms, reduction = "umap", group.by = "cell.type", 
                label = TRUE, repel = TRUE)
umap #save as "umap_ct.pdf

saveRDS(ms, file = #Edit: path with the name of the merged data set
          )

#-------------------------------------------------------------------------------

# - C. Cell population subset and further annotation *per strain* -

# --- 1. Subset data based on cell type ---

ms <- readRDS( #Edit: Path name to previous saved original merged file
                  )
ms.ct <- subset(ms, subset = cell_type == #cell population of interest
                 )
head(ms.ct@meta.data, 5) #check

# --- 2. Identify the most variable features ---

ms.ct <- FindVariableFeatures(ms.ct, selection.method = "vst", nfeatures = 2000)
top10 <- head(VariableFeatures(ms.ct), 10)
vf1 <- VariableFeaturePlot(ms.ct)
vf2 <- LabelPoints(plot = vf1, points = top10, repel = TRUE)
vf1 + vf2 #save as "vf.pdf"

# --- 3. Run through the Scaling, Dimensional Reduction, and Clustering ---

ms.ct <- ScaleData(ms.ct)

ms.ct <- RunPCA(ms.ct)
elb <- ElbowPlot(ms.ct, ndims = 30) 
elb #save as "elb30.pdf" 

ms.ct <- FindNeighbors(ms.ct, dim = 1:20)
ms.ct <- FindClusters(ms.ct, resolution = 0.5)

# --- 4. UMAP ---

ms.ct <- RunUMAP(ms.ct, dim = 1:20)
umap <- DimPlot(ms.ct, reduction = "umap", label = TRUE) + NoLegend()
umap #save as "umap.pdf"

# --- 5. Save and Create Loupe ---

saveRDS(ms.ct, file = #Edit: Unique path name for subsetted data set
        )

# Convert Seurat Object to Loupe File

ms.ct.jl <- JoinLayers(ms.ct, assay = "RNA") #need to do this with merged samples before you create the Loupe
create_loupe_from_seurat(ms.ct.jl, output_dir = #Edit: Path name that matches the save before
                                 , output_name = #Edit: sample name
                          )

# --- 6. Adding Cell Identities ---
# After cell annotation in Loupe Browser:
# Change annotations in original seurat object

ct.anno <- read.csv( #Edit: Path name for annotation file from Loupe Browser
                    )
ms.ct <- readRDS( #Edit: Path name to previous saved subsetted file
                  )

ms.ct$cell.type <- ct.anno$
                   ct.anno # edit this by how annotation file name
                   [match(colnames(ms.ct), ct.anno$Barcode)] 
umap <- DimPlot(ms.ct, reduction = "umap", group.by = "cell.type", 
                label = TRUE, repel = TRUE)
umap #save as "umap_ct.pdf

saveRDS(ms.ct, file = #edit: Path name for subsetted data set
          )

# Change the B cell label of the original matrix to the new annotation 
ms$cell.type <- as.character(ms$cell.type)
idx <- match(colnames(ms), c.anno$Barcode)
has_label <- !is.na(idx)
ms$cell.type[has_label] <- as.character(c.anno$
                                        c.anno # edit this by how annotation file name
                                        [idx[has_label]])
head(ms@meta.data, 5) #check

umap <- DimPlot(ms, reduction = "umap", group.by = "cell_type")
umap #save as "umap_ct_b.pdf"

saveRDS(ms, file = #Edit: Path name for original merged data set
          )

#-------------------------------------------------------------------------------

# - D. Processing for full data set *all strains* -

# ---1. Marge Samples---

ms1 <- readRDS( #Edit: Path name for 1st data set
                )
msn <- readRDS( #Edit: do this for all data sets that needed merged 
                )

strain_list <- c(ms1, ms2)
mms <- merge(strain_list[[1]], y = strain_list[-1], 
            project = #project name
              )

# --- 2. Identify the most variable features ---

mms <- FindVariableFeatures(mms, selection.method = "vst", nfeature = 2000)
top10 <- head(VariableFeatures(mms), 10)
vf1 <- VariableFeaturePlot(mms)
vf2 <- LabelPoints(plot = vf1, points = top10, repel = TRUE)
vf1 + vf2 #save as "vf.pdf"

# --- 3. Run through the Scaling, Dimensional Reduction, and Clustering ---

mms <- ScaleData(mms)
mms <- RunPCA(mms, features = VariableFeatures(object = ms))
elb <- ElbowPlot(mms, ndims = 30) 
elb #save as "elb30.pdf" 

mms <- FindNeighbors(mms, dim = 1:20)
mms <- FindClusters(mms, resolution = 0.5)
head(Idents(ms), 5)

# --- 4. UMAP ---

mms <- RunUMAP(mms, dim = 1:20)
umap <- DimPlot(mms, reduction = "umap", group.by = "cell.type")
umap #save as "umap_ct.pdf"

# --- 5. Save file --- 

saveRDS(mms, file = #edit: Path name for complete data set
          )

# Convert Seurat Object to Loupe File

mms.jl <- JoinLayers(mms, assay = "RNA") #need to do this with merged samples before you create the Loupe
create_loupe_from_seurat(mms.jl, output_dir = #Edit: Path name that matches the save before
                           , output_name = #Edit: sample name
                          )

# Error?
# If create_loupe_from_seurat throws an error it maybe because there are some NAs
# and/or empty string labels "" in the cell_type annotation. This violates the Loupe formatting. 
# You need to remove these NAs with the set of code below.

#Quick Check to see if there are any blanks, empty strings, or NAs
x <- as.character(ms$cell.type)
sum(is.na(x))                         # NA labels
sum(x == "", na.rm = TRUE)            # empty-string labels
sum(trimws(x) == "", na.rm = TRUE)    # blank or white-space-only labels
table(x, useNA = "ifany") #check

# Replace these errors with "Unassigned"
x[is.na(x) | trimws(x) == ""] <- "Unassigned"
ms$cell.type <- x
table(x, useNA = "ifany") #check

# Can use this to fix any misspellings too
x[x == "basophils"] <- "basophil"
ms$cell.type <- x
table(x, useNA = "ifany") #check
