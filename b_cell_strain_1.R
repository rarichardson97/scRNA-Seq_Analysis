library(dplyr)
library(Seurat)
library(patchwork)
library(loupeR)

# Upload File

ms_1 <- readRDS("/Users/RARICH5/seema_rna_seq/sample_data/merged/strain_1/ms_1.rds")

# --- 1. Subset data based on cell type ---

b_ms <- subset(ms_1, subset = cell_type == "b")
head(b_ms_1@meta.data, 5) #check to make sure this was done correctly

# --- 2. Identify the most variable features ---

b_ms <- FindVariableFeatures(b_ms, selection.method = "vst", nfeatures = 2000)
top10 <- head(VariableFeatures(b_ms), 10)
vf1 <- VariableFeaturePlot(b_ms)
vf2 <- LabelPoints(plot = vf1, points = top10, repel = TRUE)
vf1 + vf2 #save as "vf.pdf"

# --- 3. Run through the Scaling, Dimensional Reduction, and Clustering ---

b_ms <- ScaleData(b_ms)

b_ms <- RunPCA(b_ms)
elb <- ElbowPlot(b_ms, ndims = 30) 
elb #save as "elb30.pdf" 

b_ms <- FindNeighbors(b_ms, dim = 1:20)
b_ms <- FindClusters(b_ms, resolution = 0.5)

# --- 4. UMAP ---

b_ms <- RunUMAP(b_ms, dim = 1:20)
umap <- DimPlot(b_ms, reduction = "umap", label = TRUE) + NoLegend()
umap #save as "umap.pdf"

# --- 5. Save and Create Loupe ---

saveRDS(b_ms, file = "/Users/RARICH5/seema_rna_seq/sample_data/merged/strain_1/b_cell/b_cell_1.rds")

# Convert Seurat Object to Loupe File

b_ms_jl <- JoinLayers(b_ms, assay = "RNA") #need to do this with merged samples before you create the Loupe
create_loupe_from_seurat(ms_jl, output_dir = "/Users/RARICH5/seema_rna_seq/sample_data/merged/strain_1/b_cell", 
                         output_name = "b_cell_1", force = TRUE)

# --- 6. Adding Cell Identities ---
# After cell annotation in Loupe Browser:
# Change annotations in original seurat object (ms_1)

b_anno <- read.csv("/Users/RARICH5/seema_rna_seq/sample_data/merged/strain_1/b_cell/b_anno.csv")

b_ms <- readRDS("/Users/RARICH5/seema_rna_seq/sample_data/merged/strain_1/b_cell/b_cell_1.rds")
b_ms$cell_type <- b_anno$b_anno[match(colnames(b_ms), b_anno$Barcode)]
umap <- DimPlot(b_ms, reduction = "umap", group.by = "cell_type", 
                label = TRUE, repel = TRUE)
umap #save as "umap_ct.pdf

saveRDS(b_ms, file = "/Users/RARICH5/seema_rna_seq/sample_data/merged/strain_1/b_cell/b_cell_1.rds")

# Change the B cell label of the original matrix to the new annotation 
ms_1$cell_type <- as.character(ms_1$cell_type)
idx <- match(colnames(ms_1), b_anno$Barcode)
has_label <- !is.na(idx)
ms_1$cell_type[has_label] <- as.character(b_anno$b_anno[idx[has_label]])
head(ms_1@meta.data, 5)

umap <- DimPlot(ms_1, reduction = "umap", group.by = "cell_type")
umap #save as "umap_ct_b.pdf"

saveRDS(ms_1, file = "/Users/RARICH5/seema_rna_seq/sample_data/merged/strain_1/ms_1.rds")
