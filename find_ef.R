ef_anno <- read.csv("/Users/RARICH5/seema_rna_seq/sample_data/merged/strain_1/b_cell/ef_anno.csv")
ef_ms_1 <- readRDS("/Users/RARICH5/seema_rna_seq/sample_data/merged/strain_1/b_cell/b_cell_1.rds")
ef_ms_1$cell_type_ef <- ef_anno$ef.idk[match(colnames(ef_ms_1), ef_anno$Barcode)]
umap_ef <- DimPlot(ef_ms_1, reduction = "umap", group.by = "cell_type_ef", 
                label = TRUE, repel = TRUE)

umap_ef

ef_check <- list( cycling = c("Dtl", "Uhrf1", "Hells", "Mcm3", "Mki67", "Top2a"), # cycling
                  b.pc = c("Irf4", "Prdm1", "Xbp1", "Sdc1", "Jchain"),            # plasma commitment
                  b.act = c("Myc", "Cd69", "Cd83", "Nr4a1", "Nfkbid"),   # activation / positioning
                  b.gc = c("Bcl6", "S1pr2", "Gcsam", "Cxcr4", "Aicda"),           # GC
                  Ig.iso = c("Ighm", "Ighg1", "Ighg2c", "Ighg2b", "Ighg3"),                   # isotype
                  b.cell = c("Cd19", "Cd79a", "Cd79b")                            # B cell identity
                  )

sub_ef <- subset(ef_ms_1, subset = cell_type_ef == c("act", "gc", "unk"))

DotPlot(ef_ms_1, features = ef_check, group.by = "cell_type_ef") + RotatedAxis()

sub_ef <- subset(ef_ms_1, subset = cell_type_ef %in% c("act", "gc", "unk"))
DotPlot(sub_ef, features = ef_check, dot.scale = 15, 
        group.by = "cell_type_ef", scale = FALSE) + RotatedAxis()

saveRDS(ef_ms_1, file = "/Users/RARICH5/seema_rna_seq/sample_data/merged/b_cell/b.ef/ef_1.rds")

ef_ms_1 <- readRDS("/Users/RARICH5/seema_rna_seq/sample_data/merged/b_cell/b.ef/ef_1.rds")

x <- as.character(ef_ms_1$cell_type_ef)
table(x, useNA = "ifany")
