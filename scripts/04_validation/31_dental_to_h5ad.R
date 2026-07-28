## 只读 dental atlas RDS, 导出 lognorm 稀疏矩阵 + 基因 + 细胞元数据 (供 Python 组 h5ad)
suppressMessages({library(Seurat); library(Matrix)})
o <- readRDS("/home/xu2/NEWpdl_scrna_project/output/annotation/dental_atlas_annotated_v3.rds")
DefaultAssay(o) <- "RNA"
o <- NormalizeData(o, verbose=FALSE)
D <- GetAssayData(o, assay="RNA", layer="data")   # genes x cells, lognorm
cat("matrix:", nrow(D), "genes x", ncol(D), "cells\n")
md <- o@meta.data
keep <- !is.na(md[["consensus_broad"]])
D <- D[, keep]; md <- md[keep,]
cat("after NA filter:", ncol(D), "cells\n")
od <- "results/scdrs_perio/dental"
Matrix::writeMM(D, file.path(od,"data.mtx"))
writeLines(rownames(D), file.path(od,"genes.txt"))
writeLines(colnames(D), file.path(od,"barcodes.txt"))
write.csv(data.frame(barcode=colnames(D),
                     consensus_broad=as.character(md[["consensus_broad"]]),
                     consensus_fine=as.character(md[["consensus_fine"]]),
                     tissue=as.character(md[["tissue"]]),
                     n_genes=md[["nFeature_RNA"]]),
          file.path(od,"obs.csv"), row.names=FALSE)
cat("exported to", od, "\n")
