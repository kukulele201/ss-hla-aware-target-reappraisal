#!/usr/bin/env Rscript
# 02_cellchat_tier1_LR.R
# Stage B — Ligand-receptor analysis for Tier-1+2 MR candidates in HNSCC scRNA.
# We filter CellChatDB to the communication pairs that involve any of our
# target genes (as ligand OR receptor OR cofactor), then run CellChat pathway
# inference on GSE234933 (primary) or GSE103322 (fallback).
#
# Biology priors:
#   - AGER is the RAGE receptor; its CellChatDB ligands include S100s, HMGB1.
#   - HLA-E is the ligand for CD94-NKG2A on NK cells (MHC-I immune checkpoint).
#   - HLA-DRB5 is part of MHC-II; ligand complex with DRA presenting to CD4.
#   - FKBPL — limited L-R data; check for CD44 pathway.
#
# Output:
#   results/tables/cellchat_tier1_LR_pairs.tsv         (relevant L-R pairs)
#   results/tables/cellchat_tier1_comm_strength.tsv    (per-pathway cell-cell)
#   results/figures/FigS_cellchat_tier1_LR.{pdf,png}   (circle/heatmap)

suppressPackageStartupMessages({
  library(data.table); library(Seurat); library(CellChat); library(ggplot2)
})
# Raise cap for future-globals so identifyOverExpressedGenes can ship closures
# that reference the ~3 GB log-normalized matrix
options(future.globals.maxSize = 16 * 1024^3)
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))

TIER1 <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")
TIER2 <- c("HLA-DRB5","ALDH2")
TARGETS <- unique(c(TIER1, TIER2, "HLA-DRA"))  # include DRA as MHC-II proxy
cat("Targets:", paste(TARGETS, collapse=", "), "\n")

# --- 1. Filter CellChatDB to pairs that involve any target ---
cat("Loading CellChatDB.human...\n")
db <- CellChatDB.human
pairs <- as.data.table(db$interaction)
# genes from ligand/receptor columns in the DB
gene_in_pair <- function(pair_row) {
  tok <- unlist(strsplit(paste(pair_row$ligand, pair_row$receptor,
                               pair_row$agonist, pair_row$antagonist,
                               pair_row$co_A_receptor, pair_row$co_I_receptor,
                               sep = "_"), "_"))
  any(toupper(TARGETS) %in% toupper(tok))
}
pairs[, target_hit := sapply(seq_len(.N), function(i) gene_in_pair(pairs[i]))]
pairs_hit <- pairs[target_hit == TRUE]
cat(sprintf("CellChatDB total pairs: %d ; Tier-1/2 relevant: %d\n",
            nrow(pairs), nrow(pairs_hit)))
fwrite(pairs_hit, "results/tables/cellchat_tier1_LR_pairs.tsv", sep = "\t")
# Pathway summary
cat("\nRelevant CellChat pathways:\n")
print(pairs_hit[, .(n_pairs = .N), by = pathway_name][order(-n_pairs)])

# --- 2. Choose source dataset (Seurat obj) ---
CANDIDATES <- c(
  "data/processed/scrna/gse234933_seurat.rds",
  "/data/sequencing/hnscforgemini/data/processed/gse234933_seurat.rds",
  "/data/sequencing/hnscforgemini/data/processed/scrna_processed.rds"  # SCE
)
src <- CANDIDATES[file.exists(CANDIDATES)][1]
if (is.na(src)) {
  cat("\n[WARN] No pre-processed Seurat found. Run 01a_gse234933_preprocess.R first.\n")
  cat("  Wrote relevant L-R pairs table only. Exiting.\n"); quit(save="no")
}
cat(sprintf("\nUsing source object: %s\n", src))
obj <- readRDS(src)
if (inherits(obj, "Seurat")) {
  # cell type column — prefer pre-annotated major_state or subclustering
  ct_col <- NULL
  for (cc in c("major_state","cell_type","celltype","subclustering")) {
    if (cc %in% colnames(obj@meta.data)) { ct_col <- cc; break }
  }
  if (is.null(ct_col)) stop("no cell-type column found in Seurat meta")
  cat("  cell-type column:", ct_col,"\n"); print(table(obj@meta.data[[ct_col]]))
  labels <- as.character(obj@meta.data[[ct_col]])
  data.input <- tryCatch(GetAssayData(obj, layer = "data"),
                         error = function(e) GetAssayData(obj, slot = "data"))
  keep_cells <- !is.na(labels) & nzchar(labels)
  if (any(!keep_cells)) {
    cat(sprintf("  dropping %d cells with missing major_state\n", sum(!keep_cells)))
    data.input <- data.input[, keep_cells, drop = FALSE]
    labels <- labels[keep_cells]
  }
  meta <- data.frame(group = droplevels(factor(labels)),
                     samples = "sample1",
                     row.names = colnames(data.input))
} else if (inherits(obj, "list") && inherits(obj$data, "SingleCellExperiment")) {
  sce <- obj$data
  labels <- as.character(sce$cell_type)
  data.input <- SummarizedExperiment::assay(sce, "logcounts")
  meta <- data.frame(group = labels, row.names = colnames(sce))
} else stop("unexpected object class")

# --- 3. Run CellChat ---
cc <- createCellChat(object = data.input, meta = meta, group.by = "group")

# Restrict the CellChatDB to the 11 pairs (and their complexes) that contain any
# Tier-1/2 gene. This slashes the scan scope for identifyOverExpressedInteractions.
# Complex definitions referenced by ligand/receptor names must be retained.
interact_hit <- as.data.frame(pairs_hit)
rownames(interact_hit) <- interact_hit$interaction_name
needed_complex <- unique(c(interact_hit$ligand, interact_hit$receptor))
needed_complex <- needed_complex[needed_complex %in% rownames(db$complex)]
db_small <- list(
  interaction = interact_hit,
  complex     = db$complex[needed_complex, , drop = FALSE],
  cofactor    = db$cofactor,
  geneInfo    = db$geneInfo
)
cc@DB <- db_small

# Restrict features to the LR genes (ligand+receptor+cofactors of hit pairs);
# this makes identifyOverExpressedGenes O(few genes × cells) instead of all genes.
lr_genes <- unique(unlist(strsplit(
  paste(interact_hit$ligand, interact_hit$receptor,
        interact_hit$agonist, interact_hit$antagonist,
        interact_hit$co_A_receptor, interact_hit$co_I_receptor, sep = "_"), "_")))
lr_genes <- lr_genes[nzchar(lr_genes) & lr_genes != "NA"]
# Expand complex names to their subunit genes via db$complex
for (cx in intersect(lr_genes, rownames(db$complex))) {
  lr_genes <- union(lr_genes, as.character(na.omit(unlist(db$complex[cx, ]))))
}
lr_genes <- intersect(lr_genes, rownames(data.input))
cat(sprintf("  restricting to %d L-R genes: %s\n", length(lr_genes),
            paste(head(lr_genes, 20), collapse = ", ")))
cc <- subsetData(cc, features = lr_genes)
future::plan("sequential")  # sequential avoids 3GB globals-transfer error
cc <- identifyOverExpressedGenes(cc)
cc <- identifyOverExpressedInteractions(cc)
cc <- computeCommunProb(cc, population.size = TRUE)
cc <- filterCommunication(cc, min.cells = 10)
cc <- computeCommunProbPathway(cc)
cc <- aggregateNet(cc)

# Save
saveRDS(cc, "data/processed/scrna/cellchat_tier1.rds")

# Extract communication strength matrix
net <- subsetCommunication(cc)
setDT(net)
# Filter to pathways involving our targets (using the LR gene names)
net_hit <- net[interaction_name %in% pairs_hit$interaction_name |
               pathway_name   %in% unique(pairs_hit$pathway_name)]
fwrite(net_hit, "results/tables/cellchat_tier1_comm_strength.tsv", sep = "\t")
cat(sprintf("\nComm rows (any cell-pair): %d ; tier-relevant: %d\n",
            nrow(net), nrow(net_hit)))

# --- 4. Plot top pathways ---
path_top <- head(pairs_hit[, .(n_pairs = .N), by = pathway_name][order(-n_pairs)]$pathway_name, 6)
pdf("results/figures/FigS_cellchat_tier1_LR.pdf", width = 7, height = 6)
for (pw in path_top) {
  tryCatch({
    netVisual_aggregate(cc, signaling = pw, layout = "circle")
    title(main = pw)
  }, error = function(e) message("  plot ", pw, " failed: ", conditionMessage(e)))
}
dev.off()
cat("Saved FigS_cellchat_tier1_LR.pdf\n")
