#!/usr/bin/env Rscript
# 10_cellchat_byrd_fgf2_cxcl8.R   (Stage F L-R analysis, perio)
#
# CellChat FGF + CXCL pathways on Byrd 2024 perio atlas, per disease state.
# Focus: FGF2-centric sender/receiver mapping (arterial/venule endothelial,
# fibroblast, pericyte) + CXCL8-centric (neutrophil not in 27-type list here,
# but helper T / mast / plasma / macrophage-equivalents present).
#
# Inputs:
#   data/processed/scrna/byrd_cellchat_input/{X_log.mtx, features.tsv,
#                                              barcodes.tsv, obs_meta.tsv}
# Outputs:
#   data/processed/scrna/cellchat_byrd_{normal,gingivitis,periodontitis}.rds
#   data/processed/scrna/cellchat_byrd_merged.rds
#   results/tables/cellchat_byrd_LR_pairs.tsv           (FGF+CXCL interactions in DB)
#   results/tables/cellchat_byrd_comm_strength.tsv       (net rows, all 3 states)
#   results/tables/cellchat_byrd_fgf2_cxcl8_focus.tsv    (LR = FGF2 or CXCL8 only)
#   results/figures/cellchat_byrd_{FGF,CXCL}_{normal,gingivitis,periodontitis}_circle.pdf
#   results/figures/cellchat_byrd_{FGF,CXCL}_heatmap.pdf
#   results/figures/cellchat_byrd_contribution.pdf

suppressPackageStartupMessages({
  library(CellChat); library(Matrix); library(data.table); library(ggplot2)
  library(patchwork); library(future)
})
options(future.globals.maxSize = 16 * 1024^3)
future::plan("sequential")
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

IN   <- "data/processed/scrna/byrd_cellchat_input"
FIG  <- "results/figures"
TAB  <- "results/tables"
PROC <- "data/processed/scrna"
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Load matrix + metadata ----
cat("=== Reading MM + metadata ===\n")
X    <- readMM(file.path(IN, "X_log.mtx"))            # genes × cells, log-normalized
feat <- readLines(file.path(IN, "features.tsv"))
bc   <- readLines(file.path(IN, "barcodes.tsv"))
meta <- fread(file.path(IN, "obs_meta.tsv"))
rownames(X) <- feat
colnames(X) <- bc
stopifnot(all(meta$cell_id == bc))
cat(sprintf("  X: %d genes × %d cells,  sparsity %.2f%%\n",
            nrow(X), ncol(X), 100 * Matrix::nnzero(X) / (nrow(X)*ncol(X))))

# CellChat wants class dgCMatrix
X <- as(X, "CsparseMatrix")

# ---- 2. Filter CellChatDB to FGF + CXCL pathways only ----
db_full <- CellChatDB.human
ix_full <- as.data.table(db_full$interaction)
ix_keep <- ix_full[pathway_name %in% c("FGF","CXCL")]
cat(sprintf("\n=== DB: keeping %d interactions in FGF+CXCL pathways (of %d total) ===\n",
            nrow(ix_keep), nrow(ix_full)))
print(ix_keep[, .(interaction_name, ligand, receptor, pathway_name)])

needed_complex <- unique(c(ix_keep$ligand, ix_keep$receptor))
needed_complex <- needed_complex[needed_complex %in% rownames(db_full$complex)]
db_small <- list(
  interaction = as.data.frame(ix_keep, row.names = ix_keep$interaction_name),
  complex     = db_full$complex[needed_complex, , drop = FALSE],
  cofactor    = db_full$cofactor,
  geneInfo    = db_full$geneInfo
)
rownames(db_small$interaction) <- ix_keep$interaction_name
fwrite(ix_keep, file.path(TAB, "cellchat_byrd_LR_pairs.tsv"), sep = "\t")

# Expand to gene list for subsetData
lr_genes <- unique(unlist(strsplit(
  paste(ix_keep$ligand, ix_keep$receptor, ix_keep$agonist,
        ix_keep$antagonist, ix_keep$co_A_receptor, ix_keep$co_I_receptor,
        sep = "_"), "_")))
lr_genes <- lr_genes[nzchar(lr_genes) & lr_genes != "NA"]
for (cx in intersect(lr_genes, rownames(db_full$complex))) {
  lr_genes <- union(lr_genes, as.character(na.omit(unlist(db_full$complex[cx, ]))))
}
lr_genes <- intersect(lr_genes, rownames(X))
cat(sprintf("  L-R genes present in X: %d  -> %s\n",
            length(lr_genes), paste(lr_genes, collapse=", ")))

# ---- 3. Build one CellChat per disease state ----
disease_levels <- sort(unique(as.character(meta$disease)))
cat(sprintf("\n=== Building CellChat for disease states: %s ===\n",
            paste(disease_levels, collapse=", ")))

run_one <- function(dx) {
  idx <- which(meta$disease == dx & !is.na(meta$cell_type) & nzchar(as.character(meta$cell_type)))
  cat(sprintf("\n--- %s: %d cells ---\n", dx, length(idx)))
  Xd <- X[, idx, drop = FALSE]
  md <- data.frame(group   = droplevels(factor(meta$cell_type[idx])),
                   samples = "sample1",
                   row.names = colnames(Xd))
  keep_ct <- names(which(table(md$group) >= 10))       # CellChat min.cells default
  if (length(keep_ct) < nlevels(md$group)) {
    cat(sprintf("  dropping %d cell types with <10 cells\n",
                nlevels(md$group) - length(keep_ct)))
    keep_cells <- as.character(md$group) %in% keep_ct
    Xd <- Xd[, keep_cells, drop = FALSE]
    md <- md[keep_cells, , drop = FALSE]
    md$group <- droplevels(md$group)
  }
  cat("  cell-type table:\n"); print(table(md$group))

  cc <- createCellChat(object = Xd, meta = md, group.by = "group")
  cc@DB <- db_small
  cc <- subsetData(cc, features = lr_genes)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cat(sprintf("  over-expressed LR pairs: %d\n", nrow(cc@LR$LRsig)))
  cc <- computeCommunProb(cc, population.size = TRUE, raw.use = TRUE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  saveRDS(cc, file.path(PROC, sprintf("cellchat_byrd_%s.rds", gsub(" ","_",dx))))
  cc
}

cc_list <- setNames(lapply(disease_levels, run_one), disease_levels)

# Make sure cell types align across the 3 objects for mergeCellChat to work.
# Use the UNION of cell types observed; any missing ones get lifted in.
all_ct <- sort(unique(unlist(lapply(cc_list, function(x) levels(x@idents)))))
cc_list <- lapply(cc_list, function(cc) liftCellChat(cc, group.new = all_ct))

cc_merged <- mergeCellChat(cc_list,
                           add.names     = names(cc_list),
                           cell.prefix   = TRUE)
saveRDS(cc_merged, file.path(PROC, "cellchat_byrd_merged.rds"))

# ---- 4. Extract communication tables ----
cat("\n=== Writing communication tables ===\n")
net_all <- rbindlist(
  lapply(names(cc_list), function(dx) {
    n <- subsetCommunication(cc_list[[dx]])
    if (!nrow(n)) return(NULL)
    setDT(n); n[, disease := dx]; n[]
  }),
  fill = TRUE)
fwrite(net_all, file.path(TAB, "cellchat_byrd_comm_strength.tsv"), sep = "\t")
cat(sprintf("  comm rows (all 3 states): %d\n", nrow(net_all)))

focus <- net_all[ligand %in% c("FGF2","CXCL8")]
fwrite(focus, file.path(TAB, "cellchat_byrd_fgf2_cxcl8_focus.tsv"), sep = "\t")
cat(sprintf("  FGF2/CXCL8 ligand-centric rows: %d\n", nrow(focus)))
cat("\n--- FGF2-centric (top 12 by prob) ---\n")
print(head(focus[ligand=="FGF2"][order(-prob)], 12)[, .(disease, source, target, interaction_name, prob, pval)])
cat("\n--- CXCL8-centric (top 12 by prob) ---\n")
print(head(focus[ligand=="CXCL8"][order(-prob)], 12)[, .(disease, source, target, interaction_name, prob, pval)])

# ---- 5. Plots ----
cat("\n=== Plotting ===\n")
plot_circle <- function(path, pw) {
  pdf(file.path(FIG, sprintf("cellchat_byrd_%s_circle.pdf", path)),
      width = 12, height = 4.5)
  par(mfrow = c(1,3), mar = c(1,1,2,1))
  for (dx in names(cc_list)) {
    pathways_present <- unique(
      subsetCommunication(cc_list[[dx]])$pathway_name %||% "")
    if (pw %in% pathways_present) {
      tryCatch({
        netVisual_aggregate(cc_list[[dx]], signaling = pw, layout = "circle",
                            edge.width.max = 8)
      }, error = function(e) {
        plot.new(); title(sprintf("%s\n%s: %s", pw, dx, conditionMessage(e)))
      })
      title(main = sprintf("%s — %s", pw, dx), cex.main = 1)
    } else {
      plot.new(); title(main = sprintf("%s — %s (no signal)", pw, dx))
    }
  }
  dev.off()
}
`%||%` <- function(a,b) if (is.null(a)||!length(a)) b else a
plot_circle("FGF",  "FGF")
plot_circle("CXCL", "CXCL")

# Heatmaps
for (pw in c("FGF","CXCL")) {
  pdf(file.path(FIG, sprintf("cellchat_byrd_%s_heatmap.pdf", pw)),
      width = 14, height = 5.5)
  par(mfrow = c(1,3))
  for (dx in names(cc_list)) {
    tryCatch({
      print(netVisual_heatmap(cc_list[[dx]], signaling = pw, color.heatmap = "Reds"))
    }, error = function(e) {
      plot.new(); title(sprintf("%s — %s: %s", pw, dx, conditionMessage(e)))
    })
  }
  dev.off()
}

# L-R contribution bars
for (pw in c("FGF","CXCL")) {
  pdf(file.path(FIG, sprintf("cellchat_byrd_%s_contribution.pdf", pw)),
      width = 10, height = 4)
  for (dx in names(cc_list)) {
    tryCatch({
      print(netAnalysis_contribution(cc_list[[dx]], signaling = pw) +
              ggtitle(sprintf("%s contribution — %s", pw, dx)))
    }, error = function(e) message("contrib ",pw,"/",dx,": ",conditionMessage(e)))
  }
  dev.off()
}

cat("\nDone. Artifacts in results/{tables,figures}/ and data/processed/scrna/\n")
