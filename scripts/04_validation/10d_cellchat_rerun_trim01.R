#!/usr/bin/env Rscript
# 10d_cellchat_rerun_trim01.R — rerun CellChat per disease with
# type="truncatedMean" trim=0.1 instead of default triMean (which requires
# >=25% of cells to express the gene — too strict for moderate-abundance
# ligands like FGF2 that sit at ~21-28% in the top cell type per Stage F
# dotplot).
#
# This outputs a parallel set of results/tables/cellchat_byrd_trim01_*.tsv
# so we can compare the two thresholds side by side for FGF2 and CXCL8.

suppressPackageStartupMessages({
  library(CellChat); library(Matrix); library(data.table); library(ggplot2)
  library(future)
})
options(future.globals.maxSize = 16 * 1024^3)
future::plan("sequential")
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

IN  <- "data/processed/scrna/byrd_cellchat_input"
TAB <- "results/tables"
FIG <- "results/figures"
PROC <- "data/processed/scrna"

X    <- as(readMM(file.path(IN, "X_log.mtx")), "CsparseMatrix")
feat <- readLines(file.path(IN, "features.tsv"))
bc   <- readLines(file.path(IN, "barcodes.tsv"))
meta <- fread(file.path(IN, "obs_meta.tsv"))
rownames(X) <- feat; colnames(X) <- bc

db_full <- CellChatDB.human
ix_keep <- as.data.table(db_full$interaction)[pathway_name %in% c("FGF","CXCL")]
needed_complex <- intersect(unique(c(ix_keep$ligand, ix_keep$receptor)),
                            rownames(db_full$complex))
db_small <- list(
  interaction = as.data.frame(ix_keep, row.names = ix_keep$interaction_name),
  complex     = db_full$complex[needed_complex, , drop = FALSE],
  cofactor    = db_full$cofactor,
  geneInfo    = db_full$geneInfo
)
rownames(db_small$interaction) <- ix_keep$interaction_name

lr_genes <- unique(unlist(strsplit(
  paste(ix_keep$ligand, ix_keep$receptor, ix_keep$agonist,
        ix_keep$antagonist, ix_keep$co_A_receptor, ix_keep$co_I_receptor,
        sep = "_"), "_")))
lr_genes <- lr_genes[nzchar(lr_genes) & lr_genes != "NA"]
for (cx in intersect(lr_genes, rownames(db_full$complex)))
  lr_genes <- union(lr_genes,
                    as.character(na.omit(unlist(db_full$complex[cx, ]))))
lr_genes <- intersect(lr_genes, rownames(X))
cat(sprintf("L-R genes in X: %d\n", length(lr_genes)))

run_one <- function(dx) {
  idx <- which(meta$disease == dx & !is.na(meta$cell_type) &
               nzchar(as.character(meta$cell_type)))
  Xd <- X[, idx]
  md <- data.frame(group   = droplevels(factor(meta$cell_type[idx])),
                   samples = "sample1",
                   row.names = colnames(Xd))
  keep_ct <- names(which(table(md$group) >= 10))
  keep_cells <- as.character(md$group) %in% keep_ct
  Xd <- Xd[, keep_cells]; md <- md[keep_cells, , drop = FALSE]
  md$group <- droplevels(md$group)

  cc <- createCellChat(object = Xd, meta = md, group.by = "group")
  cc@DB <- db_small
  cc <- subsetData(cc, features = lr_genes)
  cc <- identifyOverExpressedGenes(cc,
          thresh.pc = 0.05, thresh.fc = 0.05, thresh.p = 0.05)
  cc <- identifyOverExpressedInteractions(cc)
  cat(sprintf("  %s: OE LR pairs = %d\n", dx, nrow(cc@LR$LRsig)))
  cc <- computeCommunProb(cc,
          type = "truncatedMean", trim = 0.1,
          population.size = TRUE, raw.use = TRUE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  saveRDS(cc, file.path(PROC,
          sprintf("cellchat_byrd_trim01_%s.rds", gsub(" ","_",dx))))
  cc
}

cc_list <- list(
  normal        = run_one("normal"),
  gingivitis    = run_one("gingivitis"),
  periodontitis = run_one("periodontitis"))

all_ct <- sort(unique(unlist(lapply(cc_list, function(x) levels(x@idents)))))
cc_list <- lapply(cc_list, function(cc) liftCellChat(cc, group.new = all_ct))
cc_merged <- mergeCellChat(cc_list, add.names = names(cc_list),
                           cell.prefix = TRUE)
saveRDS(cc_merged, file.path(PROC, "cellchat_byrd_trim01_merged.rds"))

# Extract raw probs for FGF2 and CXCL8 across 3 conditions
get_raw <- function(cc, lr_pattern, dx) {
  P <- cc@net$prob; pv <- cc@net$pval
  lrs <- dimnames(P)[[3]]
  hits <- grep(lr_pattern, lrs, value = TRUE)
  if (!length(hits)) return(data.table())
  rbindlist(lapply(hits, function(lr) {
    mat <- P[,,lr]; pvm <- pv[,,lr]
    data.table(disease = dx, interaction_name = lr,
               source = rep(rownames(mat), ncol(mat)),
               target = rep(colnames(mat), each = nrow(mat)),
               prob_raw = as.vector(mat), pval_raw = as.vector(pvm))
  }))
}
raw <- rbindlist(lapply(names(cc_list), function(dx)
         get_raw(cc_list[[dx]], "^(FGF2_|CXCL8_)", dx)), fill = TRUE)
raw_nz <- raw[prob_raw > 0]
cat("\n=== trim=0.1: rows with prob_raw>0 per LR × disease ===\n")
print(raw_nz[, .N, by = .(interaction_name, disease)])

w <- dcast(raw_nz, source + target + interaction_name ~ disease,
           value.var = "prob_raw", fill = 0)
for (dx in c("normal","gingivitis","periodontitis"))
  if (!dx %in% names(w)) w[, (dx) := 0]
setcolorder(w, c("source","target","interaction_name",
                 "normal","gingivitis","periodontitis"))
w[, delta_perio_minus_normal := periodontitis - normal]
w[, ratio_perio_over_normal := ifelse(normal > 0, periodontitis / normal, NA)]
setorder(w, -periodontitis)

fwrite(w, file.path(TAB, "cellchat_byrd_trim01_fgf2_cxcl8.tsv"), sep="\t")
cat("\n=== FGF2 LR (trim=0.1) top 15 by periodontitis prob ===\n")
print(w[grepl("^FGF2_", interaction_name)][1:min(15, .N)])
cat("\n=== CXCL8 LR (trim=0.1) top 15 by periodontitis prob ===\n")
print(w[grepl("^CXCL8_", interaction_name)][1:min(15, .N)])

# circle plots with trim=0.1
for (pw in c("FGF","CXCL")) {
  pdf(file.path(FIG, sprintf("cellchat_byrd_trim01_%s_circle.pdf", pw)),
      width = 13, height = 4.5)
  par(mfrow = c(1,3), mar = c(1,1,2.3,1))
  for (dx in names(cc_list)) {
    pw_in_obj <- pw %in% (cc_list[[dx]]@netP$pathways %||% character(0))
    if (pw_in_obj) {
      tryCatch({
        netVisual_aggregate(cc_list[[dx]], signaling = pw,
                            layout = "circle", edge.width.max = 8)
        title(main = sprintf("%s — %s", pw, dx), cex.main = 1)
      }, error = function(e) {
        plot.new(); title(sprintf("%s — %s (err)", pw, dx)) })
    } else {
      plot.new(); title(main = sprintf("%s — %s (no signal)", pw, dx))
    }
  }
  dev.off()
}
`%||%` <- function(a,b) if (is.null(a)||!length(a)) b else a

cat("\nDone.\n")
