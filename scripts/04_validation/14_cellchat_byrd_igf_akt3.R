#!/usr/bin/env Rscript
# 14_cellchat_byrd_igf_akt3.R  — IGF pathway CellChat analysis on Byrd 2024.
# Strengthens the AKT3 Tier-2 story by characterizing which cell pairs drive
# the IGF1R → PI3K → AKT3 axis in periodontitis tissue.
# (AKT3 is intracellular so we can only test its UPSTREAM CellChat signal.)

suppressPackageStartupMessages({
  library(CellChat); library(Matrix); library(data.table); library(ggplot2)
  library(future)
})
options(future.globals.maxSize = 16 * 1024^3)
future::plan("sequential")
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

IN   <- "data/processed/scrna/byrd_cellchat_input_v2"
FIG  <- "results/figures"; TAB <- "results/tables"; PROC <- "data/processed/scrna"

X    <- as(readMM(file.path(IN, "X_log.mtx")), "CsparseMatrix")
feat <- readLines(file.path(IN, "features.tsv"))
bc   <- readLines(file.path(IN, "barcodes.tsv"))
meta <- fread(file.path(IN, "obs_meta.tsv"))
rownames(X) <- feat; colnames(X) <- bc
stopifnot(all(meta$cell_id == bc))

# Filter CellChatDB to IGF pathway (+ FGF as control/padding to avoid aperm issue)
db_full <- CellChatDB.human
ix_keep <- as.data.table(db_full$interaction)[pathway_name %in% c("IGF","FGF")]
cat(sprintf("Using pathways: IGF + FGF (control padding)  -> %d L-R pairs\n",
            nrow(ix_keep)))
print(ix_keep[, .N, by=pathway_name])

needed_complex <- intersect(unique(c(ix_keep$ligand, ix_keep$receptor)),
                            rownames(db_full$complex))
db_small <- list(
  interaction = as.data.frame(ix_keep, row.names = ix_keep$interaction_name),
  complex     = db_full$complex[needed_complex, , drop=FALSE],
  cofactor    = db_full$cofactor,
  geneInfo    = db_full$geneInfo)
rownames(db_small$interaction) <- ix_keep$interaction_name

lr_genes <- unique(unlist(strsplit(
  paste(ix_keep$ligand, ix_keep$receptor, ix_keep$agonist, ix_keep$antagonist,
        ix_keep$co_A_receptor, ix_keep$co_I_receptor, sep = "_"), "_")))
lr_genes <- lr_genes[nzchar(lr_genes) & lr_genes != "NA"]
for (cx in intersect(lr_genes, rownames(db_full$complex)))
  lr_genes <- union(lr_genes,
                    as.character(na.omit(unlist(db_full$complex[cx, ]))))
lr_genes <- intersect(lr_genes, rownames(X))
cat(sprintf("LR genes present in X: %d  -> %s\n",
            length(lr_genes), paste(lr_genes, collapse=", ")))

run_one <- function(dx) {
  idx <- which(meta$disease == dx & !is.na(meta$cell_type) & nzchar(meta$cell_type))
  Xd <- X[, idx]; md <- data.frame(
    group=droplevels(factor(meta$cell_type[idx])),
    samples="sample1", row.names=colnames(Xd))
  keep_ct <- names(which(table(md$group) >= 10))
  keep_cells <- as.character(md$group) %in% keep_ct
  Xd <- Xd[, keep_cells]; md <- md[keep_cells,,drop=FALSE]
  md$group <- droplevels(md$group)
  cc <- createCellChat(object=Xd, meta=md, group.by="group")
  cc@DB <- db_small
  cc <- subsetData(cc, features=lr_genes)
  cc <- identifyOverExpressedGenes(cc,
          thresh.pc=0.05, thresh.fc=0.05, thresh.p=0.05)
  cc <- identifyOverExpressedInteractions(cc)
  cat(sprintf("  %s: OE LR = %d\n", dx, nrow(cc@LR$LRsig)))
  cc <- computeCommunProb(cc, type="truncatedMean", trim=0.1,
                          population.size=TRUE, raw.use=TRUE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  saveRDS(cc, file.path(PROC, sprintf("cellchat_byrd_igf_%s.rds",
                                      gsub(" ","_",dx))))
  cc
}
cc_list <- setNames(lapply(c("normal","gingivitis","periodontitis"), run_one),
                    c("normal","gingivitis","periodontitis"))

# ---- Extract IGF communication ----
get_raw <- function(cc, dx) {
  P <- cc@net$prob; lrs <- dimnames(P)[[3]]
  if (is.null(lrs) || !length(lrs)) return(data.table())
  rbindlist(lapply(lrs, function(lr) {
    mat <- P[,,lr]
    data.table(disease=dx, interaction_name=lr,
               source=rep(rownames(mat), ncol(mat)),
               target=rep(colnames(mat), each=nrow(mat)),
               prob_raw=as.vector(mat))
  }))
}
raw <- rbindlist(lapply(names(cc_list), function(dx) get_raw(cc_list[[dx]], dx)),
                 fill=TRUE)
raw_nz <- raw[prob_raw > 0]

# Only IGF pairs
igf_pairs <- ix_keep[pathway_name=="IGF", interaction_name]
igf <- raw_nz[interaction_name %in% igf_pairs]
cat(sprintf("\nIGF L-R rows with prob>0: %d\n", nrow(igf)))
print(igf[, .N, by=.(interaction_name, disease)])

w <- dcast(igf, source + target + interaction_name ~ disease,
           value.var="prob_raw", fill=0)
for (dx in c("normal","gingivitis","periodontitis"))
  if (!dx %in% names(w)) w[, (dx) := 0]
w[, delta_perio_minus_normal := periodontitis - normal]
w[, ratio := ifelse(normal>0, periodontitis/normal, NA_real_)]
setorder(w, -periodontitis)
fwrite(w, file.path(TAB, "cellchat_byrd_igf_wide.tsv"), sep="\t")

cat("\n=== IGF top edges in periodontitis (ligand → receptor) ===\n")
print(w[1:min(20, .N),
        .(source, target, interaction_name,
          normal=signif(normal,3), periodontitis=signif(periodontitis,3),
          delta=signif(delta_perio_minus_normal,3),
          ratio=round(ratio, 2))])

# Pathway-level ratio
pw_sum <- igf[, .(total_prob = sum(prob_raw), n_edges=.N), by=disease]
cat("\n=== IGF pathway total prob by disease ===\n"); print(pw_sum)

# ---- Per-celltype sender/receiver summary for IGF ----
cat("\n=== IGF senders (outgoing sum of prob) ===\n")
sender_dx <- igf[, .(outgoing_prob=sum(prob_raw)), by=.(disease, source)]
print(dcast(sender_dx, source ~ disease, value.var="outgoing_prob",
            fill=0)[order(-periodontitis)][1:10])

cat("\n=== IGF receivers (incoming sum of prob) ===\n")
recv_dx <- igf[, .(incoming_prob=sum(prob_raw)), by=.(disease, target)]
print(dcast(recv_dx, target ~ disease, value.var="incoming_prob",
            fill=0)[order(-periodontitis)][1:10])

# ---- Plots ----
`%||%` <- function(a,b) if (is.null(a)||!length(a)) b else a
pdf(file.path(FIG, "cellchat_byrd_igf_circle.pdf"), width=13, height=4.5)
par(mfrow=c(1,3), mar=c(0.5,0.5,2.3,0.5))
for (dx in names(cc_list)) {
  cc <- cc_list[[dx]]
  if ("IGF" %in% (cc@netP$pathways %||% character(0))) {
    tryCatch({
      netVisual_aggregate(cc, signaling="IGF", layout="circle", edge.width.max=8)
      title(main=sprintf("IGF — %s", dx), cex.main=1)
    }, error=function(e) { plot.new(); title(sprintf("IGF — %s err", dx)) })
  } else { plot.new(); title(sprintf("IGF — %s (inactive)", dx)) }
}
dev.off()

pdf(file.path(FIG, "cellchat_byrd_igf_heatmap.pdf"), width=14, height=5)
for (dx in names(cc_list)) {
  cc <- cc_list[[dx]]
  if ("IGF" %in% (cc@netP$pathways %||% character(0))) {
    tryCatch({
      print(netVisual_heatmap(cc, signaling="IGF", color.heatmap="Reds",
                              title.name=paste("IGF —", dx)))
    }, error=function(e) message("heatmap ",dx,": ",conditionMessage(e)))
  }
}
dev.off()

cat("\n=== AKT3 context ===\n")
cat("AKT3 scRNA perio-UP (Δ mean_expr):\n")
cat("  arterial endo +0.18, capillary endo +0.14, venule endo +0.14,\n")
cat("  melanocyte +0.30, smooth muscle +0.17, fibroblast +0.11\n")
cat("IGF L-R is UPSTREAM OF AKT3 — if IGF signaling perio-up at same cell types,\n")
cat("that supports the IGF1R → PI3K → AKT3 causal chain in perio.\n")
cat("\nDone.\n")
