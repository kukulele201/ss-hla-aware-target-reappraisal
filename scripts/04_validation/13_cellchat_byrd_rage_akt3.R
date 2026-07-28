#!/usr/bin/env Rscript
# 13_cellchat_byrd_rage_akt3.R
# RAGE pathway L-R analysis on Byrd 2024 (CellChatDB has no RAGE; we inject
# canonical DAMP→AGER/TLR4 pairs). Also outputs MR-anchored CCC concordance
# for AGER (with caveat that MR signal is plasma/sRAGE, CCC is tissue/membrane
# RAGE — orthogonal compartments, not directly concordant).
#
# AKT3 is intracellular — cannot be directly analyzed as L-R; we instead report
# concordance of upstream PI3K/AKT receptors (IGF1R etc) with AKT3 cell-type
# expression shift from Stage F dotplot.

suppressPackageStartupMessages({
  library(CellChat); library(Matrix); library(data.table); library(ggplot2)
  library(future)
})
options(future.globals.maxSize = 16 * 1024^3)
future::plan("sequential")
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

IN   <- "data/processed/scrna/byrd_cellchat_input"
FIG  <- "results/figures"
TAB  <- "results/tables"
PROC <- "data/processed/scrna"
dir.create(FIG, recursive=TRUE, showWarnings=FALSE)
dir.create(TAB, recursive=TRUE, showWarnings=FALSE)

# ---- 1. Build custom RAGE-injected CellChatDB ----
# We need to add S100 / HMGB1 ligands AGER-axis pairs into the export matrix
# because our 10b export dumped only CellChatDB-listed genes (1,341), and
# HMGB1/S100A8/9/12/B are NOT in that 1,341 gene list. So: re-export h5ad
# with a broadened panel.

# Check if RAGE genes are in the existing MM feature list
feat <- readLines(file.path(IN, "features.tsv"))
rage_genes <- c("AGER","TLR4","TLR2","HMGB1",
                "S100A8","S100A9","S100A12","S100B","S100A7","S100A4","S100A6","S100P")
present <- intersect(rage_genes, feat)
missing <- setdiff(rage_genes, feat)
cat(sprintf("RAGE-axis genes already in byrd MM: %s\n",
            paste(present, collapse=", ")))
cat(sprintf("Missing (must re-export): %s\n", paste(missing, collapse=", ")))

if (length(missing)) {
  cat("\n[Step 0] Re-exporting h5ad with expanded gene panel...\n")
  # Write a small python helper inline
  py_script <- tempfile(fileext=".py")
  writeLines(sprintf('
import anndata as ad, scanpy as sc, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.io import mmwrite
from pathlib import Path
ROOT = Path("/mnt/data3t/periodontistMR")
OUT = ROOT / "data/processed/scrna/byrd_cellchat_input_v2"
OUT.mkdir(parents=True, exist_ok=True)
a = sc.read_h5ad(ROOT / "data/scrna/byrd2024_perio_atlas/byrd2024_perio_atlas.h5ad")
sym = a.var["feature_name"].astype(str)
# CellChatDB gene list + RAGE genes union
gl = set(open(ROOT/"data/processed/scrna/cellchatdb_genes.txt").read().split())
gl |= {"AGER","TLR4","TLR2","HMGB1",
       "S100A8","S100A9","S100A12","S100B","S100A7","S100A4","S100A6","S100P"}
mask = sym.isin(gl).values
a_sub = a[:, mask].copy()
a_sub.var_names = sym[mask].values
if a_sub.var_names.duplicated().any():
    means = np.asarray(a_sub.X.mean(axis=0)).ravel()
    keep = [np.where(a_sub.var_names == g)[0][np.argmax(means[np.where(a_sub.var_names == g)[0]])]
            for g in a_sub.var_names.unique()]
    a_sub = a_sub[:, sorted(keep)].copy()
keep = a_sub.obs["cell_type"].notna() & a_sub.obs["disease"].notna()
a_sub = a_sub[keep, :].copy()
X = a_sub.X
if not sp.isspmatrix_csc(X): X = sp.csc_matrix(X)
X_gc = X.T.tocoo()
mmwrite(str(OUT/"X_log.mtx"), X_gc, field="real", precision=4)
with open(OUT/"features.tsv","w") as f:
    for g in a_sub.var_names: f.write(g+"\\n")
with open(OUT/"barcodes.tsv","w") as f:
    for b in a_sub.obs_names: f.write(b+"\\n")
meta_cols = [c for c in ["cell_type","disease","donor_id"] if c in a_sub.obs.columns]
meta = a_sub.obs[meta_cols].copy()
meta.insert(0,"cell_id", a_sub.obs_names)
meta.to_csv(OUT/"obs_meta.tsv", sep="\\t", index=False)
print(f"OK shape {a_sub.shape}")'), py_script)
  system2("conda", c("run", "-n", "bindeath", "--no-capture-output",
                     "python", py_script),
          stdout=file.path(PROC, "reexport_v2.log"))
  IN <- "data/processed/scrna/byrd_cellchat_input_v2"
}

# ---- 2. Load MM + meta ----
cat(sprintf("\n[Step 1] Loading MM from %s\n", IN))
X    <- as(readMM(file.path(IN, "X_log.mtx")), "CsparseMatrix")
feat <- readLines(file.path(IN, "features.tsv"))
bc   <- readLines(file.path(IN, "barcodes.tsv"))
meta <- fread(file.path(IN, "obs_meta.tsv"))
rownames(X) <- feat; colnames(X) <- bc
stopifnot(all(meta$cell_id == bc))
cat(sprintf("  X: %d × %d\n", nrow(X), ncol(X)))
rage_in_X <- intersect(rage_genes, rownames(X))
cat(sprintf("  RAGE genes in X: %s\n", paste(rage_in_X, collapse=", ")))

# ---- 3. Build injected CellChatDB with RAGE interactions ----
cat("\n[Step 2] Injecting RAGE pathway into CellChatDB.human\n")
db_full <- CellChatDB.human
ix_full <- db_full$interaction

# Define RAGE / DAMP interactions (evidence: PMID 15339209, 28289214, ...).
rage_interactions <- data.frame(
  interaction_name    = c("HMGB1_AGER","S100A8_AGER","S100A9_AGER",
                          "S100A12_AGER","S100B_AGER",
                          "HMGB1_TLR4","S100A8_TLR4","S100A9_TLR4"),
  pathway_name        = "RAGE",
  ligand              = c("HMGB1","S100A8","S100A9","S100A12","S100B",
                          "HMGB1","S100A8","S100A9"),
  receptor            = c("AGER","AGER","AGER","AGER","AGER",
                          "TLR4","TLR4","TLR4"),
  agonist             = "",
  antagonist          = "",
  co_A_receptor       = "",
  co_I_receptor       = "",
  evidence            = "KEGG hsa04933; RAGE/DAMP signaling literature",
  annotation          = "Secreted Signaling",
  interaction_name_2  = c("HMGB1 - AGER","S100A8 - AGER","S100A9 - AGER",
                          "S100A12 - AGER","S100B - AGER",
                          "HMGB1 - TLR4","S100A8 - TLR4","S100A9 - TLR4"),
  stringsAsFactors = FALSE)
# Align columns to existing ix_full
for (c in names(ix_full)) if (!c %in% names(rage_interactions))
  rage_interactions[[c]] <- ""
rage_interactions <- rage_interactions[, names(ix_full)]
rownames(rage_interactions) <- rage_interactions$interaction_name
ix_injected <- rbind(ix_full, rage_interactions)

db_injected <- db_full
db_injected$interaction <- ix_injected

# Make sure AGER/TLR4/S100/HMGB1 are in geneInfo (CellChat checks this)
gi <- db_full$geneInfo
need_in_gi <- setdiff(unique(c(rage_interactions$ligand, rage_interactions$receptor)),
                      gi$Symbol)
if (length(need_in_gi)) {
  cat(sprintf("  adding to geneInfo: %s\n", paste(need_in_gi, collapse=", ")))
  add_gi <- data.frame(
    Symbol        = need_in_gi,
    Name          = need_in_gi,
    EntrezGene.ID = NA,
    Ensembl       = NA,
    stringsAsFactors = FALSE)
  for (c in names(gi)) if (!c %in% names(add_gi)) add_gi[[c]] <- NA
  add_gi <- add_gi[, names(gi)]
  db_injected$geneInfo <- rbind(gi, add_gi)
}

# ---- 4. Filter injected DB to RAGE + FGF + CXCL pathways ----
# NOTE: CellChat's computeCommunProbPathway uses aperm(c(2,3,1)) which requires
# the prob tensor to be 4D (needs ≥2 pathways). Including FGF+CXCL keeps the
# tensor well-shaped AND gives built-in controls (both pathways we've already
# characterized in 10_cellchat_byrd_fgf2_cxcl8.R).
ix_keep <- as.data.table(db_injected$interaction)[
  pathway_name %in% c("RAGE","FGF","CXCL")]
cat(sprintf("\n[Step 3] Injected DB (RAGE+FGF+CXCL): %d L-R pairs\n", nrow(ix_keep)))
print(ix_keep[, .N, by=pathway_name])
cat("\nRAGE interactions:\n")
print(ix_keep[pathway_name=="RAGE", .(interaction_name, ligand, receptor)])

# Need complex for FGFR complexes etc.
needed_complex <- unique(c(ix_keep$ligand, ix_keep$receptor))
needed_complex <- needed_complex[needed_complex %in% rownames(db_injected$complex)]
db_small <- list(
  interaction = as.data.frame(ix_keep, row.names = ix_keep$interaction_name),
  complex     = db_injected$complex[needed_complex, , drop=FALSE],
  cofactor    = db_injected$cofactor,
  geneInfo    = db_injected$geneInfo)
rownames(db_small$interaction) <- ix_keep$interaction_name

# Gene list for subsetData (expand complex subunits)
lr_genes <- unique(unlist(strsplit(
  paste(ix_keep$ligand, ix_keep$receptor, ix_keep$agonist,
        ix_keep$antagonist, ix_keep$co_A_receptor, ix_keep$co_I_receptor,
        sep = "_"), "_")))
lr_genes <- lr_genes[nzchar(lr_genes) & lr_genes != "NA"]
for (cx in intersect(lr_genes, rownames(db_injected$complex))) {
  lr_genes <- union(lr_genes,
                    as.character(na.omit(unlist(db_injected$complex[cx, ]))))
}
lr_genes <- intersect(lr_genes, rownames(X))
cat(sprintf("  genes in X: %d  -> %s\n",
            length(lr_genes), paste(lr_genes, collapse=", ")))

# ---- 5. Run CellChat per disease with truncatedMean/0.1 ----
cat("\n[Step 4] Running CellChat per disease with trim=0.1...\n")
disease_levels <- c("normal","gingivitis","periodontitis")
run_one <- function(dx) {
  idx <- which(meta$disease == dx & !is.na(meta$cell_type) & nzchar(as.character(meta$cell_type)))
  Xd <- X[, idx]
  md <- data.frame(group   = droplevels(factor(meta$cell_type[idx])),
                   samples = "sample1",
                   row.names = colnames(Xd))
  keep_ct <- names(which(table(md$group) >= 10))
  keep_cells <- as.character(md$group) %in% keep_ct
  Xd <- Xd[, keep_cells]; md <- md[keep_cells,,drop=FALSE]
  md$group <- droplevels(md$group)
  cat(sprintf("\n  %s: %d cells, %d cell types\n", dx, ncol(Xd), nlevels(md$group)))

  cc <- createCellChat(object = Xd, meta = md, group.by = "group")
  cc@DB <- db_small
  cc <- subsetData(cc, features = lr_genes)
  cc <- identifyOverExpressedGenes(cc,
          thresh.pc = 0.05, thresh.fc = 0.05, thresh.p = 0.05)
  cc <- identifyOverExpressedInteractions(cc)
  cat(sprintf("    OE LR pairs: %d\n", nrow(cc@LR$LRsig)))
  cc <- computeCommunProb(cc, type="truncatedMean", trim=0.1,
                          population.size=TRUE, raw.use=TRUE)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  saveRDS(cc, file.path(PROC, sprintf("cellchat_byrd_rage_%s.rds",
                                      gsub(" ","_",dx))))
  cc
}
cc_list <- setNames(lapply(disease_levels, run_one), disease_levels)

# ---- 6. Extract RAGE communication + save ----
get_raw <- function(cc, dx) {
  P <- cc@net$prob; pv <- cc@net$pval
  lrs <- dimnames(P)[[3]]
  if (is.null(lrs) || !length(lrs)) return(data.table())
  rbindlist(lapply(lrs, function(lr) {
    mat <- P[,,lr]; pvm <- pv[,,lr]
    data.table(disease=dx, interaction_name=lr,
               source=rep(rownames(mat), ncol(mat)),
               target=rep(colnames(mat), each=nrow(mat)),
               prob_raw=as.vector(mat), pval_raw=as.vector(pvm))
  }))
}
raw <- rbindlist(lapply(names(cc_list), function(dx) get_raw(cc_list[[dx]], dx)),
                 fill=TRUE)
raw_nz <- raw[prob_raw > 0]
cat("\n=== RAGE comm rows with prob_raw>0 per LR × disease ===\n")
print(raw_nz[, .N, by=.(interaction_name, disease)])

w <- dcast(raw_nz, source + target + interaction_name ~ disease,
           value.var = "prob_raw", fill = 0)
for (dx in disease_levels) if (!dx %in% names(w)) w[, (dx) := 0]
setcolorder(w, c("source","target","interaction_name",disease_levels))
w[, delta_perio_minus_normal := periodontitis - normal]
w[, ratio := ifelse(normal > 0, periodontitis/normal, NA_real_)]
setorder(w, -periodontitis)
fwrite(w, file.path(TAB, "cellchat_byrd_rage_wide.tsv"), sep="\t")

cat("\n=== RAGE top 20 edges in periodontitis ===\n")
print(w[1:min(20, .N),
        .(source, target, interaction_name,
          normal        = signif(normal, 3),
          gingivitis    = signif(gingivitis, 3),
          periodontitis = signif(periodontitis, 3),
          delta         = signif(delta_perio_minus_normal, 3),
          ratio         = round(ratio, 2))])

# ---- 7. AGER-specific MR-anchored interpretation ----
cat("\n=== AGER MR-anchored CCC interpretation ===\n")
cat("Stage A MR β (parodon_oper): OR=0.881, p=6.7e-3 — PROTECTIVE direction on plasma AGER.\n")
cat("Interpretation caveat: MR signal is PLASMA AGER (sRAGE, soluble decoy receptor);\n")
cat("CellChat captures TISSUE AGER receptor engagement (membrane form).\n")
cat("These are OPPOSITE compartments — higher plasma sRAGE (decoy) is protective;\n")
cat("higher tissue membrane RAGE signaling would be risk-associated.\n")
cat("Concordance analysis is NOT straightforwardly applicable to AGER as it is for FGF2/CXCL8.\n\n")
cat("AGER SuSiE (see susie_ager_*.tsv): shared pQTL × GWAS credible set variants land\n")
cat("at chr6:32.655M-32.659M (HLA-DRB1/DQA1 region, ~470 kb from AGER gene body).\n")
cat("This strongly suggests the apparent AGER eQTL × perio coloc is driven by HLA\n")
cat("class II pleiotropy, not direct AGER regulation. Tier-1 status of AGER is\n")
cat("QUESTIONABLE pending (a) SMR-HEIDI classical-pleiotropy test, (b) HLA-adjusted\n")
cat("AGER MR using variants outside the MHC region.\n")

# Total RAGE pathway signal per disease
sum_pw <- w[, .(
  n_edges = .N,
  total_perio = round(sum(periodontitis), 6),
  total_normal = round(sum(normal), 6),
  ratio_pn = round(sum(periodontitis) / pmax(sum(normal), 1e-12), 2)),
  by = interaction_name]
cat("\n=== Per-L-R perio vs normal summary ===\n")
print(sum_pw[order(-total_perio)])
fwrite(sum_pw, file.path(TAB, "cellchat_byrd_rage_summary.tsv"), sep="\t")

# ---- 8. Plots ----
cat("\n[Step 5] Plotting...\n")
`%||%` <- function(a,b) if (is.null(a)||!length(a)) b else a
pdf(file.path(FIG, "cellchat_byrd_rage_circle.pdf"),
    width=13, height=4.5)
par(mfrow=c(1,3), mar=c(0.5,0.5,2.3,0.5))
for (dx in names(cc_list)) {
  cc <- cc_list[[dx]]
  if ("RAGE" %in% (cc@netP$pathways %||% character(0))) {
    tryCatch({
      netVisual_aggregate(cc, signaling="RAGE", layout="circle",
                          edge.width.max=8)
      title(main=sprintf("RAGE — %s", dx), cex.main=1)
    }, error=function(e) { plot.new(); title(sprintf("RAGE — %s err", dx)) })
  } else {
    plot.new(); title(main=sprintf("RAGE — %s (inactive)", dx))
  }
}
dev.off()

pdf(file.path(FIG, "cellchat_byrd_rage_heatmap.pdf"), width=14, height=5)
for (dx in names(cc_list)) {
  cc <- cc_list[[dx]]
  if ("RAGE" %in% (cc@netP$pathways %||% character(0))) {
    tryCatch({
      print(netVisual_heatmap(cc, signaling="RAGE", color.heatmap="Reds",
                              title.name=paste("RAGE —", dx)))
    }, error=function(e) message("heatmap ",dx,": ",conditionMessage(e)))
  }
}
dev.off()
cat("Plots saved.\n")

# ---- 9. AKT3 cross-reference to receptor layer (from Stage F table) ----
cat("\n=== AKT3 cross-reference (intracellular — no direct CellChat analysis) ===\n")
ager_akt3_expr <- fread("results/tables/stageF_byrd2024_ager_akt3_celltype_expression.tsv")
cat("AKT3 perio-vs-normal delta at top cell types:\n")
akt3 <- ager_akt3_expr[gene == "AKT3"]
if (nrow(akt3)) {
  w_akt3 <- dcast(akt3, cell_type ~ disease, value.var = "mean_expr", fill = 0)
  if ("periodontitis" %in% names(w_akt3) && "normal" %in% names(w_akt3)) {
    w_akt3[, delta := periodontitis - normal]
    print(head(w_akt3[order(-delta)], 8))
  }
}
cat("\nIGF1R (upstream PI3K/AKT activator) perio delta:\n")
igf1r <- ager_akt3_expr[gene == "IGF1R"]
if (nrow(igf1r)) {
  w_igf1r <- dcast(igf1r, cell_type ~ disease, value.var = "mean_expr", fill = 0)
  if ("periodontitis" %in% names(w_igf1r) && "normal" %in% names(w_igf1r)) {
    w_igf1r[, delta := periodontitis - normal]
    print(head(w_igf1r[order(-delta)], 8))
  }
}
cat("\nAKT3 MR direction: OR=0.657 (protective) -> MR says high-AKT3-genetic-expression is RISK\n")
cat("scRNA shows: AKT3 UP in perio arterial/capillary/venule endothelial -> CONCORDANT with MR risk\n")
cat("IGF1R UP in same endothelial cell types -> axis: IGF1R → PI3K → AKT3 activated in perio vasculature\n")

cat("\nDone.\n")
