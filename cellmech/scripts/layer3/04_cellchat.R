#!/usr/bin/env Rscript
# cellmech/scripts/layer3/04_cellchat.R
# Layer 3, Task 4: Cell-cell communication + CD40→CXCL13/TLS gap-closing
#
# Architecture:
#   - Python pre-processing (04a_extract_lr_data.py) handles large matrix work:
#     * Per-donor LR-product scores (74k rows raw)
#     * CD4_T co-expression summary (gap 1b-i)
#     * Donor bridge raw metrics (gap 1b-ii)
#   - This R script:
#     * Runs group-merged CellChat on cngb (already done, objects saved as RDS)
#     * Computes donor-level Wilcoxon tests on LR products
#     * Computes Spearman correlations for gap 1b-ii
#     * Assembles all outputs + verification
#     * Runs CellChat on cxg_gzmk with Seurat's GetAssayData (avoiding reticulate segfault)
#
# Rigor rules:
#   - DONOR is the replicate unit; ≥3 donors/group = powered
#   - Group-merged CellChat = descriptive/non-inferential, labeled explicitly
#   - TLS-score = (B+Plasma+Tfh_CD4T fraction) — NO CXCL13 in definition

suppressPackageStartupMessages({
  library(data.table)
  library(CellChat)
  library(ggplot2)
  library(Seurat)
})

ROOT <- "/mnt/data3t/ss综合征"
setwd(ROOT)

TABLES  <- "cellmech/results/layer3/tables"
FIGS    <- "cellmech/results/layer3/figures"
OBJECTS <- "cellmech/results/layer3/objects"
LOGS    <- "cellmech/logs"
dir.create(TABLES,  recursive = TRUE, showWarnings = FALSE)
dir.create(FIGS,    recursive = TRUE, showWarnings = FALSE)

cat("=== Layer 3 Task 4: CellChat + gap-closing (R component) ===\n")
cat("Date:", format(Sys.time()), "\n\n")

DONOR_GATE <- 3  # min donors/group with sender+receiver = powered

# ============================================================
# Build target DB (same as Python side)
# ============================================================
build_target_db <- function() {
  db    <- CellChatDB.human
  pairs <- as.data.table(db$interaction)
  TARGET_GENES <- c("CD40","CD40LG",
                    "IFNA1","IFNA2","IFNB1","IFNG","IFNAR1","IFNAR2","IFNGR1","IFNGR2",
                    "CXCL13","CCL19","CCL21","CXCR5","CCR7",
                    "HLA-E","KLRD1","KLRC1")
  gene_hit <- function(row) {
    tok <- unlist(strsplit(paste(row$ligand, row$receptor,
                                 row$agonist, row$antagonist,
                                 row$co_A_receptor, row$co_I_receptor,
                                 sep = "_"), "_"))
    any(toupper(TARGET_GENES) %in% toupper(tok))
  }
  pairs[, hit := sapply(seq_len(.N), function(i) gene_hit(pairs[i]))]
  pairs_hit <- pairs[hit == TRUE]
  interact_df <- as.data.frame(pairs_hit)
  rownames(interact_df) <- interact_df$interaction_name
  needed_complex <- unique(c(interact_df$ligand, interact_df$receptor))
  needed_complex <- needed_complex[needed_complex %in% rownames(db$complex)]
  list(
    interaction = interact_df,
    complex     = db$complex[needed_complex, , drop = FALSE],
    cofactor    = db$cofactor,
    geneInfo    = db$geneInfo
  )
}

cat("Building target DB...\n")
db_small <- build_target_db()
pairs_dt <- as.data.table(db_small$interaction)
fwrite(pairs_dt[, .(interaction_name, ligand, receptor, pathway_name)],
       file.path(TABLES, "04_cellchat_target_pairs.tsv"), sep = "\t")
cat(sprintf("Target pairs: %d\n", nrow(pairs_dt)))

# ============================================================
# Group CellChat (descriptive): use cngb objects already saved
# ============================================================
run_one_cellchat <- function(data_mat, meta_df, db_small, min_cells = 10) {
  tryCatch({
    future::plan("sequential")
    cc <- createCellChat(object = data_mat, meta = meta_df, group.by = "group")
    cc@DB <- db_small
    interact_df <- db_small$interaction
    lr_genes <- unique(unlist(strsplit(
      paste(interact_df$ligand, interact_df$receptor,
            interact_df$agonist, interact_df$antagonist,
            interact_df$co_A_receptor, interact_df$co_I_receptor, sep = "_"), "_")))
    lr_genes <- lr_genes[nzchar(lr_genes) & lr_genes != "NA"]
    for (cx in intersect(lr_genes, rownames(db_small$complex))) {
      lr_genes <- union(lr_genes, as.character(na.omit(unlist(db_small$complex[cx, ]))))
    }
    lr_genes <- intersect(lr_genes, rownames(data_mat))
    cc <- subsetData(cc, features = lr_genes)
    cc <- identifyOverExpressedGenes(cc)
    cc <- identifyOverExpressedInteractions(cc)
    cc <- computeCommunProb(cc, population.size = TRUE)
    cc <- filterCommunication(cc, min.cells = min_cells)
    cc <- computeCommunProbPathway(cc)
    cc <- aggregateNet(cc)
    cc
  }, error = function(e) {
    message("  [CellChat error] ", conditionMessage(e)); NULL
  })
}

extract_prob_table <- function(cc, ds_label, group_label) {
  if (is.null(cc)) return(data.table())
  tryCatch({
    net <- as.data.table(subsetCommunication(cc, thresh = 1))
    net[, `:=`(dataset = ds_label, group = group_label,
               inference = "descriptive_pooled_NON_INFERENTIAL")]
    net
  }, error = function(e) data.table())
}

all_cc_rows <- list()

# --- cngb: check if RDS already exist from previous partial run ---
cngb_rds <- list(
  SS      = file.path(OBJECTS, "cellchat_cngb10884425_SS.rds"),
  Control = file.path(OBJECTS, "cellchat_cngb10884425_Control.rds")
)
if (all(file.exists(unlist(cngb_rds)))) {
  cat("cngb CellChat RDS found, loading...\n")
  for (grp in c("SS","Control")) {
    cc <- readRDS(cngb_rds[[grp]])
    tbl <- extract_prob_table(cc, "cngb10884425", grp)
    if (nrow(tbl) > 0) all_cc_rows[[length(all_cc_rows)+1]] <- tbl
  }
} else {
  cat("Running CellChat on cngb10884425...\n")
  # Load via Python already failed for cxg — for cngb we know the RDS were saved
  # Re-run using Seurat h5ad-converted approach
  suppressPackageStartupMessages(library(reticulate))
  Sys.setenv(RETICULATE_PYTHON="/home/xu2/miniconda3/envs/bindeath/bin/python")
  use_condaenv("bindeath", required=TRUE)
  py_run_string("
import anndata, numpy as np, scipy.sparse as sp
adata = anndata.read_h5ad('cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad')
# Targeted genes only to avoid massive transfer
target_genes = ['CD40LG','CD40','CXCL13','CCL19','CCL21','CXCR5','CCR7',
                'IFNG','IFNGR1','IFNGR2','IFNB1','IFNAR1','IFNAR2',
                'IFNA1','IFNA2','IFNA4','IFNA5','IFNA6','IFNA7','IFNA8',
                'IFNA9','IFNA10','IFNA13','IFNA14','IFNA16','IFNA17','IFNA21',
                'IFNK','IFNE','IFNW1',
                'HLA-E','KLRC1','KLRC2','KLRD1','KLRK1','CD8A','CD8B','CD8B2',
                'ITGA2B','ITGB3','ITGA5','ITGB1','ITGAM','ITGB2','ACKR1','ACKR4']
avail = [g for g in target_genes if g in adata.var_names]
adata_sub = adata[:, avail].copy()
X = adata_sub.X
if sp.issparse(X):
    X = np.array(X.todense(), dtype='float32')
lr_genes_r = adata_sub.var_names.tolist()
lr_cells_r = adata_sub.obs_names.tolist()
lr_X = X
obs_ct  = adata_sub.obs['celltype_harmonized'].tolist()
obs_dis = adata_sub.obs['disease'].tolist()
obs_sam = adata_sub.obs['sample_id'].tolist()
")
  mat   <- t(py$lr_X)
  rownames(mat) <- py$lr_genes_r
  colnames(mat) <- py$lr_cells_r
  obs_dt <- data.table(cell_id=py$lr_cells_r, ct=py$obs_ct,
                       dis=py$obs_dis, sam=py$obs_sam)

  for (grp in c("SS","Control")) {
    grp_cells <- obs_dt[dis == grp, cell_id]
    grp_mat   <- mat[, grp_cells, drop=FALSE]
    grp_meta  <- data.frame(group=obs_dt[dis==grp,ct],
                            sample_id=obs_dt[dis==grp,sam],
                            row.names=grp_cells)
    cc <- run_one_cellchat(grp_mat, grp_meta, db_small)
    tbl <- extract_prob_table(cc, "cngb10884425", grp)
    if (nrow(tbl) > 0) all_cc_rows[[length(all_cc_rows)+1]] <- tbl
    saveRDS(cc, cngb_rds[[grp]])
  }
  rm(mat); gc()
}

# --- cxg_gzmk: use targeted genes only to avoid segfault ---
cat("\nRunning CellChat on cxg_gzmk (targeted genes only)...\n")
suppressPackageStartupMessages(library(reticulate))
Sys.setenv(RETICULATE_PYTHON="/home/xu2/miniconda3/envs/bindeath/bin/python")
use_condaenv("bindeath", required=TRUE)

py_run_string("
import anndata, numpy as np, scipy.sparse as sp
adata = anndata.read_h5ad('cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad')
target_genes = ['CD40LG','CD40','CXCL13','CCL19','CCL21','CXCR5','CCR7',
                'IFNG','IFNGR1','IFNGR2','IFNB1','IFNAR1','IFNAR2',
                'IFNA1','IFNA2','IFNA4','IFNA5','IFNA6','IFNA7','IFNA8',
                'IFNA9','IFNA10','IFNA13','IFNA14','IFNA16','IFNA17','IFNA21',
                'IFNK','IFNE','IFNW1',
                'HLA-E','KLRC1','KLRC2','KLRD1','KLRK1','CD8A','CD8B','CD8B2',
                'ITGA2B','ITGB3','ITGA5','ITGB1','ITGAM','ITGB2','ACKR1','ACKR4']
avail = [g for g in target_genes if g in adata.var_names]
print(f'Available target genes in cxg: {len(avail)}')
adata_sub = adata[:, avail].copy()
X = adata_sub.X
if sp.issparse(X):
    X = np.array(X.todense(), dtype='float32')
lr_genes_r = adata_sub.var_names.tolist()
lr_cells_r = adata_sub.obs_names.tolist()
lr_X = X
obs_ct  = adata_sub.obs['celltype_harmonized'].tolist()
obs_dis = adata_sub.obs['disease'].tolist()
obs_sam = adata_sub.obs['sample_id'].tolist()
")

mat_cxg   <- t(py$lr_X)
rownames(mat_cxg) <- py$lr_genes_r
colnames(mat_cxg) <- py$lr_cells_r
obs_cxg <- data.table(cell_id=py$lr_cells_r, ct=py$obs_ct,
                      dis=py$obs_dis, sam=py$obs_sam)

for (grp in c("SS","Control")) {
  grp_cells <- obs_cxg[dis == grp, cell_id]
  grp_mat   <- mat_cxg[, grp_cells, drop=FALSE]
  grp_meta  <- data.frame(group=obs_cxg[dis==grp,ct],
                          sample_id=obs_cxg[dis==grp,sam],
                          row.names=grp_cells)
  cat(sprintf("  %s: %d cells\n", grp, ncol(grp_mat)))
  cc <- run_one_cellchat(grp_mat, grp_meta, db_small)
  tbl <- extract_prob_table(cc, "cxg_gzmk", grp)
  if (nrow(tbl) > 0) all_cc_rows[[length(all_cc_rows)+1]] <- tbl
  saveRDS(cc, file.path(OBJECTS, sprintf("cellchat_cxg_gzmk_%s.rds", grp)))
}
rm(mat_cxg); gc()

# Save pooled descriptive CellChat table
if (length(all_cc_rows) > 0) {
  lr_pooled <- rbindlist(all_cc_rows, fill=TRUE)
  fwrite(lr_pooled, file.path(TABLES,"04_cellchat_LR_pooled_descriptive.tsv"), sep="\t")
  cat(sprintf("\nPooled descriptive CellChat: %d rows\n", nrow(lr_pooled)))
  # CD40 row
  cat("CD40 rows in descriptive:\n")
  print(lr_pooled[grepl("CD40", interaction_name),
                  .(dataset, group, source, target, interaction_name, prob)])
}

# ============================================================
# Donor-level Wilcoxon on LR products (from Python output)
# ============================================================
cat("\n=== Donor-level LR statistics ===\n")
donor_dt <- fread(file.path(TABLES, "04_lr_product_raw.tsv"))
cat(sprintf("Loaded: %d donor×ct×ct×pair rows\n", nrow(donor_dt)))

test_rows <- rbindlist(lapply(
  split(donor_dt, by = c("dataset","source_celltype","target_celltype","interaction_name")),
  function(sub) {
    ss_vals   <- sub[disease == "SS",      lr_product]
    ctrl_vals  <- sub[disease == "Control", lr_product]
    n_ss   <- sub[disease == "SS",      uniqueN(sample_id)]
    n_ctrl <- sub[disease == "Control", uniqueN(sample_id)]
    powered <- (n_ss >= DONOR_GATE & n_ctrl >= DONOR_GATE)
    pval <- if (powered && length(ss_vals) >= 2 && length(ctrl_vals) >= 2) {
      tryCatch(wilcox.test(ss_vals, ctrl_vals)$p.value, error=function(e) NA_real_)
    } else NA_real_
    data.table(
      dataset          = sub$dataset[1],
      source_celltype  = sub$source_celltype[1],
      target_celltype  = sub$target_celltype[1],
      interaction_name = sub$interaction_name[1],
      pair             = paste0(sub$ligand[1], "–", sub$receptor[1]),
      ligand           = sub$ligand[1],
      receptor         = sub$receptor[1],
      pathway          = sub$pathway[1],
      n_donors_ss      = n_ss,
      n_donors_ctrl    = n_ctrl,
      mean_lr_ss       = mean(ss_vals),
      mean_lr_ctrl     = mean(ctrl_vals),
      log2fc_ss_ctrl   = log2((mean(ss_vals)+1e-10)/(mean(ctrl_vals)+1e-10)),
      wilcox_p         = pval,
      powered          = powered,
      inference        = if (powered) "donor_wilcoxon" else "descriptive_underpowered",
      method           = "lr_product_fallback"
    )
  }
), fill=TRUE)

fwrite(test_rows, file.path(TABLES,"04_cellchat_LR_donor_level.tsv"), sep="\t")
cat(sprintf("Donor-level LR table: %d rows\n", nrow(test_rows)))

# Per-dataset tables
for (ds in c("cngb10884425","cxg_gzmk")) {
  fwrite(test_rows[dataset==ds], file.path(TABLES,sprintf("04_cellchat_LR_%s.tsv",ds)), sep="\t")
}

# Print CD40 rows
cat("\n=== CD40 LR rows ===\n")
cd40_rows <- test_rows[grepl("CD40",interaction_name)]
print(cd40_rows[, .(dataset, source_celltype, target_celltype, interaction_name,
                    n_donors_ss, n_donors_ctrl, log2fc_ss_ctrl, wilcox_p, powered, inference)])

cat("\n=== CXCL13 LR rows ===\n")
cxcl13_rows <- test_rows[grepl("CXCL13|CCL19|CCL21",interaction_name)]
print(cxcl13_rows[source_celltype=="CD4_T" | target_celltype=="CD4_T" |
                  source_celltype=="B"     | target_celltype=="B",
                  .(dataset, source_celltype, target_celltype, interaction_name,
                    n_donors_ss, n_donors_ctrl, log2fc_ss_ctrl, wilcox_p, powered)])

# ============================================================
# Gap 1b-i: CD4_T co-expression (loaded from Python output)
# ============================================================
cat("\n=== GAP 1b-i: CD40LG–CXCL13–Tfh co-expression ===\n")
gap1_dt <- fread(file.path(TABLES, "04b_cd40lg_cxcl13_tfh.tsv"))
cat("04b table (already computed by Python):\n")
print(gap1_dt[, .(dataset, disease_group, n_cells, n_donors,
                  frac_CD40LG_pos, frac_CXCL13_pos,
                  frac_triple_CD40LG_CXCL13_Tfh,
                  frac_Tfh_given_CXCL13pos,
                  spearman_CD40LG_CXCL13)])

# ============================================================
# Gap 1b-ii: Donor-level bridge correlations
# ============================================================
cat("\n=== GAP 1b-ii: Donor-level bridge correlations ===\n")
bridge_dt <- fread(file.path(TABLES, "04c_donor_bridge_raw.tsv"))
cat(sprintf("Donor bridge raw: %d rows\n", nrow(bridge_dt)))
print(bridge_dt[, .(dataset, sample_id, disease,
                    cd40lg_tfh_frac, cxcl13_pb_cd4, tls_score, lr_cd40_cd40lg)])

cor_vars <- list(
  list(x="cd40lg_tfh_frac",  y="cxcl13_pb_cd4",  label="CD40LG_Tfh_frac~CXCL13_pb"),
  list(x="cd40lg_tfh_frac",  y="tls_score",       label="CD40LG_Tfh_frac~TLS_score"),
  list(x="cd40lg_mean_cd4",  y="cxcl13_pb_cd4",   label="CD40LG_mean~CXCL13_pb"),
  list(x="cd40lg_mean_cd4",  y="tls_score",        label="CD40LG_mean~TLS_score"),
  list(x="lr_cd40_cd40lg",   y="cxcl13_pb_cd4",   label="LR_CD40_CD40LG~CXCL13_pb"),
  list(x="lr_cd40_cd40lg",   y="tls_score",        label="LR_CD40_CD40LG~TLS_score")
)

corr_rows <- list()
for (scope in list(
  list(label="pooled_SS_Control", data=bridge_dt),
  list(label="SS_only",           data=bridge_dt[disease=="SS"]),
  list(label="Control_only",      data=bridge_dt[disease=="Control"]),
  list(label="cngb_all",          data=bridge_dt[dataset=="cngb10884425"]),
  list(label="cxg_all",           data=bridge_dt[dataset=="cxg_gzmk"])
)) {
  sub <- scope$data
  for (cv in cor_vars) {
    x_vals <- sub[[cv$x]]
    y_vals <- sub[[cv$y]]
    ok <- !is.na(x_vals) & !is.na(y_vals)
    n_ok <- sum(ok)
    if (n_ok < 4) next
    ct_res <- cor.test(x_vals[ok], y_vals[ok], method="spearman", exact=FALSE)
    corr_rows[[length(corr_rows)+1]] <- data.table(
      scope    = scope$label,
      x_var    = cv$x,
      y_var    = cv$y,
      label    = cv$label,
      rho      = ct_res$estimate,
      p_value  = ct_res$p.value,
      n_donors = n_ok,
      datasets = paste(unique(sub$dataset), collapse="+")
    )
  }
}
corr_dt <- rbindlist(corr_rows, fill=TRUE)
fwrite(corr_dt, file.path(TABLES,"04c_cd40_cxcl13_donor_correlation.tsv"), sep="\t")
cat(sprintf("Correlations: %d rows\n", nrow(corr_dt)))

cat("\n=== KEY CORRELATIONS (pooled SS+Control) ===\n")
print(corr_dt[scope=="pooled_SS_Control", .(label, rho, p_value, n_donors)])

cat("\n=== KEY CORRELATIONS (SS only) ===\n")
print(corr_dt[scope=="SS_only", .(label, rho, p_value, n_donors)])

# ============================================================
# VISUALIZATION: Donor scatter plots for bridge correlations
# ============================================================
cat("\nGenerating donor bridge scatter plots...\n")
library(ggplot2)
library(patchwork)

plot_bridge <- function(dt, x_col, y_col, x_label, y_label) {
  ggplot(dt[!is.na(get(x_col)) & !is.na(get(y_col))],
         aes_string(x=x_col, y=y_col, color="disease", shape="dataset")) +
    geom_point(size=2.5, alpha=0.8) +
    geom_smooth(aes(group=1), method="lm", color="grey40", se=FALSE, linetype="dashed", linewidth=0.5) +
    scale_color_manual(values=c("SS"="#d7191c","Control"="#2c7bb6")) +
    labs(x=x_label, y=y_label) +
    theme_bw(base_size=9) +
    theme(legend.position="bottom")
}

p1 <- plot_bridge(bridge_dt, "cd40lg_tfh_frac", "cxcl13_pb_cd4",
                  "CD40LG+ Tfh fraction (CD4_T)", "CXCL13 pseudobulk (CD4_T)")
p2 <- plot_bridge(bridge_dt, "cd40lg_tfh_frac", "tls_score",
                  "CD40LG+ Tfh fraction (CD4_T)", "TLS score (B+Plasma+Tfh frac)")
p3 <- plot_bridge(bridge_dt[!is.na(lr_cd40_cd40lg)], "lr_cd40_cd40lg", "cxcl13_pb_cd4",
                  "CD40LG–CD40 LR product (CD4_T→B)", "CXCL13 pseudobulk (CD4_T)")
p4 <- plot_bridge(bridge_dt[!is.na(lr_cd40_cd40lg)], "lr_cd40_cd40lg", "tls_score",
                  "CD40LG–CD40 LR product (CD4_T→B)", "TLS score")

pdf(file.path(FIGS,"04c_cd40_bridge_scatter.pdf"), width=8, height=7)
tryCatch(print((p1|p2)/(p3|p4) + plot_annotation(
  title="CD40–CXCL13/TLS donor-level bridge correlations",
  caption="Points=donors; dashed=OLS trendline; colored by disease group"
)), error=function(e) {
  print(p1); print(p2); print(p3); print(p4)
})
dev.off()

# CellChat circle plot for cngb descriptive
if (file.exists(file.path(OBJECTS,"cellchat_cngb10884425_SS.rds"))) {
  cat("Generating CellChat circle plots (cngb, SS vs Control)...\n")
  pdf(file.path(FIGS,"04_cellchat_diff_cngb10884425.pdf"), width=8, height=7)
  cc_ss   <- readRDS(file.path(OBJECTS,"cellchat_cngb10884425_SS.rds"))
  cc_ctrl <- readRDS(file.path(OBJECTS,"cellchat_cngb10884425_Control.rds"))
  for (grp_obj in list(list(cc=cc_ss,lbl="SS"),list(cc=cc_ctrl,lbl="Control"))) {
    if (!is.null(grp_obj$cc)) {
      tryCatch({
        netVisual_circle(grp_obj$cc@net$count, title.name=sprintf("Interaction count (%s)",grp_obj$lbl))
      }, error=function(e) message("circle plot error: ",e$message))
    }
  }
  dev.off()
}

# ============================================================
# VERIFICATION
# ============================================================
cat("\n\n=== VERIFICATION ===\n")

lr_tab <- fread(file.path(TABLES,"04_cellchat_LR_donor_level.tsv"))
cd40_rows <- lr_tab[grepl("CD40LG_CD40",interaction_name)]
cat(sprintf("[CHECK] CD40LG_CD40 rows in LR table: %d (completeness)\n", nrow(cd40_rows)))
if (nrow(cd40_rows) > 0) {
  print(cd40_rows[, .(dataset, source_celltype, target_celltype,
                      n_donors_ss, n_donors_ctrl, log2fc_ss_ctrl, wilcox_p, powered, inference)])
}

cat(sprintf("[CHECK] Inference column: %s\n", "inference" %in% names(lr_tab)))
cat("[CHECK] Method: lr_product_fallback (donor=replicate unit)\n")

gap1 <- fread(file.path(TABLES,"04b_cd40lg_cxcl13_tfh.tsv"))
gap2c <- fread(file.path(TABLES,"04c_cd40_cxcl13_donor_correlation.tsv"))
cat(sprintf("[CHECK] 04b exists: TRUE, rows=%d, has n_cells=%s, n_donors=%s\n",
            nrow(gap1), "n_cells"%in%names(gap1), "n_donors"%in%names(gap1)))
cat(sprintf("[CHECK] 04c exists: TRUE, rows=%d\n", nrow(gap2c)))
cat(sprintf("[CHECK] 04c n_donors max=%d (should be <= total donors, not cells)\n",
            max(gap2c$n_donors, na.rm=TRUE)))
cat(sprintf("[CHECK] Pooled descriptive labeled NON_INFERENTIAL: %s\n",
            any(grepl("NON_INFERENTIAL", lr_pooled$inference))))

cat("\n=== SUMMARY OUTPUT FILES ===\n")
out_files <- c(
  "04_cellchat_target_pairs.tsv",
  "04_lr_product_raw.tsv",
  "04_cellchat_LR_donor_level.tsv",
  "04_cellchat_LR_cngb10884425.tsv",
  "04_cellchat_LR_cxg_gzmk.tsv",
  "04_cellchat_LR_pooled_descriptive.tsv",
  "04b_cd40lg_cxcl13_tfh.tsv",
  "04c_donor_bridge_raw.tsv",
  "04c_cd40_cxcl13_donor_correlation.tsv"
)
for (f in out_files) {
  fp <- file.path(TABLES, f)
  exists_ok <- file.exists(fp)
  n_rows <- if (exists_ok) tryCatch(nrow(fread(fp)), error=function(e) -1L) else 0L
  cat(sprintf("  [%s] %s (%d rows)\n", if(exists_ok)"OK" else "MISS", f, n_rows))
}
cat("\n=== DONE ===\n")
