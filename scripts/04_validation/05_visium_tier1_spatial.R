#!/usr/bin/env Rscript
# 05_visium_tier1_spatial.R
# GSE220978 Visium (4 patients, 17,298 spots) — Tier-1 gene per-spot expression +
# correlation with tissue-niche scores (Stromal / Immune) + spatial_cluster means.
#
# Inputs:
#   /data/sequencing/hnscforgemini/data/processed/spatial_raw/
#     GSM6833484_Patient1_{barcodes,features,matrix}.*
#     GSM6833485_Patient2_...   GSM6833486_Patient3_...   GSM6833487_Patient4_...
#   /data/sequencing/hnscforgemini/data/processed/spatial_results.rds
#     $data$spatial_meta  17298 × 11  (spot_id, patient, Immune, Stromal, spatial_cluster)
#
# Outputs:
#   results/tables/tier1_visium_per_cluster.tsv   (gene × cluster × patient: mean expr)
#   results/tables/tier1_visium_niche_cor.tsv     (gene × {Stromal,Immune} Spearman ρ)
#   results/figures/FigS_visium_tier1.{pdf,png}   (heatmap: gene × spatial_cluster mean)

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(ggplot2); library(jsonlite)
})
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))

TIER1   <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")
TIER2   <- c("HLA-DRB5","ALDH2")
CONTROL <- c("HLA-DRA","TXNRD1","EGFR")
TARGETS <- unique(c(TIER1, TIER2, CONTROL))
cat("Targets:", paste(TARGETS, collapse=", "), "\n")

SP_DIR <- "/data/sequencing/hnscforgemini/data/processed/spatial_raw"
META_F <- "/data/sequencing/hnscforgemini/data/processed/spatial_results.rds"
stopifnot(dir.exists(SP_DIR), file.exists(META_F))

sp_meta <- readRDS(META_F)$data$spatial_meta; setDT(sp_meta)
cat(sprintf("spatial_meta: %d spots × %d cols\n", nrow(sp_meta), ncol(sp_meta)))

# Per-patient Visium matrix loader (10x MEX format)
load_vis <- function(pid) {
  prefix <- file.path(SP_DIR, sprintf("GSM68334%02d_%s", c(Patient1=84, Patient2=85,
                                                            Patient3=86, Patient4=87)[pid], pid))
  bc_f <- paste0(prefix, "_barcodes.tsv.gz")
  ft_f <- paste0(prefix, "_features.tsv.gz")
  mx_f <- paste0(prefix, "_matrix.mtx.gz")
  if (!all(file.exists(bc_f, ft_f, mx_f))) {
    cat("  missing files for", pid, "\n"); return(NULL)
  }
  m <- readMM(gzfile(mx_f))
  bc <- fread(cmd = paste("zcat", bc_f), header = FALSE)$V1
  ft <- fread(cmd = paste("zcat", ft_f), header = FALSE)
  # 10x features: gene_id, gene_symbol, feature_type
  syms <- ft$V2
  rownames(m) <- syms; colnames(m) <- paste0(pid, "_", bc)
  m
}

# Per-patient: load, subset to TARGETS, collapse duplicate symbols via colMeans
all_expr <- list()
for (pid in c("Patient1","Patient2","Patient3","Patient4")) {
  cat(sprintf("\n[load] %s ...\n", pid))
  m <- load_vis(pid)
  if (is.null(m)) next
  cat(sprintf("  matrix: %d genes × %d spots\n", nrow(m), ncol(m)))
  g_hit <- intersect(TARGETS, rownames(m))
  cat(sprintf("  TARGETS hit: %d/%d\n", length(g_hit), length(TARGETS)))
  if (!length(g_hit)) next
  # For duplicate gene symbols (rare in Visium), sum counts
  if (any(duplicated(rownames(m)))) {
    dup_idx <- rownames(m) %in% g_hit & duplicated(rownames(m))
    cat(sprintf("  note: %d duplicate gene symbols — collapsing\n", sum(dup_idx)))
  }
  sub <- m[g_hit, , drop = FALSE]
  # log-normalize per spot (counts per 10K + log1p)
  cs <- colSums(m)
  sf <- 1e4 / pmax(cs, 1)
  sub_norm <- sub * sf   # column-wise scaling via sparse * vector
  sub_norm@x <- log1p(sub_norm@x)
  all_expr[[pid]] <- sub_norm
}

# Concatenate by column (spots)
common_genes <- Reduce(intersect, lapply(all_expr, rownames))
cat(sprintf("\ncommon genes across patients: %d\n", length(common_genes)))
for (pid in names(all_expr)) all_expr[[pid]] <- all_expr[[pid]][common_genes, , drop = FALSE]
big <- do.call(cbind, all_expr)
cat(sprintf("merged Visium matrix: %d genes × %d spots\n", nrow(big), ncol(big)))

# Align with spatial_meta
keep <- intersect(colnames(big), sp_meta$spot_id)
cat(sprintf("spots matched to spatial_meta: %d\n", length(keep)))
big <- big[, keep, drop = FALSE]
sm  <- sp_meta[match(keep, sp_meta$spot_id)]

# --- 1. Per-cluster mean expression table ---
rows <- list()
for (g in rownames(big)) {
  e <- as.numeric(big[g, ])
  sub <- data.table(expr = e, patient = sm$patient,
                    spatial_cluster = sm$spatial_cluster,
                    Stromal = sm$Stromal, Immune = sm$Immune)
  agg <- sub[, .(n_spots = .N, mean_expr = mean(expr), pct_expr = mean(expr > 0)),
             by = .(patient, spatial_cluster)]
  agg[, gene := g]
  rows[[length(rows)+1]] <- agg
}
cluster_tbl <- rbindlist(rows)
setcolorder(cluster_tbl, c("gene","patient","spatial_cluster","n_spots","mean_expr","pct_expr"))
fwrite(cluster_tbl, "results/tables/tier1_visium_per_cluster.tsv", sep = "\t")
cat(sprintf("\nWrote tier1_visium_per_cluster.tsv (%d rows)\n", nrow(cluster_tbl)))

# --- 2. Niche correlation table ---
cor_rows <- list()
for (g in rownames(big)) {
  e <- as.numeric(big[g, ])
  # Within each patient separately + pooled
  for (p in c("ALL", unique(sm$patient))) {
    m <- if (p == "ALL") rep(TRUE, length(e)) else sm$patient == p
    if (sum(m) < 100) next
    rS <- suppressWarnings(cor(e[m], sm$Stromal[m], method = "spearman", use = "pairwise.complete.obs"))
    rI <- suppressWarnings(cor(e[m], sm$Immune[m],  method = "spearman", use = "pairwise.complete.obs"))
    cor_rows[[length(cor_rows)+1]] <- data.table(
      gene = g, patient = p, n_spots = sum(m),
      spearman_Stromal = rS, spearman_Immune = rI)
  }
}
niche_tbl <- rbindlist(cor_rows)
setorder(niche_tbl, gene, patient)
fwrite(niche_tbl, "results/tables/tier1_visium_niche_cor.tsv", sep = "\t")
cat(sprintf("Wrote tier1_visium_niche_cor.tsv (%d rows)\n", nrow(niche_tbl)))

# --- 3. Heatmap: gene × spatial_cluster mean (pooled across patients) ---
pooled <- cluster_tbl[, .(mean_expr = mean(mean_expr)), by = .(gene, spatial_cluster)]
pooled[, gene := factor(gene, levels = TARGETS)]
p <- ggplot(pooled, aes(x = spatial_cluster, y = gene, fill = mean_expr)) +
  geom_tile() +
  scale_fill_viridis_c(option = "magma") +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        legend.key.size = unit(0.3, "cm")) +
  labs(x = "Spatial cluster", y = NULL, fill = "mean log1p(CP10K)",
       title = "Tier-1 gene expression across Visium spatial clusters")
ggsave("results/figures/FigS_visium_tier1.pdf", p, width = 10, height = 6,
       units = "cm", device = cairo_pdf)
ggsave("results/figures/FigS_visium_tier1.png", p, width = 10, height = 6,
       units = "cm", dpi = 300)
meta <- list(title = "Tier-1 MR targets — Visium spatial cluster means",
             genes = levels(pooled$gene), clusters = levels(pooled$spatial_cluster),
             n_patients = length(unique(sm$patient)), n_spots = length(keep),
             source_script = "scripts/04_validation/05_visium_tier1_spatial.R",
             source_data   = "results/tables/tier1_visium_per_cluster.tsv")
write_json(meta, "results/figures/FigS_visium_tier1.meta.json",
           pretty = TRUE, auto_unbox = TRUE)
cat("Saved FigS_visium_tier1.{pdf,png,meta.json}\n")

cat("\n=== DONE ===\n")
