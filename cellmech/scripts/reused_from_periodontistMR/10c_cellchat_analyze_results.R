#!/usr/bin/env Rscript
# 10c_cellchat_analyze_results.R — post-hoc: extract raw probs, compute
# perio-vs-normal delta, cell-count context, info-flow ranking.

suppressPackageStartupMessages({ library(data.table); library(CellChat) })
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a

# ---- 1. Pull raw (pre-significance-filter) communication probs ----
get_raw <- function(cc, lr_pattern, dx) {
  P  <- cc@net$prob
  pv <- cc@net$pval
  lrs <- dimnames(P)[[3]]
  hits <- grep(lr_pattern, lrs, value = TRUE)
  if (!length(hits)) return(data.table())
  rbindlist(lapply(hits, function(lr) {
    mat <- P[,,lr]; pvm <- pv[,,lr]
    data.table(
      disease         = dx,
      interaction_name = lr,
      source           = rep(rownames(mat), ncol(mat)),
      target           = rep(colnames(mat), each = nrow(mat)),
      prob_raw         = as.vector(mat),
      pval_raw         = as.vector(pvm))
  }))
}

cc_n <- readRDS("data/processed/scrna/cellchat_byrd_normal.rds")
cc_g <- readRDS("data/processed/scrna/cellchat_byrd_gingivitis.rds")
cc_p <- readRDS("data/processed/scrna/cellchat_byrd_periodontitis.rds")

raw <- rbindlist(list(
  get_raw(cc_n, "^(FGF2_|CXCL8_)", "normal"),
  get_raw(cc_g, "^(FGF2_|CXCL8_)", "gingivitis"),
  get_raw(cc_p, "^(FGF2_|CXCL8_)", "periodontitis")), fill = TRUE)

raw_nz <- raw[prob_raw > 0]
cat("\n=== rows with prob_raw > 0 per LR × disease ===\n")
print(raw_nz[, .N, by = .(interaction_name, disease)])

w <- dcast(raw_nz, source + target + interaction_name ~ disease,
           value.var = "prob_raw", fill = 0)
for (dx in c("normal","gingivitis","periodontitis")) {
  if (!dx %in% names(w)) w[, (dx) := 0]
}
setcolorder(w, c("source","target","interaction_name",
                 "normal","gingivitis","periodontitis"))
w[, delta_perio_minus_normal := periodontitis - normal]
w[, ratio_perio_over_normal := ifelse(normal > 0,
                                      periodontitis / normal, NA_real_)]
setorder(w, -periodontitis)

cat("\n=== FGF2 LR raw prob wide (top 15 by perio) ===\n")
print(w[grepl("^FGF2_", interaction_name)][1:min(15, .N)])
cat("\n=== CXCL8 LR raw prob wide (top 15 by perio) ===\n")
print(w[grepl("^CXCL8_", interaction_name)][1:min(15, .N)])

fwrite(w, "results/tables/cellchat_byrd_fgf2_cxcl8_perio_vs_normal.tsv",
       sep = "\t")

# ---- 2. Cell-count context ----
m <- fread("data/processed/scrna/byrd_cellchat_input/obs_meta.tsv")
keep_ct <- c("fibroblast","pericyte","capillary endothelial cell",
             "endothelial cell of venule","endothelial cell of artery",
             "neutrophil","macrophage","conventional dendritic cell",
             "Langerhans cell","keratinocyte",
             "endothelial cell of lymphatic vessel")
ct <- dcast(m[cell_type %in% keep_ct, .N, by = .(cell_type, disease)],
            cell_type ~ disease, value.var = "N", fill = 0L)
cat("\n=== Cell type × disease counts ===\n"); print(ct)
fwrite(ct, "results/tables/cellchat_byrd_cell_counts.tsv", sep = "\t")

# ---- 3. Info-flow pathway ranking ----
ccm <- readRDS("data/processed/scrna/cellchat_byrd_merged.rds")
pdf("results/figures/cellchat_byrd_pathway_rank.pdf", width = 7, height = 6)
rk_obj <- tryCatch(
  rankNet(ccm, mode = "comparison", stacked = FALSE, do.stat = TRUE,
          return.data = TRUE),
  error = function(e) { message("rankNet err: ", conditionMessage(e)); NULL })
dev.off()
if (!is.null(rk_obj)) {
  cat("\n=== rankNet return fields ===\n"); print(names(rk_obj))
  rdt <- tryCatch(as.data.table(rk_obj$signaling.contribution),
                  error = function(e) as.data.table(rk_obj))
  cat("\n=== Top 15 pathways by info flow ===\n")
  if ("contribution" %in% names(rdt)) {
    print(head(rdt[order(-contribution)], 15))
    print(rdt[name %in% c("FGF","CXCL") |
              (if ("pathway" %in% names(rdt)) pathway %in% c("FGF","CXCL") else FALSE)])
  } else {
    print(head(rdt, 20))
  }
  fwrite(rdt, "results/tables/cellchat_byrd_pathway_rank.tsv", sep = "\t")
}

cat("\nDone.\n")
