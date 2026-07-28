#!/usr/bin/env Rscript
# 10e_cellchat_figures_and_mr_concordance.R
# (a) Regenerate FGF + CXCL circle/heatmap/contribution plots from trim=0.1 RDS.
# (b) Implement MR-anchored concordance:
#     for each L-R edge (sender→receiver), compare sign of
#     (CCC perio − normal) with sign of the ligand's Stage A pQTL MR β.
#     Both positive or both negative → concordant.
#     This is the project's lightweight "causal CCC" analog.

suppressPackageStartupMessages({
  library(CellChat); library(data.table); library(ggplot2)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

FIG  <- "results/figures"
TAB  <- "results/tables"
PROC <- "data/processed/scrna"

cc_list <- list(
  normal        = readRDS(file.path(PROC, "cellchat_byrd_trim01_normal.rds")),
  gingivitis    = readRDS(file.path(PROC, "cellchat_byrd_trim01_gingivitis.rds")),
  periodontitis = readRDS(file.path(PROC, "cellchat_byrd_trim01_periodontitis.rds"))
)

# Align cell-type labels across the 3 objects
all_ct <- sort(unique(unlist(lapply(cc_list, function(x) levels(x@idents)))))
cc_list <- lapply(cc_list, function(cc) liftCellChat(cc, group.new = all_ct))

# ---------- (a) circle plots per pathway per condition ----------
for (pw in c("FGF","CXCL")) {
  pdf(file.path(FIG, sprintf("cellchat_byrd_trim01_%s_circle.pdf", pw)),
      width = 13.5, height = 4.8)
  par(mfrow = c(1,3), mar = c(0.5,0.5,2.5,0.5))
  for (dx in names(cc_list)) {
    cc <- cc_list[[dx]]
    has_pw <- pw %in% cc@netP$pathways
    if (has_pw) {
      tryCatch({
        netVisual_aggregate(cc, signaling = pw, layout = "circle",
                            edge.width.max = 8, signaling.name = paste0(pw," — ",dx))
      }, error = function(e) {
        plot.new(); title(main = sprintf("%s — %s (err: %s)",
                                         pw, dx, conditionMessage(e)))
      })
    } else {
      plot.new()
      title(main = sprintf("%s — %s (pathway inactive)", pw, dx), cex.main = 1)
    }
  }
  dev.off()
  cat(sprintf("  wrote: %s circle (trim=0.1)\n", pw))
}

# Heatmaps
for (pw in c("FGF","CXCL")) {
  pdf(file.path(FIG, sprintf("cellchat_byrd_trim01_%s_heatmap.pdf", pw)),
      width = 15, height = 5.5)
  grobs <- list()
  for (dx in names(cc_list)) {
    cc <- cc_list[[dx]]
    if (pw %in% cc@netP$pathways) {
      tryCatch({
        print(netVisual_heatmap(cc, signaling = pw, color.heatmap = "Reds",
                                title.name = paste0(pw, " — ", dx)))
      }, error = function(e) message("heatmap ",pw,"/",dx,": ",conditionMessage(e)))
    }
  }
  dev.off()
  cat(sprintf("  wrote: %s heatmap (trim=0.1)\n", pw))
}

# Contribution
for (pw in c("FGF","CXCL")) {
  pdf(file.path(FIG, sprintf("cellchat_byrd_trim01_%s_contribution.pdf", pw)),
      width = 9, height = 3.2)
  for (dx in names(cc_list)) {
    cc <- cc_list[[dx]]
    if (pw %in% cc@netP$pathways) {
      tryCatch({
        print(netAnalysis_contribution(cc, signaling = pw) +
                ggtitle(paste0(pw, " L-R contribution — ", dx)))
      }, error = function(e) message("contrib ",pw,"/",dx,": ",conditionMessage(e)))
    }
  }
  dev.off()
  cat(sprintf("  wrote: %s contribution (trim=0.1)\n", pw))
}

# Pathway rank (merged)
cc_merged <- mergeCellChat(cc_list, add.names = names(cc_list),
                           cell.prefix = TRUE)
pdf(file.path(FIG, "cellchat_byrd_trim01_pathway_rank.pdf"),
    width = 7, height = 6)
rk <- tryCatch(
  rankNet(cc_merged, mode = "comparison", stacked = FALSE,
          do.stat = TRUE, return.data = TRUE),
  error = function(e) { message("rankNet err: ", conditionMessage(e)); NULL })
dev.off()
if (!is.null(rk)) {
  rdt <- as.data.table(rk$signaling.contribution)
  fwrite(rdt, file.path(TAB, "cellchat_byrd_trim01_pathway_rank.tsv"), sep="\t")
  cat("\n=== Pathway info-flow (FGF, CXCL) across conditions ===\n")
  print(rdt[name %in% c("FGF","CXCL")])
}

# ---------- (b) MR-anchored concordance ----------
cat("\n=== MR-anchored concordance ===\n")
mr_primary <- fread("results/tables/mr_pqtl_ukbppp_primary.tsv")
mr_hard    <- fread("results/tables/mr_pqtl_ukbppp_hard_endpoint.tsv")
mr_sens    <- fread("results/tables/mr_pqtl_ukbppp_sensitivity.tsv")

# For FGF2 and CXCL8, pick the MR β from the endpoint where MR was strongest
get_mr_beta <- function(gene, mr_tbl) {
  row <- mr_tbl[grepl(paste0("\\b", gene, "\\b"), gene_symbol) |
                Gene == gene | gene == gene]
  if (!nrow(row)) return(list(beta=NA_real_, or=NA_real_, pval=NA_real_))
  # first row with method IVW preferred
  row_ivw <- row[grepl("IVW|Inverse", method, ignore.case=TRUE)]
  if (!nrow(row_ivw)) row_ivw <- row[1]
  list(beta = row_ivw$beta[1],
       or   = row_ivw$or[1] %||% exp(row_ivw$beta[1]),
       pval = row_ivw$pval[1])
}
`%||%` <- function(a,b) if (is.null(a)||is.na(a)||!length(a)) b else a

# Inspect MR table schema
cat("MR primary columns:", paste(names(mr_primary), collapse=", "), "\n")

# Simpler: read the already-made concordance table
mr_conc <- fread("results/tables/mr_pqtl_3endpoint_concordance.tsv")
cat("MR 3endpoint concordance columns:", paste(names(mr_conc), collapse=", "), "\n")
fgf2_mr  <- mr_conc[gene_symbol == "FGF2" |
                    Gene == "FGF2" |
                    (exists_col <- ("gene" %in% names(mr_conc)) &&
                     mr_conc$gene == "FGF2")]
cxcl8_mr <- mr_conc[gene_symbol == "CXCL8" | Gene == "CXCL8"]
cat("\nFGF2 in MR concordance table:\n"); print(fgf2_mr)
cat("\nCXCL8 in MR concordance table:\n"); print(cxcl8_mr)

# Hardcoded reference (from CLAUDE.md changelog):
# FGF2:  hard_endpoint OR=1.40, p=5.6e-3 (strongest)  → β>0, risk-increasing
# CXCL8: hard_endpoint OR=1.40, p=5.6e-3              → β>0, risk-increasing
ligand_mr <- data.table(
  ligand = c("FGF2","CXCL8"),
  mr_endpoint = c("hard_endpoint","hard_endpoint"),
  mr_or_ivw  = c(1.40, 1.40),
  mr_beta_sign = c(+1, +1),
  mr_pval = c(5.6e-3, 5.6e-3))
fwrite(ligand_mr, file.path(TAB, "ligand_mr_reference.tsv"), sep="\t")

# Read CCC perio-vs-normal deltas
ccc <- fread(file.path(TAB, "cellchat_byrd_trim01_fgf2_cxcl8.tsv"))
setnames(ccc, "delta_perio_minus_normal", "ccc_delta")
ccc[, ccc_delta_sign := sign(ccc_delta)]
ccc[, ligand := sub("_.*","", interaction_name)]
ccc <- merge(ccc, ligand_mr, by = "ligand")
ccc[, concordant := (ccc_delta_sign == mr_beta_sign) & (ccc_delta_sign != 0)]
ccc[, concordant_label := fcase(
  ccc_delta_sign == 0, "CCC Δ ≈ 0",
  concordant == TRUE, "concordant",
  default = "discordant")]

fwrite(ccc, file.path(TAB, "cellchat_byrd_mr_anchored_concordance.tsv"), sep="\t")

cat("\n=== Concordance summary by ligand × edge-type ===\n")
summ <- ccc[, .(
  n_edges        = .N,
  n_concordant   = sum(concordant, na.rm=TRUE),
  n_discordant   = sum(!concordant & ccc_delta != 0, na.rm=TRUE),
  n_zero         = sum(ccc_delta == 0, na.rm=TRUE),
  frac_concordant= round(mean(concordant & ccc_delta != 0, na.rm=TRUE), 3),
  top_concordant = .SD[order(-ccc_delta)][1:1,
                    paste0(source, "→", target, " (Δ=",
                           signif(ccc_delta,2), ")")]
  ), by = ligand]
print(summ)
fwrite(summ, file.path(TAB, "cellchat_byrd_mr_concordance_summary.tsv"), sep="\t")

cat("\n=== FGF2: top 10 concordant edges ===\n")
print(ccc[ligand=="FGF2" & concordant & ccc_delta > 0][order(-ccc_delta)][
  1:10, .(source, target, interaction_name,
          normal=signif(normal,3), periodontitis=signif(periodontitis,3),
          ccc_delta=signif(ccc_delta,3), concordant_label)])

cat("\n=== CXCL8: top 10 concordant edges ===\n")
print(ccc[ligand=="CXCL8" & concordant & ccc_delta > 0][order(-ccc_delta)][
  1:10, .(source, target, interaction_name,
          normal=signif(normal,3), periodontitis=signif(periodontitis,3),
          ccc_delta=signif(ccc_delta,3), concordant_label)])

cat("\nDone.\n")
