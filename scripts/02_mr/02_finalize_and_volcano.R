#!/usr/bin/env Rscript
# 02_finalize_and_volcano.R
# Consume the incremental _mr_primary_progress.tsv, compute OR/CI, write final
# tables, and draw a Nature-Communications-style volcano plot (8 cm, 7 pt).

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(ggplot2); library(ggrepel); library(scales)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
source("scripts/utils/save_fig_with_meta.R")
cfg <- load_config()

USE_CLUMPED <- as.logical(Sys.getenv("USE_CLUMPED", "FALSE"))
SFX   <- if (USE_CLUMPED) "_clumped" else ""
prog  <- fread(sprintf("results/tables/_mr_primary_progress%s.tsv", SFX), fill = TRUE)
prog  <- prog[!is.na(method) & method != "" & !is.na(pval)]
prog[, OR    := exp(b)]
prog[, OR_lo := exp(b - 1.96*se)]
prog[, OR_hi := exp(b + 1.96*se)]

n_genes_tested <- uniqueN(prog$gene)
alpha_bonf <- 0.05 / n_genes_tested
z_alpha    <- qnorm(1 - alpha_bonf/2)

# Primary = top-SNP Wald ratio; IVW used when single-IV Wald absent
primary <- prog[mode == "top_snp" & method == "Wald ratio"]
ivw     <- prog[mode == "all_cis" & method == "Inverse variance weighted"]
egger   <- prog[mode == "all_cis" & method == "MR Egger"]
wm      <- prog[mode == "all_cis" & method == "Weighted median"]

# Compose one row per gene: prefer Wald; fallback IVW if Wald absent.
primary_gene <- primary[, .(gene, method_primary = "Wald ratio",
                            b, se, pval, OR, OR_lo, OR_hi, n_iv)]
have <- primary_gene$gene
extra <- ivw[!(gene %in% have),
             .(gene, method_primary = "IVW", b, se, pval, OR, OR_lo, OR_hi, n_iv)]
pri <- rbind(primary_gene, extra)
setorder(pri, pval)
pri[, padj := p.adjust(pval, method = "BH")]
pri[, bonf_sig := pval < alpha_bonf]

# Robustness flags: IVW same-sign + nominal; Egger same-sign; WM same-sign
augment <- function(x, tag) x[, .(gene, ! paste0("b_", tag) := b,
                                   ! paste0("p_", tag) := pval)]
merge_flag <- function(pri, x, tag) {
  m <- x[, .(gene, b_x = b, p_x = pval)]
  setnames(m, c("gene", paste0("b_", tag), paste0("p_", tag)))
  merge(pri, m, by = "gene", all.x = TRUE)
}
pri <- merge_flag(pri, ivw,   "ivw")
pri <- merge_flag(pri, egger, "egger")
pri <- merge_flag(pri, wm,    "wm")
pri[, robust_IVW   := !is.na(b_ivw)   & sign(b) == sign(b_ivw)   & p_ivw   < 0.05]
pri[, robust_Egger := !is.na(b_egger) & sign(b) == sign(b_egger) & p_egger < 0.05]
pri[, robust_WM    := !is.na(b_wm)    & sign(b) == sign(b_wm)    & p_wm    < 0.05]
pri[, n_robust := robust_IVW + robust_Egger + robust_WM]

fwrite(pri,  sprintf("results/tables/mr_primary_results%s.tsv",    SFX), sep = "\t")
fwrite(prog, sprintf("results/tables/mr_all_methods_long%s.tsv",   SFX), sep = "\t")
cat(sprintf("\n=== Summary ===\n"))
cat(sprintf("  genes tested:          %d\n", n_genes_tested))
cat(sprintf("  alpha Bonferroni:      %.2e (0.05 / %d)\n", alpha_bonf, n_genes_tested))
cat(sprintf("  Bonferroni-sig genes:  %d\n", sum(pri$bonf_sig)))
cat(sprintf("  FDR<0.05 genes:        %d\n", sum(pri$padj < 0.05)))
cat(sprintf("\nTop 20 by primary p:\n"))
print(head(pri[, .(gene, method_primary, n_iv, OR = round(OR,3),
                   OR_lo = round(OR_lo,3), OR_hi = round(OR_hi,3),
                   pval = signif(pval,3), padj = signif(padj,3),
                   robust_IVW, robust_Egger, robust_WM)], 20))

# ---- Volcano (NC style: 8 cm, 7 pt) ----
pri[, log10p := -log10(pmax(pval, 1e-300))]
pri[, sig_class := ifelse(bonf_sig, "Bonf",
                   ifelse(padj < 0.05, "FDR", "NS"))]
pri[, label_it := bonf_sig]
# color: up (OR>1) vs down (OR<1)
pri[, direction := ifelse(b > 0, "Risk (OR>1)", "Protective (OR<1)")]
pri[sig_class == "NS", direction := NA]

top_n <- 12
top_lab <- head(pri[bonf_sig == TRUE], top_n)

p <- ggplot(pri, aes(x = b, y = log10p)) +
  geom_vline(xintercept = 0, linewidth = 0.2, color = "grey50") +
  geom_hline(yintercept = -log10(alpha_bonf), linetype = "dashed",
             linewidth = 0.3, color = "grey40") +
  geom_point(data = pri[sig_class == "NS"], color = "grey75", size = 0.6, stroke = 0) +
  geom_point(data = pri[sig_class == "FDR"], aes(color = direction), size = 0.8, stroke = 0, alpha = 0.8) +
  geom_point(data = pri[sig_class == "Bonf"], aes(color = direction), size = 1.2, stroke = 0) +
  ggrepel::geom_text_repel(
    data = top_lab, aes(label = gene), size = 2,
    box.padding = 0.2, point.padding = 0.1,
    segment.size = 0.15, segment.color = "grey40",
    max.overlaps = 20, min.segment.length = 0) +
  scale_color_manual(
    values = c("Risk (OR>1)" = "#D7263D", "Protective (OR<1)" = "#1B4965"),
    name = NULL, na.value = "grey75", drop = TRUE) +
  scale_x_continuous(breaks = seq(-2, 2, 0.5)) +
  labs(x = expression("MR causal estimate  "*beta*" (log OR per SD of expression)"),
       y = expression(-log[10]~italic(p)),
       title = "Druggable cis-eQTL MR -> HNSCC",
       subtitle = sprintf("Primary: Wald ratio (fallback IVW).  %d genes tested.  \u03b1=%.1e (Bonferroni).",
                          n_genes_tested, alpha_bonf)) +
  theme(legend.position = c(0.98, 0.02), legend.justification = c(1,0),
        legend.background = element_blank(),
        legend.key.size   = unit(2.5, "mm"))

save_fig_with_meta(
  plot      = p,
  out_base  = sprintf("results/figures/Fig1_mr_volcano%s", SFX),
  width_cm  = 8,
  height_cm = 6.5,
  meta = list(
    title       = "MR volcano: druggable cis-eQTL -> HNSCC",
    panel       = "Fig1",
    exposure    = "eQTLGen blood cis-eQTL (Tier 1 Open Targets druggable; 1,500 genes)",
    outcome     = cfg$outcomes$primary$label,
    n_cases     = cfg$outcomes$primary$n_cases,
    n_controls  = cfg$outcomes$primary$n_controls,
    n_genes_tested   = n_genes_tested,
    alpha_bonf       = alpha_bonf,
    n_bonferroni_sig = sum(pri$bonf_sig),
    n_FDR05_sig      = sum(pri$padj < 0.05),
    labeled_hits     = top_lab$gene,
    top_hits_OR_p    = lapply(seq_len(nrow(top_lab)), function(i) {
      list(gene = top_lab$gene[i], OR = round(top_lab$OR[i],3),
           OR_CI = paste0("[", round(top_lab$OR_lo[i],3), ", ",
                          round(top_lab$OR_hi[i],3), "]"),
           pval = signif(top_lab$pval[i],3),
           n_iv = top_lab$n_iv[i],
           robust_IVW   = top_lab$robust_IVW[i],
           robust_Egger = top_lab$robust_Egger[i],
           robust_WM    = top_lab$robust_WM[i])
    }),
    method      = "TwoSampleMR Wald ratio / IVW; colors: risk (red) vs protective (navy). Dashed line: Bonferroni \u03b1.",
    source_script = "scripts/02_mr/02_finalize_and_volcano.R",
    source_tables = c(
      "results/tables/mr_primary_results.tsv",
      "results/tables/mr_all_methods_long.tsv"
    )
  )
)
cat(sprintf("\nWrote Fig1 volcano + meta JSON.\n"))
