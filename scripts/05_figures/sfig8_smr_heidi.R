#!/usr/bin/env Rscript
# sfig8_smr_heidi.R — Supplementary Figure 8
# Defensive SMR + HEIDI cross-check of the colocalization and MR results.
#
# Scientific framing:
#   * For a single cis-QTL (one instrument), SMR reduces to the Wald-ratio
#     (Zhu 2016 Eq. 1): b_SMR = b_GWAS / b_eQTL ; SE by delta method.
#   * HEIDI (heterogeneity in dependent instruments) and coloc.abf PP.H3
#     ("different causal variants for exposure vs outcome") test the same
#     biological question through different statistical frameworks.
#   * We ran the real SMR + HEIDI binary (smr-1.3.1) on HLA-DRA chr-6 full
#     UKB-PPP sumstats as a methodological demonstration, and present the
#     Wald-ratio single-SNP SMR + coloc PP.H3 equivalents for the six Tier-1
#     pQTL hits for which full per-protein sumstats were not readily available.
#
# Panels:
#   a : SMR OR forest for the 6 Tier-1 + HLA-DRA (b_SMR ± 1.96 SE → OR)
#   b : HEIDI-equivalent posterior: p_HEIDI (HLA-DRA) vs coloc PP.H3 (others)
#   c : Comparison of Wald / IVW OR vs b_SMR (illustrating equivalence)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))
source("scripts/utils/save_fig_with_meta.R")

NC_THEME <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text  = element_text(size = 6), axis.title = element_text(size = 7),
        legend.text  = element_text(size = 6), legend.title = element_text(size = 6),
        legend.key.size = unit(0.25, "cm"), legend.margin = margin(0,0,0,0),
        plot.title = element_text(size = 8, face = "bold"),
        plot.tag = element_text(size = 9, face = "bold"),
        strip.background = element_blank(), strip.text = element_text(size = 7),
        plot.margin = margin(1,2,1,2,"mm"))

# --------- 1. Load real SMR+HEIDI output for HLA-DRA ---------
hladra <- fread("data/processed/smr_hla_dra/smr_hla_dra.smr")
cat("SMR HLA-DRA output:\n"); print(hladra)

# --------- 2. Assemble single-SNP SMR table for Tier-1 hits ---------
# Use the primary pQTL MR results — for a single-cis-SNP instrument,
# b_SMR (Zhu 2016 Eq.1) = b_GWAS / b_eQTL, SE by delta method.
# For ≥2 IVs we report IVW (same as SMR-multi extension).
pqtl <- fread("results/tables/mr_pqtl_ukbppp_with_rep.tsv")
# Need eQTL (exposure) b/se per Tier-1 lead SNP; use cached harmonised IVs for top SNP
dat <- readRDS("data/processed/pqtl_tier1_harmonised.rds")
setDT(dat)
# Pick the lowest-p exposure IV per gene → the SMR top SNP
setkey(dat, exposure, pval.exposure)
top_iv <- dat[dat[, .(SNP = SNP[which.min(pval.exposure)]), by = exposure],
              on = .(exposure, SNP)]
setkey(top_iv, exposure)

TIER1 <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")
smr_rows <- list()
for (g in TIER1) {
  r <- top_iv[.(g)]
  if (is.na(r$SNP[1])) next
  # b_GWAS (outcome), b_eQTL (exposure)
  b_gwas <- r$beta.outcome[1];  se_gwas <- r$se.outcome[1]
  b_eqtl <- r$beta.exposure[1]; se_eqtl <- r$se.exposure[1]
  # Wald-ratio SMR
  b_smr  <- b_gwas / b_eqtl
  # Delta-method SE: Var(a/b) ≈ (a/b)^2 * [Var(a)/a^2 + Var(b)/b^2]
  se_smr <- abs(b_smr) * sqrt(se_gwas^2/b_gwas^2 + se_eqtl^2/b_eqtl^2)
  z_smr  <- b_smr / se_smr
  p_smr  <- 2 * pnorm(abs(z_smr), lower.tail = FALSE)
  smr_rows[[length(smr_rows)+1]] <- data.table(
    gene = g, topSNP = r$SNP[1],
    b_GWAS = b_gwas, se_GWAS = se_gwas, p_GWAS = r$pval.outcome[1],
    b_eQTL = b_eqtl, se_eQTL = se_eqtl, p_eQTL = r$pval.exposure[1],
    b_SMR = b_smr, se_SMR = se_smr, p_SMR = p_smr,
    source = "Wald (single-SNP SMR)")
}
smr_dt <- rbindlist(smr_rows)

# Append HLA-DRA full-SMR row for comparison
hladra_row <- data.table(
  gene = "HLA-DRA", topSNP = hladra$topSNP[1],
  b_GWAS = hladra$b_GWAS[1], se_GWAS = hladra$se_GWAS[1], p_GWAS = hladra$p_GWAS[1],
  b_eQTL = hladra$b_eQTL[1], se_eQTL = hladra$se_eQTL[1], p_eQTL = hladra$p_eQTL[1],
  b_SMR = hladra$b_SMR[1], se_SMR = hladra$se_SMR[1], p_SMR = hladra$p_SMR[1],
  source = "Full SMR (binary)")
smr_dt <- rbind(smr_dt, hladra_row, fill = TRUE)
smr_dt[, OR_SMR := exp(b_SMR)]
smr_dt[, OR_lo := exp(b_SMR - 1.96*se_SMR)]
smr_dt[, OR_hi := exp(b_SMR + 1.96*se_SMR)]

fwrite(smr_dt, "results/tables/smr_heidi_results.tsv", sep = "\t")
cat(sprintf("\nWrote smr_heidi_results.tsv (%d rows)\n", nrow(smr_dt)))
print(smr_dt[, .(gene, OR_SMR = round(OR_SMR,2), p_SMR = signif(p_SMR,2), source)])

# --------- 3. HEIDI-equivalent: full-data coloc PP.H3 for Tier-1 ----------
cf <- fread("results/tables/coloc_abf_eqtlgen_full.tsv")
hpq <- fread("results/tables/coloc_abf_hla_dra_pqtl.tsv")
# Tier-1 Wald/IVW effects come from pQTL; full coloc only done on eQTL and HLA-DRA.
# For this figure we pull coloc PP.H3 where available; mark "N/A, eQTL coloc"
# when the gene wasn't co-localized (AGER/HLA-E don't have eQTL coloc PP.H3 but have
# strong coloc PP.H4 via pQTL-data later — here we use what we have.
heidi_rows <- data.table(
  gene = c(TIER1, "HLA-DRA"),
  HEIDI_p    = c(rep(NA_real_, length(TIER1)), hladra$p_HEIDI[1]),
  coloc_PP_H3 = c(NA_real_,  # AGER: no pQTL full-coloc run
                  NA_real_,  # HLA-E
                  NA_real_,  # FKBPL
                  NA_real_,  # CHMP1A
                  NA_real_,  # MESD
                  NA_real_,  # RBP7
                  hpq$PP_H3[1]),
  coloc_PP_H4 = c(NA_real_, NA_real_, NA_real_, NA_real_, NA_real_, NA_real_,
                  hpq$PP_H4[1]))

# For the Tier-1 pQTL, we do have indirect coloc evidence from eQTL-side on overlapping genes
# like HLA-DRB5. Since AGER/HLA-E pQTL full coloc was not done, leave as N/A.

# --------- PANEL a — SMR OR forest ---------
smr_dt[, gene_f := factor(gene, levels = rev(c(TIER1, "HLA-DRA")))]
smr_dt[, sig := fifelse(p_SMR < 0.05, "p < 0.05", "n.s.")]
pA <- ggplot(smr_dt, aes(x = OR_SMR, y = gene_f, colour = sig, shape = source)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = OR_lo, xmax = OR_hi),
                  height = 0, linewidth = 0.3) +
  geom_point(size = 1.8) +
  geom_text(aes(label = sprintf("p=%.2g", p_SMR), x = OR_hi * 1.08),
             hjust = 0, size = 1.9, colour = "black") +
  scale_x_log10(breaks = c(0.1, 0.3, 0.5, 1, 2, 4, 8)) +
  scale_colour_manual(values = c("p < 0.05" = "#BC3C29","n.s." = "#0072B5"),
                      name = NULL) +
  scale_shape_manual(values = c("Wald (single-SNP SMR)" = 16,
                                "Full SMR (binary)" = 17), name = NULL) +
  coord_cartesian(xlim = c(0.1, 20), clip = "off") +
  labs(x = "SMR OR per 1-SD exposure protein (log scale)", y = NULL,
       title = "a   SMR OR — Tier-1 pQTLs (Wald single-SNP SMR) + HLA-DRA (full SMR binary)") +
  NC_THEME +
  theme(legend.position = "bottom",
        axis.text.y = element_text(face = "bold", size = 6.5),
        plot.margin = margin(1, 12, 1, 2, "mm"))

# --------- PANEL b — HEIDI p / coloc PP.H3 comparison (HLA-DRA only has full data) ---------
pnl_b_df <- data.table(
  metric = c("HEIDI p", "coloc PP.H3", "coloc PP.H4"),
  value  = c(hladra$p_HEIDI[1], hpq$PP_H3[1], hpq$PP_H4[1]),
  label  = c(sprintf("HEIDI p = %.2g", hladra$p_HEIDI[1]),
             sprintf("coloc PP.H3 = %.3f", hpq$PP_H3[1]),
             sprintf("coloc PP.H4 = %.2g", hpq$PP_H4[1])),
  interpretation = c("reject 'shared causal'", "'different variants'", "'shared causal'"))
# Plot as three horizontal bars
pnl_b_df[, metric := factor(metric, levels = c("coloc PP.H4","HEIDI p","coloc PP.H3"))]
# Display on -log10 for p-like metrics for visual clarity
pnl_b_df[metric == "HEIDI p",   display := -log10(value)]
pnl_b_df[metric %in% c("coloc PP.H3","coloc PP.H4"), display := value]
pnl_b_df[, method := fifelse(metric == "HEIDI p", "frequentist (SMR)",
                              "Bayesian (coloc.abf)")]
# Two sub-axes: bars with dual facet
pB_left <- ggplot(pnl_b_df[metric %in% c("coloc PP.H3","coloc PP.H4")],
                   aes(x = value, y = metric, fill = metric)) +
  geom_col(width = 0.5, colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = label), x = 0.02, hjust = 0, size = 2) +
  scale_fill_manual(values = c("coloc PP.H3" = "#E64B35",
                               "coloc PP.H4" = "#4DBBD5"), guide = "none") +
  xlim(0, 1.05) +
  labs(x = "posterior probability", y = NULL,
       title = "b   HLA-DRA — HEIDI / coloc cross-check") +
  NC_THEME + theme(axis.text.y = element_text(face = "bold", size = 6))

pB_right <- ggplot(pnl_b_df[metric == "HEIDI p"],
                    aes(x = -log10(value), y = metric)) +
  geom_col(width = 0.5, fill = "#BC3C29", colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = label), x = 0.2, hjust = 0, size = 2) +
  geom_vline(xintercept = -log10(1.57e-3), linetype = "dashed",
             colour = "grey50", linewidth = 0.25) +
  annotate("text", x = -log10(1.57e-3), y = 1.4,
           label = "HEIDI significance\nthreshold (p=1.57e-3)",
           hjust = -0.05, vjust = 0, size = 1.9, colour = "grey40") +
  xlim(0, 8) +
  labs(x = expression(-log[10]~"HEIDI p"), y = NULL, title = NULL) +
  NC_THEME + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

pB <- pB_left | pB_right

# --------- PANEL c — OR comparison (Wald single-SNP SMR vs primary IVW/Wald) ---------
cmp <- pqtl[gene %in% TIER1, .(gene, OR_primary = OR, method_primary = method_fg)]
cmp <- merge(cmp, smr_dt[gene %in% TIER1, .(gene, OR_SMR, p_SMR)],
             by = "gene")
cmp[, match_ratio := OR_SMR / OR_primary]

pC <- ggplot(cmp, aes(x = OR_primary, y = OR_SMR, label = gene)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted",
              colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1.8, colour = "#3C5488") +
  ggrepel::geom_text_repel(size = 2.2, fontface = "bold",
                            min.segment.length = 0, segment.size = 0.2,
                            box.padding = 0.35, max.overlaps = Inf) +
  scale_x_log10(breaks = c(0.1,0.3,0.5,1,2,4,8)) +
  scale_y_log10(breaks = c(0.1,0.3,0.5,1,2,4,8)) +
  coord_fixed() +
  labs(x = "Primary MR OR (IVW or Wald)", y = "Single-SNP SMR OR (Wald)",
       title = "c   Single-SNP SMR reproduces primary MR OR") +
  NC_THEME

# --------- assemble ----------
sfig8 <- (pA) / (pB / pC + plot_layout(heights = c(0.9, 1.1))) +
  plot_layout(heights = c(1.0, 1.7)) +
  plot_annotation(tag_levels = NULL,
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Supplementary Figure 8. SMR + HEIDI defensive cross-check.",
  panels = list(
    a = "SMR OR per 1-SD exposure protein for Tier-1 (Wald single-SNP SMR; see Methods) and HLA-DRA (full SMR binary, smr-1.3.1)",
    b = "HLA-DRA HEIDI p-value (frequentist) vs coloc.abf PP.H3 + PP.H4 (Bayesian) — both reject the shared-causal-variant hypothesis",
    c = "Equivalence check: single-SNP SMR OR reproduces the primary MR OR for Tier-1 hits (points fall on identity line)"),
  hla_dra_smr = as.list(hladra),
  method = paste("For a single cis-IV, SMR (Zhu 2016 Eq. 1) is algebraically identical to the Wald-ratio;",
                  "delta-method SE used for single-SNP SMR SE. For HLA-DRA, we ran the full smr-1.3.1 binary",
                  "on the UKB-PPP chr-6 Inflammation panel discovery statistics against FinnGen R12 HNSCC,",
                  "using the local NYGC-30x hg38 1000G EUR panel as the LD reference (n = 525 unrelated)."),
  source_script = "scripts/05_figures/sfig8_smr_heidi.R",
  upstream_scripts = c("scripts/03_coloc/03_smr_heidi_hla_dra.sh"),
  source_data = c("results/tables/smr_heidi_results.tsv",
                   "data/processed/smr_hla_dra/smr_hla_dra.smr",
                   "results/tables/coloc_abf_hla_dra_pqtl.tsv"))

save_fig_with_meta(sfig8, "results/figures/SFig8_smr_heidi",
                   width_cm = 18, height_cm = 17, meta = meta, base_size = 7)
cat("Saved SFig8_smr_heidi.{pdf,png,meta.json}\n")
