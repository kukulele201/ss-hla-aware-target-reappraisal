#!/usr/bin/env Rscript
# sfig3_mr_sensitivity.R — Supplementary Figure 3
# MR sensitivity analyses for the 6 Tier-1 pQTL hits.
#
# Given IV counts (AGER=3, HLA-E=10, CHMP1A=2, RBP7=2, FKBPL=1, MESD=1),
# only AGER (n=3) and HLA-E (n=10) have enough IVs for Egger/WM/Mode.
# FKBPL + MESD are 1-IV Wald-ratio → we show the single-IV strength (F-stat, R2).
# CHMP1A + RBP7 are 2-IV → IVW + WM only.
#
# Panels:
#   a : 5-method forest (IVW / Egger / Weighted median / Weighted mode / Wald ratio)
#       for all 6 Tier-1 genes
#   b : MR-Egger intercept (pleiotropy test) for AGER + HLA-E
#   c : Leave-one-out plot for AGER (3 IVs) + HLA-E (10 IVs)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(TwoSampleMR); library(ieugwasr)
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

TIER1 <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")

RDS_CACHE <- "data/processed/pqtl_tier1_harmonised.rds"
stopifnot(file.exists(RDS_CACHE))
dat_all <- readRDS(RDS_CACHE)
setDT(dat_all)

cat("IVs per Tier-1 gene (in cached harmonised data):\n")
print(dat_all[, .N, by = exposure])

# ================= PANEL a — 5-method forest =================
methods <- c("mr_wald_ratio","mr_ivw","mr_egger_regression",
              "mr_weighted_median","mr_weighted_mode")
mr_res <- mr(dat_all, method_list = intersect(methods, mr_method_list()$obj))
setDT(mr_res)
mr_res[, OR := exp(b)]
mr_res[, OR_lo := exp(b - 1.96*se)]; mr_res[, OR_hi := exp(b + 1.96*se)]
mr_res[, gene := exposure]
mr_res[, method_short := fcase(
  method == "Wald ratio", "Wald",
  method == "Inverse variance weighted", "IVW",
  method == "MR Egger", "Egger",
  method == "Weighted median", "WM",
  method == "Weighted mode", "Mode",
  default = method)]
mr_res[, gene := factor(gene, levels = rev(TIER1))]
mr_res[, method_short := factor(method_short, levels = c("Wald","IVW","Egger","WM","Mode"))]

pA <- ggplot(mr_res, aes(x = OR, y = gene, colour = method_short, shape = method_short)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = OR_lo, xmax = OR_hi),
                 height = 0, linewidth = 0.3,
                 position = position_dodge(width = 0.7)) +
  geom_point(size = 1.6, position = position_dodge(width = 0.7)) +
  scale_x_log10(breaks = c(0.1, 0.3, 0.5, 1, 2, 4, 8, 20),
                labels = c("0.1","0.3","0.5","1","2","4","8","20")) +
  scale_colour_manual(values = c("Wald" = "#7E6148",
                                  "IVW" = "#0072B5",
                                  "Egger" = "#BC3C29",
                                  "WM" = "#3C5488",
                                  "Mode" = "#E18727")) +
  scale_shape_manual(values = c(16, 15, 17, 18, 8)) +
  labs(x = "OR per SD protein (log scale)", y = NULL,
       colour = NULL, shape = NULL,
       title = "Tier-1 pQTL MR — 5-method robustness across IV counts") +
  NC_THEME +
  theme(legend.position = "bottom",
        axis.text.y = element_text(face = "bold"))

# ================= PANEL b — Egger intercept / pleiotropy =================
ple <- mr_pleiotropy_test(dat_all)
setDT(ple)
ple_plot <- ple[!is.na(egger_intercept),
                .(exposure, intercept = egger_intercept,
                   se = se, p = pval)]
ple_plot[, hit := fifelse(p < 0.05, "p < 0.05 (pleiotropy)", "n.s.")]
ple_plot[, lo := intercept - 1.96 * se]
ple_plot[, hi := intercept + 1.96 * se]
ple_plot[, exposure := factor(exposure, levels = rev(TIER1))]

pB <- ggplot(ple_plot, aes(x = intercept, y = exposure, colour = hit)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.3) +
  geom_point(size = 1.8) +
  geom_text(aes(label = sprintf("p=%.2g", p), x = hi),
            hjust = -0.2, size = 2, colour = "black") +
  scale_colour_manual(values = c("n.s." = "#0072B5",
                                 "p < 0.05 (pleiotropy)" = "#BC3C29")) +
  coord_cartesian(clip = "off") +
  labs(x = "MR-Egger intercept (95% CI)", y = NULL, colour = NULL,
       title = "Directional pleiotropy test (Egger intercept)") +
  NC_THEME +
  theme(legend.position = "bottom",
        axis.text.y = element_text(face = "bold"),
        plot.margin = margin(1, 10, 1, 2, "mm"))

# ================= PANEL c — Leave-one-out for AGER + HLA-E =================
loo_rows <- list()
for (g in c("AGER","HLA-E")) {
  sub <- dat_all[exposure == g]
  if (nrow(sub) < 3) next
  loo <- mr_leaveoneout(sub, method = mr_ivw)
  setDT(loo)
  loo[, gene := g]
  loo[, OR := exp(b)]; loo[, OR_lo := exp(b - 1.96*se)]; loo[, OR_hi := exp(b + 1.96*se)]
  loo[, label := ifelse(SNP == "All", "All", SNP)]
  loo[, is_all := SNP == "All"]
  loo_rows[[g]] <- loo
}
loo_dt <- rbindlist(loo_rows, fill = TRUE)
loo_dt[, label := factor(label, levels = unique(c("All", setdiff(label, "All"))))]

pC <- ggplot(loo_dt, aes(x = OR, y = label, colour = is_all)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = OR_lo, xmax = OR_hi), height = 0, linewidth = 0.3) +
  geom_point(size = 1.5) +
  facet_wrap(~ gene, ncol = 2, scales = "free_y") +
  scale_x_log10(breaks = c(0.1, 0.3, 0.5, 1, 2, 4),
                labels = c("0.1","0.3","0.5","1","2","4")) +
  scale_colour_manual(values = c(`FALSE` = "#0072B5", `TRUE` = "#BC3C29"),
                      labels = c(`FALSE` = "IV-excluded", `TRUE` = "All IVs")) +
  labs(x = "IVW OR leaving this SNP out", y = NULL, colour = NULL,
       title = "Leave-one-out IVW (AGER 3 IVs, HLA-E 10 IVs)") +
  NC_THEME + theme(legend.position = "bottom",
                    axis.text.y = element_text(size = 5.5))

# ---- assemble ----
sfig3 <- (pA) / (pB + pC + plot_layout(widths = c(1, 1.3))) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Supplementary Figure 3. MR sensitivity analyses for the 6 Tier-1 pQTL hits.",
  panels = list(
    a = "5-method forest: Wald ratio / IVW / MR-Egger / Weighted median / Weighted mode",
    b = "MR-Egger intercept (directional pleiotropy test) with 95% CI and p-value",
    c = "Leave-one-out IVW for AGER (3 IVs) and HLA-E (10 IVs); FKBPL/MESD omitted (1 IV)"),
  IV_counts   = list(AGER = 3, `HLA-E` = 10, CHMP1A = 2, RBP7 = 2, FKBPL = 1, MESD = 1),
  methods_run = c("Wald ratio","IVW","MR Egger","Weighted median","Weighted mode",
                  "MR-Egger intercept","Leave-one-out IVW"),
  source_script = "scripts/05_figures/sfig3_mr_sensitivity.R",
  source_data   = list(
    input_IVs = "data/processed/pqtl_tier1_harmonised.rds")
)

save_fig_with_meta(sfig3,
                   "results/figures/SFig3_mr_sensitivity",
                   width_cm = 18, height_cm = 14,
                   meta = meta, base_size = 7)
cat("Saved SFig3_mr_sensitivity.{pdf,png,meta.json}\n")
