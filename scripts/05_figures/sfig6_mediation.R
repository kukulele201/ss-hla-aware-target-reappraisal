#!/usr/bin/env Rscript
# sfig6_mediation.R — Supplementary Figure 6
# Two-step (product-of-coefficients) mediation MR: exposure → mediator → HNSCC.
# Null indirect-effect result — defensive / "we tried the obvious mediators".
#
# Panels:
#   a : Step 1 forest — exposure → mediator β₁ (log OR of mediator per 1-SD protein)
#   b : Step 2 forest — mediator → HNSCC β₂ (log OR of HNSCC per 1-SD mediator)
#   c : HLA-E → Lymphocyte → HNSCC pathway diagram (strong step 1 / null step 2)
#   d : AGER → CRP / IL-6 → HNSCC pathway diagram (null step 1 + null step 2)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(grid)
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

res <- fread("results/tables/mediation_mr_results.tsv")
# Short-label helper
short <- function(trait) {
  sub(" \\(.*\\)","", trait)
}
res[, mediator_short := short(mediator_trait)]
res[, pair := sprintf("%s → %s", exposure, mediator_short)]
res[, exposure := factor(exposure, levels = c("AGER","HLA-E","FKBPL","RBP7"))]

# ================= PANEL a — Step 1 (exposure → mediator) =================
step1 <- res[, .(exposure, mediator_short, mediator_category,
                  b = b_step1, se = se_step1, p = p_step1, n_iv = n_iv_step1)]
step1[, lo := b - 1.96*se]; step1[, hi := b + 1.96*se]
step1[, sig := fifelse(p < 0.05, "p < 0.05", "n.s.")]
step1[, label := sprintf("%s \u2192 %s  (n=%d IV)", exposure, mediator_short, n_iv)]
step1 <- step1[order(exposure, -b)]
step1[, label := factor(label, levels = rev(label))]

pA <- ggplot(step1, aes(x = b, y = label, colour = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.3) +
  geom_point(size = 1.7) +
  geom_text(aes(label = sprintf("p=%.2g", p),
                x = ifelse(hi > 0, hi, 0) + 0.02),
            hjust = 0, size = 1.8, colour = "black") +
  scale_colour_manual(values = c("p < 0.05" = "#BC3C29","n.s." = "#0072B5")) +
  coord_cartesian(clip = "off", xlim = c(-0.35, 1.30)) +
  labs(x = expression("Step-1 "*beta[1]*"  (exposure \u2192 mediator, log scale)"),
       y = NULL, colour = NULL,
       title = "a   Step 1 — exposure \u2192 mediator") +
  NC_THEME +
  theme(axis.text.y = element_text(face = "bold", size = 5.5, lineheight = 0.9),
        legend.position = "bottom",
        plot.margin = margin(1, 8, 1, 2, "mm"))

# ================= PANEL b — Step 2 (mediator → HNSCC) =================
# Deduplicate mediators (same mediator across multiple exposures has the same step-2)
step2 <- unique(res[, .(mediator_short, mediator_category,
                          b = b_step2, se = se_step2, p = p_step2, n_iv = n_iv_step2)],
                by = "mediator_short")
step2[, lo := b - 1.96*se]; step2[, hi := b + 1.96*se]
step2[, sig := fifelse(p < 0.05, "p < 0.05", "n.s.")]
step2[, label := sprintf("%s  (n=%d IV)", mediator_short, n_iv)]
step2 <- step2[order(-b)]
step2[, label := factor(label, levels = rev(label))]

pB <- ggplot(step2, aes(x = b, y = label, colour = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.3) +
  geom_point(size = 1.7) +
  geom_text(aes(label = sprintf("p=%.2g", p), x = hi + 0.02),
            hjust = 0, size = 1.8, colour = "black") +
  scale_colour_manual(values = c("p < 0.05" = "#BC3C29","n.s." = "#0072B5")) +
  coord_cartesian(clip = "off", xlim = c(-0.05, 0.22)) +
  labs(x = expression("Step-2 "*beta[2]*"  (mediator \u2192 HNSCC, log OR)"),
       y = NULL, colour = NULL,
       title = "b   Step 2 — mediator \u2192 HNSCC (FinnGen R12)") +
  NC_THEME +
  theme(axis.text.y = element_text(face = "bold", size = 5.5, lineheight = 0.9),
        legend.position = "bottom",
        plot.margin = margin(1, 8, 1, 2, "mm"))

# ================= PANEL c — HLA-E pathway diagram =================
# HLA-E (node) -> Lymphocyte count (node) -> HNSCC (node)
# Step 1 strong (red, p=4.6e-5), Step 2 null (grey dashed, crossed)
build_path_plot <- function(title_txt, exposure_name, mediator_name,
                            b1, p1, b2, p2, b_ind, p_ind) {
  df_nodes <- data.frame(
    x = c(0.15, 0.5, 0.85),
    y = c(0.55, 0.55, 0.55),
    label = c(exposure_name, mediator_name, "HNSCC"),
    fill = c("#E64B35", "#F7A399", "#4DBBD5"))
  df_edges_strong <- data.frame(
    x = 0.23, xend = 0.42, y = 0.55, yend = 0.55,
    col = ifelse(p1 < 0.05, "#BC3C29", "grey60"),
    lty = "solid",
    lab_x = 0.325, lab_y = 0.65,
    lab_txt = sprintf("\u03b2\u2081 = %.3f\np = %.2g", b1, p1))
  df_edges_weak <- data.frame(
    x = 0.58, xend = 0.77, y = 0.55, yend = 0.55,
    col = ifelse(p2 < 0.05, "#BC3C29", "grey60"),
    lty = ifelse(p2 < 0.05, "solid", "dashed"),
    lab_x = 0.675, lab_y = 0.65,
    lab_txt = sprintf("\u03b2\u2082 = %.3f\np = %.2g", b2, p2))
  # Null-arrow cross
  df_cross <- data.frame(
    x1 = c(0.66, 0.70), x2 = c(0.70, 0.66),
    y1 = c(0.52, 0.58), y2 = c(0.58, 0.52))
  # Total (dashed arc label)
  df_ind <- data.frame(
    x = 0.5, y = 0.30,
    txt = sprintf("Indirect effect: \u03b2\u2081\u00d7\u03b2\u2082 = %.3f, p = %.2g",
                   b_ind, p_ind))

  ggplot() +
    geom_segment(data = df_edges_strong,
                 aes(x = x, xend = xend, y = y, yend = yend),
                 colour = df_edges_strong$col, linewidth = 0.7,
                 linetype = df_edges_strong$lty,
                 arrow = arrow(length = unit(0.15, "cm"), type = "closed")) +
    geom_segment(data = df_edges_weak,
                 aes(x = x, xend = xend, y = y, yend = yend),
                 colour = df_edges_weak$col, linewidth = 0.7,
                 linetype = df_edges_weak$lty,
                 arrow = arrow(length = unit(0.15, "cm"), type = "closed")) +
    { if (p2 >= 0.05) geom_segment(data = df_cross,
                 aes(x = x1, xend = x2, y = y1, yend = y2),
                 colour = "grey30", linewidth = 0.7) } +
    geom_point(data = df_nodes, aes(x = x, y = y),
               size = 11, colour = df_nodes$fill, shape = 21,
               fill = df_nodes$fill, stroke = 0.3) +
    geom_text(data = df_nodes, aes(x = x, y = y, label = label),
              size = 2.4, fontface = "bold", colour = "white") +
    geom_text(data = df_edges_strong,
              aes(x = lab_x, y = lab_y, label = lab_txt),
              size = 2, fontface = "italic", colour = df_edges_strong$col,
              lineheight = 0.9) +
    geom_text(data = df_edges_weak,
              aes(x = lab_x, y = lab_y, label = lab_txt),
              size = 2, fontface = "italic", colour = df_edges_weak$col,
              lineheight = 0.9) +
    geom_text(data = df_ind, aes(x = x, y = y, label = txt),
              size = 2.1, fontface = "italic", colour = "grey25") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0.15, 0.80), clip = "off") +
    labs(title = title_txt) +
    theme_void(base_family = "Helvetica") +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0,
                                     margin = margin(b = 4)),
          plot.margin = margin(2, 2, 2, 2, "mm"),
          plot.tag = element_text(size = 9, face = "bold"))
}

# For panel c: pick the HLA-E → Lymphocyte row (strongest step 1 among null indirect)
hle_ly <- res[exposure == "HLA-E" & mediator_short == "Lymphocyte count"]
pC <- build_path_plot(
  title_txt = "c   HLA-E \u2192 lymphocyte count \u2192 HNSCC (step 1 strong, step 2 null)",
  exposure_name = "HLA-E",
  mediator_name = "Lymphocyte\ncount",
  b1 = hle_ly$b_step1, p1 = hle_ly$p_step1,
  b2 = hle_ly$b_step2, p2 = hle_ly$p_step2,
  b_ind = hle_ly$b_indirect, p_ind = hle_ly$p_indirect)

# Panel d: AGER → CRP → HNSCC (both steps null; shows the "walked through obvious inflammation" check)
agr_crp <- res[exposure == "AGER" & mediator_short == "CRP"]
pD <- build_path_plot(
  title_txt = "d   AGER \u2192 CRP \u2192 HNSCC (both steps null)",
  exposure_name = "AGER",
  mediator_name = "CRP",
  b1 = agr_crp$b_step1, p1 = agr_crp$p_step1,
  b2 = agr_crp$b_step2, p2 = agr_crp$p_step2,
  b_ind = agr_crp$b_indirect, p_ind = agr_crp$p_indirect)

# ---- assemble SFig6 ----
sfig6 <- (pA + pB + plot_layout(widths = c(1.1, 1))) /
         (pC + pD + plot_layout(widths = c(1, 1))) +
  plot_layout(heights = c(1.2, 0.9)) +
  plot_annotation(tag_levels = NULL,
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Supplementary Figure 6. Two-step Mendelian randomization mediation analysis finds no peripheral-biomarker channel for AGER or HLA-E effects on HNSCC.",
  panels = list(
    a = "Step-1 forest: causal effect of each Tier-1 exposure on candidate mediator (log-scale, IVW or Wald)",
    b = "Step-2 forest: causal effect of each mediator on HNSCC (FinnGen R12)",
    c = "Pathway diagram — HLA-E → lymphocyte count → HNSCC. Step 1 is strong (\u03b2\u2081 = -0.157, p = 4.6\u00d710\u207b\u2075) but step 2 is null (p = 0.78), so no closed indirect effect",
    d = "Pathway diagram — AGER → CRP → HNSCC (both steps null). Shows the inflammation channel does not mediate AGER's HNSCC effect"),
  method = "Product-of-coefficients mediation MR (Burgess AJE 2017); step 1 IVW/Wald on exposure cis-IVs against mediator GWAS; step 2 IVW/Wald on mediator top-clumped IVs (p<5e-8, r^2<0.001, 10 Mb) against FinnGen R12 HNSCC; delta-method SE for indirect effect.",
  mediators_tested = unique(res$mediator_trait),
  key_finding = paste(
    "None of the 9 exposure\u00d7mediator pairs tested showed a significant indirect effect (all P_indirect > 0.4).",
    "Despite a strong causal effect of HLA-E on lymphocyte count (\u03b2 = -0.157, p = 4.6 \u00d7 10^-5), the lymphocyte-count \u2192 HNSCC step was null (p = 0.78).",
    "These results are consistent with a tissue-local mechanism of HLA-E action within the tumor microenvironment",
    "(supporting the single-cell MHC-I communication in Fig. 3c and the causal-vs-prognostic discordance in Fig. 2b)",
    "rather than mediation through peripheral immune homeostasis."),
  source_script = "scripts/05_figures/sfig6_mediation.R",
  source_data = "results/tables/mediation_mr_results.tsv",
  upstream_script = "scripts/02_mr/08_mediation_mr.R")

save_fig_with_meta(sfig6, "results/figures/SFig6_mediation",
                   width_cm = 18, height_cm = 15, meta = meta, base_size = 7)
cat("Saved SFig6_mediation.{pdf,png,meta.json}\n")
