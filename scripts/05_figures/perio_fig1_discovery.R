#!/usr/bin/env Rscript
# perio_fig1_discovery.R  — Main Figure 1: Discovery overview + Stage K heatmap
# Panels:
#   a) Volcano of pQTL MR (parodon_oper, 48k-case primary, n=2091 proteins),
#      highlighting Tier-1/2 candidates and classical positive controls.
#   b) Candidate flow bar: 2091 proteins -> nominal-sig -> any endpoint -> Tier-1/2
#   c) Stage K heatmap for 4 Tier-1/2 candidates × 8 evidence columns
#   d) Drug-stage bar for AKT3/AGER/FGF2/CXCL8 drug portfolio

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(RColorBrewer); library(scales)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))
source("scripts/utils/save_fig_with_meta.R")
source("scripts/05_figures/_nc_palette.R")
theme_set(theme_nc_tight())

OUT_DIR <- "results/figures_manuscript"
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

# ---------- Panel a: Volcano for parodon_oper (8x primary) ----------
mr_par <- fread("results/tables/mr_pqtl_ukbppp_parodon_oper.tsv")
mr_par <- mr_par[method %in% c("IVW","Wald")]
mr_par <- mr_par[, .SD[1], by = gene]
mr_par[, log10p := -log10(pval)]
mr_par[, beta := b]
mr_par[, direction := ifelse(beta > 0, "Risk", "Protective")]
TIER1  <- c("FGF2")
TIER2  <- c("AKT3","CXCL8")
AGER_C <- c("AGER")
POSCTR <- c("TNFSF11","IL12B","IL4R","TNF","IL6R","TNFRSF11B")
NEGCTR <- c("PCSK9","LPA")
mr_par[, panel := fcase(
  gene %in% TIER1,  "Tier-1",
  gene %in% TIER2,  "Tier-2",
  gene %in% AGER_C, "Tier-3 (HLA)",
  gene %in% POSCTR, "Positive ctrl",
  gene %in% NEGCTR, "Negative ctrl",
  default = "Other")]
mr_par[, panel := factor(panel, levels=c("Tier-1","Tier-2","Tier-3 (HLA)",
                                         "Positive ctrl","Negative ctrl","Other"))]
label_genes <- unique(c(TIER1, TIER2, AGER_C, POSCTR, NEGCTR))

p_a <- ggplot(mr_par, aes(x = beta, y = log10p)) +
  geom_point(data = mr_par[panel == "Other"],
             aes(colour = panel), size = 0.4, alpha = 0.3) +
  geom_point(data = mr_par[panel != "Other"],
             aes(colour = panel), size = 1.4, alpha = 0.95) +
  geom_text(data = mr_par[gene %in% label_genes],
            aes(label = gene), size = 2, vjust = -0.8, check_overlap = TRUE) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             linewidth = 0.3, color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.3, color = "grey40") +
  scale_color_manual(values = PANEL_PAL, name = NULL) +
  scale_x_continuous(limits = c(-0.7, 0.7), breaks = seq(-0.6, 0.6, 0.3)) +
  labs(x = expression(paste("pQTL MR ", beta)),
       y = expression(-log[10]*"(P)")) +
  guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1)))

# ---------- Panel b: Candidate flow ----------
flow <- data.table(
  stage   = c("UKB-PPP proteins\n(n=2,091)",
              "Nominal p<0.05 in\n≥1 endpoint",
              "Tier-3+\n(2+ endpoint concord.)",
              "Full-pQTL or\neQTL coloc PP.H4≥0.5",
              "Cross-layer\nconvergent (Tier-1/2)"),
  n       = c(2091L, 683L, 64L, 6L, 4L))
flow[, stage := factor(stage, levels = stage)]
p_b <- ggplot(flow, aes(x = stage, y = n)) +
  geom_col(fill = PAL$positive_ctrl, width = 0.62) +
  geom_text(aes(label = scales::comma(n)), vjust = -0.4, size = 2.2) +
  scale_y_log10(expand = expansion(mult = c(0.02, 0.2))) +
  labs(x = NULL, y = "Candidates (log scale)") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 5.5, lineheight = 0.8))

# ---------- Panel c: Stage K heatmap (8-column, ASCII single-line headers) ----------
mr_p    <- c(0.0056, 0.0027, 0.0056, 0.0067)
mr_sign <- c(+1, -1, +1, -1)
mr_signed_logp <- mr_sign * (-log10(mr_p))   # signed -log10 P, range ~ +/- 5

stage_k <- data.table(
  gene = c("FGF2","AKT3","CXCL8","AGER"),
  tier = c("1","2","2","3 caveat"),
  `1. MR signed -log10P` = sprintf("%+.2f", mr_signed_logp),
  `2. pQTL H4`           = sprintf("%.2f", c(0.729, 0.464, 0.410, 0.103)),
  `3. eQTL H4`           = c(sprintf("%.2f", c(0.694, 0.608)), "NA", sprintf("%.2f", 0.834)),
  `4. scRNA dlt`         = sprintf("%+.2f", c(0.36, 0.30, 0.80, 0.02)),
  `5. CCC ratio`         = c(sprintf("%.2f", c(6.78, 1.12, 1.84)), "NA"),
  `6. LIANA+`            = c("Y","Y","Y","TLR4"),
  `7. Bulk log2FC`       = sprintf("%+.2f", c(0.28, 0.42, 1.32, 0.10)),
  `8. Shungin dir`       = c("ns","Y","ns","Y"))

stg_long <- melt(stage_k[, -c("tier")], id.vars = "gene",
                 variable.name = "column", value.name = "value")

# Numeric score for heatmap colour (works on sprintf-emitted "+0.36" / "-5.57")
stg_long[, score := suppressWarnings(as.numeric(value))]
# Normalise the unbounded MR signed -log10 P column into [-1, 1] so it
# does not dominate the divergent fill scale used by 0-1 coloc cells.
stg_long[column == "1. MR signed -log10P",
         score := sign(score) * pmin(abs(score) / 6, 1)]
# Categorical columns
stg_long[column == "6. LIANA+",
         score := fifelse(value == "Y", 1, 0.3)]
stg_long[column == "8. Shungin dir",
         score := fifelse(value == "Y", 1, NA_real_)]

stg_long[, gene := factor(gene, levels = c("FGF2","AKT3","CXCL8","AGER"))]

p_c <- ggplot(stg_long, aes(x = column, y = gene, fill = score)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = value), size = 2.4) +
  scale_fill_gradient2(low = PAL$div_low, mid = PAL$div_mid, high = PAL$div_high,
                       midpoint = 0.3, na.value = "grey94", guide = "none") +
  scale_x_discrete(expand = expansion(add = 0.15)) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 6),
        axis.text.y = element_text(face = "bold", size = 7),
        plot.margin = margin(2, 2, 4, 2, "mm"),
        panel.grid = element_blank())

# ---------- Panel d: Drug portfolio ----------
drugs <- data.table(
  gene = c("FGF2","AKT3","AKT3","AKT3","AKT3",
           "CXCL8","CXCL8","AGER"),
  drug = c("nintedanib",
           "CAPIVASERTIB","IPATASERTIB","AFURESERTIB","MK-2206",
           "BMS-986253","paquinimod","Azeliragon"),
  stage = c("Approved (IPF)",
            "Approved (breast ca)","Phase 3","Phase 3","Phase 2",
            "Phase 2","Phase 1-2","Phase 3 (Alz)"),
  phase_num = c(4, 4, 3, 3, 2, 2, 1.5, 3))
drugs[, drug := factor(drug, levels = rev(drugs$drug))]
drugs[, gene := factor(gene, levels = c("FGF2","AKT3","CXCL8","AGER"))]
p_d <- ggplot(drugs, aes(x = phase_num, y = drug, fill = gene)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = stage), hjust = -0.05, size = 2) +
  scale_fill_manual(values = TIER_PAL, name = NULL) +
  scale_x_continuous(limits = c(0, 5.5),
                     breaks = 1:4,
                     labels = c("Ph1","Ph2","Ph3","Approved")) +
  labs(x = "Max clinical stage", y = NULL) +
  theme(legend.position = "right",
        axis.text.y = element_text(size = 6))

# ---------- Compose ----------
bottom_row <- p_c + p_d + plot_layout(widths = c(1.7, 1))
fig1 <- (p_a + p_b) / bottom_row +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold", size = 9)))

save_fig_with_meta(
  fig1,
  out_base = file.path(OUT_DIR, "Fig1_discovery_StageK"),
  width_cm = 18, height_cm = 16,
  meta = list(
    figure_id    = "Fig1",
    title        = "Proteome-wide MR discovery and Stage K multi-layer integration",
    n_proteins_tested = 2091,
    n_endpoints = 4,
    n_tier_1_2 = 4,
    tier1 = TIER1, tier2 = TIER2, tier3_caveat = AGER_C,
    panels = list(
      a = list(type = "volcano",
               desc = "pQTL MR β vs −log10P on K11_PARODON_OPER (48k cases); Tier-1/2, HLA-caveated, and positive/negative classical drug-target controls highlighted",
               n_genes = nrow(mr_par)),
      b = list(type = "discovery_funnel",
               desc = "Candidate count through discovery stages on log10 scale",
               stages = flow$stage, n = flow$n),
      c = list(type = "heatmap",
               desc = "Stage K 8-column evidence matrix for the 4 Tier-1/2 candidates. Columns: pQTL MR direction/P, pQTL coloc PP.H4, eQTLGen coloc PP.H4, scRNA perio−normal Δ, CellChat perio/normal ratio, LIANA+ detection, bulk GEO log2FC, Shungin cross-cohort replication."),
      d = list(type = "drug_portfolio",
               desc = "Open Targets clinical-stage inhibitors for 4 Tier-1/2 candidates.",
               drugs = drugs$drug, stages = drugs$stage))))
cat("Fig1 saved.\n")
