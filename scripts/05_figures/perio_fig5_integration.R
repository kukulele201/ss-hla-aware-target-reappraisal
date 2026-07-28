#!/usr/bin/env Rscript
# perio_fig5_integration.R — Main Figure 5: Integration + druggability + replicates
# Panels:
#   a) Multi-candidate cross-source forest (Stage A pQTL MR, Shungin, Bulk GEO meta)
#   b) Classical drug-target MR recall across 4 endpoints (pipeline validation)
#   c) AGER MHC SuSiE credible-set region plot (HLA-pleiotropy visual)
#   d) Tier-1/2 mechanism schematic summary (written in caption)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(scales)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))
source("scripts/utils/save_fig_with_meta.R")
source("scripts/05_figures/_nc_palette.R")
theme_set(theme_nc_tight())
OUT_DIR <- "results/figures_manuscript"

# ---------- Panel a: Cross-source forest ----------
candidates <- c("FGF2","AKT3","CXCL8","AGER")
# Stage A (strongest endpoint per gene)
stageA <- data.table(
  gene    = candidates,
  source  = "FinnGen pQTL MR (Stage A)",
  b       = c(0.038, -0.420, 0.339, -0.127),
  se      = c(0.015, 0.140, 0.122, 0.047),
  P       = c(9.8e-3, 2.7e-3, 5.6e-3, 6.7e-3))
# Shungin UKB_looseteeth (best per gene)
sh_meta <- fread("results/tables/shungin2019_tier12_meta.tsv")
sh_meta[, source := "Shungin 2019 UKB_looseteeth"]
setnames(sh_meta, c("Gene","b_ivw","se_ivw","p_ivw"),
                   c("gene","b","se","P"))
shungin <- sh_meta[gene %in% candidates, .(gene, source, b, se, P)]
# Bulk GEO meta (log2FC — orthogonal; not a β, different scale)
bulk <- fread("results/tables/stageE_bulk_de_meta.tsv")[gene %in% candidates,
  .(gene, source = "Bulk GEO meta (log2FC)",
    b = log2FC_meta, se = SE_meta, P = P_meta)]
forest <- rbindlist(list(stageA, shungin, bulk), fill = TRUE)
forest[, lo := b - 1.96 * se]; forest[, hi := b + 1.96 * se]
forest[, gene := factor(gene, levels = rev(candidates))]
forest[, source := factor(source, levels =
  c("FinnGen pQTL MR (Stage A)","Shungin 2019 UKB_looseteeth","Bulk GEO meta (log2FC)"))]
p_a <- ggplot(forest, aes(x = b, y = gene, color = source)) +
  geom_vline(xintercept = 0, color = "grey50", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi),
                orientation = "y",
                position = position_dodge(width = 0.6),
                width = 0.25, linewidth = 0.4) +
  geom_point(position = position_dodge(width = 0.6),
             size = 2, shape = 18) +
  scale_color_manual(values = c("FinnGen pQTL MR (Stage A)" = PAL$tier1_FGF2,
                                "Shungin 2019 UKB_looseteeth" = PAL$tier2_AKT3,
                                "Bulk GEO meta (log2FC)" = PAL$bulk),
                    name = NULL) +
  labs(x = "Effect size (β or log2FC; different scales)", y = NULL) +
  theme(legend.position = "top",
        legend.text = element_text(size = 5.5),
        axis.text.y = element_text(face = "italic", size = 7))

# ---------- Panel b: Drug-target recall heatmap ----------
pc <- fread("results/tables/cross_disease_positive_control.tsv")
pc[, endpoint := factor(endpoint,
                         levels = c("primary","sensitivity","hard_endpoint","parodon_oper"))]
ordered_genes <- c("TNFSF11","IL12B","IL4R","TNF","IL1R1","IL6R","IL6",
                    "TNFRSF11B","PCSK9","LPA")
ordered_genes <- intersect(ordered_genes, pc$gene)
pc[, gene := factor(gene, levels = ordered_genes)]
pc[, signed_log10p := -log10(pmax(pval, 1e-20)) * sign(b)]
p_b <- ggplot(pc[!is.na(gene)], aes(x = endpoint, y = gene, fill = signed_log10p)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", pval)), size = 1.8) +
  scale_fill_gradient2(low = PAL$div_low, mid = PAL$div_mid, high = PAL$div_high,
                       midpoint = 0, name = "signed\n-log10(P)",
                       limits = c(-4, 4), oob = scales::squish) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 6),
        axis.text.y = element_text(face = "italic", size = 6.5))

# ---------- Panel c: AGER SuSiE cross-CS overlap visualization ----------
cs <- fread("results/tables/susie_ager_credible_sets.tsv")
cs[, pos_mb := pos / 1e6]
cs[, trait_cs := paste0(trait, " CS", cs)]
p_c <- ggplot(cs, aes(x = pos_mb, y = pip, color = trait, shape = trait)) +
  annotate("rect", xmin = 32.18 - 0.01, xmax = 32.19 + 0.01,
           ymin = -Inf, ymax = Inf, alpha = 0.3, fill = "#ffd966") +
  annotate("rect", xmin = 32.55, xmax = 32.70,
           ymin = -Inf, ymax = Inf, alpha = 0.2, fill = "#a9d18e") +
  geom_vline(xintercept = c(32.655, 32.659), linetype = "dashed",
             color = PAL$tier1_FGF2, linewidth = 0.3) +
  geom_vline(xintercept = 32.185, linetype = "dotted",
             color = "grey40", linewidth = 0.3) +
  geom_point(size = 1.6) +
  scale_color_manual(values = c("pQTL" = PAL$pQTL, "parodon_oper" = PAL$tier2_AKT3),
                     name = NULL) +
  scale_shape_manual(values = c("pQTL" = 19, "parodon_oper" = 17), name = NULL) +
  scale_x_continuous(breaks = seq(31.7, 32.7, 0.2)) +
  annotate("text", x = 32.185, y = 1.02, label = "AGER", size = 2.5,
           fontface = "italic", color = "grey40") +
  annotate("text", x = 32.63, y = 1.02, label = "HLA class II",
           size = 2.5, color = "grey40") +
  labs(x = "chr6 position (Mb, hg38)", y = "SuSiE PIP") +
  theme(legend.position = "top")

# ---------- Panel d: Tier-1/2 mechanism summary (text-free, caption heavy) ----------
# Build a mini-table plot showing which axis each candidate represents
mech <- data.table(
  gene = factor(c("FGF2","AKT3","CXCL8","AGER"),
                levels = c("FGF2","AKT3","CXCL8","AGER")),
  axis = c("Vascular/wound-healing\nfibroblast→endothelial",
           "Stromal PI3K\nIGF1R→AKT3",
           "Neutrophil extravasation\nCXCL8→ACKR1",
           "DAMP sensing\n(HLA-confounded)"),
  approved_drug = c("nintedanib (IPF)",
                    "capivasertib (breast ca)",
                    "none approved\n(BMS-986253 Ph2)",
                    "azeliragon (Ph3 Alz)"),
  tier_color = unname(TIER_PAL[c("FGF2","AKT3","CXCL8","AGER")]))
# vertical ranks
mech[, y := 4:1]
p_d <- ggplot(mech, aes(x = 0, y = y, color = tier_color)) +
  geom_text(aes(label = gene, x = 0),
            size = 2.8, fontface = "bold.italic", hjust = 0) +
  geom_text(aes(label = axis, x = 0.5), size = 2, hjust = 0) +
  geom_text(aes(label = approved_drug, x = 2), size = 2, hjust = 0) +
  scale_color_identity() +
  xlim(0, 3) + ylim(0.4, 4.6) +
  labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.line = element_blank(),
        panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, color = "grey70", linewidth = 0.3))

fig5 <- (p_a + p_b) / (p_c + p_d) +
  plot_layout(heights = c(1, 0.9)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold", size = 9)))

save_fig_with_meta(
  fig5, out_base = file.path(OUT_DIR, "Fig5_integration_druggability"),
  width_cm = 17, height_cm = 13,
  meta = list(
    figure_id = "Fig5",
    title = "Cross-source integration, pipeline validation, and druggability",
    panels = list(
      a = list(desc = "Cross-source forest for the 4 Tier-1/2 candidates: FinnGen Stage A pQTL MR β, Shungin 2019 UKB loose-teeth Wald β, and bulk GEO meta log2FC. Scales differ (genetic MR β vs tissue log2FC) — direction and confidence interval comparison only. AKT3 and AGER replicate direction across both genetic and transcriptomic layers."),
      b = list(desc = "Classical drug-target MR recall heatmap across 4 FinnGen endpoints. Cells colored by signed −log10(P) (Stage A MR β sign × −log10 P). P-values annotated. Inflammation/bone targets (TNFSF11/IL12B/IL4R/TNF) recall nominally; negative controls (PCSK9/LPA) are null."),
      c = list(desc = "SuSiE credible-set variant positions (PIP) in the AGER MHC cis region. Yellow band: AGER gene body (chr6:32.18–32.19 Mb). Green band: HLA-DRB1/DQA1 class II cluster (chr6:32.55–32.70 Mb). Dashed red lines: two variants shared between pQTL and GWAS credible sets (chr6:32.655 and 32.659 Mb) — land in HLA, 470 kb from AGER. Dotted grey line marks AGER TSS. Pattern demonstrates MHC pleiotropy, not direct AGER–perio causation."),
      d = list(desc = "Tier-1/2 candidate-mechanism summary table. Columns: gene, mechanistic cell-cell communication axis (derived from CellChat + LIANA+ ensemble), most-advanced drug with existing clinical-stage data. See Fig 2–4 for per-candidate evidence.")),
    key_claims = list(
      "AKT3 and AGER directions replicate across FinnGen + Shungin UKB cohorts",
      "4/8 classical inflammation/bone drug targets recalled nominally; 0/2 negative controls hit → pipeline specific",
      "AGER's eQTL/pQTL MR signal is inseparable from HLA class II pleiotropy via SuSiE fine-mapping",
      "Capivasertib (approved) is the fastest AKT3 repurposing path; nintedanib (approved) for FGF2")))
cat("Fig5 saved.\n")
