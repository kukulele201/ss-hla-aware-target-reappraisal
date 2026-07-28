#!/usr/bin/env Rscript
# fig4_spatial_safety.R — Figure 4: Spatial niche, pheWAS safety, integrated ranking
#
# Panel A : Visium heatmap gene × spatial-cluster mean expression (GSE220978)
# Panel B : Niche correlation scatter — gene ρ(Stromal) vs ρ(Immune)
# Panel C : pheWAS safety heatmap — top non-cancer associations (Open Targets)
# Panel D : Final Tier-1 evidence & ranking (MR × coloc × scRNA × DE × HR × safety)
#
# Output: results/figures/Fig4_spatial_safety.{pdf,png,meta.json}

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel); library(patchwork); library(scales)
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
TIER2 <- c("HLA-DRB5","ALDH2")
CTRL  <- c("HLA-DRA","TXNRD1","EGFR")
GENES_ORDER <- c(TIER1, TIER2, CTRL)

# ---- load ----
vc   <- fread("results/tables/tier1_visium_per_cluster.tsv")
vn   <- fread("results/tables/tier1_visium_niche_cor.tsv")
phe  <- fread("results/tables/tier1_opentargets_pheWAS.tsv")
pqtl <- fread("results/tables/mr_pqtl_ukbppp_with_rep.tsv")
de   <- fread("results/tables/tcga_tier1_de.tsv")
surv <- fread("results/tables/tcga_tier1_survival.tsv")
coloc_p <- fread("results/tables/coloc_abf_hla_dra_pqtl.tsv")

# ================= PANEL A — Visium spatial-cluster heatmap =================
vc_pool <- vc[, .(mean_expr = mean(mean_expr)), by = .(gene, spatial_cluster)]
vc_pool[, gene := factor(gene, levels = rev(GENES_ORDER))]
cl_levels <- unique(vc_pool$spatial_cluster)
pA <- ggplot(vc_pool, aes(x = spatial_cluster, y = gene, fill = mean_expr)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_viridis_c(option = "magma", direction = 1,
                       name = "mean\nlog1p(CP10K)") +
  labs(x = "Spatial cluster (GSE220978, 4 patients, 17,298 spots)", y = NULL,
       title = "Visium per-spot expression by spatial cluster") +
  NC_THEME +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        axis.text.y = element_text(face = "bold"),
        panel.grid = element_blank(),
        legend.position = "right")

# ================= PANEL B — Niche correlation scatter =================
vn_all <- vn[patient == "ALL"]
vn_all[, tier := fifelse(gene %in% TIER1, "Tier-1",
                  fifelse(gene %in% TIER2, "Tier-2", "Control"))]
# Make labels bigger for Tier-1
pB <- ggplot(vn_all, aes(x = spearman_Stromal, y = spearman_Immune,
                          colour = tier)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50", linetype = "dashed") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey50", linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.2, colour = "grey70", linetype = "dotted") +
  geom_point(size = 1.5) +
  geom_text_repel(aes(label = gene), size = 2.3, fontface = "bold",
                  min.segment.length = 0, segment.size = 0.2,
                  box.padding = 0.4, max.overlaps = Inf) +
  scale_colour_manual(values = c("Tier-1" = "#E64B35", "Tier-2" = "#4DBBD5",
                                 "Control" = "grey60")) +
  coord_cartesian(xlim = c(-0.05, 0.55), ylim = c(-0.05, 0.55)) +
  labs(x = expression("Spearman "*rho*" with Stromal score"),
       y = expression("Spearman "*rho*" with Immune score"),
       colour = NULL,
       title = "Tier-1 spatial-niche correlations (Visium, n = 17,298 spots)") +
  NC_THEME + theme(legend.position = "bottom")

# ================= PANEL C — pheWAS safety heatmap =================
# Keep only non-cancer top-5 diseases per gene; build gene × disease score matrix
# Keep top-3 non-cancer per Tier-1/2 gene; plot as grouped horizontal bars
phe_nc <- phe[is_cancer == FALSE & gene %in% c(TIER1, TIER2)]
phe_nc[, rank := frank(-overall_score, ties.method = "min"), by = gene]
phe_top <- phe_nc[rank <= 3]
# Truncate long names for axis label
phe_top[, disease_label := ifelse(nchar(disease_name) > 34,
                                   paste0(substr(disease_name, 1, 33), "\u2026"),
                                   disease_name)]
phe_top[, gene := factor(gene, levels = c(TIER1, TIER2))]
# Rank within gene for dodge position
setorder(phe_top, gene, -overall_score)
phe_top[, ypos := .N:1, by = gene]
phe_top[, unique_id := paste(gene, rank, sep = "_")]
phe_top[, fill_cat := fcase(overall_score >= 0.5, ">=0.5 (high flag)",
                             overall_score >= 0.3, "0.3-0.5 (flag)",
                             overall_score >= 0.1, "0.1-0.3 (mild)",
                             default = "<0.1 (clean)")]
phe_top[, fill_cat := factor(fill_cat,
                              levels = c("<0.1 (clean)","0.1-0.3 (mild)",
                                         "0.3-0.5 (flag)",">=0.5 (high flag)"))]

pC <- ggplot(phe_top, aes(x = overall_score, y = reorder(unique_id, -ypos),
                           fill = fill_cat)) +
  geom_col(colour = "grey30", linewidth = 0.15, width = 0.75) +
  geom_text(aes(label = disease_label),
            x = 0.005, hjust = 0, size = 1.8, colour = "black") +
  facet_wrap(~ gene, ncol = 2, scales = "free_y",
             strip.position = "left") +
  scale_fill_manual(values = c("<0.1 (clean)" = "#B8E186",
                               "0.1-0.3 (mild)" = "#FFEDA0",
                               "0.3-0.5 (flag)" = "#FC4E2A",
                               ">=0.5 (high flag)" = "#B10026"),
                    drop = FALSE) +
  coord_cartesian(xlim = c(0, 1.0), clip = "off") +
  scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "Open Targets overall association score", y = NULL, fill = NULL,
       title = "pheWAS non-cancer safety — top-3 associations per gene") +
  NC_THEME +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text.y.left = element_text(face = "bold", angle = 0, size = 6),
        strip.placement = "outside", panel.spacing = unit(1, "mm"),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.text = element_text(size = 5.5))

# ================= PANEL D — Integrated Tier-1 evidence ranking =================
# Build multi-metric table for Tier-1 (+ 2 examples from Tier-2) with z-ish normalized color
axes <- data.table(gene = c(TIER1, TIER2))
# Pull metrics
axes <- merge(axes, pqtl[, .(gene, OR_fg = OR, p_fg = pval)],        by = "gene", all.x = TRUE)
axes <- merge(axes, pqtl[, .(gene, OR_rep, p_rep)],                   by = "gene", all.x = TRUE)
axes <- merge(axes, de[,   .(gene = gene_symbol, l2fc = log2FoldChange, padj_de = padj)],
              by = "gene", all.x = TRUE)
axes <- merge(axes, surv[stratum == "all",
                         .(gene, HR_all = HR, p_HR = p_cox)],         by = "gene", all.x = TRUE)
# Niche specificity = Stromal ρ (higher = more stromal/infiltrate)
axes <- merge(axes, vn_all[, .(gene, rho_stromal = spearman_Stromal,
                               rho_immune  = spearman_Immune)],       by = "gene", all.x = TRUE)
# Safety top non-cancer score
pheS <- phe[is_cancer == FALSE, .(safety_max = max(overall_score, na.rm = TRUE)), by = gene]
axes <- merge(axes, pheS, by = "gene", all.x = TRUE)

# Convert to a tidy long table for tile render with normalized color
mm <- melt(axes, id.vars = "gene",
           measure.vars = c("OR_fg","OR_rep","l2fc","HR_all","rho_stromal","rho_immune","safety_max"),
           variable.name = "axis", value.name = "value")
axis_labels <- c(
  OR_fg       = "OR FinnGen",
  OR_rep      = "OR HEADSpAcE",
  l2fc        = "log2FC (T/N)",
  HR_all      = "Cox HR",
  rho_stromal = "\u03c1 Stromal",
  rho_immune  = "\u03c1 Immune",
  safety_max  = "pheWAS max")
mm[, axis := factor(axis, levels = names(axis_labels), labels = axis_labels)]
mm[, gene := factor(gene, levels = rev(c(TIER1, TIER2)))]
# Per-axis color scaling (divergent from 1 for OR/HR, divergent from 0 for l2fc/rho, linear for safety)
mm[, fill_norm := NA_real_]
mm[axis == axis_labels["OR_fg"],       fill_norm := log2(pmin(pmax(value, 0.2), 5))]
mm[axis == axis_labels["OR_rep"],      fill_norm := log2(pmin(pmax(value, 0.2), 5))]
mm[axis == axis_labels["HR_all"],      fill_norm := log2(pmin(pmax(value, 0.2), 5))]
mm[axis == axis_labels["l2fc"],        fill_norm := pmin(pmax(value, -1.5), 1.5)]
mm[axis == axis_labels["rho_stromal"], fill_norm := pmin(pmax(value, -0.5), 0.5)]
mm[axis == axis_labels["rho_immune"],  fill_norm := pmin(pmax(value, -0.5), 0.5)]
mm[axis == axis_labels["safety_max"],  fill_norm := pmin(pmax(value, 0), 0.8)]
# Separate fills: use two passes (positive/negative scale)
mm[, label := fifelse(is.na(value), "",
                       fifelse(axis %in% c(axis_labels["OR_fg"],axis_labels["OR_rep"],axis_labels["HR_all"]),
                               sprintf("%.2f", value),
                               fifelse(axis == axis_labels["safety_max"], sprintf("%.2f", value),
                                       sprintf("%.2f", value))))]
# Global color: map fill_norm to colorbrewer RdBu diverging (reverse so high=red for risk)
pD <- ggplot(mm, aes(x = axis, y = gene, fill = fill_norm)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = label), size = 1.9) +
  scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C",
                       midpoint = 0, na.value = "grey92",
                       name = "standardized\neffect") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       title = "Integrated evidence matrix — Tier-1 and Tier-2 MR targets") +
  NC_THEME +
  theme(axis.text.x.top = element_text(face = "bold", size = 5.5,
                                        angle = 35, hjust = 0, vjust = 0),
        axis.text.y = element_text(face = "bold"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank(),
        plot.margin = margin(6, 2, 1, 2, "mm"),
        legend.position = "right")

# ---- assemble Fig 4 ----
top <- pA + pB + plot_layout(widths = c(1.0, 1.1))
bot <- pC + pD + plot_layout(widths = c(1.2, 1.2))
fig4 <- top / bot +
  plot_layout(heights = c(1, 1.1)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Figure 4. Spatial niche localization, pheWAS safety, and integrated ranking.",
  panels = list(
    A = "Visium spatial-cluster mean expression (GSE220978, 4 pts, 17,298 spots)",
    B = "Tier-1 \u03c1(Stromal) vs \u03c1(Immune) per gene across all spots",
    C = "Open Targets pheWAS top non-cancer associations (safety flags)",
    D = "Integrated evidence matrix: MR OR, replication, DE l2FC, Cox HR, niche \u03c1, pheWAS max"),
  tier1_genes = TIER1,
  tier2_genes = TIER2,
  key_findings = list(
    A = "HLA-E dominates several spatial clusters; AGER/RBP7/FKBPL low everywhere",
    B = "HLA-DRB5/HLA-DRA stromal-immune infiltrate; HLA-E moderate; Tier-1 mostly uniform",
    C = "CHMP1A & MESD have LoF-associated non-cancer diseases (PCH type 8, OI type 20)",
    D = "AGER, HLA-E, FKBPL survive Stage B integration; CHMP1A/MESD demoted by safety"),
  source_script = "scripts/05_figures/fig4_spatial_safety.R",
  source_data   = list(
    panelA = "results/tables/tier1_visium_per_cluster.tsv",
    panelB = "results/tables/tier1_visium_niche_cor.tsv",
    panelC = "results/tables/tier1_opentargets_pheWAS.tsv",
    panelD = c("results/tables/mr_pqtl_ukbppp_with_rep.tsv",
               "results/tables/tcga_tier1_de.tsv",
               "results/tables/tcga_tier1_survival.tsv",
               "results/tables/tier1_visium_niche_cor.tsv",
               "results/tables/tier1_opentargets_pheWAS.tsv")))

save_fig_with_meta(fig4,
                   "results/figures/Fig4_spatial_safety",
                   width_cm  = 18, height_cm = 16,
                   meta = meta, base_size = 7)
cat("Saved Fig4_spatial_safety.{pdf,png,meta.json}\n")
