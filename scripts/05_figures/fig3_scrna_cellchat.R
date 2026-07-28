#!/usr/bin/env Rscript
# fig3_scrna_cellchat.R — Figure 3: Single-cell localization & intercellular communication
#
# Panel A : Dotplot gene × cell-type across 2 cohorts (GSE103322 + GSE234933 major_state)
# Panel B : HPV-stratified tumor-cell expression for Tier-1 (GSE234933, HPV+ vs HPV-)
# Panel C : CellChat — tumor→T-cell immune-evasion signal (HLA-E) source→target heatmap
#
# Output: results/figures/Fig3_scrna_cellchat.{pdf,png,meta.json}   (18 cm × 13 cm)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(scales)
})
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))
source("scripts/utils/save_fig_with_meta.R")

NC_THEME <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text  = element_text(size = 6),
        axis.title = element_text(size = 7),
        legend.text = element_text(size = 6), legend.title = element_text(size = 6),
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
sc  <- fread("results/tables/scrna_tier1_expression_summary.tsv")
sc  <- sc[!is.na(cell_type) & cell_type != "NA" & nzchar(cell_type)]
sch <- fread("results/tables/scrna_tier1_expression_gse234933_hpv.tsv")
cc  <- fread("results/tables/cellchat_tier1_comm_strength.tsv")

# ================= PANEL A — Dotplot =================
sc[, gene := factor(gene, levels = rev(GENES_ORDER))]
sc[, dataset := factor(dataset, levels = c("GSE103322","GSE234933"),
                       labels = c("GSE103322\n(Puram 2017, n = 5,902)",
                                  "GSE234933\n(MGH, n = 187,399)"))]
# Order cell types within each dataset by overall tumor-axis relevance
ct_order <- c("Cancer","Tumor","NormalEpith",
              "T cell","T_cells",
              "B cell","B_cells",
              "Macrophage","Macrophages",
              "Monocytes","Dendritic_cells","Neutrophils","Mast_cells",
              "Endothelial","Endothelial_cells",
              "Fibroblast","Fibroblasts",
              "Myocyte","-Fibroblast")
sc[, cell_type := factor(cell_type,
                         levels = intersect(ct_order, unique(sc$cell_type)))]

pA <- ggplot(sc, aes(x = cell_type, y = gene, size = pct_expr, colour = mean_expr)) +
  geom_point() +
  facet_wrap(~ dataset, nrow = 1, scales = "free_x") +
  scale_colour_viridis_c(option = "viridis", direction = 1,
                         name = "mean\nlog-expr") +
  scale_size_continuous(range = c(0.3, 3.2),
                        breaks = c(0.05, 0.2, 0.5, 0.8),
                        labels = percent_format(accuracy = 1),
                        name = "% cells\nexpressing") +
  labs(x = NULL, y = NULL,
       title = "Single-cell localization of Tier-1 MR targets") +
  NC_THEME +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(face = "bold"),
        panel.grid.major = element_line(colour = "grey93", linewidth = 0.2),
        panel.grid.minor = element_blank(),
        legend.position = "right")

# ================= PANEL B — HPV-stratified tumor cells =================
tum <- sch[cell_type == "Tumor" & hpv_status %in% c("HPV-","HPV+") &
           gene %in% TIER1]
tum[, gene := factor(gene, levels = TIER1)]
tum[, hpv_status := factor(hpv_status, levels = c("HPV-","HPV+"),
                           labels = c("HPV\u2212","HPV+"))]
pB <- ggplot(tum, aes(x = gene, y = pct_expr * 100, fill = hpv_status)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65,
           colour = "grey30", linewidth = 0.2) +
  scale_fill_manual(values = c("HPV\u2212" = "#0072B5", "HPV+" = "#BC3C29")) +
  labs(x = NULL, y = "% tumor cells expressing", fill = NULL,
       title = "HPV\u2212 vs HPV+ tumor cells (GSE234933)") +
  NC_THEME +
  theme(axis.text.x = element_text(face = "bold", angle = 35, hjust = 1),
        legend.position = "right")

# ================= PANEL C — Bar plot: which source cells signal to T cells =================
# CellChat's 70 rows (all with p=0) have only 3 unique receptors in the filtered DB:
# CD8A, CD8B (both T-cell specific -> target = T_cells for MHC-I axis)
# CD4 (CD4+ T / macrophage -> MHC-II axis)
# Show both arms as grouped horizontal bars — much clearer than a sparse heatmap.
cc_mhc <- rbind(
  cc[ligand == "HLA-E" & target == "T_cells",
     .(source, axis = "HLA-E \u2192 CD8A/B (MHC-I)\nsignal to CD8+ T cells", prob)],
  cc[ligand %in% c("HLA-DRA","HLA-DRB5") & target %in% c("T_cells","Macrophages"),
     .(source, axis = "HLA-DRA/B \u2192 CD4 (MHC-II)\nsignal to CD4+ cells", prob)]
)
cc_mhc <- cc_mhc[, .(prob_sum = sum(prob, na.rm = TRUE)), by = .(source, axis)]

# Rank sources by MHC-I probability so the bar plot is sorted
rank_order <- cc_mhc[axis == unique(cc_mhc$axis)[1]][order(-prob_sum)]$source
cc_mhc[, source := factor(source,
                          levels = rev(union(rank_order, cc_mhc$source)))]
cc_mhc[, is_tumor := source == "Tumor"]

pC <- ggplot(cc_mhc, aes(x = prob_sum, y = source, fill = is_tumor)) +
  geom_col(colour = "grey30", linewidth = 0.2, width = 0.75) +
  geom_text(aes(label = format(prob_sum, digits = 2, scientific = TRUE)),
            x = 0, hjust = -0.1, size = 1.8, colour = "black",
            data = cc_mhc[prob_sum > 0]) +
  facet_wrap(~ axis, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = c(`TRUE` = "#BC3C29", `FALSE` = "grey60"),
                    name = NULL, labels = c(`TRUE` = "Tumor", `FALSE` = "non-tumor"),
                    guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "CellChat communication probability", y = NULL,
       title = "Source-cell contribution to MHC-I / MHC-II presentation axes") +
  NC_THEME +
  theme(axis.text.y = element_text(face = "bold"),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.2),
        strip.text = element_text(size = 6.5, face = "bold", lineheight = 0.9),
        panel.spacing.x = unit(3, "mm"))

# ---- assemble Fig 3 ----
top  <- pA
bot  <- pB + pC + plot_layout(widths = c(0.8, 1.6))
fig3 <- top / bot +
  plot_layout(heights = c(1.0, 0.95)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Figure 3. Single-cell localization and ligand-receptor inference for Tier-1 MR targets.",
  panels = list(
    A = "Dotplot: gene × cell-type across 2 HNSCC scRNA cohorts (GSE103322, GSE234933)",
    B = "HPV\u2212 vs HPV+ % tumor cells expressing each Tier-1 gene (GSE234933, 32,626 tumor cells)",
    C = "CellChat tumor\u2192T communication probability for HLA-E \u2192 CD8A+CD8B (summed) across cell types"),
  n_scRNA_total = "5,902 + 187,399 cells",
  key_finding_A = "HLA-E broadly expressed; AGER epithelial-restricted <5%; RBP7 low",
  key_finding_B = "No major HPV-status difference in tumor-cell Tier-1 expression",
  key_finding_C = "Tumor\u2192T_cells HLA-E\u2192CD8A/B prob ~1.4e-3 (p=0); APC\u2192T axis strongest",
  source_script = "scripts/05_figures/fig3_scrna_cellchat.R",
  source_data   = list(
    panelA = "results/tables/scrna_tier1_expression_summary.tsv",
    panelB = "results/tables/scrna_tier1_expression_gse234933_hpv.tsv",
    panelC = "results/tables/cellchat_tier1_comm_strength.tsv"))

save_fig_with_meta(fig3,
                   "results/figures/Fig3_scrna_cellchat",
                   width_cm  = 18, height_cm = 15,
                   meta = meta, base_size = 7)
cat("Saved Fig3_scrna_cellchat.{pdf,png,meta.json}\n")
