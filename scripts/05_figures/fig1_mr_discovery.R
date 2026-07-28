#!/usr/bin/env Rscript
# fig1_mr_discovery.R — Figure 1: druggable-genome MR discovers 6 HNSCC risk proteins
#
# Panel A : Volcano of UKB-PPP cis-pQTL → FinnGen HNSCC MR (all 2,122 proteins)
# Panel B : Forest plot of 6 Tier-1 hits (FinnGen OR vs HEADSpAcE replication OR)
# Panel C : Coloc PP.H4 bars — eQTLGen-full vs UKB-PPP HLA-DRA (shows MHC-II proxy failure)
# Panel D : Evidence table — MR / coloc / drug class / scRNA niche summary for Tier-1
#
# Output: results/figures/Fig1_mr_discovery.{pdf,png,meta.json}  (18 cm wide, NC 2-col)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel); library(patchwork)
  library(ggsci); library(scales); library(grid)
})
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))
source("scripts/utils/save_fig_with_meta.R")

# NC figure style
NC_THEME <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line  = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text  = element_text(size = 6),
        axis.title = element_text(size = 7),
        legend.text  = element_text(size = 6),
        legend.title = element_text(size = 6),
        legend.key.size = unit(0.25, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        plot.title = element_text(size = 8, face = "bold"),
        plot.tag   = element_text(size = 9, face = "bold"),
        strip.background = element_blank(),
        strip.text = element_text(size = 7),
        plot.margin = margin(1, 2, 1, 2, "mm"))

TIER1 <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")
HIGHLIGHT <- TIER1

# ---- load data ----
pqtl <- fread("results/tables/mr_pqtl_ukbppp_with_rep.tsv")
# pqtl has b, se, pval, OR, OR_lo, OR_hi + replication columns
pqtl[, pval_fg := pval]
pqtl[, pval_rep := p_rep]

coloc_e <- fread("results/tables/coloc_abf_eqtlgen_full.tsv")
coloc_p <- fread("results/tables/coloc_abf_hla_dra_pqtl.tsv")

# ================= PANEL A — pQTL MR volcano =================
pqtl[, is_tier1 := gene %in% HIGHLIGHT]
pqtl[, neglog10p := -log10(pmax(pval_fg, 1e-12))]
# Top-by-pval cap for y-axis clarity
pqtl[, label := ifelse(is_tier1, gene, "")]
# Bonferroni line for 2,122 tests
bonf <- -log10(0.05 / nrow(pqtl))

pA <- ggplot(pqtl, aes(x = log(OR), y = neglog10p)) +
  geom_point(data = pqtl[(!is_tier1)], colour = "grey70", size = 0.25, alpha = 0.55) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             colour = "grey50", linewidth = 0.25) +
  geom_hline(yintercept = bonf, linetype = "dashed",
             colour = "firebrick3", linewidth = 0.3) +
  geom_point(data = pqtl[(is_tier1)], aes(colour = gene), size = 1.1) +
  geom_text_repel(data = pqtl[(is_tier1)], aes(label = gene, colour = gene),
                  size = 2.3, fontface = "bold",
                  min.segment.length = 0, segment.size = 0.2,
                  segment.color = "grey40",
                  max.overlaps = Inf,
                  box.padding = 0.4, point.padding = 0.2) +
  scale_colour_npg(name = "Tier-1 hit") +
  annotate("text", x = Inf, y = bonf, label = " Bonferroni",
           hjust = 1, vjust = -0.3, size = 2, colour = "firebrick3") +
  annotate("text", x = Inf, y = -log10(0.05), label = " p = 0.05",
           hjust = 1, vjust = -0.3, size = 2, colour = "grey40") +
  labs(x = expression("ln OR per SD protein (FinnGen HNSCC)"),
       y = expression(-log[10]~"p"),
       title = "UKB-PPP cis-pQTL \u2192 HNSCC MR (n = 2,122 proteins)") +
  guides(colour = "none") +
  NC_THEME

# ================= PANEL B — Tier-1 forest (OR across two cohorts) =================
fp <- rbind(
  pqtl[gene %in% TIER1, .(gene, cohort = "FinnGen R12", OR, OR_lo, OR_hi, p = pval_fg)],
  pqtl[gene %in% TIER1, .(gene, cohort = "HEADSpAcE (ieu-b-5123)",
                           OR = OR_rep, OR_lo = OR_rep_lo, OR_hi = OR_rep_hi, p = p_rep)])
fp <- fp[!is.na(OR)]
fp[, gene := factor(gene, levels = rev(TIER1))]   # top-down Tier-1 order
fp[, cohort := factor(cohort, levels = c("FinnGen R12", "HEADSpAcE (ieu-b-5123)"))]

pB <- ggplot(fp, aes(x = OR, y = gene, colour = cohort, shape = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = OR_lo, xmax = OR_hi),
                 height = 0, linewidth = 0.35,
                 position = position_dodge(width = 0.55)) +
  geom_point(size = 1.6, position = position_dodge(width = 0.55)) +
  scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8)) +
  scale_colour_manual(values = c("FinnGen R12" = "#0072B5",
                                 "HEADSpAcE (ieu-b-5123)" = "#BC3C29")) +
  scale_shape_manual(values = c(16, 17)) +
  labs(x = "OR per SD protein (log scale)", y = NULL, colour = NULL, shape = NULL,
       title = "Two-cohort pQTL MR replication (Tier-1 triple-validated)") +
  NC_THEME +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.box = "horizontal", axis.text.y = element_text(face = "bold"))

# ================= PANEL C — Coloc PP.H4 bars =================
# Combine: eQTL full-data coloc PP.H4 (per top eQTL hit) + HLA-DRA pQTL coloc PP.H4
cc <- rbind(
  coloc_e[, .(gene, source = "eQTLGen-full", PP_H4)],
  coloc_p[, .(gene, source = "UKB-PPP full-chr6", PP_H4)])
cc[, gene_pretty := factor(gene, levels = cc[order(-PP_H4)]$gene)]
# Mark PP.H4 thresholds
pC <- ggplot(cc, aes(x = gene_pretty, y = PP_H4, fill = source)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.8), colour = "grey30",
           linewidth = 0.2) +
  geom_hline(yintercept = 0.8, linetype = "dashed", colour = "firebrick3", linewidth = 0.3) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey40", linewidth = 0.25) +
  annotate("text", x = 0.6, y = 0.8, label = "high-confidence", hjust = 0, vjust = -0.3,
           size = 1.8, colour = "firebrick3") +
  annotate("text", x = 0.6, y = 0.5, label = "suggestive", hjust = 0, vjust = -0.3,
           size = 1.8, colour = "grey30") +
  scale_fill_manual(values = c("eQTLGen-full" = "#6BAED6",
                               "UKB-PPP full-chr6" = "#E6550D")) +
  labs(x = NULL, y = expression("coloc PP.H"[4]),
       title = "Full-data colocalization — no shared causal variant for any hit",
       fill = NULL) +
  ylim(0, 1) + NC_THEME +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, face = "bold"),
        legend.position = "right")

# ================= PANEL D — Tier-1 evidence table =================
# Build a tidy evidence grid (rows = Tier-1 genes, cols = evidence axes, fill = score or category)
drug <- fread("results/tables/tier1_drug_annotation.tsv")
setnames(drug, "gene_symbol", "gene")
# Extract OR + replication p + coloc PP.H4 per gene
evid <- pqtl[gene %in% TIER1, .(gene, OR_fg = OR, p_fg = pval_fg,
                                  OR_rep, p_rep, top_rsid)]
evid <- merge(evid, drug[, .(gene, ot_tier, mode = modalities)],
              by = "gene", all.x = TRUE)
evid[, gene := factor(gene, levels = TIER1)]
setorder(evid, gene)
# Render as a ggplot-based table
# Compact scientific format: "7.9e-3" (single digit exponent where possible)
fmt_p <- function(p) {
  e  <- floor(log10(p))
  m  <- p / 10^e
  sprintf("%.1fe%d", m, e)
}

evid_long <- rbindlist(list(
  data.table(gene = evid$gene, col = "OR\nFinnGen",
             val = sprintf("%.2f", evid$OR_fg),
             sub = sprintf("p=%s", fmt_p(evid$p_fg))),
  data.table(gene = evid$gene, col = "OR\nHEADSpAcE",
             val = sprintf("%.2f", evid$OR_rep),
             sub = sprintf("p=%s", fmt_p(evid$p_rep))),
  data.table(gene = evid$gene, col = "OT\ntier",
             val = sprintf("T%s", evid$ot_tier),
             sub = sprintf("(%s)", evid$mode)),
  data.table(gene = evid$gene, col = "cis lead\nSNP",
             val = evid$top_rsid, sub = "")
))
evid_long[, col := factor(col, levels = c("OR\nFinnGen","OR\nHEADSpAcE",
                                           "OT\ntier","cis lead\nSNP"))]
evid_long[, gene := factor(gene, levels = rev(TIER1))]

pD <- ggplot(evid_long, aes(x = col, y = gene)) +
  geom_tile(fill = "white", colour = "grey75", linewidth = 0.3) +
  geom_text(aes(label = val), size = 2.0, fontface = "bold",
            nudge_y = 0.13) +
  geom_text(aes(label = sub), size = 1.6, colour = "grey30",
            nudge_y = -0.17) +
  labs(x = NULL, y = NULL, title = "Tier-1 evidence grid") +
  scale_x_discrete(position = "top", expand = expansion(add = 0.05)) +
  scale_y_discrete(expand = expansion(add = 0.05)) +
  NC_THEME +
  theme(axis.text.x = element_text(face = "bold", size = 6, lineheight = 0.85,
                                    margin = margin(b = 1)),
        axis.text.y = element_text(face = "bold"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank())

# ---- assemble 2x2 composite — panel letters a/b/c/d ----
fig1 <- (pA + pB + plot_layout(widths = c(1, 1))) /
        (pC + pD + plot_layout(widths = c(1.0, 1.0))) +
  plot_annotation(tag_levels = "a", theme = theme(plot.tag = element_text(size = 9, face = "bold"))) +
  plot_layout(heights = c(1, 0.9))

meta <- list(
  title     = "Figure 1. Druggable-genome Mendelian randomization identifies 6 HNSCC risk proteins.",
  panels    = list(
    A = "UKB-PPP cis-pQTL → FinnGen HNSCC MR volcano (2,122 proteins)",
    B = "Forest plot: Tier-1 OR in FinnGen R12 vs HEADSpAcE (ieu-b-5123)",
    C = "Full-data coloc PP.H4 for top hits (eQTLGen + HLA-DRA UKB-PPP)",
    D = "Tier-1 evidence grid — MR, replication, tractability, lead SNP"),
  tier1_genes     = TIER1,
  outcome_primary = "FinnGen R12 C3_HEAD_AND_NECK_EXALLC (3,942 cases)",
  outcome_rep     = "HEADSpAcE ieu-b-5123 (UKB-excluded)",
  n_pqtl_tested   = nrow(pqtl),
  bonferroni_p    = 0.05 / nrow(pqtl),
  coloc_eqtl_rows = nrow(coloc_e),
  coloc_pqtl_rows = nrow(coloc_p),
  source_script   = "scripts/05_figures/fig1_mr_discovery.R",
  source_data     = list(
    panelA = "results/tables/mr_pqtl_ukbppp_with_rep.tsv",
    panelB = "results/tables/mr_pqtl_ukbppp_with_rep.tsv",
    panelC = c("results/tables/coloc_abf_eqtlgen_full.tsv",
               "results/tables/coloc_abf_hla_dra_pqtl.tsv"),
    panelD = c("results/tables/mr_pqtl_ukbppp_with_rep.tsv",
               "results/tables/tier1_drug_annotation.tsv"))
)

save_fig_with_meta(fig1,
                   "results/figures/Fig1_mr_discovery",
                   width_cm  = 18, height_cm = 16,
                   meta = meta, base_size = 7)
cat("Saved Fig1_mr_discovery.{pdf,png,meta.json}\n")
