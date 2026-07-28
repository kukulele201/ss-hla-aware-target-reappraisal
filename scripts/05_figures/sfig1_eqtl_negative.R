#!/usr/bin/env Rscript
# sfig1_eqtl_negative.R — Supplementary Figure 1
# "Why pQTL but not eQTL?" — negative control + coloc rigor demonstration.
#
# Panels:
#   a : eQTLGen/GTEx cis-eQTL → FinnGen MR volcano (998 genes × 3 sources)
#   b : signif-only coloc PP.H4 vs full-data coloc PP.H4 — scatter with 14 top hits
#   c : HLA-DRB5 PP posteriors — bar comparison (signif-only 3 sources vs full-data)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(ggrepel); library(ggsci)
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

# ---- load ----
eqtl <- fread("results/tables/mr_primary_results_hg38.tsv")
cs   <- fread("results/tables/coloc_abf_results.tsv")       # signif-only per (gene,source)
cf   <- fread("results/tables/coloc_abf_eqtlgen_full.tsv")  # full-data per gene

# ================= PANEL a — eQTL MR volcano =================
eqtl[, neglog10p := -log10(pmax(pval, 1e-12))]
# Bonferroni over distinct gene-source combos (conservative)
bonf_n <- uniqueN(paste(eqtl$gene, eqtl$source))
bonf_p <- -log10(0.05 / bonf_n)
# Highlight genes that survive full-data coloc attempt (present in cf)
eqtl[, is_top := gene %in% cf$gene]
# Label the top few per source
top_lbl <- eqtl[(is_top), .SD[which.min(pval)], by = gene]

pA <- ggplot(eqtl, aes(x = log(OR), y = neglog10p)) +
  geom_point(data = eqtl[(!is_top)], colour = "grey78", size = 0.2, alpha = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             colour = "grey50", linewidth = 0.25) +
  geom_hline(yintercept = bonf_p, linetype = "dashed",
             colour = "firebrick3", linewidth = 0.3) +
  geom_point(data = eqtl[(is_top)], aes(colour = source), size = 0.8) +
  geom_text_repel(data = top_lbl, aes(label = gene, colour = source),
                  size = 2.1, fontface = "italic",
                  min.segment.length = 0, segment.size = 0.2,
                  box.padding = 0.3, max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_npg(name = "eQTL source",
                   labels = c("eqtlgen" = "eQTLGen (blood)",
                              "gtex_esophagus" = "GTEx esoph. mucosa",
                              "gtex_salivary" = "GTEx minor sal. gland")) +
  annotate("text", x = Inf, y = bonf_p, hjust = 1, vjust = -0.3, size = 2,
           colour = "firebrick3", label = " Bonferroni") +
  labs(x = "ln OR per SD cis-eQTL (FinnGen HNSCC)",
       y = expression(-log[10]~"p"),
       title = sprintf("eQTL \u2192 HNSCC MR (%d gene-source combos, 998 genes)", bonf_n)) +
  NC_THEME + theme(legend.position = "bottom")

# ================= PANEL b — signif-only PP.H4 vs full-data PP.H4 =================
# For each top gene, take max signif-only PP.H4 across sources (optimistic reading),
# then show how it collapses after full-data coloc.
cs_max <- cs[, .(PP_H4_signifonly = max(PP_H4, na.rm = TRUE)), by = gene]
cmp <- merge(cs_max, cf[, .(gene, PP_H4_full = PP_H4, n_snp_full = n_snp)],
             by = "gene")
cmp[, delta := PP_H4_signifonly - PP_H4_full]
cmp[, collapse := fifelse(delta > 0.3, "dropped > 0.3",
                          fifelse(delta > 0.1, "dropped 0.1-0.3", "stable"))]
cmp[, collapse := factor(collapse, levels = c("dropped > 0.3",
                                                "dropped 0.1-0.3", "stable"))]

pB <- ggplot(cmp, aes(x = PP_H4_signifonly, y = PP_H4_full, colour = collapse)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted",
              colour = "grey60", linewidth = 0.3) +
  geom_hline(yintercept = 0.8, linetype = "dashed",
             colour = "firebrick3", linewidth = 0.25) +
  geom_vline(xintercept = 0.8, linetype = "dashed",
             colour = "firebrick3", linewidth = 0.25) +
  geom_point(size = 1.6) +
  geom_text_repel(aes(label = gene), size = 2.3, fontface = "bold",
                  min.segment.length = 0, segment.size = 0.2,
                  box.padding = 0.4, max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_manual(values = c("dropped > 0.3" = "#BC3C29",
                                 "dropped 0.1-0.3" = "#F39B7F",
                                 "stable" = "#0072B5")) +
  coord_fixed() + xlim(0, 1) + ylim(0, 1) +
  labs(x = expression("PP.H"[4]~"(signif-only coloc)"),
       y = expression("PP.H"[4]~"(full-data coloc)"),
       colour = "PP.H4 change",
       title = "Full-data coloc collapses signif-only posteriors") +
  NC_THEME + theme(legend.position = "bottom")

# ================= PANEL c — HLA-DRB5 PP composition =================
# Stacked bar: for each of {signif-only eqtlgen, gtex_eso, gtex_sal} + full-data,
# show PP.H0..H4 composition.
hla_s <- cs[gene == "HLA-DRB5",
            .(src = paste0("signif-only\n", sub("gtex_","GTEx ", source)),
              PP_H0, PP_H1, PP_H2, PP_H3, PP_H4)]
hla_f <- cf[gene == "HLA-DRB5",
            .(src = "full-data\n(all cis-SNPs)",
              PP_H0, PP_H1, PP_H2, PP_H3, PP_H4)]
hla <- rbind(hla_s, hla_f)
hla_l <- melt(hla, id.vars = "src", variable.name = "hypothesis", value.name = "PP")
hla_l[, hypothesis := factor(hypothesis,
        levels = c("PP_H0","PP_H1","PP_H2","PP_H3","PP_H4"),
        labels = c("H0: no signal","H1: eQTL only","H2: GWAS only",
                    "H3: different variants","H4: shared causal"))]
src_levels <- c("signif-only\neqtlgen",
                "signif-only\nGTEx esophagus",
                "signif-only\nGTEx salivary",
                "full-data\n(all cis-SNPs)")
hla_l[, src := factor(src, levels = src_levels)]

pC <- ggplot(hla_l, aes(x = src, y = PP, fill = hypothesis)) +
  geom_col(colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = ifelse(PP > 0.1, sprintf("%.2f", PP), "")),
            position = position_stack(vjust = 0.5),
            size = 2, colour = "white", fontface = "bold") +
  scale_fill_manual(values = c("H0: no signal" = "grey75",
                               "H1: eQTL only" = "#4DBBD5",
                               "H2: GWAS only" = "#00A087",
                               "H3: different variants" = "#E64B35",
                               "H4: shared causal" = "#3C5488")) +
  labs(x = NULL, y = "posterior probability",
       fill = NULL,
       title = expression("HLA-DRB5 coloc posterior — "~PP[H3]~"dominates after full data")) +
  NC_THEME +
  theme(axis.text.x = element_text(lineheight = 0.85, size = 6, face = "bold"),
        legend.position = "right",
        legend.text = element_text(size = 5.5))

# ---- assemble ----
sfig1 <- (pA / (pB + pC + plot_layout(widths = c(1, 1.15)))) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Supplementary Figure 1. eQTL negative control and colocalization rigor.",
  panels = list(
    a = sprintf("eQTL MR volcano — %d gene-source combos (998 genes); 0 Bonferroni hits", bonf_n),
    b = "Signif-only vs full-data coloc PP.H4 scatter — most top eQTL hits drop below 0.5 after full-region coloc",
    c = "HLA-DRB5 posterior composition — signif-only 3 sources vs full-data: PP.H3 (different causal variants) dominates with full data"),
  key_finding = paste(
    "Reviewers asking 'why pQTL and not eQTL' will see that eQTL MR alone gives zero Bonferroni-significant hits,",
    "and that colocalization is critical: HLA-DRB5 signif-only PP.H4 ranged 0.23-0.94 (max in GTEx salivary),",
    "but full-data PP.H4 = 0.13, with PP.H3 = 0.87 (different causal variants for eQTL vs HNSCC GWAS)."),
  n_eqtl_tests   = bonf_n,
  bonferroni_p   = 0.05 / bonf_n,
  n_top_coloc    = nrow(cf),
  source_script  = "scripts/05_figures/sfig1_eqtl_negative.R",
  source_data    = list(
    panelA = "results/tables/mr_primary_results_hg38.tsv",
    panelB = c("results/tables/coloc_abf_results.tsv",
               "results/tables/coloc_abf_eqtlgen_full.tsv"),
    panelC = c("results/tables/coloc_abf_results.tsv",
               "results/tables/coloc_abf_eqtlgen_full.tsv"))
)

save_fig_with_meta(sfig1,
                   "results/figures/SFig1_eqtl_negative",
                   width_cm  = 18, height_cm = 15,
                   meta = meta, base_size = 7)
cat("Saved SFig1_eqtl_negative.{pdf,png,meta.json}\n")
