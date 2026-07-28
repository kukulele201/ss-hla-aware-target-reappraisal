#!/usr/bin/env Rscript
# sfig5_pathway_enrichment.R — Supplementary Figure 5
# Over-representation analysis (Reactome + GO:BP) for the 8 Tier-1+2 MR targets,
# using the 2,122 UKB-PPP tested proteins as background universe.
#
# Panels:
#   a : top Reactome pathways (over-represented)
#   b : top GO:BP biological processes
#   c : gene-pathway heatmap for the top 10 pathways

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(clusterProfiler); library(ReactomePA); library(org.Hs.eg.db)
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
ALL8  <- c(TIER1, TIER2)

pqtl <- fread("results/tables/mr_pqtl_ukbppp_with_rep.tsv")
universe_syms <- unique(pqtl$gene)
cat(sprintf("Universe (UKB-PPP tested): %d gene symbols\n", length(universe_syms)))

# Map symbols to ENTREZIDs
map_to_entrez <- function(syms) {
  tryCatch({
    res <- bitr(syms, fromType = "SYMBOL", toType = "ENTREZID",
                 OrgDb = org.Hs.eg.db)
    setDT(res)
    res
  }, error = function(e) { cat("bitr err:", conditionMessage(e), "\n"); data.table() })
}
univ_map <- map_to_entrez(universe_syms)
gene_map <- map_to_entrez(ALL8)
cat(sprintf("gene symbols mapped to entrez: %d/%d (foreground); %d/%d (background)\n",
            nrow(gene_map), length(ALL8),
            nrow(univ_map), length(universe_syms)))

fg <- unique(gene_map$ENTREZID)
bg <- unique(univ_map$ENTREZID)

# ================= PANEL a — Reactome ORA =================
ra <- tryCatch(
  enrichPathway(gene = fg, universe = bg, organism = "human",
                pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE),
  error = function(e) { cat("Reactome err:", conditionMessage(e), "\n"); NULL })
if (!is.null(ra) && nrow(as.data.frame(ra)) > 0) {
  ra_df <- as.data.table(as.data.frame(ra))
  setorder(ra_df, pvalue)
  ra_top <- head(ra_df, 10)
  ra_top[, Description := substr(Description, 1, 48)]
  # disambiguate duplicates after truncation
  ra_top[, Description := make.unique(Description)]
  ra_top[, label := factor(Description, levels = rev(Description))]
  pA <- ggplot(ra_top, aes(x = -log10(pvalue), y = label, fill = Count)) +
    geom_col(colour = "grey30", linewidth = 0.2, width = 0.7) +
    geom_text(aes(label = sprintf("%d/%d", Count,
                                    as.integer(sub("/.*","", BgRatio)))),
              x = 0.05, hjust = 0, size = 1.8, colour = "black") +
    scale_fill_viridis_c(option = "viridis", direction = 1) +
    labs(x = expression(-log[10]~"p"), y = NULL, fill = "hits",
         title = "Reactome pathways (ORA)") +
    NC_THEME + theme(axis.text.y = element_text(size = 5.5, lineheight = 0.85))
} else {
  pA <- ggplot() + annotate("text", 0, 0, label = "No significant Reactome pathways") +
    labs(title = "Reactome pathways (ORA)") + NC_THEME
  ra_top <- data.table()
}

# ================= PANEL b — GO:BP ORA =================
gb <- tryCatch(
  enrichGO(gene = fg, universe = bg, OrgDb = org.Hs.eg.db, ont = "BP",
           pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE),
  error = function(e) { cat("GO err:", conditionMessage(e), "\n"); NULL })
if (!is.null(gb) && nrow(as.data.frame(gb)) > 0) {
  gb_df <- as.data.table(as.data.frame(gb))
  setorder(gb_df, pvalue)
  gb_top <- head(gb_df, 10)
  gb_top[, Description := substr(Description, 1, 45)]
  gb_top[, Description := make.unique(Description)]
  gb_top[, label := factor(Description, levels = rev(Description))]
  pB <- ggplot(gb_top, aes(x = -log10(pvalue), y = label, fill = Count)) +
    geom_col(colour = "grey30", linewidth = 0.2, width = 0.7) +
    geom_text(aes(label = sprintf("%d/%d", Count,
                                    as.integer(sub("/.*","", BgRatio)))),
              x = 0.05, hjust = 0, size = 1.8, colour = "black") +
    scale_fill_viridis_c(option = "magma", direction = 1, end = 0.9) +
    labs(x = expression(-log[10]~"p"), y = NULL, fill = "hits",
         title = "GO biological processes (ORA)") +
    NC_THEME + theme(axis.text.y = element_text(size = 5.5, lineheight = 0.85))
} else {
  pB <- ggplot() + annotate("text", 0, 0, label = "No significant GO:BP terms") +
    labs(title = "GO:BP (ORA)") + NC_THEME
  gb_top <- data.table()
}

# ================= PANEL c — gene × pathway heatmap (top 10 across sets) =================
parts <- list()
if (nrow(ra_top))
  parts[[length(parts)+1]] <- ra_top[, .(source = "Reactome", term = Description,
                                           p = pvalue, genes = geneID)]
if (nrow(gb_top))
  parts[[length(parts)+1]] <- gb_top[, .(source = "GO:BP", term = Description,
                                           p = pvalue, genes = geneID)]
if (length(parts)) {
  combo <- rbindlist(parts, fill = TRUE)
  setorder(combo, p)
  combo <- head(combo, 12)
} else combo <- data.table()
if (nrow(combo) > 0) {
  # Disambiguate duplicate truncated terms by appending source
  combo[, term_s := paste0(substr(term, 1, 44), " [", source, "]")]
  combo_uniq <- unique(combo[, .(source, term_s, term, p, genes)], by = "term_s")
  long <- combo_uniq[, .(gene = strsplit(genes, "/")), by = .(source, term_s, p)]
  long <- long[, .(gene = unlist(gene)), by = .(source, term_s, p)]
  long <- long[gene %in% ALL8]
  long[, term_s := factor(term_s, levels = rev(unique(term_s)))]
  long[, gene := factor(gene, levels = ALL8)]
  pC <- ggplot(long, aes(x = gene, y = term_s, fill = -log10(p))) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = "\u2022"), size = 3, colour = "grey30") +
    facet_grid(source ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_viridis_c(option = "plasma", direction = 1,
                         name = expression(-log[10]~"p")) +
    labs(x = NULL, y = NULL, title = "Tier-1+2 genes contributing to top pathways") +
    NC_THEME +
    theme(axis.text.x = element_text(face = "bold", angle = 35, hjust = 1),
          axis.text.y = element_text(size = 5.5),
          strip.text.y.left = element_text(face = "bold", angle = 0),
          strip.placement = "outside",
          panel.grid = element_blank())
} else {
  pC <- ggplot() + annotate("text", 0, 0, label = "No enriched pathway → no gene-pathway map") +
    labs(title = "Gene-pathway map (ORA)") + NC_THEME
}

sfig5 <- (pA + pB + plot_layout(widths = c(1, 1))) / pC +
  plot_layout(heights = c(0.9, 1.1)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Supplementary Figure 5. Over-representation analysis of Tier-1+2 MR targets.",
  panels = list(
    a = "Top 10 Reactome pathways (BH-adjusted ORA, background = 2,122 UKB-PPP proteins)",
    b = "Top 10 GO biological processes (BH-adjusted ORA)",
    c = "Gene-pathway heatmap showing which Tier-1+2 genes drive top terms"),
  foreground_n = length(ALL8),
  background_n = length(universe_syms),
  method = "clusterProfiler::enrichPathway + enrichGO (BH FDR, q<0.25)",
  source_script = "scripts/05_figures/sfig5_pathway_enrichment.R",
  source_data   = list(
    foreground = "Tier-1+2 MR hits (hard-coded)",
    background = "results/tables/mr_pqtl_ukbppp_with_rep.tsv"))

save_fig_with_meta(sfig5,
                   "results/figures/SFig5_pathway_enrichment",
                   width_cm = 18, height_cm = 14,
                   meta = meta, base_size = 7)
cat("Saved SFig5_pathway_enrichment.{pdf,png,meta.json}\n")
