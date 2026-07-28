#!/usr/bin/env Rscript
# perio_fig4_CXCL8.R — CXCL8 + DAMP/S100 axis. Revision: NC palette, tight layout.
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(scales)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))
source("scripts/utils/save_fig_with_meta.R")
source("scripts/05_figures/_nc_palette.R")
OUT_DIR <- "results/figures_manuscript"
theme_set(theme_nc_tight())

SHORTEN_CT <- function(x) {
  x <- gsub("endothelial cell of ", "endo. ", x)
  x <- gsub("conventional dendritic cell", "cDC", x)
  x <- gsub("plasmacytoid dendritic cell", "pDC", x)
  x <- gsub("vascular associated smooth muscle cell", "vSMC", x)
  x <- gsub("Langerhans cell", "Langerhans", x)
  x <- gsub(" cell$", "", x)
  x
}

# Panel a: CXCL8 pQTL coloc
coloc <- fread("results/tables/pqtl_coloc_cxcl8.tsv")
coloc[, endpoint := factor(role, levels=c("primary","sensitivity","hard_endpoint","parodon_oper"),
                            labels=c("primary","sens","hard","par_op"))]
long <- melt(coloc[, .(endpoint, PP.H4=PP_H4, PP.H3=PP_H3, PP.H1=PP_H1)],
             id.vars="endpoint", variable.name="hypothesis", value.name="PP")
p_a <- ggplot(long, aes(x=endpoint, y=PP, fill=hypothesis)) +
  geom_col(position="dodge", width=0.72) +
  geom_hline(yintercept=0.5, linetype="dashed", color="grey55", linewidth=0.3) +
  scale_fill_manual(values=c(PP.H4=PAL$tier2_CXCL8, PP.H3=PAL$PP_H3, PP.H1="grey85"),
                    name=NULL) +
  scale_y_continuous(limits=c(0,1), expand=c(0,0)) +
  labs(x=NULL, y="Posterior prob.") +
  theme(legend.position="top")

# Panel b: scRNA CXCL8 + S100 family
e1 <- fread("results/tables/stageF_byrd2024_celltype_expression.tsv")
e2 <- fread("results/tables/stageF_byrd2024_ager_akt3_celltype_expression.tsv")
ea <- unique(rbind(e1, e2), by=c("gene","cell_type","disease"))
pick_g <- c("CXCL8","S100A8","S100A9","S100A12","HMGB1")
pick_ct <- c("neutrophil","macrophage","conventional dendritic cell",
             "Langerhans cell","keratinocyte","fibroblast",
             "endothelial cell of venule","endothelial cell of artery",
             "capillary endothelial cell","mast cell")
sub <- ea[gene %in% pick_g & cell_type %in% pick_ct &
          disease %in% c("normal","periodontitis")]
sub[, cell_type := factor(SHORTEN_CT(as.character(cell_type)),
                           levels=rev(SHORTEN_CT(pick_ct)))]
sub[, gene := factor(gene, levels=pick_g)]
sub[, disease := factor(disease, levels=c("normal","periodontitis"),
                         labels=c("N","P"))]
p_b <- ggplot(sub, aes(x=disease, y=cell_type, size=pct_expr*100, color=mean_expr)) +
  geom_point() +
  facet_wrap(~gene, nrow=1) +
  scale_color_gradient2(low=PAL$div_low, mid="grey93", high=PAL$div_high,
                        midpoint=1, name="mean\nexpr") +
  scale_size_continuous(range=c(0.5, 3.5), name="% cells",
                        breaks=c(10, 30, 60)) +
  labs(x=NULL, y=NULL) +
  theme(axis.text.x=element_text(size=6),
        axis.text.y=element_text(size=6),
        strip.text=element_text(size=6, face="italic"),
        panel.spacing.x=unit(1.5, "mm"),
        legend.position="right",
        legend.box="vertical")

# Panel c: CellChat CXCL8 top edges
cc <- fread("results/tables/cellchat_byrd_trim01_fgf2_cxcl8.tsv")
cc_top <- cc[grepl("^CXCL8_", interaction_name) & periodontitis > 0][
  order(-periodontitis)][1:10]
cc_top[, edge := sprintf("%s → %s",
                          SHORTEN_CT(source), SHORTEN_CT(target))]
cc_long <- melt(cc_top[, .(edge, normal, periodontitis)],
                id.vars="edge", variable.name="disease", value.name="prob")
cc_long[, edge := factor(edge, levels=rev(unique(cc_top$edge)))]
cc_long[, disease := factor(disease, levels=c("normal","periodontitis"))]
p_c <- ggplot(cc_long, aes(x=prob, y=edge, fill=disease)) +
  geom_col(position="dodge", width=0.7) +
  scale_fill_manual(values=DISEASE_PAL[c("normal","periodontitis")], name=NULL) +
  scale_x_continuous(labels=scientific_format(digits=1)) +
  labs(x="CellChat comm. prob. (CXCL8→ACKR1)", y=NULL) +
  theme(axis.text.y=element_text(size=6),
        legend.position="top")

# Panel d: bulk GEO meta forest (Tier-1/2 + controls)
meta <- fread("results/tables/stageE_bulk_de_meta.tsv")
key <- c("CXCL8","C3","MMP9","IL6","TNF","AIF1","MMP2",
         "FGF2","AKT3","AGER","TNFSF11","TNFRSF11B","PCSK9","LPA")
bm <- meta[gene %in% key]
bm[, gene := factor(gene, levels=rev(key))]
bm[, lo := log2FC_meta - 1.96*SE_meta]
bm[, hi := log2FC_meta + 1.96*SE_meta]
bm[, class := fcase(
  gene %in% c("FGF2","AKT3","AGER","CXCL8"), "Tier-1/2",
  gene %in% c("PCSK9","LPA"), "Negative",
  default="Positive")]
p_d <- ggplot(bm, aes(x=log2FC_meta, y=gene, color=class)) +
  geom_vline(xintercept=0, color="grey55", linewidth=0.3) +
  geom_errorbar(aes(xmin=lo, xmax=hi), orientation="y",
                width=0.22, linewidth=0.4) +
  geom_point(size=1.8, shape=18) +
  scale_color_manual(values=c("Tier-1/2"=PAL$tier2_CXCL8,
                              "Positive"=PAL$positive_ctrl,
                              "Negative"=PAL$negative_ctrl), name=NULL) +
  labs(x=expression(log[2]*"FC meta"), y=NULL) +
  theme(legend.position="top",
        axis.text.y=element_text(face="italic", size=6))

fig4 <- (p_a + p_b) / (p_c + p_d) +
  plot_layout(heights=c(1, 1.05), widths=c(1, 1.2)) +
  plot_annotation(tag_levels="a",
                  theme=theme(plot.tag=element_text(face="bold", size=10)))

save_fig_with_meta(
  fig4, out_base=file.path(OUT_DIR,"Fig4_CXCL8_DAMP"),
  width_cm=17, height_cm=13,
  meta=list(
    figure_id="Fig4",
    title="CXCL8 neutrophil-endothelial axis and DAMP/S100 signaling",
    gene="CXCL8",
    panels=list(
      a=list(desc="CXCL8 pQTL coloc PP.H1/H3/H4 across 4 FinnGen endpoints. parodon_oper PP.H4=0.410 (near-suggestive, low PP.H3=0.096)."),
      b=list(desc="Per-cell-type expression of CXCL8 + canonical RAGE-ligand S100A8/9/12 + HMGB1 across 10 perio-relevant cell types. Columns: N=normal, P=periodontitis."),
      c=list(desc="Top 10 CXCL8→ACKR1 CellChat edges by perio communication probability (trim=0.1). Neutrophil → venule endothelial is the classical trans-endothelial migration axis."),
      d=list(desc="Bulk GEO meta log2FC (GSE10334 + GSE16134, n=557) for Tier-1/2 candidates (green), classical inflammation/bone positive controls (blue), and negative controls (tan). All Tier-1/2 Bonferroni-UP; positive controls textbook-recalled; LPA null as expected.")),
    key_values=list(
      pqtl_coloc_parodon_oper=0.410, pqtl_coloc_parodon_oper_H3=0.096,
      bulk_meta_log2FC=1.316, bulk_meta_P=9.56e-30,
      cellchat_top_edge="neutrophil→venule endothelial CXCL8_ACKR1",
      mr_ccc_concordance=0.926)))
cat("Fig4 saved.\n")
