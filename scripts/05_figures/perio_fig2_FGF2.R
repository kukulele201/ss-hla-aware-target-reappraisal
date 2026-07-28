#!/usr/bin/env Rscript
# perio_fig2_FGF2.R  — FGF2 mechanism (Tier-1). Revision: NC palette + tight layout.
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
  x <- gsub("mucosal invariant T cell", "MAIT", x)
  x <- gsub("gamma-delta T cell", "γδ T", x)
  x <- gsub("T-helper 17 cell", "Th17", x)
  x <- gsub("Langerhans cell", "Langerhans", x)
  x <- gsub(" cell$", "", x)
  x
}

# Panel a: coloc bar
coloc_pq <- fread("results/tables/pqtl_coloc_fgf2.tsv")
coloc_eq <- fread("results/tables/coloc_abf_eqtlgen_full_perio.tsv")[gene=="FGF2"]
cb <- rbind(
  coloc_pq[, .(endpoint=role, PP.H4=PP_H4, PP.H3=PP_H3, layer="pQTL")],
  coloc_eq[, .(endpoint=role, PP.H4=PP_H4, PP.H3=PP_H3, layer="eQTL")])
cb[, endpoint := factor(endpoint, levels=c("primary","sensitivity","hard_endpoint","parodon_oper"),
                         labels=c("primary","sens","hard","par_op"))]
cb <- cb[!is.na(endpoint)]
cb_long <- melt(cb, id.vars=c("endpoint","layer"), measure.vars=c("PP.H4","PP.H3"))
p_a <- ggplot(cb_long, aes(x=endpoint, y=value, fill=variable)) +
  geom_col(position=position_dodge(width=0.8), width=0.72) +
  facet_wrap(~layer, ncol=1, strip.position="right") +
  geom_hline(yintercept=0.5, linetype="dashed", color="grey55", linewidth=0.3) +
  geom_hline(yintercept=0.8, linetype="dashed", color=PAL$tier1_FGF2, linewidth=0.3) +
  scale_fill_manual(values=c(PP.H4=PAL$PP_H4, PP.H3=PAL$PP_H3), name=NULL) +
  scale_y_continuous(limits=c(0,1), expand=c(0,0)) +
  labs(x=NULL, y="Posterior prob.") +
  theme(legend.position="top",
        legend.margin=margin(0,0,0,0))

# Panel b: dotplot — FGF2 top 10 cell types
expr <- fread("results/tables/stageF_byrd2024_celltype_expression.tsv")
fgf2 <- expr[gene=="FGF2" & disease %in% c("normal","periodontitis")]
top_ct <- fgf2[, .(mx = max(mean_expr)), by=cell_type][order(-mx)][1:10]$cell_type
sub <- fgf2[cell_type %in% top_ct]
sub[, cell_type := factor(SHORTEN_CT(as.character(cell_type)),
                           levels=rev(SHORTEN_CT(top_ct)))]
sub[, disease := factor(disease, levels=c("normal","periodontitis"))]
p_b <- ggplot(sub, aes(x=disease, y=cell_type, size=pct_expr*100, color=mean_expr)) +
  geom_point() +
  scale_color_gradient2(low=PAL$div_low, mid="grey93", high=PAL$div_high,
                        midpoint=0.2, name="mean\nexpr") +
  scale_size_continuous(range=c(0.5, 4.5), name="% cells",
                        breaks=c(5, 15, 30)) +
  labs(x=NULL, y=NULL) +
  theme(axis.text.x=element_text(angle=30, hjust=1),
        axis.text.y=element_text(size=6),
        legend.position="right",
        legend.box="vertical")

# Panel c: CellChat FGF2 top edges
cc <- fread("results/tables/cellchat_byrd_trim01_fgf2_cxcl8.tsv")
fgf2_top <- cc[grepl("^FGF2_", interaction_name) & periodontitis > 0][
  order(-periodontitis)][1:10]
fgf2_top[, edge := sprintf("%s → %s  (%s)",
                            SHORTEN_CT(source), SHORTEN_CT(target),
                            sub("FGF2_","",interaction_name))]
long_c <- melt(fgf2_top[, .(edge, normal, periodontitis)],
               id.vars="edge", variable.name="disease", value.name="prob")
long_c[, edge := factor(edge, levels=rev(unique(fgf2_top$edge)))]
long_c[, disease := factor(disease, levels=c("normal","periodontitis"))]
p_c <- ggplot(long_c, aes(x=prob, y=edge, fill=disease)) +
  geom_col(position="dodge", width=0.7) +
  scale_fill_manual(values=DISEASE_PAL[c("normal","periodontitis")], name=NULL) +
  scale_x_continuous(labels=scientific_format(digits=1)) +
  labs(x="Communication prob.", y=NULL) +
  theme(axis.text.y=element_text(size=6),
        legend.position="top")

# Panel d: bulk GEO forest
de1 <- fread("results/tables/stageE_bulk_de_gse10334.tsv")[gene=="FGF2"]
de2 <- fread("results/tables/stageE_bulk_de_gse16134.tsv")[gene=="FGF2"]
meta <- fread("results/tables/stageE_bulk_de_meta.tsv")[gene=="FGF2"]
fd <- rbindlist(list(
  de1[, .(dataset="GSE10334 (n=247)", logFC, se=abs(logFC/t), P=P.Value)],
  de2[, .(dataset="GSE16134 (n=310)", logFC, se=abs(logFC/t), P=P.Value)],
  meta[, .(dataset="Meta (IVW, k=2)", logFC=log2FC_meta, se=SE_meta, P=P_meta)]))
fd[, lo := logFC - 1.96*se]; fd[, hi := logFC + 1.96*se]
fd[, dataset := factor(dataset, levels=rev(fd$dataset))]
fd[, is_meta := grepl("Meta", dataset)]
xmax <- max(fd$hi) + 0.4
p_d <- ggplot(fd, aes(x=logFC, y=dataset)) +
  geom_vline(xintercept=0, color="grey55", linewidth=0.3) +
  geom_errorbar(aes(xmin=lo, xmax=hi), orientation="y",
                width=0.18, linewidth=0.4, color=PAL$bulk) +
  geom_point(aes(fill=is_meta), size=2.4, shape=23, color="black",
             stroke=0.3) +
  geom_text(aes(label=sprintf("%+.2f  P=%.1e", logFC, P), x=hi + 0.04),
            hjust=0, size=2) +
  scale_fill_manual(values=c(`TRUE`=PAL$tier1_FGF2, `FALSE`="white"),
                    guide="none") +
  xlim(min(fd$lo)-0.05, xmax) +
  labs(x=expression(log[2]*"FC (perio vs healthy)"), y=NULL)

fig2 <- (p_a + p_b) / (p_c + p_d) +
  plot_layout(heights=c(1, 1)) +
  plot_annotation(tag_levels="a",
                  theme=theme(plot.tag=element_text(face="bold", size=10)))

save_fig_with_meta(
  fig2, out_base=file.path(OUT_DIR,"Fig2_FGF2_mechanism"),
  width_cm=17, height_cm=12,
  meta=list(
    figure_id="Fig2",
    title="FGF2 multi-layer mechanistic evidence",
    gene="FGF2",
    panels=list(
      a=list(desc="PP.H4 (red) and PP.H3 (tan) of pQTL (UKB-PPP) and eQTL (eQTLGen) coloc across 4 FinnGen endpoints. Dashed lines: 0.5 suggestive (grey), 0.8 strict (red)."),
      b=list(desc="Per-cell-type FGF2 expression in top-10 most-expressing Byrd 2024 cell types, stratified by disease state. Dot size=% cells expressing, color=mean log-normalized expression. Abbreviations: endo.=endothelial cell of, cDC=conventional dendritic, vSMC=vascular-associated smooth muscle."),
      c=list(desc="Top 10 FGF2→FGFR1/2/3 CellChat edges by perio communication probability (trim=0.1); normal vs periodontitis side-by-side."),
      d=list(desc="Bulk tissue log2FC for FGF2 in GSE10334 (n=247), GSE16134 (n=310), and IVW meta. Error bars=95% CI. Filled red diamond=meta estimate.")),
    key_values=list(
      pqtl_coloc_hard=0.729, eqtl_coloc_hard=0.694,
      bulk_meta_log2FC=0.282, bulk_meta_P=1.98e-20,
      cellchat_perio_over_normal=6.78)))
cat("Fig2 saved.\n")
