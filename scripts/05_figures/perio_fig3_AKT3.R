#!/usr/bin/env Rscript
# perio_fig3_AKT3.R — AKT3 + IGF axis. Revision: NC palette, tight layout.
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

# Panel a: dual-layer coloc
coloc_pq <- fread("results/tables/pqtl_coloc_akt3.tsv")
coloc_eq <- fread("results/tables/eqtlgen_coloc_akt3_ager.tsv")[gene == "AKT3"]
dt <- rbind(
  coloc_pq[, .(endpoint=role, PP.H4=PP_H4, PP.H3=PP_H3, layer="pQTL")],
  coloc_eq[, .(endpoint=role, PP.H4=PP_H4, PP.H3=PP_H3, layer="eQTL")])
dt[, endpoint := factor(endpoint, levels=c("primary","sensitivity","hard_endpoint","parodon_oper"),
                         labels=c("primary","sens","hard","par_op"))]
dt <- dt[!is.na(endpoint)]
long <- melt(dt, id.vars=c("endpoint","layer"), measure.vars=c("PP.H4","PP.H3"))
p_a <- ggplot(long, aes(x=endpoint, y=value, fill=variable)) +
  geom_col(position=position_dodge(width=0.8), width=0.72) +
  facet_wrap(~layer, ncol=1, strip.position="right") +
  geom_hline(yintercept=0.5, linetype="dashed", color="grey55", linewidth=0.3) +
  geom_hline(yintercept=0.8, linetype="dashed", color=PAL$tier2_AKT3, linewidth=0.3) +
  scale_fill_manual(values=c(PP.H4=PAL$tier2_AKT3, PP.H3=PAL$PP_H3), name=NULL) +
  scale_y_continuous(limits=c(0,1), expand=c(0,0)) +
  labs(x=NULL, y="Posterior prob.") +
  theme(legend.position="top")

# Panel b: AKT3 + IGF1R co-expression
expr <- fread("results/tables/stageF_byrd2024_ager_akt3_celltype_expression.tsv")
pick_ct <- c("endothelial cell of artery","endothelial cell of venule",
             "capillary endothelial cell","endothelial cell of lymphatic vessel",
             "pericyte","fibroblast","vascular associated smooth muscle cell",
             "keratinocyte","melanocyte",
             "neutrophil","macrophage","conventional dendritic cell")
sub <- expr[gene %in% c("AKT3","IGF1R") & cell_type %in% pick_ct &
            disease %in% c("normal","periodontitis")]
sub[, cell_type := factor(SHORTEN_CT(as.character(cell_type)),
                           levels=rev(SHORTEN_CT(pick_ct)))]
sub[, panel_var := paste0(gene, "\n", disease)]
sub[, panel_var := factor(panel_var,
  levels=c("AKT3\nnormal","AKT3\nperiodontitis",
           "IGF1R\nnormal","IGF1R\nperiodontitis"))]
p_b <- ggplot(sub, aes(x=panel_var, y=cell_type, size=pct_expr*100, color=mean_expr)) +
  geom_point() +
  scale_color_gradient2(low=PAL$div_low, mid="grey93", high=PAL$div_high,
                        midpoint=0.15, name="mean\nexpr") +
  scale_size_continuous(range=c(0.5, 4), name="% cells",
                        breaks=c(5, 15, 30)) +
  labs(x=NULL, y=NULL) +
  theme(axis.text.x=element_text(angle=30, hjust=1, size=5.5, lineheight=0.85),
        axis.text.y=element_text(size=6),
        legend.position="right",
        legend.box="vertical")

# Panel c: IGF CellChat
igf <- fread("results/tables/cellchat_byrd_igf_wide.tsv")
igf_top <- igf[order(-periodontitis)][1:10]
igf_top[, edge := sprintf("%s → %s  (%s)",
                           SHORTEN_CT(source), SHORTEN_CT(target),
                           sub("IGF1_","", interaction_name))]
long_igf <- melt(igf_top[, .(edge, normal, periodontitis)],
                 id.vars="edge", variable.name="disease", value.name="prob")
long_igf[, edge := factor(edge, levels=rev(unique(igf_top$edge)))]
long_igf[, disease := factor(disease, levels=c("normal","periodontitis"))]
p_c <- ggplot(long_igf, aes(x=prob, y=edge, fill=disease)) +
  geom_col(position="dodge", width=0.7) +
  scale_fill_manual(values=DISEASE_PAL[c("normal","periodontitis")], name=NULL) +
  scale_x_continuous(labels=scientific_format(digits=1)) +
  labs(x="Communication prob.", y=NULL) +
  theme(axis.text.y=element_text(size=5.5),
        legend.position="top")

# Panel d: AKT3 cross-source forest
sh <- fread("results/tables/shungin2019_tier12_meta.tsv")[Gene == "AKT3"]
de1 <- fread("results/tables/stageE_bulk_de_gse10334.tsv")[gene == "AKT3"]
de2 <- fread("results/tables/stageE_bulk_de_gse16134.tsv")[gene == "AKT3"]
meta <- fread("results/tables/stageE_bulk_de_meta.tsv")[gene == "AKT3"]
finngen <- data.table(dataset="FinnGen Stage A (par_op)", b=-0.420, se=0.140, P=2.7e-3,
                      layer="Genetic MR β")
shungin <- data.table(dataset="Shungin UKB loose-teeth", b=sh$b_ivw, se=sh$se_ivw,
                      P=sh$p_ivw, layer="Genetic MR β")
bulk <- data.table(
  dataset = c("GSE10334 bulk (n=247)","GSE16134 bulk (n=310)","Bulk meta"),
  b  = c(de1$logFC, de2$logFC, meta$log2FC_meta),
  se = c(abs(de1$logFC/de1$t), abs(de2$logFC/de2$t), meta$SE_meta),
  P  = c(de1$P.Value, de2$P.Value, meta$P_meta),
  layer = "Bulk tissue log2FC")
fd <- rbindlist(list(finngen, shungin, bulk))
fd[, lo := b - 1.96*se]; fd[, hi := b + 1.96*se]
fd[, dataset := factor(dataset, levels=rev(fd$dataset))]
p_d <- ggplot(fd, aes(x=b, y=dataset, color=layer)) +
  geom_vline(xintercept=0, color="grey55", linewidth=0.3) +
  geom_errorbar(aes(xmin=lo, xmax=hi), orientation="y",
                width=0.18, linewidth=0.4) +
  geom_point(size=2, shape=18) +
  geom_text(aes(label=sprintf("%+.2f (P=%.1e)", b, P), x=max(fd$hi)+0.05),
            hjust=0, size=2, color="black") +
  scale_color_manual(values=c(`Genetic MR β`=PAL$tier2_AKT3,
                              `Bulk tissue log2FC`=PAL$bulk), name=NULL) +
  xlim(min(fd$lo)-0.05, max(fd$hi)+0.7) +
  labs(x="Effect size (direction only)", y=NULL) +
  theme(legend.position="top")

fig3 <- (p_a + p_b) / (p_c + p_d) +
  plot_layout(heights=c(1, 1)) +
  plot_annotation(tag_levels="a",
                  theme=theme(plot.tag=element_text(face="bold", size=10)))

save_fig_with_meta(
  fig3, out_base=file.path(OUT_DIR,"Fig3_AKT3_IGF_axis"),
  width_cm=17, height_cm=13,
  meta=list(
    figure_id="Fig3",
    title="AKT3 as Tier-2 druggable candidate with IGF1R upstream CCC support",
    gene="AKT3",
    panels=list(
      a=list(desc="Dual-layer coloc (eQTL + pQTL) PP.H4/PP.H3 for AKT3 across 4 FinnGen endpoints. Both layers peak at parodon_oper (eQTL 0.608; pQTL 0.464). Dashed lines: 0.5 suggestive (grey), 0.8 strict (navy = AKT3 color)."),
      b=list(desc="AKT3 (intracellular kinase) and its upstream IGF1R co-expression in Byrd 2024 atlas, 12 vascular + stromal + immune cell types, stratified by disease. Abbreviations: endo.=endothelial cell of, vSMC=vascular-associated smooth muscle, cDC=conventional dendritic."),
      c=list(desc="Top 10 IGF1/IGF2→IGF1R or →ITGAV_ITGB3 CellChat edges by perio communication probability; fibroblast→fibroblast IGF1_IGF1R autocrine loop is the strongest perio-specific signal."),
      d=list(desc="Cross-source direction forest for AKT3: FinnGen Stage A (MR β=−0.420), Shungin 2019 UKB loose-teeth Wald (same direction), per-dataset bulk GEO + meta log2FC (+0.42). Colors split by layer (genetic MR navy, bulk transcriptomic teal-green).")),
    key_values=list(
      eqtl_coloc_parodon_oper=0.608, pqtl_coloc_parodon_oper=0.464,
      stage_a_OR=0.657, stage_a_P=2.7e-3,
      bulk_meta_log2FC=0.420, bulk_meta_P=2.45e-34,
      top_ccc="fibroblast→fibroblast IGF1_IGF1R (perio-only)",
      approved_drug="capivasertib (HR+ breast cancer, 2023)")))
cat("Fig3 saved.\n")
