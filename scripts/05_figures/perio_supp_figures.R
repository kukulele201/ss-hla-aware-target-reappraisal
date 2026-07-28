#!/usr/bin/env Rscript
# perio_supp_figures.R — Supplementary figures (6 panels, one per SFig)
# SFig 1: 4-endpoint MR concordance for Tier-1/2 + classical drug targets
# SFig 2: Bulk GEO per-dataset + meta with classical positive controls (large panel)
# SFig 3: scRNA 21-target cell-type × disease heatmap
# SFig 4: LIANA+ ensemble vs CellChat method consensus
# SFig 5: Pseudobulk DE volcano
# SFig 6: Bulk-vs-scRNA composition artefact (S100A8/9, HMGB1, C3)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(scales)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))
source("scripts/utils/save_fig_with_meta.R")
source("scripts/05_figures/_nc_palette.R")
theme_set(theme_nc_tight())
OUT_DIR <- "results/figures_manuscript"
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

# ============================================================================
# SFig 1 — 4-endpoint MR concordance heatmap (Tier-1/2 + classical controls)
# ============================================================================
EPS <- c("primary","sensitivity","hard_endpoint","parodon_oper")
mr_all <- rbindlist(lapply(EPS, function(e) {
  d <- fread(sprintf("results/tables/mr_pqtl_ukbppp_%s.tsv", e))
  d <- d[method %in% c("IVW","Wald")][, .SD[1], by=gene]
  d[, endpoint := e]
  d
}))
GENES <- c("FGF2","AKT3","CXCL8","AGER",
           "TNFSF11","TNFRSF11B","TNF","IL12B","IL4R","IL1R1","IL6R",
           "PCSK9","LPA",
           "SUSD1","DNMBP","DSG3","FGF21")     # demoted Tier-2 for context
sub <- mr_all[gene %in% GENES]
sub[, endpoint := factor(endpoint, levels=EPS)]
sub[, gene := factor(gene, levels=rev(GENES))]
sub[, signed_l10p := -log10(pmax(pval, 1e-15)) * sign(b)]
sub[, sig_label := fcase(
  pval < 0.05/2091, "†",       # Bonferroni
  pval < 0.05, "*", default="")]

sf1 <- ggplot(sub, aes(x=endpoint, y=gene, fill=signed_l10p)) +
  geom_tile(color="white", linewidth=0.3) +
  geom_text(aes(label=sprintf("%.2e%s", pval, sig_label)), size=1.5) +
  scale_fill_gradient2(low=PAL$div_low, mid=PAL$div_mid, high=PAL$div_high,
                       midpoint=0, name=bquote(signed~-log[10]*"(P)"),
                       limits=c(-3, 3), oob=squish) +
  labs(x=NULL, y=NULL) +
  theme(axis.text.x = element_text(angle=20, hjust=1, size=6),
        axis.text.y = element_text(face="italic", size=6),
        legend.position="right",
        legend.key.size=unit(0.3,"cm"))
save_fig_with_meta(sf1, file.path(OUT_DIR,"SFig1_4endpoint_MR"),
                   width_cm=14, height_cm=13,
                   meta=list(figure_id="SFig1",
                     title="4-endpoint pQTL MR concordance heatmap",
                     desc="Stage A MR for Tier-1/2 (top 4), classical positive controls (TNFSF11/TNFRSF11B/TNF/IL12B/IL4R/IL1R1/IL6R), negative controls (PCSK9/LPA), and previously-demoted Tier-3 candidates (SUSD1/DNMBP/DSG3/FGF21) across 4 FinnGen endpoints. Cell color = signed −log10(P) (direction × significance). Cell annotation = P-value; * p<0.05, † Bonferroni (0.05/2091)."))
cat("SFig1 saved.\n")

# ============================================================================
# SFig 2 — Bulk GEO per-dataset meta forest (Tier-1/2 + classical)
# ============================================================================
meta <- fread("results/tables/stageE_bulk_de_meta.tsv")
de1  <- fread("results/tables/stageE_bulk_de_gse10334.tsv")
de2  <- fread("results/tables/stageE_bulk_de_gse16134.tsv")
key  <- c("FGF2","AKT3","CXCL8","AGER",
          "C3","AIF1","MMP9","MMP2","IL6","IL4R","TNF","TNFSF11","TNFRSF11B",
          "HMGB1","S100A8","S100A9","PCSK9","LPA")
forest2 <- rbindlist(list(
  de1[gene %in% key, .(gene, dataset="GSE10334", logFC, se=abs(logFC/t), P=P.Value)],
  de2[gene %in% key, .(gene, dataset="GSE16134", logFC, se=abs(logFC/t), P=P.Value)],
  meta[gene %in% key, .(gene, dataset="Meta (IVW)",
                          logFC=log2FC_meta, se=SE_meta, P=P_meta)]),
  fill=TRUE)
forest2[, gene := factor(gene, levels=rev(key))]
forest2[, dataset := factor(dataset, levels=c("GSE10334","GSE16134","Meta (IVW)"))]
forest2[, lo := logFC - 1.96*se]
forest2[, hi := logFC + 1.96*se]
forest2[, tier := fcase(
  gene %in% c("FGF2","AKT3","CXCL8","AGER"), "Tier-1/2",
  gene %in% c("PCSK9","LPA"), "Negative",
  default="Positive")]

sf2 <- ggplot(forest2, aes(x=logFC, y=gene, color=tier)) +
  geom_vline(xintercept=0, color="grey50", linewidth=0.3) +
  geom_errorbar(aes(xmin=lo, xmax=hi), orientation="y",
                position=position_dodge(width=0.55),
                width=0.2, linewidth=0.35) +
  geom_point(aes(shape=dataset),
             position=position_dodge(width=0.55),
             size=1.6) +
  scale_color_manual(values=c("Tier-1/2"=PAL$tier1_FGF2,
                              "Positive"=PAL$positive_ctrl,
                              "Negative"=PAL$negative_ctrl), name=NULL) +
  scale_shape_manual(values=c("GSE10334"=16,"GSE16134"=15,"Meta (IVW)"=18), name=NULL) +
  labs(x=expression(log[2]*"FC (perio vs healthy)"), y=NULL) +
  theme(legend.position="top",
        legend.box="horizontal",
        legend.text=element_text(size=5.5),
        axis.text.y=element_text(face="italic", size=6))
save_fig_with_meta(sf2, file.path(OUT_DIR,"SFig2_bulkGEO_forest"),
                   width_cm=14, height_cm=15,
                   meta=list(figure_id="SFig2",
                     title="Bulk gingival-biopsy differential expression forest",
                     desc="Per-dataset (GSE10334 n=247, GSE16134 n=310) and IVW meta log2FC (perio vs healthy) for Tier-1/2 candidates, classical positive controls (inflammation/bone), and negative controls. Error bars: 95% CI. Genes ordered: Tier-1/2 (top 4) then classical controls then negatives. All Tier-1/2 Bonferroni-UP in perio; C3/MMP9/IL6/TNF recapitulate textbook perio biology; PCSK9/LPA null as expected."))
cat("SFig2 saved.\n")

# ============================================================================
# SFig 3 — scRNA 21-target × cell-type heatmap (perio mean expr)
# ============================================================================
expr <- fread("results/tables/stageF_byrd2024_celltype_expression.tsv")
expr_r <- fread("results/tables/stageF_byrd2024_ager_akt3_celltype_expression.tsv")
all_e <- rbind(expr, expr_r)
all_e <- all_e[!duplicated(paste(gene, cell_type, disease))]
TGT <- c("FGF2","AKT3","CXCL8","AGER",
         "TNFSF11","TNFRSF11B","TNF","IL6","IL12B","IL4R",
         "C3","AIF1","MMP9","MMP2","APOE",
         "HMGB1","S100A8","S100A9","TLR4","IGF1R")
sub <- all_e[gene %in% TGT & disease == "periodontitis"]
sub[, gene := factor(gene, levels=TGT)]
# Pick cell types with at least one gene > 0.1
ct_keep <- sub[, .(max_e = max(mean_expr)), by=cell_type][max_e > 0.01]$cell_type
sub <- sub[cell_type %in% ct_keep]
sub[, cell_type := factor(cell_type, levels=ct_keep)]

sf3 <- ggplot(sub, aes(x=gene, y=cell_type,
                       size=pct_expr*100, color=mean_expr)) +
  geom_point() +
  scale_color_gradient2(low=PAL$div_low, mid="grey93", high=PAL$div_high,
                        midpoint=1, name="mean expr") +
  scale_size_continuous(range=c(0.3, 3.2), name="% cells",
                        breaks=c(5, 20, 50)) +
  scale_x_discrete(expand = expansion(add = 0.6)) +
  labs(x=NULL, y=NULL) +
  theme(axis.text.x = element_text(angle=30, hjust=1, vjust=1,
                                   face="italic", size=6),
        axis.text.y = element_text(size=6),
        legend.position="right",
        legend.box="vertical",
        legend.key.size=unit(0.25,"cm"),
        plot.margin = margin(2, 3, 6, 3, "mm"))
save_fig_with_meta(sf3, file.path(OUT_DIR,"SFig3_scRNA_full_dotplot"),
                   width_cm=15, height_cm=16,
                   meta=list(figure_id="SFig3",
                     title="Full 21-gene × cell-type expression in periodontitis (Byrd 2024)",
                     desc="Byrd 2024 periodontitis-sample expression dotplot for all Tier-1/2 candidates, classical drug targets, and RAGE-axis ligands/receptors across all cell types with at least one gene detected. Dot size = % cells expressing, color = mean log-normalized expression."))
cat("SFig3 saved.\n")

# ============================================================================
# SFig 4 — LIANA+ ensemble top Tier-1 edges (rank stability)
# ============================================================================
liana_p <- fread("results/tables/liana_byrd_periodontitis_ensemble.tsv")
liana_p[, key := paste(source, ligand_complex, receptor_complex)]
liana_p <- liana_p[!duplicated(key)]
# Top edges for FGF2, CXCL8, HMGB1, S100A8, S100A9, S100A12
FOCUS <- c("FGF2","CXCL8","HMGB1","S100A8","S100A9","S100A12","IGF1")
top <- liana_p[ligand_complex %in% FOCUS]
# For each ligand, take top 5 by magnitude_rank
top[, rnk := rank(magnitude_rank, ties.method="first"), by=ligand_complex]
top_sub <- top[rnk <= 5]
top_sub[, edge := sprintf("%s → %s (%s)",
                          substr(source, 1, 14),
                          substr(target, 1, 14), receptor_complex)]
top_sub[, ligand_complex := factor(ligand_complex, levels=FOCUS)]
top_sub[, edge := factor(edge, levels=rev(unique(edge)))]

sf4 <- ggplot(top_sub,
              aes(x=-log10(magnitude_rank), y=edge,
                  fill=ligand_complex)) +
  geom_col(width=0.7) +
  facet_wrap(~ligand_complex, scales="free_y", ncol=2) +
  scale_fill_brewer(palette="Set2", guide="none") +
  labs(x=expression(-log[10]*"(LIANA+ magnitude rank)"), y=NULL) +
  theme(axis.text.y = element_text(size=4.5),
        strip.text = element_text(face="bold", size=7),
        panel.spacing = unit(3, "mm"))
save_fig_with_meta(sf4, file.path(OUT_DIR,"SFig4_LIANA_ensemble"),
                   width_cm=18, height_cm=16,
                   meta=list(figure_id="SFig4",
                     title="LIANA+ multi-method ensemble top L-R edges in periodontitis",
                     desc="For FGF2 / CXCL8 / IGF1 / HMGB1 / S100A8/9/12 ligands, top 5 sender→receiver edges in periodontitis by LIANA+ magnitude rank (robust rank aggregation across CellPhoneDB + NATMI + SingleCellSignalR + Connectome + LogFC). Bar = −log10 of rank (higher = better). S100/HMGB1 panels show CD68/ITGB2/CD69 receptors absent from CellChatDB's RAGE set."))
cat("SFig4 saved.\n")

# ============================================================================
# SFig 5 — Pseudobulk DE volcano (composition-controlled)
# ============================================================================
pb <- fread("results/tables/stageF_byrd2024_pseudobulk_DE.tsv")
pb[, neglog10 := -log10(pmax(pvalue, 1e-15))]
pb[, sig := pvalue < 0.05 & abs(log2FC_perio_vs_norm) > 1]
pb[, label := ifelse(gene %in% c("FGF2","AKT3","CXCL8","AGER","SUSD1","VCAN",
                                  "APOE","C3","AIF1","MMP9") & sig,
                      paste0(gene,"/",substr(cell_type,1,8)), NA)]

sf5 <- ggplot(pb, aes(x=log2FC_perio_vs_norm, y=neglog10)) +
  geom_point(aes(color=sig), size=0.6, alpha=0.5) +
  scale_color_manual(values=c(`TRUE`=PAL$tier1_FGF2, `FALSE`="grey70"),
                     guide="none") +
  geom_hline(yintercept=-log10(0.05), linetype="dashed",
             color="grey50", linewidth=0.3) +
  geom_text(data=pb[!is.na(label)], aes(label=label), size=1.8,
            hjust=0, vjust=-0.6, check_overlap=TRUE) +
  labs(x=expression(log[2]*"FC (perio vs normal, pseudobulk)"),
       y=expression(-log[10]*"(P)")) +
  xlim(-15, 15)
save_fig_with_meta(sf5, file.path(OUT_DIR,"SFig5_pseudobulk_volcano"),
                   width_cm=12, height_cm=10,
                   meta=list(figure_id="SFig5",
                     title="Pseudobulk differential expression volcano (composition-controlled)",
                     desc="Donor-level pseudobulk DE for 21 target genes × ~15 cell types (Welch t-test on size-factor normalized log2(CPM+1), n=15 perio vs 15 healthy donors per cell type). Significant points (p<0.05 & |log2FC|>1) highlighted. Labeled points are Tier-1/2 + canonical perio genes. SUSD1/VCAN show protective concordant DE in lymphatic endothelial (visible here as left-of-zero labels) — rescued the raw-scRNA discordance seen in Stage K Column 6."))
cat("SFig5 saved.\n")

# ============================================================================
# SFig 6 — Bulk vs scRNA composition artefact for S100A8/9 + HMGB1
# ============================================================================
bulk_meta <- fread("results/tables/stageE_bulk_de_meta.tsv")
sc_expr   <- fread("results/tables/stageF_byrd2024_ager_akt3_celltype_expression.tsv")
GENES6 <- c("S100A8","S100A9","HMGB1","C3","FGF2","CXCL8","AKT3","AGER")
bulk_vals <- bulk_meta[gene %in% GENES6, .(gene, log2FC=log2FC_meta, layer="Bulk tissue meta")]
sc_agg <- sc_expr[gene %in% GENES6 & disease %in% c("normal","periodontitis")]
sc_agg <- sc_agg[, .(
  mean_expr = mean(mean_expr),
  pct = mean(pct_expr)), by=.(gene, disease)]
sc_wide <- dcast(sc_agg, gene ~ disease, value.var="mean_expr")
sc_wide[, log2FC := log2(periodontitis+0.01) - log2(normal+0.01)]
sc_vals <- sc_wide[, .(gene, log2FC, layer="scRNA (avg per-cell)")]
combo <- rbindlist(list(bulk_vals, sc_vals), fill=TRUE)
combo[, gene := factor(gene, levels=GENES6)]
combo[, layer := factor(layer, levels=c("Bulk tissue meta","scRNA (avg per-cell)"))]

sf6 <- ggplot(combo, aes(x=log2FC, y=gene, fill=layer)) +
  geom_vline(xintercept=0, color="grey50", linewidth=0.3) +
  geom_col(position=position_dodge(width=0.7), width=0.6) +
  scale_fill_manual(values=c("Bulk tissue meta"=PAL$bulk,
                             "scRNA (avg per-cell)"=PAL$scRNA),
                    name=NULL) +
  labs(x=expression(log[2]*"FC (perio vs healthy)"), y=NULL) +
  theme(legend.position="top",
        axis.text.y=element_text(face="italic", size=7))
save_fig_with_meta(sf6, file.path(OUT_DIR,"SFig6_bulk_vs_scRNA"),
                   width_cm=12, height_cm=9,
                   meta=list(figure_id="SFig6",
                     title="Bulk tissue vs per-cell scRNA DE for S100/HMGB1 — composition artefact",
                     desc="Comparison of bulk meta log2FC (GSE10334+GSE16134 n=557) vs scRNA-averaged log2FC (approximate, perio vs healthy mean expression) for 8 genes. S100A8/9/HMGB1 show opposite directions: DOWN in bulk, UP in scRNA. Interpretation: bulk gingival biopsy tissue composition shifts away from neutrophil-rich microenvironments, pulling down neutrophil-specific marker bulk signal, while per-cell scRNA capture of the same gene in the same cells shows upregulation. Tier-1/2 (FGF2/AKT3/CXCL8/AGER) are concordant in both layers."))
cat("SFig6 saved.\n")

cat("\nAll supp figures saved to", OUT_DIR, "\n")
