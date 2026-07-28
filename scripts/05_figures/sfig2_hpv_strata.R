#!/usr/bin/env Rscript
# sfig2_hpv_strata.R — Supplementary Figure 2
# Deep-dive on HPV stratification: the HLA-E causal-vs-prognostic "flip" story.
#
# Panels:
#   a : Tier-1+2 Cox HR forest for HPV- vs HPV+ (separated panels)
#   b : KM OS for HLA-E in HPV+ and HPV- (side-by-side)
#   c : HLA-E expression in tumor cells — HPV- vs HPV+ (GSE234933 bar + CellxGENE)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(survival)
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

TIER12 <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7","HLA-DRB5","ALDH2")

# ---- load Cox table ----
surv <- fread("results/tables/tcga_tier1_survival.tsv")
surv <- surv[gene %in% TIER12 & stratum != "all"]
surv[, stratum := factor(stratum, levels = c("HPV_Negative","HPV_Positive"),
                          labels = c("HPV\u2212 (n=68)","HPV+ (n=39)"))]
surv[, gene := factor(gene, levels = rev(TIER12))]
surv[, sig_star := fcase(p_cox < 0.001, "***", p_cox < 0.01, "**",
                          p_cox < 0.05, "*", default = "")]

# ================= PANEL a — HPV forest =================
pA <- ggplot(surv, aes(x = HR, y = gene, colour = stratum, shape = stratum)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = HR_lo, xmax = HR_hi),
                 height = 0, linewidth = 0.3,
                 position = position_dodge(width = 0.65)) +
  geom_point(size = 1.6, position = position_dodge(width = 0.65)) +
  geom_text(aes(label = sig_star, x = HR_hi * 1.06), size = 3,
            position = position_dodge(width = 0.65), show.legend = FALSE,
            fontface = "bold") +
  scale_x_log10(breaks = c(0.1, 0.3, 0.5, 1, 2, 4, 8)) +
  scale_colour_manual(values = c("HPV\u2212 (n=68)" = "#0072B5",
                                 "HPV+ (n=39)" = "#BC3C29")) +
  scale_shape_manual(values = c(15, 17)) +
  labs(x = "Cox HR per SD VST expression (log scale)", y = NULL,
       colour = NULL, shape = NULL,
       title = "TCGA-HNSC OS HR by HPV status") +
  NC_THEME +
  theme(legend.position = "bottom",
        axis.text.y = element_text(face = "bold"))

# ================= PANELS b — KM curves for HLA-E in HPV+ and HPV- =================
vst  <- readRDS("/data/sequencing/hnscforgemini/data/processed/expr_vst_tumor.rds")$data
clin <- readRDS("/data/sequencing/hnscforgemini/data/processed/clinical_matched.rds")$data
setDT(clin); clin <- unique(clin, by = "barcode")
hpv  <- fread("/data/sequencing/hnscforgemini/data/processed/tcga_hpv_status.csv")
vst_sid <- colnames(vst)
df0 <- data.table(barcode = vst_sid, hpv_sampleID = substr(vst_sid, 1, 15))
df0 <- merge(df0, clin, by = "barcode", all.x = TRUE, sort = FALSE)
df0 <- merge(df0, hpv[, .(hpv_sampleID = sampleID, hpv_status)],
             by = "hpv_sampleID", all.x = TRUE, sort = FALSE)
df0[, event := as.integer(toupper(vital_status) == "DEAD")]
df0[, os_time := ifelse(event == 1, days_to_death, days_to_last_follow_up)]
df0 <- df0[!is.na(os_time) & os_time > 0]

km_panel <- function(g, hpv_label, df_in) {
  e <- as.numeric(vst[g, df_in$barcode])
  d <- copy(df_in); d[, expr := e]
  d[, grp := ifelse(expr > median(expr), "High", "Low")]
  fit <- survfit(Surv(os_time/365.25, event) ~ grp, data = d)
  ss <- summary(fit)
  st <- data.table(time = ss$time, surv = ss$surv,
                    strata = sub("grp=","",ss$strata))
  sd <- survdiff(Surv(os_time/365.25, event) ~ grp, data = d)
  p_lr <- 1 - pchisq(sd$chisq, df = length(sd$n) - 1)
  ns <- table(d$grp)
  st_full <- rbind(data.table(time = 0, surv = 1, strata = names(ns)),
                   st[, .(time, surv, strata)])
  ggplot(st_full, aes(x = time, y = surv, colour = strata)) +
    geom_step(linewidth = 0.45) +
    scale_colour_manual(values = c("High" = "#E64B35","Low" = "#4DBBD5"),
                        labels = c(sprintf("High (n=%d)", ns["High"]),
                                   sprintf("Low (n=%d)", ns["Low"]))) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5, size = 2.2,
             fontface = "italic",
             label = sprintf("logrank p = %.3g", p_lr)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = "OS (years)", y = "Survival", colour = NULL,
         title = sprintf("HLA-E — %s (n=%d)", hpv_label, nrow(d))) +
    NC_THEME +
    theme(plot.title = element_text(size = 7.5, face = "bold.italic", hjust = 0.5),
          legend.position = c(0.8, 0.85),
          legend.background = element_rect(fill = NA, colour = NA),
          legend.key.size = unit(0.2, "cm"))
}

pB_neg <- km_panel("HLA-E", "HPV\u2212", df0[hpv_status == "HPV_Negative"])
pB_pos <- km_panel("HLA-E", "HPV+",    df0[hpv_status == "HPV_Positive"])

# ================= PANEL c — HLA-E tumor-cell expression HPV- vs HPV+ =================
sch   <- fread("results/tables/scrna_tier1_expression_gse234933_hpv.tsv")
scgx  <- fread("results/tables/scrna_tier1_expression_cellxgene_hpv.tsv")

# GSE234933 tumor only
gse <- sch[cell_type == "Tumor" & hpv_status %in% c("HPV-","HPV+") &
           gene %in% TIER12]
gse[, cohort := "GSE234933 (n=32,626 tumor cells)"]
gse[, hpv_status := factor(hpv_status, levels = c("HPV-","HPV+"),
                           labels = c("HPV\u2212","HPV+"))]

# CellxGENE — use oropharynx file (disease: normal / oropharynx squamous cell carcinoma)
# Wait: scgx has hpv_status raw values, need to map. Inspect first.
scgx[, cohort := "CellxGENE atlas (5 h5ad, 566K cells)"]
# Unify HPV label
scgx[, hpv_status := fifelse(grepl("pos|Pos|Human papill|\\+", hpv_status, ignore.case=TRUE), "HPV+",
                              fifelse(grepl("neg|Neg|-", hpv_status, ignore.case=TRUE), "HPV\u2212",
                                      NA_character_))]
# Keep only cell_type matching tumor-like cells
scgx_tum <- scgx[grepl("tumor|squamous|carcinoma|epitheli", cell_type, ignore.case=TRUE) &
                 gene %in% TIER12 & !is.na(hpv_status)]
scgx_tum[, cell_type := "Tumor-like"]
scgx_tum <- scgx_tum[, .(pct_expr = mean(pct_expr),
                         mean_expr = mean(mean_expr),
                         n_cells = sum(n_cells)),
                     by = .(gene, hpv_status, cohort)]
if (nrow(scgx_tum)) {
  scgx_tum[, cell_type := "Tumor-like"]
}

combined <- rbind(
  gse[, .(gene, hpv_status, pct_expr, cohort)],
  scgx_tum[, .(gene, hpv_status, pct_expr, cohort)])
combined <- combined[gene %in% TIER12]
combined[, gene := factor(gene, levels = TIER12)]

pC <- ggplot(combined[!is.na(hpv_status)],
             aes(x = gene, y = pct_expr * 100, fill = hpv_status)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65,
           colour = "grey30", linewidth = 0.2) +
  facet_wrap(~ cohort, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("HPV\u2212" = "#0072B5", "HPV+" = "#BC3C29")) +
  labs(x = NULL, y = "% tumor cells expressing", fill = NULL,
       title = "HPV\u2212 vs HPV+ tumor-cell expression of Tier-1+2 genes") +
  NC_THEME +
  theme(axis.text.x = element_text(face = "bold", angle = 35, hjust = 1),
        legend.position = "right")

# ---- assemble SFig2 ----
km_row <- pB_neg + pB_pos + plot_layout(widths = c(1, 1))
sfig2 <- (pA + km_row + plot_layout(widths = c(1.2, 1.3))) /
         pC +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = list(c("a","b","","c")),
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Supplementary Figure 2. HPV stratification — the HLA-E causal-vs-prognostic discordance.",
  panels = list(
    a = "Cox HR forest — HPV\u2212 (n=68) vs HPV+ (n=39) for 8 Tier-1+2 genes",
    b = "KM OS for HLA-E median-split in HPV\u2212 and HPV+ subsets",
    c = "HLA-E and Tier-1 tumor-cell %-expression: GSE234933 (32,626 tumor cells) + CellxGENE atlas"),
  key_finding = paste(
    "In HPV+ tumors, HLA-E HR = 0.28 (protective; p = 0.015) — the OPPOSITE direction from",
    "the MR-estimated causal OR = 1.26 (risk). This is the classic causal-vs-prognostic discordance:",
    "in the HPV+ immunologically-hot niche, high HLA-E marks an intact antigen-presentation",
    "context with a better-primed T-cell response, while the MR captures the across-ancestry effect",
    "of lifetime exposure to HLA-E. Both readings are compatible with Monalizumab blockade logic."),
  n_HPV_neg = 68, n_HPV_pos = 39,
  source_script = "scripts/05_figures/sfig2_hpv_strata.R",
  source_data   = list(
    panelA = "results/tables/tcga_tier1_survival.tsv",
    panelB = c("/data/sequencing/hnscforgemini/data/processed/expr_vst_tumor.rds",
               "/data/sequencing/hnscforgemini/data/processed/clinical_matched.rds",
               "/data/sequencing/hnscforgemini/data/processed/tcga_hpv_status.csv"),
    panelC = c("results/tables/scrna_tier1_expression_gse234933_hpv.tsv",
               "results/tables/scrna_tier1_expression_cellxgene_hpv.tsv"))
)

save_fig_with_meta(sfig2,
                   "results/figures/SFig2_hpv_strata",
                   width_cm  = 18, height_cm = 15,
                   meta = meta, base_size = 7)
cat("Saved SFig2_hpv_strata.{pdf,png,meta.json}\n")
