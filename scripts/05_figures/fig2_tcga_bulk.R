#!/usr/bin/env Rscript
# fig2_tcga_bulk.R — Figure 2: TCGA-HNSC bulk concordance with MR hits
#
# Panel A : Tumor-vs-normal DE log2FC barplot for Tier-1+2+control
# Panel B : Cox HR forest (overall + HPV+ / HPV-), Tier-1+2
# Panel C : KM curves (4-panel): AGER, HLA-E, ALDH2, HLA-DRB5 (median split)
#
# Output: results/figures/Fig2_tcga_bulk.{pdf,png,meta.json}  (18 cm wide NC 2-col)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(survival); library(ggsci)
})
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))
source("scripts/utils/save_fig_with_meta.R")

NC_THEME <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text  = element_text(size = 6), axis.title = element_text(size = 7),
        legend.text = element_text(size = 6), legend.title = element_text(size = 6),
        legend.key.size = unit(0.25, "cm"), legend.margin = margin(0,0,0,0),
        plot.title = element_text(size = 8, face = "bold"),
        plot.tag = element_text(size = 9, face = "bold"),
        strip.background = element_blank(), strip.text = element_text(size = 7),
        plot.margin = margin(1,2,1,2,"mm"))

TIER1 <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")
TIER2 <- c("HLA-DRB5","ALDH2")
CONTROL <- c("HLA-DRA","TXNRD1","EGFR")

# ---- load ----
de   <- fread("results/tables/tcga_tier1_de.tsv")
surv <- fread("results/tables/tcga_tier1_survival.tsv")

# ================= PANEL A — DE barplot =================
de[, tier := fifelse(gene_symbol %in% TIER1, "Tier-1",
               fifelse(gene_symbol %in% TIER2, "Tier-2", "Control"))]
de[, sig  := fcase(padj < 1e-6, "***", padj < 1e-3, "**",
                    padj < 0.05, "*",  default = "ns")]
de[, gene_symbol := factor(gene_symbol,
                            levels = de[order(log2FoldChange)]$gene_symbol)]
pA <- ggplot(de, aes(x = gene_symbol, y = log2FoldChange, fill = tier)) +
  geom_col(width = 0.7, colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = sig,
                y = log2FoldChange + sign(log2FoldChange) * 0.08),
            size = 2.5, fontface = "bold") +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("Tier-1" = "#E64B35",
                               "Tier-2" = "#4DBBD5",
                               "Control" = "grey70")) +
  coord_flip() +
  labs(x = NULL, y = expression(log[2]~"FC (Tumor / Normal)"),
       fill = NULL, title = "TCGA-HNSC differential expression (n = 520 T, 44 N)") +
  NC_THEME +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        axis.text.y = element_text(face = "bold"))

# ================= PANEL B — Cox HR forest (overall + HPV strata) =================
plot_genes <- c(TIER1, TIER2)
fp <- surv[gene %in% plot_genes]
fp[, stratum := factor(stratum, levels = c("all","HPV_Negative","HPV_Positive"),
                        labels  = c("Overall","HPV\u2212","HPV+"))]
fp[, gene := factor(gene, levels = rev(plot_genes))]
fp[, sig_star := fcase(p_cox < 0.001, "***", p_cox < 0.01, "**",
                        p_cox < 0.05, "*", default = "")]

pB <- ggplot(fp, aes(x = HR, y = gene, colour = stratum, shape = stratum)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = HR_lo, xmax = HR_hi),
                 height = 0, linewidth = 0.3,
                 position = position_dodge(width = 0.65)) +
  geom_point(size = 1.5, position = position_dodge(width = 0.65)) +
  geom_text(aes(label = sig_star, x = HR_hi * 1.08), size = 2.5,
            position = position_dodge(width = 0.65), show.legend = FALSE) +
  scale_x_log10(breaks = c(0.1, 0.3, 0.5, 1, 2, 4, 8)) +
  scale_colour_manual(values = c("Overall" = "black",
                                 "HPV\u2212" = "#0072B5",
                                 "HPV+" = "#BC3C29")) +
  scale_shape_manual(values = c(16, 15, 17)) +
  labs(x = "Cox HR per SD VST expression (log scale)", y = NULL,
       colour = NULL, shape = NULL,
       title = "TCGA overall survival — Cox hazard ratios (n = 458 pts, 207 events)") +
  NC_THEME +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        axis.text.y = element_text(face = "bold"))

# ================= PANEL C — KM curves for top 4 =================
# Build KM manually using survival::survfit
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

km_gene <- function(g) {
  if (!(g %in% rownames(vst))) return(NULL)
  e <- as.numeric(vst[g, df0$barcode])
  d <- copy(df0); d[, expr := e]
  d[, grp := ifelse(expr > median(expr), "High", "Low")]
  fit <- survfit(Surv(os_time/365.25, event) ~ grp, data = d)
  # Extract survival table
  ss <- summary(fit)
  st <- data.table(time = ss$time, surv = ss$surv, strata = sub("grp=","",ss$strata))
  # log-rank p
  sd <- survdiff(Surv(os_time/365.25, event) ~ grp, data = d)
  p_lr <- 1 - pchisq(sd$chisq, df = length(sd$n) - 1)
  # Compute n per group for subtitle
  ns <- table(d$grp)
  attr(st, "p_lr") <- p_lr
  attr(st, "ns")   <- ns
  attr(st, "gene") <- g
  st
}

top_km <- c("AGER", "HLA-E", "ALDH2", "HLA-DRB5")
km_plots <- lapply(top_km, function(g) {
  st <- km_gene(g)
  if (is.null(st)) return(NULL)
  p_lr <- attr(st, "p_lr"); ns <- attr(st, "ns")
  # Prepend time=0, surv=1 for each group
  st_full <- rbind(
    data.table(time = 0, surv = 1, strata = names(ns)),
    st[, .(time, surv, strata)])
  ggplot(st_full, aes(x = time, y = surv, colour = strata)) +
    geom_step(linewidth = 0.4) +
    scale_colour_manual(values = c("High" = "#E64B35", "Low" = "#4DBBD5")) +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("logrank p = %.2g", p_lr),
             hjust = 1.05, vjust = 1.5, size = 2, fontface = "italic") +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = "OS (years)", y = "Survival", colour = NULL, title = g) +
    NC_THEME +
    theme(plot.title = element_text(size = 7.5, face = "bold.italic", hjust = 0.5),
          legend.position = c(0.82, 0.82),
          legend.background = element_rect(fill = NA, colour = NA),
          legend.key.size = unit(0.2, "cm"))
})
km_row <- wrap_plots(km_plots, nrow = 1) +
  plot_annotation()

# ---- assemble Fig 2: (A + B) on top, KM row below ----
fig2 <- (pA + pB) / km_row +
  plot_layout(heights = c(1.1, 0.7)) +
  plot_annotation(tag_levels = list(c("a","b","c","","","")),
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Figure 2. Bulk-tumor concordance of MR targets in TCGA-HNSC.",
  panels = list(
    A = "log2FC tumor vs normal (DESeq2, Wald) for 11 candidates; stars = padj < 1e-6/1e-3/0.05",
    B = "Cox HR (continuous VST) forest — Overall + HPV\u2212 + HPV+",
    C = "Kaplan-Meier OS by median-split expression for AGER, HLA-E, ALDH2, HLA-DRB5"),
  n_tumor   = 520, n_normal = 44,
  n_patients_surv = 458, n_events = 207,
  HPV_strata_n    = list("HPV-" = 68, "HPV+" = 39),
  source_script   = "scripts/05_figures/fig2_tcga_bulk.R",
  source_data     = list(
    panelA = "results/tables/tcga_tier1_de.tsv",
    panelB = "results/tables/tcga_tier1_survival.tsv",
    panelC = c("/data/sequencing/hnscforgemini/data/processed/expr_vst_tumor.rds",
               "/data/sequencing/hnscforgemini/data/processed/clinical_matched.rds",
               "/data/sequencing/hnscforgemini/data/processed/tcga_hpv_status.csv"))
)

save_fig_with_meta(fig2,
                   "results/figures/Fig2_tcga_bulk",
                   width_cm  = 18, height_cm = 14,
                   meta = meta, base_size = 7)
cat("Saved Fig2_tcga_bulk.{pdf,png,meta.json}\n")
