#!/usr/bin/env Rscript
# 03_tcga_de_survival.R
# Stage B — TCGA-HNSC bulk DE (tumor vs normal) + Cox/KM survival for Tier-1+2 hits.
#
# Reused inputs (all are list objects with $data + $meta — unpack $data first):
#   /data/sequencing/hnscforgemini/data/processed/
#     clinical_matched.rds  $data = 522 × 85 df (barcode, patient, sample, ajcc_stage,
#                                                days_to_death/follow_up, vital_status,…)
#     expr_vst_tumor.rds    $data = 24260 symbols × 522 tumor aliquots (VST)
#     gene_mapping.rds      $data = ENSG(versioned) ↔ symbol
#     tcga_hpv_status.csv   sampleID (TCGA-XX-XXXX-01) + hpv_status (HPV_Positive/Negative/Unknown)
#   /data/sequencing/hnscforgemini/hnsc/scRNA/TCGA_HNSC_counts.txt   60k ENSG × 566 (tumor+normal)
#
# Outputs:
#   results/tables/tcga_tier1_de.tsv
#   results/tables/tcga_tier1_survival.tsv
#   results/figures/FigS_tcga_km_tier1.{pdf,png}  (KM panel, tumor VST median-split)

suppressPackageStartupMessages({
  library(data.table); library(DESeq2); library(survival); library(survminer); library(ggplot2)
})
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))

TIER1   <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")
TIER2   <- c("HLA-DRB5","ALDH2")
CONTROL <- c("HLA-DRA","TXNRD1","EGFR")
TARGETS <- unique(c(TIER1, TIER2, CONTROL))
cat("Targets:", paste(TARGETS, collapse=", "), "\n")

COUNTS_F <- "/data/sequencing/hnscforgemini/hnsc/scRNA/TCGA_HNSC_counts.txt"
CLIN_F   <- "/data/sequencing/hnscforgemini/data/processed/clinical_matched.rds"
VST_F    <- "/data/sequencing/hnscforgemini/data/processed/expr_vst_tumor.rds"
MAP_F    <- "/data/sequencing/hnscforgemini/data/processed/gene_mapping.rds"
HPV_F    <- "/data/sequencing/hnscforgemini/data/processed/tcga_hpv_status.csv"
stopifnot(file.exists(COUNTS_F), file.exists(CLIN_F), file.exists(VST_F),
          file.exists(MAP_F), file.exists(HPV_F))

clin <- readRDS(CLIN_F)$data; setDT(clin)
vst  <- readRDS(VST_F)$data              # 24260 × 522 matrix, symbol rownames
map  <- readRDS(MAP_F)$data; setDT(map)  # ensg_id (versioned) ↔ symbol
hpv  <- fread(HPV_F)
cat(sprintf("clinical: %d rows ; vst: %d genes × %d samples ; mapping: %d rows ; hpv: %d rows\n",
            nrow(clin), nrow(vst), ncol(vst), nrow(map), nrow(hpv)))

# === 1. DE: tumor vs normal for TARGETS ===
cat("\n[1/3] Loading TCGA raw counts (~90 MB) ...\n")
cnts <- fread(COUNTS_F); setDF(cnts)
rownames(cnts) <- cnts[[1]]; cnts[[1]] <- NULL
cnts_m <- as.matrix(cnts); storage.mode(cnts_m) <- "integer"
cat(sprintf("  counts: %d genes × %d samples\n", nrow(cnts_m), ncol(cnts_m)))
# Sample type from barcode positions 14–15 (01=tumor, 11=normal)
sample_type <- ifelse(substr(colnames(cnts_m), 14, 15) == "01", "Tumor",
                ifelse(substr(colnames(cnts_m), 14, 15) == "11", "Normal", "Other"))
cat("  sample_type:\n"); print(table(sample_type))
use <- sample_type %in% c("Tumor","Normal")
cnts_m <- cnts_m[, use]; sample_type <- sample_type[use]
coldata <- data.frame(sample = colnames(cnts_m),
                      group  = factor(sample_type, levels = c("Normal","Tumor")),
                      row.names = colnames(cnts_m))

# Map TARGETS → ENSG (versioned) via gene_mapping$data
sub <- map[symbol %in% TARGETS]
cat(sprintf("  TARGETS mapped to ENSG rows: %d / %d (via gene_mapping)\n",
            uniqueN(sub$symbol), length(TARGETS)))
# Match ENSG to count rownames (both versioned so direct)
idx <- match(sub$ensg_id, rownames(cnts_m))
good <- !is.na(idx)
if (!any(good)) stop("No target ENSG matched TCGA counts rownames")
sub <- sub[good]; idx <- idx[good]
cat(sprintf("  TARGETS matched in counts: %d ENSG ids\n", length(idx)))

cnts_sub <- cnts_m[idx, , drop = FALSE]
rownames(cnts_sub) <- sub$ensg_id
dds <- DESeqDataSetFromMatrix(countData = cnts_sub, colData = coldata, design = ~ group)
dds <- DESeq(dds, quiet = TRUE)
de  <- as.data.table(results(dds))
de[, ensembl := rownames(cnts_sub)]
de[, gene_symbol := sub$symbol]
setcolorder(de, c("gene_symbol","ensembl","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj"))
setorder(de, pvalue)
fwrite(de, "results/tables/tcga_tier1_de.tsv", sep = "\t")
cat("\nDE results:\n")
print(de[, .(gene_symbol,
             baseMean = signif(baseMean,3),
             log2FC   = signif(log2FoldChange,3),
             p        = signif(pvalue,2),
             padj     = signif(padj,2))])

# === 2. Survival: Cox (VST per gene) + HPV-stratified ===
cat("\n[2/3] Survival analysis (Cox + KM) — VST expression on tumor samples ...\n")
# Sample ID matching: vst colnames are like "TCGA-CQ-6221-01A-11R-2081-07";
# clin$barcode has same format; HPV$sampleID is the first 15 chars "TCGA-CQ-6221-01"
vst_sid <- colnames(vst)
patient  <- substr(vst_sid, 1, 12)
aliquot  <- substr(vst_sid, 1, 16)       # TCGA-XX-XXXX-01A
hpv15    <- substr(vst_sid, 1, 15)       # TCGA-XX-XXXX-01 (HPV key)

# Clinical keyed by barcode (aliquot-level) — join on vst_sid
setDT(clin)
clin <- unique(clin, by = "barcode")   # drop any duplicated aliquot rows
vst_df <- data.table(barcode = vst_sid, hpv_sampleID = hpv15)
clin_join <- merge(vst_df, clin, by = "barcode", all.x = TRUE, sort = FALSE)
# HPV keyed by sampleID (e.g. TCGA-CQ-6221-01) — join on hpv_sampleID
hpv_dt <- copy(as.data.table(hpv))
setnames(hpv_dt, "sampleID", "hpv_sampleID")
hpv_dt <- unique(hpv_dt, by = "hpv_sampleID")
clin_join <- merge(clin_join, hpv_dt[, .(hpv_sampleID, hpv_status)],
                   by = "hpv_sampleID", all.x = TRUE, sort = FALSE)
stopifnot(nrow(clin_join) == length(vst_sid))

# Survival columns: days_to_death + days_to_last_follow_up + vital_status
# vital_status: "Alive"/"Dead" in TCGA — convert to 0/1
if (!"vital_status" %in% names(clin_join)) stop("no vital_status in clinical")
clin_join[, event := as.integer(toupper(vital_status) == "DEAD")]
clin_join[, os_time := ifelse(event == 1, days_to_death, days_to_last_follow_up)]
clin_join <- clin_join[!is.na(os_time) & os_time > 0]
cat(sprintf("  usable samples for survival: %d (events: %d)\n",
            nrow(clin_join), sum(clin_join$event, na.rm = TRUE)))
cat("  HPV distribution:\n"); print(table(clin_join$hpv_status, useNA = "ifany"))

# Cox per gene — overall + HPV-stratified
surv_out <- list()
km_plots <- list()
plot_genes <- c(TIER1, TIER2)  # plot only Tier-1+2 (not pure controls)

for (g in TARGETS) {
  if (!(g %in% rownames(vst))) { cat("  [skip]", g, "not in VST matrix\n"); next }
  expr <- as.numeric(vst[g, clin_join$barcode])
  df <- copy(clin_join)
  df[, expr := expr]

  # Overall Cox (continuous)
  cx <- tryCatch(coxph(Surv(os_time, event) ~ expr, data = df), error = function(e) NULL)
  if (!is.null(cx)) {
    s <- summary(cx)
    surv_out[[length(surv_out)+1]] <- data.table(
      gene = g, stratum = "all",
      n = s$n, nevent = s$nevent,
      HR = s$conf.int[1,1], HR_lo = s$conf.int[1,3], HR_hi = s$conf.int[1,4],
      p_cox = s$coefficients[1,5])
  }
  # HPV-stratified
  for (h in c("HPV_Positive","HPV_Negative")) {
    dh <- df[hpv_status == h]
    if (nrow(dh) < 30 || sum(dh$event, na.rm = TRUE) < 5) next
    cxh <- tryCatch(coxph(Surv(os_time, event) ~ expr, data = dh), error = function(e) NULL)
    if (is.null(cxh)) next
    sh <- summary(cxh)
    surv_out[[length(surv_out)+1]] <- data.table(
      gene = g, stratum = h,
      n = sh$n, nevent = sh$nevent,
      HR = sh$conf.int[1,1], HR_lo = sh$conf.int[1,3], HR_hi = sh$conf.int[1,4],
      p_cox = sh$coefficients[1,5])
  }

  # KM median-split (for plotting top hits)
  if (g %in% plot_genes) {
    df[, expr_grp := ifelse(expr > median(expr, na.rm = TRUE), "High", "Low")]
    fit <- survfit(Surv(os_time, event) ~ expr_grp, data = df)
    p <- ggsurvplot(fit, data = df, pval = TRUE, conf.int = FALSE,
                    risk.table = FALSE, title = g,
                    palette = c("#E64B35","#4DBBD5"),
                    ggtheme = theme_classic(base_size = 8))$plot +
         theme(plot.title = element_text(size = 9, face = "bold"),
               legend.text = element_text(size = 6),
               legend.title = element_blank(),
               axis.title = element_text(size = 7),
               axis.text  = element_text(size = 6))
    km_plots[[g]] <- p
  }
}

surv_dt <- rbindlist(surv_out, fill = TRUE)
setorder(surv_dt, gene, stratum)
fwrite(surv_dt, "results/tables/tcga_tier1_survival.tsv", sep = "\t")
cat("\nSurvival results:\n"); print(surv_dt)

# === 3. KM panel figure ===
cat("\n[3/3] Writing KM panel figure ...\n")
if (length(km_plots)) {
  # Arrange as 4×2 grid for up to 8 Tier-1+2 genes; actual N determines layout
  n <- length(km_plots); cols <- ifelse(n <= 4, n, 4); rows <- ceiling(n / cols)
  g_all <- cowplot::plot_grid(plotlist = km_plots, ncol = cols)
  ggsave("results/figures/FigS_tcga_km_tier1.pdf", g_all,
         width = 18, height = rows * 5, units = "cm", device = cairo_pdf)
  ggsave("results/figures/FigS_tcga_km_tier1.png", g_all,
         width = 18, height = rows * 5, units = "cm", dpi = 300)
  meta <- list(title = "TCGA-HNSC OS by median-split Tier-1+2 expression",
               genes = names(km_plots),
               source_script = "scripts/04_validation/03_tcga_de_survival.R",
               source_data   = "results/tables/tcga_tier1_survival.tsv")
  jsonlite::write_json(meta, "results/figures/FigS_tcga_km_tier1.meta.json",
                       pretty = TRUE, auto_unbox = TRUE)
  cat("Saved FigS_tcga_km_tier1.{pdf,png,meta.json}\n")
}

cat("\n=== DONE ===\n")
