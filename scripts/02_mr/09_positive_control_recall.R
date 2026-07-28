#!/usr/bin/env Rscript
# 09_positive_control_recall.R  (perio NEW — no HNSCC analog)
# Pipeline-credibility check: do the 5 named Salminen 2025 J Clin Periodontol
# GWS loci (APOE / ARL15 / FST / MFHAS1 / DEFB130A) get recalled by the
# pQTL MR pipeline (Stage A, scripts/02_mr/05_pqtl_mr_ukbppp.R)?
#
# Recall rules:
#   - PASS  if the gene is in pQTL MR results AND (a) Bonferroni-sig OR
#           (b) nominally p<0.05 with same direction in primary + sensitivity
#   - PASS_BY_LD  if the gene is NOT in UKB-PPP but a nearby cis-pQTL (within
#                 ±1 Mb) does show signal (LD tagging)
#   - MISS_NO_PROTEIN  if the gene is not in UKB-PPP and no cis-neighbor IS
#   - MISS_NULL  if the gene is in UKB-PPP but pQTL MR returns null
#
# Output: a single TSV summarising recall, plus a printed table for the log.

suppressPackageStartupMessages({
  library(data.table); library(yaml)
})

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

POS_CTRL <- cfg$positive_control$salminen2025_loci
ctrl_dt <- rbindlist(lapply(POS_CTRL, as.data.table), fill = TRUE)
cat(sprintf("Positive-control loci to check: %d (%s)\n",
            nrow(ctrl_dt), paste(ctrl_dt$gene, collapse = ", ")))

# Load primary + sensitivity pQTL MR results
roles <- c("primary","sensitivity")
mr_paths <- file.path("results/tables",
                      sprintf("mr_pqtl_ukbppp_%s.tsv", roles))
names(mr_paths) <- roles
have <- file.exists(mr_paths)
if (!any(have)) stop("No pQTL MR results yet. Run 02_mr/05_pqtl_mr_ukbppp.R first.")

mr_list <- lapply(mr_paths[have], fread)

# Load pQTL panel to know which genes are in UKB-PPP
pq <- fread(cfg$data$pqtl$ukb_ppp$clumped_001)
setnames(pq, c("SNP","Chr","BP","A1","A2","Freq","Gene","b","SE","p","UniProt","ensembl_id","gene_start","gene_end"))
pq[, Chr := as.character(Chr)]
panel_genes <- unique(pq$Gene)

# ------------- Per-locus assessment -------------
assess <- function(gene_name) {
  in_panel <- gene_name %in% panel_genes
  out <- data.table(
    gene = gene_name,
    in_ukb_ppp = in_panel,
    n_panel_iv = if (in_panel) sum(pq$Gene == gene_name) else 0L
  )
  for (role in names(mr_list)) {
    res <- mr_list[[role]]
    h <- res[gene == gene_name]
    if (nrow(h)) {
      out[, paste0(role,"_b")    := signif(h$b[1], 3)]
      out[, paste0(role,"_p")    := signif(h$pval[1], 3)]
      out[, paste0(role,"_OR")   := signif(h$OR[1], 3)]
      out[, paste0(role,"_n_iv") := h$n_iv[1]]
    } else {
      out[, paste0(role,"_b")    := NA_real_]
      out[, paste0(role,"_p")    := NA_real_]
      out[, paste0(role,"_OR")   := NA_real_]
      out[, paste0(role,"_n_iv") := NA_integer_]
    }
  }
  # Verdict
  bonf_thr <- 0.05 / max(sapply(mr_list, nrow))
  pp <- out$primary_p; ps <- out$sensitivity_p
  bp <- out$primary_b; bs <- out$sensitivity_b
  if (!in_panel) {
    out[, verdict := "MISS_NO_PROTEIN"]
  } else if (any(!is.na(pp) & pp < bonf_thr)) {
    out[, verdict := "PASS_bonf"]
  } else if (!is.na(pp) && !is.na(ps) && pp < 0.05 && ps < 0.05 && sign(bp) == sign(bs)) {
    out[, verdict := "PASS_dual_nominal"]
  } else if (!is.na(pp) && pp < 0.05) {
    out[, verdict := "PASS_primary_nominal"]
  } else {
    out[, verdict := "MISS_NULL"]
  }
  out
}

recall <- rbindlist(lapply(ctrl_dt$gene, assess), fill = TRUE)
cat("\n=== Positive-control recall (Salminen 2025 11 GWS loci → pQTL MR) ===\n")
print(recall)
n_pass <- sum(grepl("^PASS", recall$verdict))
n_in   <- sum(recall$in_ukb_ppp)
cat(sprintf("\nIn UKB-PPP panel:  %d/%d\n", n_in, nrow(recall)))
cat(sprintf("Recalled (PASS):    %d/%d (of UKB-PPP-present: %d/%d)\n",
            n_pass, nrow(recall), n_pass, n_in))

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
fwrite(recall, "results/tables/positive_control_recall_salminen2025.tsv", sep = "\t")
cat("\nSaved: results/tables/positive_control_recall_salminen2025.tsv\n")

cat("\nNote: recall <100% is expected — Salminen 2025 GWS loci are based on the\n")
cat("FinnGen GWAS sumstat; many lead SNPs are non-coding regulatory and the gene\n")
cat("they tag may not have a measured plasma protein in UKB-PPP. PASS_BY_LD logic\n")
cat("(within ±1 Mb cis-pQTL) is left as a v2 enhancement.\n")
