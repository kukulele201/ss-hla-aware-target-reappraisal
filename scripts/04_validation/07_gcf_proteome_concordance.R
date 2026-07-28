#!/usr/bin/env Rscript
# 07_gcf_proteome_concordance.R   (Stage A'-2 entry, perio NEW vs HNSCC)
#
# Plasma-pQTL → GCF (gingival crevicular fluid) proteome concordance per
# claudeperiov5.md Stage A'-2.
#
# Question: for each Tier-1/2 candidate (currently FGF2; growing), does the
# pQTL-MR-implied direction (OR > 1 = risk-increasing protein) match observed
# GCF protein concentration in periodontitis vs healthy controls?
#
# 4 candidate datasets (see data/gcf_proteomics/gcf_dataset_manifest.tsv):
#   1) Bostanci 2018 EuPA            — healthy vs chronic perio (n=15)
#   2) Kuboniwa 2016 Sci Rep         — pre/post non-surgical therapy
#   3) Kebschull 2014 J Dent Res     — gingival tissue + GCF, n=240 (LARGEST)
#   4) Silva-Boghossian 2013 J Periodontol — GCF inflammation cohort
#
# Pilot strategy: start with Bostanci 2018 (most accessible, smallest, fastest
# to build pipeline against). Once framework works, iterate to Kebschull (n=240
# = real statistical power).
#
# Output schema (planned):
#   gene  dataset  group_low  group_high  fold_change  p  n_low  n_high
#   pQTL_MR_OR  perio_dir_predicted  GCF_observed_dir  concordance

suppressPackageStartupMessages({
  library(data.table); library(yaml)
})

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

manifest_path <- "data/gcf_proteomics/gcf_dataset_manifest.tsv"
if (!file.exists(manifest_path)) {
  stop("GCF manifest missing — run scripts/01_data_prep/10_gcf_proteomics_metadata.R first.")
}
manifest <- fread(manifest_path)
cat("=== GCF datasets registered ===\n")
print(manifest[, .(dataset_id, n_samples_approx, access_status)])

# --- Tier-1/2 candidates to look up in GCF ---
TARGETS <- c("FGF2",         # Tier-1: pQTL coloc 0.729 in tooth-loss
             "DNMBP", "TANK", "FGR", "TIMD4",   # Tier-2 from Stage A
             "SUSD1",        # demoted but still pQTL signal — useful negative control
             "C3", "CXCL8",  # Stage A primary p<0.01 in primary/hard
             "IL12B", "IL4R")
cat(sprintf("\nLooking for %d candidate proteins in GCF datasets:\n",
            length(TARGETS)))
cat("  ", paste(TARGETS, collapse=", "), "\n\n")

# --- Per-dataset access ---
gcf_dir <- "data/gcf_proteomics"
status <- list()
for (i in seq_len(nrow(manifest))) {
  ds <- manifest[i]
  cat(sprintf("--- %s ---\n  citation: %s\n  comparison: %s\n",
              ds$dataset_id, ds$citation, ds$comparison))
  d_dir <- file.path(gcf_dir, ds$dataset_id)
  if (!dir.exists(d_dir)) {
    cat(sprintf("  STATUS: not yet downloaded.\n  Source: %s\n  Action: %s\n",
                ds$pride_or_url, ds$notes))
    status[[ds$dataset_id]] <- "pending_download"
  } else {
    files <- list.files(d_dir, recursive = TRUE)
    cat(sprintf("  STATUS: dir present, %d files\n", length(files)))
    if (length(files) > 0) {
      cat(sprintf("    first 5: %s\n", paste(head(files, 5), collapse=", ")))
      status[[ds$dataset_id]] <- "in_progress"
    } else {
      status[[ds$dataset_id]] <- "empty_dir"
    }
  }
  cat("\n")
}

cat("=== Summary ===\n")
print(data.table(dataset = names(status), status = unlist(status)))

cat("\nNext steps:\n")
cat("  1) Download at least one dataset's protein-quantification table:\n")
cat("     - Bostanci 2018 EuPA: try PRIDE PXD007510 → MaxQuant txt or supplement Table S?\n")
cat("     - Kebschull 2014 JDR: contact author or check PRIDE for combined gingival+GCF\n")
cat("  2) Place protein-by-sample matrix as data/gcf_proteomics/<id>/protein_intensities.tsv\n")
cat("     with sample metadata as data/gcf_proteomics/<id>/sample_metadata.tsv\n")
cat("  3) Re-run this script — it will (once data present):\n")
cat("     - lookup TARGETS by gene symbol / UniProt\n")
cat("     - compute log2 fold change perio vs healthy with Wilcoxon p\n")
cat("     - merge with Stage A pQTL MR direction (OR)\n")
cat("     - flag concordance (MR risk + GCF up = perfect causal chain)\n")
