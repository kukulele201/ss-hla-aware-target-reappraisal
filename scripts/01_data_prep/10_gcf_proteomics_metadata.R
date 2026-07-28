#!/usr/bin/env Rscript
# 10_gcf_proteomics_metadata.R
# Build a registry of the 4 GCF (gingival crevicular fluid) proteomics datasets
# named in claudeperiov5.md Stage A'-2.
#
# This script does NOT download the raw data (each source has different access:
# PRIDE FTP, journal supplementary tables, or direct from corresponding author).
# It writes a TSV manifest with all needed fields so the actual ingestion script
# (07_gcf_proteome_concordance.R, future) can iterate over it.
#
# Output: data/gcf_proteomics/gcf_dataset_manifest.tsv

suppressPackageStartupMessages({
  library(data.table)
})

ROOT <- Sys.getenv("ROOT", "/mnt/data3t/periodontistMR")
out_dir <- file.path(ROOT, "data", "gcf_proteomics")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

manifest <- data.table(
  dataset_id = c(
    "bostanci2018_eupa",
    "kuboniwa2016_scirep",
    "kebschull2014_jdr",
    "silvaboghossian2013_jp"
  ),
  citation = c(
    "Bostanci N et al. EuPA Open Proteom 2018",
    "Kuboniwa M et al. Sci Rep 2016",
    "Kebschull M et al. J Dent Res 2014",
    "Silva-Boghossian CM et al. J Periodontol 2013"
  ),
  comparison = c(
    "healthy vs chronic periodontitis (GCF)",
    "GCF pre vs post non-surgical periodontal therapy",
    "gingival tissue + GCF, perio vs healthy",
    "GCF inflammation marker cohort, perio vs healthy"
  ),
  n_samples_approx = c(15, NA_integer_, 240, NA_integer_),
  technology = c("LC-MS/MS shotgun", "LC-MS/MS", "LC-MS/MS + microarray", "LC-MS/MS"),
  pride_or_url = c(
    # PRIDE / supplementary table candidate URLs to chase
    "https://www.ebi.ac.uk/pride/archive/projects/PXD007510",
    "https://www.nature.com/articles/srep23797",
    "https://pubmed.ncbi.nlm.nih.gov/24574141/",
    "https://pubmed.ncbi.nlm.nih.gov/23286403/"
  ),
  access_status = "pending_manual_check",
  expected_id_type = c("UniProt", "UniProt", "Probe + UniProt", "Protein name"),
  notes = c(
    "Open access; PXD007510 likely; Bostanci is corresponding author at KI",
    "Need supplementary table; Kuboniwa et al. Osaka U; pre/post pairs",
    "Combined transcriptome + proteome, n=240 (largest); contact Kebschull at NYU",
    "Smaller cohort, focus on cytokines/MMPs"
  )
)

out <- file.path(out_dir, "gcf_dataset_manifest.tsv")
fwrite(manifest, out, sep = "\t")

cat("Wrote GCF dataset manifest:\n")
cat(sprintf("  %s\n  rows=%d cols=%d\n",
            out, nrow(manifest), ncol(manifest)))
cat("\nFirst rows:\n")
print(manifest, nrows = 4)
cat("\nNext step: per-dataset access (PRIDE FTP, supp table extraction, or author email).\n")
cat("All four are public; the bottleneck is data format heterogeneity, not access.\n")
