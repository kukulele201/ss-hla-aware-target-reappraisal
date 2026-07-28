#!/usr/bin/env Rscript
# 11_agp_munz2018_replication.R   (Stage A.5 entry, perio NEW vs HNSCC)
#
# AgP plaque-stripping replication MR — claudeperiov5.md Stage A.5.
# Inputs (NOT YET PRESENT — see W0 todo): Munz 2018 *Hum Mol Genet* aggressive
# periodontitis (AgP) GWAS summary stats. 1,306 cases / 7,817 controls (DE/NL/ES).
# Known AgP loci: GLT6D1, SIGLEC5, DEFA1A3 — these must recall as in-sample
# positive controls for the pipeline.
#
# Once Munz 2018 sumstats are obtained:
#   * Place at data/gwas/munz2018_agp/munz_agp_sumstats.tsv.gz
#   * Update config.yaml gwas.munz2018_agp.path
#   * Re-run this script
#
# Decision rules (per claudeperiov5.md Stage A.5):
#   AgP same-direction & |β_AgP| ≥ |β_main| → "host-driven, plaque-independent" (strongest Tier-1)
#   AgP same-direction & |β_AgP| < |β_main|  → partial plaque-mediated, retain
#   AgP opposite or n.s. with power > 60%    → suspect plaque confounder, demote
#   AgP n.s. with power < 60%                → underpowered, no decision

suppressPackageStartupMessages({
  library(data.table); library(yaml)
})

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

cfg_agp <- cfg$data$gwas$munz2018_agp
agp_path <- cfg_agp$path
if (is.null(agp_path) || !nzchar(agp_path) || !file.exists(agp_path)) {
  cat("Munz 2018 AgP sumstats NOT YET AVAILABLE.\n")
  cat("Acquisition options (do these in order):\n")
  cat("  1) GWAS Catalog: search PMID 29333231 (Munz 2018) — most likely uploaded\n")
  cat("     URL: https://www.ebi.ac.uk/gwas/publications/29333231\n")
  cat("  2) Email Schaefer / Munz team — they have unreleased extended cohort\n")
  cat("     (claudeperiov5.md flags possible 2023-2025 expanded version, ~3k cases)\n")
  cat("  3) GLIDE consortium data access (formal application)\n")
  cat("\nOnce obtained, place at: data/gwas/munz2018_agp/\n")
  cat("Update config.yaml: data.gwas.munz2018_agp.path: <path>\n")
  cat("Then re-run this script — it will:\n")
  cat("  - harmonize to internal MR schema\n")
  cat("  - check pipeline credibility via in-sample positive control recall\n")
  cat("    (GLT6D1 / SIGLEC5 / DEFA1A3 must show signal in AgP)\n")
  cat("  - run Wald-ratio MR for current Tier-1/2 candidates (FGF2 first)\n")
  cat("    using the same UKB-PPP cis-pQTL IVs as Stage A\n")
  cat("  - apply the 4-rule decision logic above to classify host-driven vs plaque-mediated\n")
  quit(status = 0)
}

# --- (Future code path; not yet runnable) ---
cat("Munz 2018 AgP sumstats found at:", agp_path, "\n")
cat("Loading and harmonizing...\n")
agp <- fread(agp_path)
cat(sprintf("  rows: %d   cols: %s\n", nrow(agp), paste(names(agp), collapse=", ")))

cat("\nNote: Schema-specific code (column mapping, allele harmonization, MR loop)\n")
cat("will be filled in once we know the actual file format Munz et al. supply.\n")
cat("Common formats: PLINK assoc, MAGMA-style, GCTA-COJO. Identify and adapt then.\n")
