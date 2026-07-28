#!/usr/bin/env Rscript
# 08_bostanci_gcf_serum_concordance.R   (Stage A'-2 pilot, perio NEW)
#
# Pilot of plasma-to-local concordance using Bostanci/Bao 2025 PXD055509
# paired Saliva + GCF + Serum proteomics on n=3 stage III grade C periodontitis
# patients (no healthy controls — proof-of-concept only, not perio-vs-healthy).
#
# Question (1): For high-abundance Stage A candidates that ARE detected
# (C3, AIF1), what is the relative abundance ratio GCF/Serum per patient?
# Higher GCF/Serum = the protein is enriched in the perio-active local site
# beyond what blood circulation alone would put there.
#
# Question (2): for FGF2 + low-abundance candidates — confirm they are NOT
# detected at this MS depth, thereby motivating the Kebschull n=240 ask.
#
# Output: results/tables/stageAprime2_bostanci_gcf_serum.tsv

suppressPackageStartupMessages({
  library(data.table)
})

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)

PR <- "data/gcf_proteomics/bostanci2025_PXD055509/Protein_Report.xls"
DSN <- "data/gcf_proteomics/bostanci2025_PXD055509/Expriment_design.csv"
stopifnot(file.exists(PR), file.exists(DSN))

# Skip the 47-line metadata header
prot <- fread(PR, sep = "\t", skip = 47, header = TRUE,
              showProgress = FALSE, fill = TRUE)
cat(sprintf("Loaded Protein_Report: %d rows × %d cols\n", nrow(prot), ncol(prot)))

design <- fread(DSN)
cat("\n=== Sample design ===\n")
print(design)

# Parse gene symbol from Cluster column "Cluster of XXX OS=... GN=GENE PE=..."
prot[, gene := sub(".*GN=([A-Za-z0-9_-]+).*", "\\1", Cluster)]
prot[gene == Cluster, gene := NA_character_]
# Extract UniProt accession from Cluster
prot[, uniprot := sub(".*\\(sp\\|([A-Z0-9-]+)\\|.*", "\\1", Cluster)]
prot[uniprot == Cluster, uniprot := sub(".*\\(tr\\|([A-Z0-9-]+)\\|.*", "\\1", Cluster)]
prot[uniprot == Cluster, uniprot := NA_character_]

# Standardize sample category (lowercase variants present)
prot[, sample_cat := tolower(`Biological sample category`)]

cat(sprintf("\nUnique genes parsed: %d\n", uniqueN(prot$gene[!is.na(prot$gene)])))
cat("Sample categories:\n"); print(prot[, .N, by = sample_cat])

# Spectral count is the abundance proxy
prot[, spc := as.numeric(`Total spectrum count`)]

# ---------------- Look up our candidates ----------------
# Tier-1 (FGF2) + Tier-2/3 with strong Stage A signal
TARGETS <- c("FGF2", "C3", "AIF1", "DNMBP", "SUSD1", "TANK", "FGR",
             "TIMD4", "IL12B", "IL4R", "CXCL8", "VCAN", "APOE")

cat("\n=== Detection summary for Stage A targets ===\n")
det <- prot[gene %in% TARGETS,
            .(n_rows = .N,
              n_GCF   = sum(sample_cat == "gcf"),
              n_serum = sum(sample_cat == "serum"),
              n_saliva = sum(sample_cat == "saliva"),
              max_spc = max(spc, na.rm = TRUE)),
            by = .(gene, uniprot)]
miss <- setdiff(TARGETS, det$gene)
if (length(miss)) {
  det <- rbind(det,
               data.table(gene = miss, uniprot = NA_character_,
                          n_rows = 0L, n_GCF = 0L, n_serum = 0L,
                          n_saliva = 0L, max_spc = 0))
}
det[, status := fifelse(n_rows == 0, "NOT DETECTED",
                       fifelse(n_serum >= 1 & n_GCF >= 1, "BOTH",
                              fifelse(n_GCF >= 1, "GCF-only", "no-GCF")))]
print(det[order(-n_rows)])

# ---------------- Per-patient GCF/Serum ratio for detected proteins ----------------
detected <- det[n_rows > 0, gene]
if (length(detected) == 0) {
  cat("\nNo target proteins detected — Bostanci 2025 too shallow for our candidates.\n")
  quit(status = 0)
}
cat(sprintf("\n=== Per-patient GCF / Serum spectral count for %d detected target(s) ===\n",
            length(detected)))

# Build per-patient × per-fluid spectral counts.
# `Biological sample name` field encodes patient ID (1/2/3) at end of file name.
# Robust extraction: use design table to map sample-name → patient.
prot_target <- prot[gene %in% detected]
# Match by extracting the part of "Biological sample name" that matches design "Sample ID"
prot_target[, sample_match := sub(" \\(F\\d+\\)$", "",
                                  `MS/MS sample name`)]
# design$`Sample ID` looks like "060416_Saliva_FASP 20190427_018_Saliva_1.mgf"
design[, sample_match := sub("\\.mgf$", "", `Sample ID`)]
design[, sample_match := sub("^060416_Saliva_FASP ", "", sample_match)]
design[, sample_match := sub("_rep$", "_rep", sample_match)]

# Note prot's MS/MS sample name doesn't include the leading "060416_Saliva_FASP " prefix
# Verify:
cat("\nProt 'MS/MS sample name' values (unique):\n")
print(unique(prot$`MS/MS sample name`))
cat("\nDesign sample_match (unique):\n")
print(unique(design$sample_match))

# Build mapping: extract identifier pattern like "20190427_018_Saliva_1"
prot_target[, sample_key := sub(" \\(F\\d+\\)$", "", `MS/MS sample name`)]
design_map <- design[, .(sample_key = sample_match,
                         patient = Patient,
                         fluid = sources)]

merged <- merge(prot_target[, .(gene, sample_key, spc)],
                design_map, by = "sample_key", all.x = TRUE)
cat("\nPer-(gene, patient, fluid) spectral counts:\n")
agg <- merged[, .(spc = sum(spc, na.rm = TRUE)),
              by = .(gene, patient, fluid)]
print(agg[order(gene, patient, fluid)])

# Wide pivot per gene
wide <- dcast(agg, gene + patient ~ fluid, value.var = "spc", fill = 0L)
cat("\nWide format (per gene × patient):\n")
print(wide)
if ("GCF" %in% names(wide) && "Serum" %in% names(wide)) {
  wide[, GCF_over_Serum := ifelse(Serum > 0, GCF / Serum, NA_real_)]
  cat("\nGCF / Serum ratio per patient:\n")
  print(wide[order(gene, patient)])
}

# Save
fwrite(det, "results/tables/stageAprime2_bostanci_detection.tsv", sep = "\t")
fwrite(agg, "results/tables/stageAprime2_bostanci_per_sample.tsv", sep = "\t")
fwrite(wide, "results/tables/stageAprime2_bostanci_gcf_serum_wide.tsv", sep = "\t")
cat("\nSaved 3 output TSVs.\n")

# Interpretation framing
cat("\n=== Interpretation (caveat: n=3 patients, no healthy ctrl) ===\n")
cat("- A protein with GCF >> Serum spectral count = enriched at perio-active local site\n")
cat("  beyond passive blood diffusion. Consistent with local production by gingival tissue.\n")
cat("- For full direction concordance with Stage A pQTL MR direction, would need a\n")
cat("  perio-vs-healthy comparison (Kebschull n=240 ideal).\n")
cat("- This pilot establishes the analysis framework end-to-end.\n")
