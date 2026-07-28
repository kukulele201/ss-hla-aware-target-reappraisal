#!/usr/bin/env Rscript
# 15_build_eqtlgen_full_cis.R
# Build per-hub full-cis-region eQTLGen cache for SS Task 7 coloc.
#
# For each IFN hub gene (TYK2, STAT4, IRF5, STAT1, SPI1):
#   1. Stream eQTLGen FULL file (3.9 GB hg37) filtered to ±1 Mb of TSS
#      (col 9 = GeneSymbol, col 4 = SNPPos, col 3 = SNPChr)
#   2. Join SNP_AF for MAF
#   3. Z→beta/se conversion (Zhu 2016 SMR Appendix formula)
#   4. LiftOver hg19→hg38 via chain
#   5. Write data/processed/eqtlgen_full_cis_hg38/<gene>_cis_hg38.tsv.gz
#
# Z→beta (canonical, from 03_liftover_eqtlgen.R + 02_coloc_eqtlgen_full.R):
#   beta = Z / sqrt(2 * MAF * (1-MAF) * (N + Z^2))
#   se   = 1  / sqrt(2 * MAF * (1-MAF) * (N + Z^2))
#
# NOTE: full file is hg37; gene TSS coordinates are hg37 (GenePos col).
# We use GeneSymbol + hg37 GenePos for the cis-window filter BEFORE liftover.

suppressPackageStartupMessages({
  library(data.table)
  library(rtracklayer)
  library(GenomicRanges)
  library(yaml)
})

ROOT <- Sys.getenv("SS_ROOT", "/mnt/data3t/ss综合征")
setwd(ROOT)
source("scripts/utils/config_loader.R")
cfg <- load_config("config.yaml", root = ROOT)

EQTL_FULL <- cfg$data$eqtl$eqtlgen$full
AF_FILE   <- cfg$data$eqtl$eqtlgen$snp_af
CHAIN_FILE <- file.path(ROOT, "data/reference/hg19ToHg38.over.chain")
OUT_DIR   <- cfg$data$eqtl$eqtlgen$full_region_cache

stopifnot(file.exists(EQTL_FULL))
stopifnot(file.exists(AF_FILE))
stopifnot(file.exists(CHAIN_FILE))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

CHAIN     <- import.chain(CHAIN_FILE)
CIS_BP    <- cfg$params$cis_window_kb * 1000L   # 1,000,000
N_EQTLGEN <- cfg$data$eqtl$eqtlgen$N            # 31684
HUB_GENES <- cfg$targets$ifn_hub_genes

cat(sprintf("Hub genes: %s\n", paste(HUB_GENES, collapse = ", ")))
cat(sprintf("Cis window: ±%d bp\n", CIS_BP))
cat(sprintf("Chain: %s\n", CHAIN_FILE))
cat(sprintf("Output dir: %s\n", OUT_DIR))

# ---------- Load AF file (once) ----------
cat("\nReading SNP_AF file...\n")
af <- fread(cmd = paste("zcat", AF_FILE), header = TRUE, showProgress = FALSE)
# Cols: SNP hg19_chr hg19_pos AlleleA AlleleB allA_total allAB_total allB_total AlleleB_all (=AF_B)
setnames(af, c("SNP","hg19_chr","hg19_pos","AlleleA","AlleleB",
               "allA_total","allAB_total","allB_total","AF_B"))
# Compute MAF from AF_B (AF of AlleleB)
af[, MAF := as.numeric(AF_B)]
af[, MAF := pmin(MAF, 1 - MAF)]
af <- af[!is.na(MAF) & MAF > 0 & MAF < 1, .(SNP, AlleleA, AlleleB, AF_B = as.numeric(AF_B), MAF)]
setkey(af, SNP)
cat(sprintf("  AF rows after MAF filter: %d\n", nrow(af)))

# ---------- Liftover helper ----------
lift_positions <- function(chrvec, posvec) {
  gr <- GRanges(
    seqnames = paste0("chr", sub("^chr", "", chrvec)),
    ranges   = IRanges(start = as.integer(posvec), end = as.integer(posvec))
  )
  lo <- suppressWarnings(liftOver(gr, CHAIN))
  sapply(lo, function(x) if (length(x) == 1L) as.integer(start(x)[1L]) else NA_integer_)
}

# ---------- Per-gene extraction ----------
# Full eQTLGen file columns (hg37):
# Pvalue SNP SNPChr SNPPos AssessedAllele OtherAllele Zscore Gene GeneSymbol GeneChr GenePos NrCohorts NrSamples FDR BonferroniP
# col:   1   2      3      4              5              6         7       8    9          10       11       12         13     14  15

t_total <- Sys.time()

for (gene in HUB_GENES) {
  cat(sprintf("\n=== %s ===\n", gene))
  t0 <- Sys.time()
  out_file <- file.path(OUT_DIR, paste0(gene, "_cis_hg38.tsv.gz"))

  # First pass: get gene's hg37 TSS from the significant file (already have gene coords)
  # We already confirmed from signif file: GenePos (hg37) for each hub
  # Use awk to extract all rows for this gene from full file
  cat(sprintf("  Streaming %s rows from full eQTLGen (3.9 GB)...\n", gene))

  tmp_file <- tempfile(fileext = ".tsv")
  cmd <- sprintf(
    "zcat %s | awk -F'\\t' 'NR==1 || $9==\"%s\"' > %s",
    EQTL_FULL, gene, tmp_file)
  system(cmd, intern = FALSE)

  dt <- fread(tmp_file, showProgress = FALSE)
  unlink(tmp_file)

  cat(sprintf("  Raw rows for %s: %d\n", gene, nrow(dt)))
  if (!nrow(dt)) {
    cat(sprintf("  WARNING: %s not found in full eQTLGen — skipping\n", gene))
    next
  }

  # Get hg37 TSS (GenePos from the data itself)
  tss_hg37 <- dt$GenePos[1]
  chr_gene  <- as.character(dt$GeneChr[1])
  cat(sprintf("  Gene coords (hg37): chr%s TSS=%d\n", chr_gene, tss_hg37))

  # Filter to ±1 Mb cis window (hg37 coordinates)
  # SNPChr and SNPPos are hg37
  dt <- dt[as.character(SNPChr) == chr_gene &
             SNPPos >= (tss_hg37 - CIS_BP) &
             SNPPos <= (tss_hg37 + CIS_BP)]
  cat(sprintf("  Cis-window rows (±%d bp hg37): %d\n", CIS_BP, nrow(dt)))
  if (!nrow(dt)) {
    cat(sprintf("  WARNING: No cis-SNPs in window for %s\n", gene))
    next
  }

  # Join AF
  dt_af <- merge(dt, af, by = "SNP", all.x = TRUE)
  # Compute EAF: if AssessedAllele == AlleleB, eaf = AF_B; else 1 - AF_B
  dt_af[, eaf := fifelse(AssessedAllele == AlleleB, AF_B,
                  fifelse(AssessedAllele == AlleleA, 1 - AF_B, NA_real_))]
  dt_af <- dt_af[!is.na(eaf) & !is.na(MAF) & MAF > 0 & MAF < 1]
  cat(sprintf("  Rows after AF join: %d\n", nrow(dt_af)))
  if (!nrow(dt_af)) {
    cat(sprintf("  WARNING: No rows with MAF for %s\n", gene))
    next
  }

  # Z→beta/se (canonical conversion, Zhu 2016 SMR Appendix)
  # Use NrSamples (per-SNP N from eQTLGen) — more accurate than fixed N
  dt_af[, denom := 2 * MAF * (1 - MAF) * (NrSamples + Zscore^2)]
  dt_af <- dt_af[denom > 0]
  dt_af[, beta_e    := Zscore / sqrt(denom)]
  dt_af[, se_e      := 1      / sqrt(denom)]
  dt_af[, varbeta_e := se_e^2]

  # LiftOver hg19→hg38
  cat(sprintf("  LiftOver %d positions hg19→hg38...\n", nrow(dt_af)))
  dt_af[, pos_hg38 := lift_positions(SNPChr, SNPPos)]
  n_lifted <- sum(!is.na(dt_af$pos_hg38))
  cat(sprintf("  Kept after liftover: %d / %d (%.1f%%)\n",
              n_lifted, nrow(dt_af), 100 * n_lifted / nrow(dt_af)))
  dt_af <- dt_af[!is.na(pos_hg38)]
  if (!nrow(dt_af)) {
    cat(sprintf("  WARNING: No rows after liftover for %s\n", gene))
    next
  }

  # Construct hg38 chr column
  dt_af[, chr_hg38 := paste0("chr", sub("^chr", "", SNPChr))]

  # Build output with canonical column names
  out <- dt_af[, .(
    SNP              = SNP,
    chr              = chr_hg38,
    pos              = pos_hg38,
    effect_allele    = AssessedAllele,
    other_allele     = OtherAllele,
    eaf              = eaf,
    MAF              = MAF,
    beta_e           = beta_e,
    se_e             = se_e,
    varbeta_e        = varbeta_e,
    Zscore           = Zscore,
    Pvalue           = Pvalue,
    NrSamples        = NrSamples,
    gene_symbol      = GeneSymbol,
    Gene             = Gene,
    FDR              = FDR,
    BonferroniP      = BonferroniP
  )]

  # Remove duplicates (by chr:pos allele key, keep lowest Pvalue)
  out[, key_tmp := paste(chr, pos, pmin(effect_allele, other_allele),
                         pmax(effect_allele, other_allele), sep = ":")]
  setorder(out, Pvalue)
  out <- out[!duplicated(key_tmp)]
  out[, key_tmp := NULL]

  fwrite(out, out_file, sep = "\t", compress = "gzip")
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("  Written: %s  (rows=%d, %.1f s)\n", out_file, nrow(out), elapsed))
}

cat(sprintf("\nTotal wall time: %.1f min\n",
            as.numeric(difftime(Sys.time(), t_total, units = "mins"))))
cat("Done: 15_build_eqtlgen_full_cis.R\n")
