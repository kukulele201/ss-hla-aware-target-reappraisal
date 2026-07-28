#!/usr/bin/env Rscript
# 04_replicate_top_hits.R
# Replicate the 14 cross-source-consistent MR hits (p<0.05 in >=2 sources, same
# direction) against the HEADSpAcE 2023 meta (ieu-b-5123, excl UKB, n=31,523)
# and the Lesseur 2016 oral+pharyngeal cohort (ieu-b-89, n_case=2,497).
# Query-by-association: for each (gene, source) top_snp we pull its summary
# stats from OpenGWAS and compute a Wald ratio MR.

suppressPackageStartupMessages({
  library(data.table); library(ieugwasr)
  library(rtracklayer); library(GenomicRanges)
})
CHAIN <- import.chain("/mnt/data3t/drugableMR/data/reference/hg38ToHg19.over.chain")
hg38_to_hg19 <- function(chr, pos) {
  gr <- GRanges(seqnames = paste0("chr", sub("^chr","",chr)),
                ranges = IRanges(start = pos, end = pos))
  out <- tryCatch(liftOver(gr, CHAIN), error = function(e) NULL)
  if (is.null(out) || !length(out) || !length(out[[1]])) return(NA_integer_)
  as.integer(start(out[[1]])[1])
}
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R"); cfg <- load_config()

mr <- fread("results/tables/mr_primary_results_hg38.tsv")
man <- fread(file.path(cfg$processed$instruments_dir,
                       "instruments_manifest_clumped_hg38.tsv"))

# Candidate genes: nominal p<0.05 in >=2 sources, same direction
sig <- mr[pval < 0.05, .(gene, source, b)]
sig[, dir := sign(b)]
cross <- sig[, .(n_src = uniqueN(source), n_dir = uniqueN(dir)),
             by = gene][n_src >= 2 & n_dir == 1, gene]
cat(sprintf("Cross-source consistent genes: %d\n", length(cross)))

# Also include standalone strong hits (p<0.001 in any single source)
strong <- mr[pval < 0.001, unique(gene)]
targets <- unique(c(cross, strong))
cat(sprintf("Total replication targets: %d\n", length(targets)))

# For each (gene, source) row, we want the top-snp SNP ID + effect allele / beta
# so we can match to the replication cohort.
top_rows <- unique(man[symbol %in% targets,
                       .(source, symbol, top_snp, top_beta, top_se, top_pval,
                         top_eaf, chr)])
cat(sprintf("Top-SNP exposure rows: %d\n", nrow(top_rows)))

# Need effect/other allele. Load from the clumped top file.
get_alleles <- function(symbol, source) {
  f <- file.path(cfg$project$root,
                 "data/processed/instruments/instruments_top_clumped_hg38",
                 source, paste0(symbol, ".tsv"))
  if (!file.exists(f)) return(NULL)
  r <- fread(f)
  r[, .(SNP, effect_allele, other_allele, eaf, beta_exp = beta, se_exp = se,
        pval_exp = pval)]
}

# For GTEx, SNP is chr:pos:ref:alt - we need an rsid to query ieugwasr.
# Strategy: query by chr:position region (±0 bp) and match alleles.
# ieugwasr::associations takes "chr:start-end" region + id.

REPL_IDS <- c(HEADSpAcE_exclUKB = "ieu-b-5123",
              Lesseur_OralPharyngeal = "ieu-b-89")

query_one <- function(chr, pos, ea, oa, id, rsid = NA_character_) {
  # Prefer rsid query (build-agnostic); fall back to position
  r <- NULL
  if (!is.na(rsid) && nzchar(rsid) && grepl("^rs[0-9]+$", rsid)) {
    r <- tryCatch(associations(rsid, id), error = function(e) NULL)
  }
  if (is.null(r) || !nrow(r)) {
    reg <- sprintf("%s:%d-%d", sub("^chr","",chr), pos, pos)
    r <- tryCatch(associations(reg, id), error = function(e) NULL)
  }
  if (is.null(r) || !nrow(r)) return(NULL)
  r <- as.data.table(r)
  # Match by allele pair (unordered); flip if needed
  r[, ak := pmin(toupper(ea), toupper(nea))]
  r[, bk := pmax(toupper(ea), toupper(nea))]
  tgt_ak <- min(toupper(ea), toupper(oa)); tgt_bk <- max(toupper(ea), toupper(oa))
  r <- r[ak == tgt_ak & bk == tgt_bk]
  if (!nrow(r)) return(NULL)
  # pick first; flip if replication effect allele != exposure effect allele
  r <- r[1]
  if (toupper(r$ea) != toupper(ea)) {
    r[, `:=`(beta = -beta, eaf = 1 - eaf, ea = toupper(ea), nea = toupper(oa))]
  }
  r[, .(rep_rsid = rsid, rep_beta = beta, rep_se = se, rep_eaf = eaf,
        rep_p = p, rep_n = n, rep_ea = ea, rep_nea = nea)]
}

all_out <- list()
for (i in seq_len(nrow(top_rows))) {
  row <- top_rows[i]
  al <- get_alleles(row$symbol, row$source)
  if (is.null(al) || !nrow(al)) next
  # Use the first row (top SNP)
  snp <- al[SNP == row$top_snp][1]
  if (!nrow(snp)) snp <- al[1]
  chr <- sub("^chr","", as.character(row$chr))
  # Extract pos from SNP if SNP is chr:pos:ref:alt, else use man pos
  pos <- suppressWarnings(as.integer(sub("^chr[0-9XYM]+:([0-9]+):.*", "\\1", snp$SNP)))
  if (is.na(pos) || pos == 0) {
    # rsid for eqtlgen; need to look up by querying the clumped all file for pos
    f_all <- file.path(cfg$project$root,
                       "data/processed/instruments/instruments_all_clumped_hg38",
                       row$source, paste0(row$symbol, ".tsv"))
    if (file.exists(f_all)) {
      ac <- fread(f_all)
      m <- ac[SNP == snp$SNP]
      if (nrow(m)) pos <- as.integer(m$pos[1])
    }
  }
  if (is.na(pos)) next

  # Decide rsid hint for query: eqtlgen SNP is already rsid
  rsid_hint <- if (row$source == "eqtlgen" && grepl("^rs", snp$SNP)) snp$SNP else NA_character_
  # Liftover hg38 pos -> hg19 (OpenGWAS studies are GRCh37)
  pos_hg19 <- hg38_to_hg19(chr, pos)
  if (is.na(pos_hg19)) next

  for (rep_nm in names(REPL_IDS)) {
    rep_id <- REPL_IDS[[rep_nm]]
    q <- query_one(chr, pos_hg19, snp$effect_allele, snp$other_allele, rep_id, rsid = rsid_hint)
    if (is.null(q)) next
    # Wald ratio: (rep_beta) / (exposure_beta); SE via delta method approx
    b_e <- snp$beta_exp; se_e <- snp$se_exp
    b_o <- q$rep_beta;   se_o <- q$rep_se
    wald_b  <- b_o / b_e
    wald_se <- sqrt( (se_o^2)/(b_e^2) + (b_o^2 * se_e^2)/(b_e^4) )
    wald_p  <- 2 * pnorm(-abs(wald_b / wald_se))
    all_out[[length(all_out)+1]] <- data.table(
      gene = row$symbol, source = row$source, rep_cohort = rep_nm, rep_id = rep_id,
      snp_exp = snp$SNP, rep_rsid = q$rep_rsid,
      beta_exp = b_e, se_exp = se_e, p_exp = snp$pval_exp,
      beta_rep = b_o, se_rep = se_o, p_rep = q$rep_p, n_rep = q$rep_n,
      beta_mr = wald_b, se_mr = wald_se, p_mr = wald_p,
      OR_mr = exp(wald_b), OR_lo = exp(wald_b - 1.96*wald_se),
      OR_hi = exp(wald_b + 1.96*wald_se))
  }
}
if (!length(all_out)) stop("No replication rows produced.")
res <- rbindlist(all_out)

# Compare sign vs primary (FinnGen)
prim <- mr[mode == "top_snp", .(gene, source, prim_beta = b, prim_p = pval)]
res <- merge(res, prim, by = c("gene","source"), all.x = TRUE)
res[, sign_match := sign(beta_mr) == sign(prim_beta)]

fwrite(res, "results/tables/mr_replication_opengwas.tsv", sep = "\t")
cat("\n=== Replication summary ===\n")
cat(sprintf("Rows: %d  (genes: %d, cohorts: %d)\n",
            nrow(res), uniqueN(res$gene), uniqueN(res$rep_cohort)))
cat("\nNominal (p<0.05) replication with sign match:\n")
print(res[p_mr < 0.05 & sign_match == TRUE,
          .(gene, source, rep_cohort, b = signif(beta_mr,3),
            p_rep = signif(p_mr,2), prim_p = signif(prim_p,2),
            OR = signif(OR_mr,3), OR_lo = signif(OR_lo,3), OR_hi = signif(OR_hi,3))][order(p_rep)])
