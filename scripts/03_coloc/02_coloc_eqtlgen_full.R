#!/usr/bin/env Rscript
# 02_coloc_eqtlgen_full.R   (perio Stage B; v2 — single-pass eQTLGen extraction)
#
# v1 (2026-04-21 16:00) bug: ran awk on the 3.9 GB eQTLGen_full once per gene
# → ~2 min/gene × 162 genes = 5+ hr. v2 fix: ONE awk pass extracts all 162
# target genes into a small cached file (~10 min once), then per-gene work in R
# is essentially free.
#
# Per-gene FULL-DATA coloc.abf: eQTLGen full cis-eQTL × FinnGen perio outcomes
# (primary K11_PERIODON_CHRON, sensitivity K11_GINGIVITIS_PERIODONTAL,
#  hard endpoint K11_MISS_TEETH_ACCID_EXTR_PAROD).
#
# Target gene set (Stage B "hard gate" candidates):
#   1) Tier-3-suggestive from mr_pqtl_3endpoint_concordance.tsv (15)
#   2) 5 Salminen 2025 GWS positive-control loci (APOE/ARL15/FST/MFHAS1/DEFB130A)
#   3) 768 same-direction (dir_3way == TRUE) genes ∩ Open Targets Tier-1 druggable

suppressPackageStartupMessages({
  library(data.table); library(coloc)
  library(rtracklayer); library(GenomicRanges)
  library(yaml)
})

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

TABIX     <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
EQTL_FULL <- cfg$data$eqtl$eqtlgen$full
AF_FILE   <- cfg$data$eqtl$eqtlgen$snp_af
CHAIN     <- import.chain(cfg$data$reference$hg19_to_hg38)
stopifnot(file.exists(EQTL_FULL), file.exists(AF_FILE))

CACHE_TARGETS <- "data/processed/eqtlgen_full_target_subset.tsv"
CACHE_GENES   <- "data/processed/eqtlgen_coloc_target_genes.txt"
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)

# Per-endpoint setup
endpoints <- list(
  primary = list(
    bgz   = cfg$processed$finngen_primary,
    label = cfg$data$gwas$finngen_r12$primary$label,
    Ncase = cfg$data$gwas$finngen_r12$primary$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$primary$n_controls
  ),
  sensitivity = list(
    bgz   = cfg$processed$finngen_sensitivity,
    label = cfg$data$gwas$finngen_r12$sensitivity$label,
    Ncase = cfg$data$gwas$finngen_r12$sensitivity$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$sensitivity$n_controls
  ),
  hard_endpoint = list(
    bgz   = cfg$processed$finngen_hard_endpoint,
    label = cfg$data$gwas$finngen_r12$hard_endpoint$label,
    Ncase = cfg$data$gwas$finngen_r12$hard_endpoint$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$hard_endpoint$n_controls
  )
)
for (r in names(endpoints)) {
  endpoints[[r]]$Nout <- endpoints[[r]]$Ncase + endpoints[[r]]$Nctrl
  endpoints[[r]]$Sout <- endpoints[[r]]$Ncase / endpoints[[r]]$Nout
  stopifnot(file.exists(endpoints[[r]]$bgz))
}

# ---------------- Build target gene set ----------------
conc <- fread("results/tables/mr_pqtl_3endpoint_concordance.tsv")
tier3 <- conc[tier == "Tier-3-suggestive", gene]
same_dir <- conc[dir_3way == TRUE, gene]
pos_ctrl_genes <- sapply(cfg$positive_control$salminen2025_loci, function(x) x$gene)

druggable <- fread(cfg$data$druggable_genes$tier1_tsv)
drug_set <- unique(druggable$gene_symbol)

target_genes <- unique(c(tier3, pos_ctrl_genes,
                         intersect(same_dir, drug_set)))
cat(sprintf("Target genes for coloc:\n"))
cat(sprintf("  Tier-3-suggestive:                       %d\n", length(tier3)))
cat(sprintf("  Salminen 2025 positive controls:         %d\n", length(pos_ctrl_genes)))
cat(sprintf("  same-direction (3-way) ∩ Tier-1 drug:    %d\n",
            length(intersect(same_dir, drug_set))))
cat(sprintf("  TOTAL UNIQUE:                            %d\n", length(target_genes)))

writeLines(target_genes, CACHE_GENES)

# ---------------- One-pass eQTLGen extraction ----------------
gene_tag_helper <- function(g) {
  tags <- character(0)
  if (g %in% tier3)          tags <- c(tags, "tier3_sugg")
  if (g %in% pos_ctrl_genes) tags <- c(tags, "pos_ctrl")
  if (g %in% same_dir && g %in% drug_set) tags <- c(tags, "same_dir_drug")
  paste(tags, collapse = "|")
}

if (file.exists(CACHE_TARGETS) &&
    file.info(CACHE_TARGETS)$mtime > file.info(CACHE_GENES)$mtime) {
  cat(sprintf("\nUsing cached eQTLGen subset: %s\n", CACHE_TARGETS))
} else {
  cat(sprintf("\nExtracting %d target genes from eQTLGen full (single-pass awk on 3.9 GB; ~10 min)...\n",
              length(target_genes)))
  t0 <- Sys.time()
  cmd <- sprintf(
    "zcat %s | awk -F'\\t' 'NR==FNR{g[$1]=1; next} FNR==1 || $9 in g' %s - > %s",
    EQTL_FULL, CACHE_GENES, CACHE_TARGETS)
  rc <- system(cmd, intern = FALSE)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("  awk done in %.1f min  (exit=%d)\n", el, rc))
}

cat("Loading cached eQTLGen subset...\n")
eqtl_full <- fread(CACHE_TARGETS, showProgress = FALSE)
cat(sprintf("  rows: %d   genes covered: %d / %d target\n",
            nrow(eqtl_full), uniqueN(eqtl_full$GeneSymbol), length(target_genes)))
missing_genes <- setdiff(target_genes, unique(eqtl_full$GeneSymbol))
if (length(missing_genes)) {
  cat(sprintf("  genes NOT in eQTLGen (no cis-eQTL ever measured): %d\n",
              length(missing_genes)))
  cat("  ", paste(head(missing_genes, 20), collapse = ", "),
      if (length(missing_genes) > 20) " ..." else "", "\n")
}

# ---------------- AF table (once) ----------------
cat("\nReading eQTLGen MAF file (240 MB gz, ~10 s)...\n")
af <- fread(cmd = paste("zcat", AF_FILE), header = TRUE, showProgress = FALSE)
maf_col <- names(af)[grepl("MAF|AlleleB_all", names(af), ignore.case = TRUE)][1]
if (is.na(maf_col)) maf_col <- names(af)[ncol(af)]
af[, MAF := as.numeric(get(maf_col))]
af[, MAF := pmin(MAF, 1 - MAF)]
af <- af[!is.na(MAF) & MAF > 0 & MAF < 1, .(SNP, MAF)]
cat(sprintf("  AF after MAF filter: %d SNPs\n", nrow(af)))

# Pre-merge MAF onto eQTLGen subset
eqtl_full <- merge(eqtl_full, af, by = "SNP", all.x = TRUE)
eqtl_full <- eqtl_full[!is.na(MAF)]
cat(sprintf("After MAF merge: %d eQTL rows  (%d genes)\n",
            nrow(eqtl_full), uniqueN(eqtl_full$GeneSymbol)))

# ---------------- Helpers ----------------
lift_pos <- function(chr, pos) {
  gr <- GRanges(seqnames = paste0("chr", sub("^chr","",chr)),
                ranges   = IRanges(start = pos, end = pos))
  lo <- suppressWarnings(liftOver(gr, CHAIN))
  sapply(lo, function(x) if (!length(x)) NA_integer_ else as.integer(start(x)[1]))
}

query_fg <- function(bgz, chr, pos_lo, pos_hi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), pos_lo, pos_hi)
  txt <- tryCatch(system2(TABIX, c(bgz, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt,
        col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

z_to_beta <- function(z, maf, n) {
  vb <- 1 / (2 * maf * (1 - maf) * (n + z^2))
  list(beta = z * sqrt(vb), varbeta = vb)
}

# ---------------- Per-gene per-endpoint coloc ----------------
prep_eqtl <- function(gene_sym) {
  e <- eqtl_full[GeneSymbol == gene_sym]
  if (!nrow(e)) return(NULL)
  e <- copy(e)
  e[, pos_hg38 := lift_pos(SNPChr, SNPPos)]
  e <- e[!is.na(pos_hg38)]
  if (!nrow(e)) return(NULL)
  bb <- z_to_beta(e$Zscore, e$MAF, e$NrSamples)
  e[, `:=`(beta_e = bb$beta, varbeta_e = bb$varbeta)]
  e[, ak := pmin(AssessedAllele, OtherAllele)]
  e[, bk := pmax(AssessedAllele, OtherAllele)]
  e
}

run_coloc_one_endpoint <- function(eqtl, role, ep) {
  chr    <- as.character(eqtl$SNPChr[1])
  pos_lo <- min(eqtl$pos_hg38); pos_hi <- max(eqtl$pos_hg38)
  out <- query_fg(ep$bgz, chr, pos_lo, pos_hi)
  if (is.null(out) || !nrow(out)) return(list(skip = "no_finngen"))
  out[, pos := as.integer(pos)]
  out[, ak  := pmin(effect_allele, other_allele)]
  out[, bk  := pmax(effect_allele, other_allele)]

  both <- merge(
    eqtl[, .(pos = pos_hg38, ak, bk, ea_e = AssessedAllele,
             beta_e, varbeta_e, MAF_e = MAF, SNP_e = SNP, p_e = Pvalue)],
    out [, .(SNP = SNP, pos, ak, bk, ea_o = effect_allele,
             beta_o = beta, se_o = se, eaf_o = eaf, p_o = pval)],
    by = c("pos","ak","bk"))
  if (!nrow(both)) return(list(skip = "no_merge"))
  flip <- both$ea_e != both$ea_o
  both[flip, beta_e := -beta_e]
  both <- unique(both, by = "SNP")
  if (nrow(both) < 50) return(list(skip = sprintf("only_%d_shared_snps", nrow(both))))

  D1 <- list(beta = both$beta_e, varbeta = both$varbeta_e, snp = both$SNP,
             N = 31684, MAF = both$MAF_e, type = "quant", sdY = 1)
  D2 <- list(beta = both$beta_o, varbeta = both$se_o^2, snp = both$SNP,
             N = ep$Nout, s = ep$Sout, type = "cc",
             MAF = pmin(both$eaf_o, 1 - both$eaf_o))
  res <- tryCatch(suppressMessages(coloc.abf(D1, D2)),
                  error = function(e) NULL)
  if (is.null(res)) return(list(skip = "coloc_err"))

  list(
    n_snp = nrow(both),
    PP_H0 = res$summary[["PP.H0.abf"]],
    PP_H1 = res$summary[["PP.H1.abf"]],
    PP_H2 = res$summary[["PP.H2.abf"]],
    PP_H3 = res$summary[["PP.H3.abf"]],
    PP_H4 = res$summary[["PP.H4.abf"]]
  )
}

gene_tag <- function(g) gene_tag_helper(g)

# ---------------- Main loop ----------------
all_rows  <- list()
skip_rows <- list()
t0 <- Sys.time()
genes_in_eqtl <- intersect(target_genes, unique(eqtl_full$GeneSymbol))
cat(sprintf("\n=== Coloc loop: %d genes × 3 endpoints ===\n", length(genes_in_eqtl)))

for (i in seq_along(genes_in_eqtl)) {
  g <- genes_in_eqtl[i]
  cat(sprintf("[%d/%d] %s  (%s)\n", i, length(genes_in_eqtl), g, gene_tag(g)))
  eqtl <- tryCatch(prep_eqtl(g), error = function(e) NULL)
  if (is.null(eqtl) || !nrow(eqtl)) {
    skip_rows[[length(skip_rows)+1]] <- data.table(
      gene = g, role = "ALL", reason = "no_eqtl_after_lift")
    next
  }
  for (role in names(endpoints)) {
    ep <- endpoints[[role]]
    r <- tryCatch(run_coloc_one_endpoint(eqtl, role, ep),
                  error = function(e) list(skip = sprintf("err:%s", conditionMessage(e))))
    if (!is.null(r$skip)) {
      skip_rows[[length(skip_rows)+1]] <- data.table(
        gene = g, role = role, reason = r$skip)
    } else {
      tag <- ""
      if (r$PP_H4 >= 0.8)      tag <- "  *** HIGH-CONFIDENCE COLOC ***"
      else if (r$PP_H4 >= 0.5) tag <- "  ** suggestive **"
      else if (r$PP_H3 >= 0.8) tag <- "  (LD contamination)"
      cat(sprintf("    [%s] PP.H4=%.3f H3=%.3f n=%d%s\n",
                  role, r$PP_H4, r$PP_H3, r$n_snp, tag))
      all_rows[[length(all_rows)+1]] <- data.table(
        gene = g, source_tag = gene_tag(g), role = role,
        n_snp = r$n_snp,
        PP_H0 = r$PP_H0, PP_H1 = r$PP_H1, PP_H2 = r$PP_H2,
        PP_H3 = r$PP_H3, PP_H4 = r$PP_H4)
    }
  }
  if (i %% 25 == 0) {
    el <- difftime(Sys.time(), t0, units = "mins")
    cat(sprintf(">> elapsed %.1f min  ETA %.1f min\n",
                as.numeric(el),
                as.numeric(el) * (length(genes_in_eqtl) - i) / i))
  }
}

# ---------------- Save + summary ----------------
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
if (length(all_rows)) {
  res_all <- rbindlist(all_rows, fill = TRUE)
  fwrite(res_all, "results/tables/coloc_abf_eqtlgen_full_perio.tsv", sep = "\t")
  cat("\n=== Full-data coloc summary (eQTLGen full × FinnGen perio) ===\n")
  cat(sprintf("Total gene-endpoint coloc results: %d\n", nrow(res_all)))
  cat("\n--- High-confidence (PP.H4 >= 0.8) ---\n")
  print(res_all[PP_H4 >= 0.8][order(-PP_H4)])
  cat("\n--- Suggestive (0.5 <= PP.H4 < 0.8) ---\n")
  print(res_all[PP_H4 >= 0.5 & PP_H4 < 0.8][order(-PP_H4)])
  cat("\n--- Strong LD-contamination (PP.H3 >= 0.8, top 30) ---\n")
  print(head(res_all[PP_H3 >= 0.8][order(-PP_H3)], 30))
}
if (length(skip_rows)) {
  skip_dt <- rbindlist(skip_rows, fill = TRUE)
  fwrite(skip_dt, "results/tables/coloc_abf_eqtlgen_full_perio_skipped.tsv", sep = "\t")
  cat(sprintf("\nSkipped: %d (gene, role) pairs — see _skipped.tsv\n",
              nrow(skip_dt)))
}
cat(sprintf("\nWall time: %.1f min\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
