#!/usr/bin/env Rscript
# 01_coloc_top_hits.R
# Colocalization (coloc.abf) between cis-eQTL and HNSCC GWAS for the top
# MR-significant genes. One run per (gene, tissue).
#
# NOTE on data completeness: coloc.abf requires ALL SNPs tested in the cis
# region for both traits (not just signif). Our instruments_all/ files only
# hold FDR<0.05 cis-eQTLs for eQTLGen and signif-only pairs for GTEx. For a
# publication-grade coloc we must supplement these with the full all-SNP cis
# tables (eqtlgen full ~40 GB, GTEx v8 allpairs per tissue ~15-20 GB).
# As a first pass we run with what we have (signif-only on the eQTL side) and
# flag the subset that reaches PP.H4>=0.5 for a full-data rerun.
#
# Usage: Rscript 03_coloc/01_coloc_top_hits.R
#   optional env: COLOC_INPUT = path to a one-col gene list (default: top-20 MR)

suppressPackageStartupMessages({
  library(data.table); library(coloc)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

TABIX <- Sys.which("tabix")
if (TABIX == "") TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
finngen_bgz <- cfg$processed$finngen_primary
stopifnot(file.exists(finngen_bgz))

inst_dir <- cfg$processed$instruments_dir
man <- fread(file.path(inst_dir, "instruments_manifest_clumped_hg38.tsv"))
mr <- fread("results/tables/mr_primary_results_hg38.tsv")

# --- Pick target genes: those with nominal p<0.01 in top_snp Wald or IVW ---
GL_PATH <- Sys.getenv("COLOC_INPUT", "")
if (nchar(GL_PATH) && file.exists(GL_PATH)) {
  target_genes <- fread(GL_PATH, header = FALSE)$V1
} else {
  tgt_top <- mr[mode == "top_snp" & pval < 0.01, unique(gene)]
  tgt_ivw <- mr[mode == "all_cis" & method == "Inverse variance weighted" & pval < 0.01, unique(gene)]
  target_genes <- unique(c(tgt_top, tgt_ivw))
}
cat(sprintf("Coloc on %d candidate genes\n", length(target_genes)))

# Outcome N+case info for coloc (FinnGen primary endpoint)
N_CASE <- 3942; N_CTRL <- 378749; N_OUT <- N_CASE + N_CTRL
S_OUT  <- N_CASE / N_OUT

query_outcome <- function(chr, pos_lo, pos_hi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), pos_lo, pos_hi)
  txt <- tryCatch(system2(TABIX, c(finngen_bgz, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt,
        col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

# Per-tissue cis-eQTL SNP loader: reads from instruments_all (signif-only) for
# the gene. Returns NULL if no data.
load_eqtl <- function(gene_sym, src) {
  sub_man <- man[symbol == gene_sym & source == src]
  if (!nrow(sub_man)) return(NULL)
  f <- file.path(cfg$project$root, sub_man$path_all_clumped[1])
  # use unclumped (signif-only) for coloc; clumped is too sparse
  f_uncl <- sub("_clumped_hg38/", "/", sub("instruments_all_clumped_hg38","instruments_all", f))
  if (!file.exists(f_uncl)) return(NULL)
  d <- fread(f_uncl)
  d <- d[!is.na(beta) & !is.na(se) & se > 0 & !is.na(eaf) & eaf > 0 & eaf < 1]
  d
}

# --- coloc.abf per (gene, tissue) ---
run_coloc_one <- function(gene_sym, source, N_exp) {
  eqtl <- load_eqtl(gene_sym, source)
  # eqtl is the signif-only/clumped cis SNPs for this (gene,source)
  if (is.null(eqtl) || nrow(eqtl) < 20) return(NULL)  # too sparse
  # region for tabix: pad ±500 kb
  chr <- unique(as.character(eqtl$chr))[1]
  pos_lo <- max(min(eqtl$pos) - 500000, 1); pos_hi <- max(eqtl$pos) + 500000
  out <- query_outcome(chr, pos_lo, pos_hi)
  if (is.null(out) || nrow(out) < 20) return(NULL)
  # GTEx SNP column is chr:pos:ref:alt; FinnGen uses rsid. Harmonise by pos+alleles.
  eqtl <- as.data.table(eqtl); out <- as.data.table(out)
  eqtl[, pos := as.integer(pos)]; out[, pos := as.integer(pos)]
  eqtl[, ak := pmin(effect_allele, other_allele)]; eqtl[, bk := pmax(effect_allele, other_allele)]
  out [, ak := pmin(effect_allele, other_allele)]; out [, bk := pmax(effect_allele, other_allele)]
  both <- merge(
    eqtl[, .(pos, ak, bk, ea_e=effect_allele, beta_e = beta, se_e = se, eaf_e = eaf, p_e = pval)],
    out [, .(pos, ak, bk, ea_o=effect_allele, SNP, beta_o = beta, se_o = se, eaf_o = eaf, p_o = pval)],
    by = c("pos","ak","bk"))
  # flip exposure beta if effect allele differs
  flip <- both$ea_e != both$ea_o
  both[flip, `:=`(beta_e = -beta_e, eaf_e = 1 - eaf_e, ea_e = ea_o)]
  both <- unique(both, by = "SNP")
  if (nrow(both) < 20) return(NULL)
  D1 <- list(beta = both$beta_e, varbeta = both$se_e^2, snp = both$SNP,
             N = N_exp, MAF = pmin(both$eaf_e, 1 - both$eaf_e),
             type = "quant", sdY = 1)
  D2 <- list(beta = both$beta_o, varbeta = both$se_o^2, snp = both$SNP,
             N = N_OUT, s = S_OUT, type = "cc",
             MAF = pmin(both$eaf_o, 1 - both$eaf_o))
  res <- tryCatch(coloc.abf(D1, D2), error = function(e) NULL)
  if (is.null(res)) return(NULL)
  data.table(gene = gene_sym, source = source,
             n_snp = nrow(both),
             PP_H0 = res$summary[["PP.H0.abf"]],
             PP_H1 = res$summary[["PP.H1.abf"]],
             PP_H2 = res$summary[["PP.H2.abf"]],
             PP_H3 = res$summary[["PP.H3.abf"]],
             PP_H4 = res$summary[["PP.H4.abf"]])
}

# GTEx N per tissue
GTEX_N <- c(gtex_esophagus = 497, gtex_salivary = 162, eqtlgen = 31684)

all_coloc <- list()
for (g in target_genes) {
  for (src in c("eqtlgen","gtex_esophagus","gtex_salivary")) {
    r <- run_coloc_one(g, src, GTEX_N[[src]])
    if (!is.null(r)) all_coloc[[length(all_coloc)+1]] <- r
  }
}
res_all <- rbindlist(all_coloc)
fwrite(res_all, "results/tables/coloc_abf_results.tsv", sep = "\t")

cat(sprintf("\n=== Coloc summary ===\nN tests: %d across %d genes x %d sources\n",
            nrow(res_all), uniqueN(res_all$gene), uniqueN(res_all$source)))
cat("PP.H4 >= 0.8 (high confidence):\n"); print(res_all[PP_H4 >= 0.8][order(-PP_H4)])
cat("PP.H4 0.5-0.8 (suggestive):\n"); print(res_all[PP_H4 >= 0.5 & PP_H4 < 0.8][order(-PP_H4)])
