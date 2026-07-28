#!/usr/bin/env Rscript
# 00_data_audit.R — Stage 2.-1 pre-flight checks for SS Layer 2.
suppressPackageStartupMessages({ library(data.table); library(yaml) })
`%||%` <- function(a,b) if (is.null(a)||!length(a)) b else a
ROOT <- Sys.getenv("SS_ROOT", "/mnt/data3t/ss综合征"); setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)
TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
report <- c("# SS Layer 2 data audit", paste0("_", Sys.getenv("AUDIT_DATE", "see git"), "_"), "")
fail <- 0L
chk <- function(cond, msg) { report[[length(report)+1]] <<- sprintf("- [%s] %s", if(cond)"PASS"else"FAIL", msg); if(!cond) fail <<- fail + 1L }

## --- FinnGen SS outcome ---
ss <- cfg$data$gwas$finngen_ss$primary$path
chk(file.exists(ss), paste("FinnGen SS file present:", ss))
chk(file.exists(paste0(ss, ".tbi")), "FinnGen SS tabix index present")
hdr <- fread(cmd = sprintf("zcat %s | head -200000", ss), sep = "\t")
need <- c("#chrom","pos","ref","alt","rsids","pval","beta","sebeta","af_alt")
chk(all(need %in% names(hdr)), paste("FinnGen schema has required cols; missing:",
      paste(setdiff(need, names(hdr)), collapse=",")))
chk(all(grepl("^([1-9]|1[0-9]|2[0-2]|X|Y|MT|chr)", as.character(hdr$`#chrom`))), "chrom values sane")
chk(hdr[, sum(is.na(beta) | is.na(sebeta) | sebeta<=0)] == 0, "no missing/zero beta·se in first 200k rows")
dup <- hdr[, .N, by=.(`#chrom`, pos, ref, alt)][N>1, .N]
chk(dup == 0, sprintf("no duplicate chrom:pos:ref:alt in first 200k rows (found %d)", dup))
# tabix query works on a known autosome locus (CD40 region chr20)
# NOTE: FinnGen R12 raw files use numeric chrom (no chr-prefix); index uses "20" not "chr20"
q <- system2(TABIX, c(ss, "20:46100000-46150000"), stdout=TRUE)
chk(length(q) > 0, "tabix query returns rows for chr20:46.1Mb (CD40 region)")

## --- case/control counts: HARD requirement before any coloc (type="cc" needs s=Ncase/N) ---
nca <- cfg$data$gwas$finngen_ss$primary$n_cases
nco <- cfg$data$gwas$finngen_ss$primary$n_controls
have_n <- !is.null(nca) && !is.null(nco) && !is.na(nca) && !is.na(nco)
chk(have_n, "FinnGen SS n_cases/n_controls populated in config (REQUIRED for coloc s=Ncase/N)")
if (have_n) {
  meta <- data.table(endpoint="M13_SJOGREN", n_cases=as.integer(nca), n_controls=as.integer(nco),
                     n_total=as.integer(nca)+as.integer(nco), s=as.numeric(nca)/(as.numeric(nca)+as.numeric(nco)),
                     source="https://r12.finngen.fi/api/pheno/M13_SJOGREN", date=Sys.getenv("AUDIT_DATE","NA"))
  fwrite(meta, "results/audit/ss_outcome_meta.tsv", sep="\t")   # consumed by ALL coloc tasks
  report[[length(report)+1]] <- sprintf("\n## Case/control N\nN_cases=%s N_controls=%s s=%.4f → results/audit/ss_outcome_meta.tsv", nca, nco, meta$s)
} else {
  report[[length(report)+1]] <- "\n## Case/control N — **MISSING**\nFill config.yaml finngen_ss.primary.n_cases/n_controls from FinnGen Risteys (https://risteys.finngen.fi/endpoints/M13_SJOGREN), then re-run this audit. Pipeline MUST NOT proceed to coloc until ss_outcome_meta.tsv exists."
}

## --- Exposure / reference assets ---
for (p in c(cfg$data$pqtl$ukb_ppp$clumped_001,
            cfg$data$eqtl$eqtlgen$lifted_signif,
            cfg$data$eqtl$eqtlgen$full,
            paste0(cfg$data$reference$ld_eur_hg38, ".bed"),
            cfg$data$reference$plink2)) {
  chk(file.exists(p), paste("asset present:", p))
}
# per-chr LD bfiles for SuSiE (need chr5,6,12,20 at least)
for (c in c(5,6,12,20)) chk(file.exists(sprintf("%s/chr%d.bed", cfg$data$reference$ld_per_chr, c)),
                            sprintf("per-chr LD bfile chr%d present", c))

writeLines(unlist(report), "results/audit/ss_layer2_data_audit.md")
cat(sprintf("\nAudit complete: %d FAIL(s). Report: results/audit/ss_layer2_data_audit.md\n", fail))
if (fail > 0) quit(status = 1)
