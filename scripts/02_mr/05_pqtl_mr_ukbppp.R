#!/usr/bin/env Rscript
# 05_pqtl_mr_ukbppp.R  (perio adaptation; parametrized by env OUTCOME_ROLE)
# cis-pQTL MR: UKB-PPP subset (data/synapse/ukb-e5-0.001.csv, 2,122 proteins, hg38, r2<0.001 clumped)
#  → FinnGen R12 perio outcome (tabix on the harmonized .bgz file)
#
# Usage:
#   OUTCOME_ROLE=primary       Rscript scripts/02_mr/05_pqtl_mr_ukbppp.R
#   OUTCOME_ROLE=sensitivity   Rscript scripts/02_mr/05_pqtl_mr_ukbppp.R
#   OUTCOME_ROLE=hard_endpoint Rscript scripts/02_mr/05_pqtl_mr_ukbppp.R
#
# Replication via ieugwasr is intentionally NOT done here (HNSCC's HEADSpAcE
# was perio-irrelevant; perio replication = Shungin 2019 GLIDE + Salminen 2025
# in a follow-up script once those sumstats are obtained).

suppressPackageStartupMessages({
  library(data.table); library(yaml)
})

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

OUTCOME_ROLE <- Sys.getenv("OUTCOME_ROLE", "primary")
stopifnot(OUTCOME_ROLE %in% c("primary","sensitivity","hard_endpoint","parodon_oper","parodon_oper_meta"))

TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

FG_BGZ <- switch(OUTCOME_ROLE,
                 primary           = cfg$processed$finngen_primary,
                 sensitivity       = cfg$processed$finngen_sensitivity,
                 hard_endpoint     = cfg$processed$finngen_hard_endpoint,
                 parodon_oper      = cfg$processed$finngen_parodon_oper,
                 parodon_oper_meta = cfg$processed$meta_parodon_oper)
ENDPOINT_LABEL <- switch(OUTCOME_ROLE,
                         primary           = cfg$data$gwas$finngen_r12$primary$label,
                         sensitivity       = cfg$data$gwas$finngen_r12$sensitivity$label,
                         hard_endpoint     = cfg$data$gwas$finngen_r12$hard_endpoint$label,
                         parodon_oper      = cfg$data$gwas$finngen_r12$parodon_oper$label,
                         parodon_oper_meta = cfg$data$gwas$finngen_r12$parodon_oper_meta$label)
stopifnot(file.exists(FG_BGZ))

cat(sprintf("=== pQTL MR: outcome [%s] %s ===\n", OUTCOME_ROLE, ENDPOINT_LABEL))
cat(sprintf("FinnGen tabix: %s\n", FG_BGZ))

# --- Load pQTL instruments ---
pq_path <- cfg$data$pqtl$ukb_ppp$clumped_001
pq <- fread(pq_path)
setnames(pq, c("SNP","Chr","BP","A1","A2","Freq","Gene","b","SE","p","UniProt","ensembl_id","gene_start","gene_end"))
pq[, Chr := as.character(Chr)]
pq <- pq[!is.na(b) & !is.na(SE) & SE > 0]
pq[, F_stat := (b / SE)^2]
cat(sprintf("pQTL rows: %d across %d genes  (median F=%.0f)\n",
            nrow(pq), uniqueN(pq$Gene), median(pq$F_stat)))

# --- FinnGen tabix helper ---
query_fg <- function(chr, pos_lo, pos_hi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), pos_lo, pos_hi)
  txt <- tryCatch(system2(TABIX, c(FG_BGZ, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt,
        col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

# --- Per-gene MR ---
mr_one <- function(sub) {
  gene <- sub$Gene[1]; chr <- sub$Chr[1]
  pos_lo <- min(sub$BP) - 1; pos_hi <- max(sub$BP) + 1
  fg <- query_fg(chr, pos_lo, pos_hi)
  if (is.null(fg) || !nrow(fg)) return(NULL)
  j <- merge(sub[, .(SNP, Chr, BP, A1, A2, Freq, b_exp = b, se_exp = SE, p_exp = p)],
             fg[, .(SNP, fg_ea = effect_allele, fg_oa = other_allele,
                    fg_eaf = eaf, fg_b = beta, fg_se = se, fg_p = pval, fg_N = N)],
             by = "SNP")
  if (!nrow(j)) return(NULL)
  j[, flip := toupper(fg_ea) != toupper(A1)]
  j[(flip), `:=`(fg_b = -fg_b, fg_eaf = 1 - fg_eaf, fg_ea = A1, fg_oa = A2)]
  j <- j[toupper(fg_ea) == toupper(A1) & toupper(fg_oa) == toupper(A2)]
  if (!nrow(j)) return(NULL)
  n_iv <- nrow(j)

  if (n_iv == 1) {
    b_mr  <- j$fg_b / j$b_exp
    se_mr <- sqrt(j$fg_se^2 / j$b_exp^2 + (j$fg_b^2 * j$se_exp^2) / j$b_exp^4)
    meth  <- "Wald"
  } else {
    w     <- 1 / (j$fg_se^2)
    b_mr  <- sum((j$fg_b / j$b_exp) * w * j$b_exp^2) / sum(w * j$b_exp^2)
    se_mr <- sqrt(1 / sum(w * j$b_exp^2))
    meth  <- "IVW"
  }
  p_mr <- 2 * pnorm(-abs(b_mr / se_mr))
  data.table(gene = gene, n_iv = n_iv, method = meth,
             b = b_mr, se = se_mr, pval = p_mr,
             OR = exp(b_mr), OR_lo = exp(b_mr - 1.96*se_mr),
             OR_hi = exp(b_mr + 1.96*se_mr),
             top_rsid = j[which.min(p_exp), SNP],
             top_bp_hg38 = j[which.min(p_exp), BP])
}

# --- Iterate across all proteins ---
genes <- unique(pq$Gene)
all_res <- vector("list", length(genes))
for (i in seq_along(genes)) {
  sub <- pq[Gene == genes[i]]
  all_res[[i]] <- mr_one(sub)
  if (i %% 200 == 0) cat(sprintf("  [%d/%d]\n", i, length(genes)))
}
res <- rbindlist(all_res, fill = TRUE)
res[, outcome_role := OUTCOME_ROLE]
res[, outcome_label := ENDPOINT_LABEL]
cat(sprintf("\n[%s] %d gene results\n", OUTCOME_ROLE, nrow(res)))

# Bonferroni
n_g <- uniqueN(res$gene); a <- 0.05 / n_g
cat(sprintf("  Bonferroni (0.05/%d = %.2e): %d sig\n", n_g, a, sum(res$pval < a, na.rm = TRUE)))
cat(sprintf("  FDR 0.05: %d\n", sum(p.adjust(res$pval, "BH") < 0.05, na.rm = TRUE)))

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
out_tsv <- sprintf("results/tables/mr_pqtl_ukbppp_%s.tsv", OUTCOME_ROLE)
fwrite(res, out_tsv, sep = "\t")
cat(sprintf("Saved: %s\n", out_tsv))

cat("\nTop 20 by p:\n")
print(head(res[order(pval)], 20)[, .(gene, n_iv, method,
  b = signif(b,3), p = signif(pval,2),
  OR = signif(OR,3), OR_lo = signif(OR_lo,3), OR_hi = signif(OR_hi,3))])
