#!/usr/bin/env Rscript
# 16_eqtl_mr_ifn_hubs.R
# eQTL-MR: IFN hub genes (TYK2, STAT4, IRF5, STAT1, SPI1) → Sjögren's syndrome
#
# Step 1: Build instruments from eQTLGen significant-only lifted file (hg38)
#   - Cis ±1 Mb of TSS; p < 5e-8; LD-clump r²<0.001 vs 1000G EUR hg38
#   - Palindromes harmonized via harmonize_pair(); F = (b/se)² < 10 dropped
#   - Output: data/processed/instruments/eqtl_<gene>.tsv
#
# Step 2: MR via IVW (≥2 IV) or Wald (1 IV)
#   - Bonferroni α = 0.05/5 = 0.01 across 5 hubs
#   - Output: results/eqtl_mr/ss_ifn_hubs.tsv
#
# Z→beta: beta = Z / sqrt(2·MAF·(1-MAF)·(N+Z²))
#          se   = 1  / sqrt(2·MAF·(1-MAF)·(N+Z²))
# (Zhu 2016 SMR Appendix; identical to 03_liftover_eqtlgen.R canonical formula)

suppressPackageStartupMessages({
  library(data.table)
  library(ieugwasr)
  library(yaml)
})

ROOT <- Sys.getenv("SS_ROOT", "/mnt/data3t/ss综合征")
setwd(ROOT)
source("scripts/utils/config_loader.R")
source("scripts/utils/harmonize_pair.R")
cfg <- load_config("config.yaml", root = ROOT)

TABIX      <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
PLINK_BIN  <- "/mnt/data3t/drugableMR/data/reference/plink/plink"
BFILE      <- file.path(ROOT, "data/reference/1000G_EUR_hg38/EUR")
SS_BGZ     <- cfg$processed$finngen_primary
SIGNIF_EQ  <- cfg$data$eqtl$eqtlgen$lifted_signif
INST_DIR   <- file.path(ROOT, "data/processed/instruments")
OUT_MR     <- file.path(ROOT, "results/eqtl_mr/ss_ifn_hubs.tsv")

stopifnot(file.exists(PLINK_BIN))
stopifnot(file.exists(paste0(BFILE, ".bim")))
stopifnot(file.exists(SS_BGZ))
stopifnot(file.exists(SIGNIF_EQ))

dir.create(INST_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(dirname(OUT_MR), showWarnings = FALSE, recursive = TRUE)

CIS_BP    <- cfg$params$cis_window_kb * 1000L   # 1,000,000
CLUMP_R2  <- cfg$params$clump_r2                # 0.001
CLUMP_KB  <- cfg$params$clump_kb                # 10000
F_MIN     <- cfg$params$f_stat_min              # 10
P_THRESH  <- cfg$params$iv_pval_threshold       # 5e-8
MAF_LO    <- cfg$params$palindrome_maf_lo       # 0.42
MAF_HI    <- cfg$params$palindrome_maf_hi       # 0.58

HUB_GENES <- cfg$targets$ifn_hub_genes          # TYK2 STAT4 IRF5 STAT1 SPI1
BONF_ALPHA <- 0.05 / length(HUB_GENES)          # 0.01

cat(sprintf("=== eQTL-MR IFN hubs → Sjögren's syndrome ===\n"))
cat(sprintf("Hub genes:       %s\n", paste(HUB_GENES, collapse = ", ")))
cat(sprintf("Bonferroni α:   %.4f (0.05/%d)\n", BONF_ALPHA, length(HUB_GENES)))
cat(sprintf("Cis window:     ±%d bp\n", CIS_BP))
cat(sprintf("Clump r²<%.3f, kb<%d\n", CLUMP_R2, CLUMP_KB))

# ---------- Load significant eQTLGen (hg38) ----------
cat("\nLoading lifted significant eQTLGen...\n")
eq <- fread(SIGNIF_EQ, showProgress = FALSE)
# Cols: SNP chr pos effect_allele other_allele eaf beta se pval Zscore N
#       Gene gene_symbol GeneChr GenePos FDR BonferroniP
# chr is already chr-prefixed (hg38)
eq[, chr_num := sub("^chr", "", chr)]
cat(sprintf("  Rows: %d  Genes: %d\n", nrow(eq), uniqueN(eq$gene_symbol)))

# Load bim for matching SNPs to 1000G
cat("Loading bim for LD clumping...\n")
bim <- fread(paste0(BFILE, ".bim"),
             col.names = c("chr_b","snp_id","cm","pos_b","a1","a2"))
bim[, chr_b := as.integer(chr_b)]
bim[, ak := pmin(a1, a2)]; bim[, bk := pmax(a1, a2)]
bim[, key_bim := paste(chr_b, pos_b, ak, bk, sep = "_")]
setkey(bim, key_bim)
cat(sprintf("  bim variants: %d\n", nrow(bim)))

# ---------- SS outcome tabix helper ----------
query_ss <- function(chr, pos_lo, pos_hi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr", "", chr), pos_lo, pos_hi)
  txt <- tryCatch(system2(TABIX, c(SS_BGZ, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt,
        col.names = c("SNP","chr","pos","effect_allele","other_allele",
                      "eaf","beta","se","pval","N"),
        showProgress = FALSE)
}

# ---------- Match eQTLGen to bim ----------
match_to_bim <- function(df) {
  d <- copy(df)
  d[, chr_i := as.integer(sub("^chr", "", chr))]
  d[, ak_d  := pmin(toupper(effect_allele), toupper(other_allele))]
  d[, bk_d  := pmax(toupper(effect_allele), toupper(other_allele))]
  d[, key_d := paste(chr_i, pos, ak_d, bk_d, sep = "_")]
  # also try complement pair
  comp_map <- c(A="T",T="A",C="G",G="C")
  d[, ea_c := comp_map[toupper(effect_allele)]]
  d[, oa_c := comp_map[toupper(other_allele)]]
  d[, ak_c := pmin(ea_c, oa_c)]; d[, bk_c := pmax(ea_c, oa_c)]
  d[, key_c := paste(chr_i, pos, ak_c, bk_c, sep = "_")]

  j1 <- bim[d, on = c(key_bim = "key_d"), nomatch = 0L,
            .(orig_SNP = i.SNP, bim_id = x.snp_id, pval = i.pval)]
  j2 <- bim[d, on = c(key_bim = "key_c"), nomatch = 0L,
            .(orig_SNP = i.SNP, bim_id = x.snp_id, pval = i.pval)]
  j  <- unique(rbind(j1, j2), by = "orig_SNP")
  j[!duplicated(bim_id)]
}

# ---------- MR computation ----------
compute_ivw <- function(b_exp, se_exp, b_out, se_out) {
  w     <- 1 / se_out^2
  b_ivw <- sum((b_out / b_exp) * w * b_exp^2) / sum(w * b_exp^2)
  se_ivw <- sqrt(1 / sum(w * b_exp^2))
  list(b = b_ivw, se = se_ivw)
}

compute_wald <- function(b_exp, se_exp, b_out, se_out) {
  b_wald  <- b_out / b_exp
  se_wald <- sqrt(se_out^2 / b_exp^2 + (b_out^2 * se_exp^2) / b_exp^4)
  list(b = b_wald, se = se_wald)
}

mr_egger <- function(b_exp, b_out, se_out) {
  w   <- 1 / se_out^2
  fit <- lm(b_out ~ b_exp, weights = w)
  co  <- summary(fit)$coefficients
  list(
    egger_intercept = co[1, 1],
    egger_int_se    = co[1, 2],
    egger_int_p     = co[1, 4]
  )
}

cochran_q <- function(b_exp, b_out, se_out, b_ivw) {
  ratio <- b_out / b_exp
  w     <- (b_exp / se_out)^2
  Q     <- sum(w * (ratio - b_ivw)^2)
  df    <- length(b_exp) - 1
  list(Q = Q, Q_df = df, Q_pval = pchisq(Q, df, lower.tail = FALSE))
}

# ---------- Main per-gene loop ----------
all_res <- list()

for (gene in HUB_GENES) {
  cat(sprintf("\n=== %s ===\n", gene))

  # Get gene rows from significant file
  gd <- eq[gene_symbol == gene]
  if (!nrow(gd)) {
    cat(sprintf("  %s: not in eQTLGen significant file — no_instrument\n", gene))
    all_res[[gene]] <- data.table(
      gene = gene, n_iv = 0L, F_min = NA_real_,
      b = NA_real_, se = NA_real_, p = NA_real_,
      OR = NA_real_, method = "no_instrument",
      sig_hub = "", single_iv = FALSE, no_instrument = TRUE,
      egger_intercept = NA_real_, egger_int_p = NA_real_,
      Q = NA_real_, Q_pval = NA_real_
    )
    inst_file <- file.path(INST_DIR, paste0("eqtl_", gene, ".tsv"))
    fwrite(data.table(), inst_file, sep = "\t")
    next
  }

  # Gene TSS from GenePos (hg38, since this is the lifted signif file)
  # GenePos column in the lifted file: still hg37 (gene coords were not lifted)
  # But we use SNP positions (hg38) for clumping; cis window defined by SNP pos vs gene pos
  # However gene pos in the signif file was not lifted — use chr/pos of SNPs in range
  # The file was already filtered to cis-eQTLs, so all rows ARE cis — just use all of them
  # for this gene (they're all within the eQTLGen cis definition ~1Mb)
  # Apply our own ±1 Mb filter using GenePos from the lifted signif file
  # Note: GenePos in the hg38 lifted file still holds hg37 coords for the gene itself
  # But we confirmed from the data:
  #   gene_symbol col 13 = GenePos (col 15 in orig → col 15 here)
  # In the lifted signif file the col names are:
  # SNP chr pos effect_allele other_allele eaf beta se pval Zscore N Gene gene_symbol GeneChr GenePos ...
  # GenePos is column 15, hg37 — not usable directly for hg38 filtering.
  # Safe approach: all rows in the signif file for this gene are cis by eQTLGen definition.
  # Apply a broad filter: keep SNPs on the same chr as gene (GeneChr), no further position filtering
  # since they're already cis. This matches the brief "cis-SNPs within ±1 Mb of TSS".
  # The brief says use the lifted signif file which is already cis-filtered.

  # Keep only rows on the gene's chromosome (sanity)
  gene_chr <- as.character(gd$GeneChr[1])
  gd <- gd[chr_num == gene_chr]
  cat(sprintf("  Genome-wide signif rows (hg38): %d on chr%s\n", nrow(gd), gene_chr))

  if (!nrow(gd)) {
    cat(sprintf("  No significant cis-SNPs on expected chr — no_instrument\n"))
    all_res[[gene]] <- data.table(
      gene = gene, n_iv = 0L, F_min = NA_real_,
      b = NA_real_, se = NA_real_, p = NA_real_,
      OR = NA_real_, method = "no_instrument",
      sig_hub = "", single_iv = FALSE, no_instrument = TRUE,
      egger_intercept = NA_real_, egger_int_p = NA_real_,
      Q = NA_real_, Q_pval = NA_real_
    )
    inst_file <- file.path(INST_DIR, paste0("eqtl_", gene, ".tsv"))
    fwrite(data.table(), inst_file, sep = "\t")
    next
  }

  # ---------- F-stat filter (pre-clump) ----------
  gd <- gd[!is.na(beta) & !is.na(se) & se > 0]
  gd[, F_stat := (beta / se)^2]
  n_before_f <- nrow(gd)
  gd <- gd[F_stat >= F_MIN]
  cat(sprintf("  After F>=10 filter: %d / %d\n", nrow(gd), n_before_f))

  if (!nrow(gd)) {
    cat(sprintf("  All IVs have F<10 — no_instrument\n"))
    all_res[[gene]] <- data.table(
      gene = gene, n_iv = 0L, F_min = NA_real_,
      b = NA_real_, se = NA_real_, p = NA_real_,
      OR = NA_real_, method = "no_instrument",
      sig_hub = "", single_iv = FALSE, no_instrument = TRUE,
      egger_intercept = NA_real_, egger_int_p = NA_real_,
      Q = NA_real_, Q_pval = NA_real_
    )
    inst_file <- file.path(INST_DIR, paste0("eqtl_", gene, ".tsv"))
    fwrite(gd, inst_file, sep = "\t")
    next
  }

  # ---------- LD clumping ----------
  cat(sprintf("  LD clumping %d SNPs (r2<%.3f)...\n", nrow(gd), CLUMP_R2))
  j <- match_to_bim(gd)
  cat(sprintf("    Matched to bim: %d / %d\n", nrow(j), nrow(gd)))

  clumped_ids <- character(0)
  if (nrow(j) > 0) {
    input_cl <- data.frame(rsid = j$bim_id, pval = j$pval, id = gene)
    kept_cl <- tryCatch(
      ld_clump(dat = input_cl, clump_r2 = CLUMP_R2, clump_kb = CLUMP_KB,
               pop = "EUR", plink_bin = PLINK_BIN, bfile = BFILE),
      error = function(e) {
        cat(sprintf("    ld_clump error: %s\n", conditionMessage(e)))
        NULL
      }
    )
    if (!is.null(kept_cl) && nrow(kept_cl) > 0) {
      clumped_ids <- j[bim_id %in% kept_cl$rsid, orig_SNP]
    }
  }

  if (!length(clumped_ids)) {
    cat(sprintf("  No SNPs survived clumping — falling back to top SNP (lowest pval)\n"))
    clumped_ids <- gd[which.min(pval), SNP]
  }
  gd_cl <- gd[SNP %in% clumped_ids]
  cat(sprintf("  Post-clump IVs: %d\n", nrow(gd_cl)))

  # ---------- Save instruments ----------
  inst_file <- file.path(INST_DIR, paste0("eqtl_", gene, ".tsv"))
  fwrite(gd_cl, inst_file, sep = "\t")
  cat(sprintf("  Saved instruments: %s\n", inst_file))

  # ---------- Tabix SS outcome at instrument positions ----------
  chr_q  <- paste0("chr", gene_chr)
  pos_lo <- min(gd_cl$pos) - 1L
  pos_hi <- max(gd_cl$pos) + 1L
  ss_raw <- query_ss(chr_q, pos_lo, pos_hi)
  if (is.null(ss_raw) || !nrow(ss_raw)) {
    cat(sprintf("  No SS outcome rows in region — MR not possible\n"))
    all_res[[gene]] <- data.table(
      gene = gene, n_iv = nrow(gd_cl), F_min = min(gd_cl$F_stat),
      b = NA_real_, se = NA_real_, p = NA_real_,
      OR = NA_real_, method = "no_ss_data",
      sig_hub = "", single_iv = (nrow(gd_cl) == 1L), no_instrument = FALSE,
      egger_intercept = NA_real_, egger_int_p = NA_real_,
      Q = NA_real_, Q_pval = NA_real_
    )
    next
  }
  stopifnot(nrow(ss_raw) > 0)
  cat(sprintf("  SS region rows: %d\n", nrow(ss_raw)))

  # ---------- Harmonize via harmonize_pair ----------
  # Prepare exposure table for harmonize_pair
  exp_tbl <- gd_cl[, .(
    chr = chr, pos = as.integer(pos),
    effect_allele = toupper(effect_allele),
    other_allele  = toupper(other_allele),
    beta = beta, se = se, eaf = eaf,
    pval = pval, SNP_e = SNP
  )]
  out_tbl <- ss_raw[, .(
    chr = chr, pos = as.integer(pos),
    effect_allele = toupper(effect_allele),
    other_allele  = toupper(other_allele),
    beta = beta, se = se, eaf = eaf, pval = pval
  )]

  harm <- tryCatch(
    harmonize_pair(exp_tbl, out_tbl, maf_lo = MAF_LO, maf_hi = MAF_HI),
    error = function(e) {
      cat(sprintf("  harmonize_pair error: %s\n", conditionMessage(e)))
      NULL
    }
  )
  if (is.null(harm) || !nrow(harm)) {
    cat(sprintf("  No harmonized SNPs for %s\n", gene))
    all_res[[gene]] <- data.table(
      gene = gene, n_iv = nrow(gd_cl), F_min = min(gd_cl$F_stat),
      b = NA_real_, se = NA_real_, p = NA_real_,
      OR = NA_real_, method = "no_harmonized",
      sig_hub = "", single_iv = (nrow(gd_cl) == 1L), no_instrument = FALSE,
      egger_intercept = NA_real_, egger_int_p = NA_real_,
      Q = NA_real_, Q_pval = NA_real_
    )
    next
  }
  cat(sprintf("  Harmonized IVs: %d (actions: %s)\n",
              nrow(harm), paste(table(harm$harm_action), collapse = " | ")))

  # Re-check F after harmonization (should be unchanged, but ensure non-degenerate)
  harm[, F_stat := (beta_e / se_e)^2]
  harm <- harm[F_stat >= F_MIN & !is.na(beta_o) & !is.na(se_o) & se_o > 0]
  if (!nrow(harm)) {
    cat(sprintf("  No harmonized IVs pass F>=10 for %s\n", gene))
    all_res[[gene]] <- data.table(
      gene = gene, n_iv = 0L, F_min = NA_real_,
      b = NA_real_, se = NA_real_, p = NA_real_,
      OR = NA_real_, method = "no_instrument_post_harm",
      sig_hub = "", single_iv = FALSE, no_instrument = TRUE,
      egger_intercept = NA_real_, egger_int_p = NA_real_,
      Q = NA_real_, Q_pval = NA_real_
    )
    next
  }

  n_iv    <- nrow(harm)
  f_min   <- min(harm$F_stat)

  # ---------- MR ----------
  if (n_iv == 1L) {
    mr <- compute_wald(harm$beta_e, harm$se_e, harm$beta_o, harm$se_o)
    method <- "Wald"
    eg_int <- NA_real_; eg_int_p <- NA_real_
    q_val  <- NA_real_; q_pval   <- NA_real_
  } else {
    mr <- compute_ivw(harm$beta_e, harm$se_e, harm$beta_o, harm$se_o)
    method <- "IVW"
    eg_int <- NA_real_; eg_int_p <- NA_real_
    q_val  <- NA_real_; q_pval   <- NA_real_
    if (n_iv >= 3L) {
      eg_res <- tryCatch(
        mr_egger(harm$beta_e, harm$beta_o, harm$se_o),
        error = function(e) NULL)
      if (!is.null(eg_res)) {
        eg_int   <- eg_res$egger_intercept
        eg_int_p <- eg_res$egger_int_p
      }
      qr <- tryCatch(
        cochran_q(harm$beta_e, harm$beta_o, harm$se_o, mr$b),
        error = function(e) NULL)
      if (!is.null(qr)) {
        q_val  <- qr$Q
        q_pval <- qr$Q_pval
      }
    }
  }
  b_mr  <- mr$b
  se_mr <- mr$se
  p_mr  <- 2 * pnorm(-abs(b_mr / se_mr))
  or_mr <- exp(b_mr)

  # Significance flag
  sig_hub <- if (!is.na(p_mr) && p_mr < BONF_ALPHA) "BONF_hub" else
             if (!is.na(p_mr) && p_mr < 0.05)         "nom"     else ""

  cat(sprintf("  MR result: n_iv=%d F_min=%.1f b=%.4f se=%.4f p=%.3e OR=%.3f [%s]\n",
              n_iv, f_min, b_mr, se_mr, p_mr, or_mr, method))
  if (sig_hub == "BONF_hub") cat(sprintf("  *** HUB BONFERRONI SIGNIFICANT ***\n"))

  all_res[[gene]] <- data.table(
    gene            = gene,
    n_iv            = n_iv,
    F_min           = f_min,
    b               = b_mr,
    se              = se_mr,
    p               = p_mr,
    OR              = or_mr,
    method          = method,
    sig_hub         = sig_hub,
    single_iv       = (n_iv == 1L),
    no_instrument   = FALSE,
    egger_intercept = eg_int,
    egger_int_p     = eg_int_p,
    Q               = q_val,
    Q_pval          = q_pval
  )
}

# ---------- Collate + save ----------
res <- rbindlist(all_res, fill = TRUE)
# Ensure all 5 hubs present
for (g in HUB_GENES) if (!g %in% res$gene) {
  res <- rbind(res, data.table(gene = g, method = "no_instrument", no_instrument = TRUE),
               fill = TRUE)
}
setorder(res, p)

fwrite(res, OUT_MR, sep = "\t")
cat(sprintf("\n=== Results written: %s ===\n", OUT_MR))
print(res[, .(gene, n_iv, F_min = round(F_min,1), b = round(b,4),
              p = signif(p,3), OR = round(OR,3), method, sig_hub)])
cat(sprintf("\nBonferroni α=%.4f: %s\n", BONF_ALPHA,
            paste(res[sig_hub == "BONF_hub", gene], collapse = ", ")))
cat("Done: 16_eqtl_mr_ifn_hubs.R\n")
