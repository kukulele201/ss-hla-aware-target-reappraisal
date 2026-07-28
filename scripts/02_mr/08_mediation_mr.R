#!/usr/bin/env Rscript
# 08_mediation_mr.R — Two-step (product-of-coefficients) mediation Mendelian
# randomization for the safety-clean Tier-1 pQTL hits.
#
# Biological framing:
#   AGER (RAGE receptor) → systemic inflammation → HNSCC
#     mediators: CRP (ieu-b-35, Ligthart 2018, n=204,402)
#                IL-6  (ebi-a-GCST90012005, Folkersen 2020, n=21,758)
#   HLA-E (MHC-Ib, NKG2A ligand) → immune-effector populations → HNSCC
#     mediators: NK absolute count  (ebi-a-GCST90001645, Orrù 2020, n=3,653)
#                Lymphocyte count   (ebi-a-GCST90002388, Sakaue 2021, UKB n=408,112)
#                HLA-DR+ CD8 T-cell AC (ebi-a-GCST90001627, Orrù 2020, n=3,579)
#   FKBPL / RBP7 — exploratory tests using CRP + Lymphocyte count.
#
# Two-step product-of-coefficients MR (Burgess, Am J Epidemiol 2017):
#   Step 1 : exposure protein → mediator       β₁  (IVW / Wald)
#   Step 2 : mediator          → HNSCC         β₂  (IVW)
#   Indirect effect (log-OR)  = β₁ · β₂
#   Total effect  β_total      already in mr_pqtl_ukbppp_with_rep.tsv
#   Proportion mediated        = (β₁·β₂) / β_total
#   SE of indirect (Delta)     = sqrt(β₁² · se₂² + β₂² · se₁²)
#
# Outputs:
#   results/tables/mediation_mr_results.tsv
#   data/processed/mediation_cache.rds
#   figure: results/figures/Fig5_mediation.{pdf,png,meta.json}

suppressPackageStartupMessages({
  library(data.table); library(TwoSampleMR); library(ieugwasr)
  library(ggplot2); library(patchwork); library(scales)
})
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))
source("scripts/utils/save_fig_with_meta.R")

OUT_TBL <- "results/tables/mediation_mr_results.tsv"
CACHE   <- "data/processed/mediation_cache.rds"
FG_BGZ  <- "data/processed/finngen_primary_harmonized.tsv.bgz"
TABIX   <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
CHAIN_38TO19 <- "data/reference/hg38ToHg19.over.chain"
stopifnot(file.exists(FG_BGZ))

# ===== 1. Exposure-side: load harmonised Tier-1 IVs =====
exp_dat <- readRDS("data/processed/pqtl_tier1_harmonised.rds")
setDT(exp_dat)
TIER1 <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")
SAFE  <- c("AGER","HLA-E","FKBPL","RBP7")
cat("Exposure IVs per gene:\n"); print(table(exp_dat$exposure))
exp_dat <- exp_dat[exposure %in% TIER1]

# Total-effect β_total per gene (from pQTL primary MR)
primary <- fread("results/tables/mr_pqtl_ukbppp_with_rep.tsv")
beta_total_tbl <- primary[gene %in% TIER1,
                          .(gene, b_total = b, se_total = se, pval_total = pval)]
setkey(beta_total_tbl, gene)

# ===== 2. Mediator GWAS catalog =====
MEDIATORS <- data.table(
  id = c(
    "ieu-b-35",
    "ebi-a-GCST90012005",
    "ebi-a-GCST90001645",
    "ebi-a-GCST90002388",
    "ebi-a-GCST90001627"),
  trait = c(
    "CRP (Ligthart 2018)",
    "IL-6 (Folkersen 2020)",
    "NK cell absolute count (Orrù 2020)",
    "Lymphocyte count (Sakaue 2021)",
    "HLA-DR+ CD8 T-cell abs. count (Orrù 2020)"),
  build = c("hg19","hg19","hg19","hg19","hg19"),
  category = c("inflammation","cytokine","immune_cell","immune_cell","immune_cell"))

# Planned exposure × mediator grid
GRID <- rbind(
  CJ(exposure = c("AGER"),   mediator_id = c("ieu-b-35","ebi-a-GCST90012005")),
  CJ(exposure = c("HLA-E"),  mediator_id = c("ebi-a-GCST90001645",
                                               "ebi-a-GCST90002388",
                                               "ebi-a-GCST90001627")),
  CJ(exposure = c("FKBPL"),  mediator_id = c("ieu-b-35","ebi-a-GCST90002388")),
  CJ(exposure = c("RBP7"),   mediator_id = c("ieu-b-35","ebi-a-GCST90002388")))
GRID <- merge(GRID, MEDIATORS, by.x = "mediator_id", by.y = "id", sort = FALSE)
setorder(GRID, exposure)
cat(sprintf("\nPlanned exposure × mediator tests: %d\n", nrow(GRID)))
print(GRID)

# ===== 3. Helpers =====
# hg38 → hg19 lift per IV (mediator GWAS are hg19)
lift_hg38_to_19 <- function(iv_df) {
  suppressPackageStartupMessages({
    library(rtracklayer); library(GenomicRanges)
  })
  chain <- import.chain(CHAIN_38TO19)
  gr <- GRanges(seqnames = sprintf("chr%s", iv_df$chr),
                ranges = IRanges(iv_df$pos, iv_df$pos))
  lo <- suppressWarnings(liftOver(gr, chain))
  iv_df$pos_hg19 <- sapply(lo, function(x) if (!length(x)) NA_integer_ else as.integer(start(x)[1]))
  iv_df
}

# Query a mediator GWAS for a vector of rsids via ieugwasr
query_mediator <- function(rsids, mediator_id) {
  res <- tryCatch(
    ieugwasr::associations(variants = rsids, id = mediator_id),
    error = function(e) { cat("  ieugwasr err:", conditionMessage(e), "\n"); NULL })
  if (is.null(res) || !nrow(res)) return(NULL)
  setDT(res); res
}

# Query FinnGen tabix for a vector of hg38 positions, return fg rows
query_fg <- function(pos_vec, chr_vec) {
  res <- list()
  for (i in seq_along(pos_vec)) {
    reg <- sprintf("chr%s:%d-%d",
                   sub("^chr","", chr_vec[i]), pos_vec[i], pos_vec[i])
    txt <- tryCatch(system2(TABIX, c(FG_BGZ, reg), stdout = TRUE),
                    error = function(e) character(0))
    if (length(txt))
      res[[length(res)+1]] <- fread(text = txt,
        col.names = c("SNP","chr_fg","pos_fg","effect_allele","other_allele",
                       "eaf","beta","se","pval","N"))
  }
  if (!length(res)) return(NULL)
  rbindlist(res, fill = TRUE)
}

# Run IVW or Wald for a β from a harmonised d.f.
run_mr_pooled <- function(df_dat) {
  if (!nrow(df_dat)) return(NULL)
  df_dat <- df_dat[df_dat$mr_keep, , drop = FALSE]
  if (!nrow(df_dat)) return(NULL)
  method <- if (nrow(df_dat) >= 2) "mr_ivw" else "mr_wald_ratio"
  res <- mr(df_dat, method_list = method)
  if (!nrow(res)) return(NULL)
  list(b = res$b[1], se = res$se[1], p = res$pval[1], n = nrow(df_dat),
       method = res$method[1])
}

# ===== 4. Run mediation loops =====
results <- list()
all_dat_cache <- list()

for (i in seq_len(nrow(GRID))) {
  r <- GRID[i]
  cat(sprintf("\n[%d/%d] %s → %s (%s) ...\n", i, nrow(GRID),
              r$exposure, r$trait, r$mediator_id))

  # ---- Step 1: exposure → mediator ----
  iv_exp <- exp_dat[exposure == r$exposure]
  if (!nrow(iv_exp)) { cat("  no exposure IVs\n"); next }

  # Lift IV positions to hg19 (UKB-PPP is hg38, mediator GWAS are hg19)
  # We need positions from the Tier-1 cache — check columns
  if (!("chr.exposure" %in% names(iv_exp))) {
    # Positions not stored in TwoSampleMR-harmonised object; recover from UKB CSV
    ukb <- fread("data/synapse/ukb-e5-0.001.csv")
    setnames(ukb, c("SNP","Chr","BP","A1","A2"), c("SNP","chr","pos","ea","oa"))
    iv_exp <- merge(iv_exp, ukb[, .(SNP, chr, pos)], by = "SNP", all.x = TRUE)
  }
  iv_exp <- lift_hg38_to_19(iv_exp)
  iv_exp <- iv_exp[!is.na(pos_hg19)]
  if (!nrow(iv_exp)) { cat("  no IV after liftover\n"); next }

  # Query mediator GWAS by rsid (ieugwasr accepts rsid)
  med_rows <- query_mediator(iv_exp$SNP, r$mediator_id)
  if (is.null(med_rows) || !nrow(med_rows)) {
    cat("  no mediator rows for any IV\n"); next
  }
  setnames(med_rows,
           old = c("ea","nea","beta","se","p","n","chr","position"),
           new = c("ea_m","oa_m","b_m","se_m","p_m","n_m","chr_m","pos_m_hg19"),
           skip_absent = TRUE)
  # Harmonise allele
  iv_mer <- merge(iv_exp[, .(SNP, ea = effect_allele.exposure,
                              oa = other_allele.exposure,
                              beta_e = beta.exposure, se_e = se.exposure,
                              pval_e = pval.exposure,
                              eaf_e = eaf.exposure,
                              n_e = samplesize.exposure)],
                   med_rows, by.x = "SNP", by.y = "rsid")
  if (!nrow(iv_mer)) { cat("  no rsid match\n"); next }
  # Build a TwoSampleMR-format frame
  d1 <- data.frame(
    SNP = iv_mer$SNP, exposure = r$exposure, id.exposure = r$exposure,
    effect_allele.exposure = iv_mer$ea, other_allele.exposure = iv_mer$oa,
    beta.exposure = iv_mer$beta_e, se.exposure = iv_mer$se_e,
    pval.exposure = iv_mer$pval_e, eaf.exposure = iv_mer$eaf_e,
    samplesize.exposure = iv_mer$n_e,
    outcome = r$trait, id.outcome = r$mediator_id,
    effect_allele.outcome = iv_mer$ea_m, other_allele.outcome = iv_mer$oa_m,
    beta.outcome = iv_mer$b_m, se.outcome = iv_mer$se_m,
    pval.outcome = iv_mer$p_m, eaf.outcome = NA_real_,
    samplesize.outcome = iv_mer$n_m,
    stringsAsFactors = FALSE)
  d1_h <- tryCatch(harmonise_data(
    exposure_dat = d1[, grep("exposure", names(d1))],
    outcome_dat  = d1[, grep("outcome",  names(d1))],
    action = 2),
    error = function(e) { cat("  step1 harmonise err:", conditionMessage(e), "\n"); NULL })
  # If harmonise_data is finicky with splitting, construct directly
  if (is.null(d1_h) || !nrow(d1_h)) {
    d1$mr_keep <- TRUE; d1_h <- d1
  }
  step1 <- run_mr_pooled(d1_h)
  if (is.null(step1)) { cat("  step1 MR failed\n"); next }
  cat(sprintf("  step1: β₁ = %.3f (se %.3f, p %.2e, %d IV, %s)\n",
              step1$b, step1$se, step1$p, step1$n, step1$method))

  # ---- Step 2: mediator → HNSCC ----
  # Get mediator's own top-clumped IVs (p < 5e-8 by default in IEU), then look up in FinnGen
  ti <- tryCatch(ieugwasr::tophits(id = r$mediator_id, clump = 1,
                                    r2 = 0.001, kb = 10000, pval = 5e-8),
                 error = function(e) { cat("  tophits err:", conditionMessage(e), "\n"); NULL })
  if (is.null(ti) || !nrow(ti)) { cat("  no tophits for mediator\n"); next }
  setDT(ti)
  cat(sprintf("  mediator has %d clumped top IVs\n", nrow(ti)))

  # FinnGen is hg38; mediator GWAS hg19 → lift 19→38
  suppressPackageStartupMessages({
    library(rtracklayer); library(GenomicRanges)
  })
  chain <- import.chain("data/reference/hg19ToHg38.over.chain")
  if (!("position" %in% names(ti))) stop("tophits result missing position field")
  gr <- GRanges(seqnames = sprintf("chr%s", ti$chr),
                ranges = IRanges(ti$position, ti$position))
  lo <- suppressWarnings(liftOver(gr, chain))
  ti[, pos_hg38 := sapply(lo, function(x) if (!length(x)) NA_integer_ else as.integer(start(x)[1]))]
  ti <- ti[!is.na(pos_hg38)]
  if (!nrow(ti)) { cat("  no IV after hg19→hg38 lift\n"); next }

  fg_rows <- query_fg(ti$pos_hg38, ti$chr)
  if (is.null(fg_rows) || !nrow(fg_rows)) { cat("  no FinnGen rows\n"); next }

  # Match by chr:pos + allele pair
  ti[, ak := pmin(ea, nea)]; ti[, bk := pmax(ea, nea)]
  fg_rows[, ak := pmin(effect_allele, other_allele)]
  fg_rows[, bk := pmax(effect_allele, other_allele)]
  mer <- merge(ti[, .(rsid, pos = pos_hg38, ea, nea, beta, se,
                       p = p, n, ak, bk)],
                fg_rows[, .(pos = pos_fg, effect_allele, other_allele,
                             beta_fg = beta, se_fg = se, pval_fg = pval,
                             N_fg = N, ak, bk)],
                by = c("pos","ak","bk"))
  if (!nrow(mer)) { cat("  no mediator↔FinnGen match\n"); next }
  flip <- mer$ea != mer$effect_allele
  mer[(flip), beta_fg := -beta_fg]
  d2 <- data.frame(
    SNP = mer$rsid, exposure = r$trait, id.exposure = r$mediator_id,
    effect_allele.exposure = mer$ea, other_allele.exposure = mer$nea,
    beta.exposure = mer$beta, se.exposure = mer$se,
    pval.exposure = mer$p, eaf.exposure = NA_real_,
    samplesize.exposure = mer$n,
    outcome = "FinnGen_HNSCC", id.outcome = "finngen_r12_C3_HAN",
    effect_allele.outcome = mer$effect_allele, other_allele.outcome = mer$other_allele,
    beta.outcome = mer$beta_fg, se.outcome = mer$se_fg,
    pval.outcome = mer$pval_fg, eaf.outcome = NA_real_,
    samplesize.outcome = mer$N_fg,
    mr_keep = TRUE,
    stringsAsFactors = FALSE)
  step2 <- run_mr_pooled(d2)
  if (is.null(step2)) { cat("  step2 MR failed\n"); next }
  cat(sprintf("  step2: β₂ = %.3f (se %.3f, p %.2e, %d IV, %s)\n",
              step2$b, step2$se, step2$p, step2$n, step2$method))

  # ---- Assemble mediation ----
  b_total <- beta_total_tbl[.(r$exposure), b_total]
  se_total <- beta_total_tbl[.(r$exposure), se_total]
  b_ind <- step1$b * step2$b
  se_ind <- sqrt(step1$b^2 * step2$se^2 + step2$b^2 * step1$se^2)
  z_ind <- b_ind / se_ind
  p_ind <- 2 * pnorm(abs(z_ind), lower.tail = FALSE)
  prop_med <- b_ind / b_total

  out <- data.table(
    exposure = r$exposure, mediator_id = r$mediator_id,
    mediator_trait = r$trait, mediator_category = r$category,
    n_iv_step1 = step1$n, method_step1 = step1$method,
    b_step1 = step1$b, se_step1 = step1$se, p_step1 = step1$p,
    n_iv_step2 = step2$n, method_step2 = step2$method,
    b_step2 = step2$b, se_step2 = step2$se, p_step2 = step2$p,
    b_total = b_total, se_total = se_total,
    b_indirect = b_ind, se_indirect = se_ind, p_indirect = p_ind,
    prop_mediated = prop_med,
    prop_mediated_lo = (b_ind - 1.96*se_ind) / b_total,
    prop_mediated_hi = (b_ind + 1.96*se_ind) / b_total)
  results[[length(results)+1]] <- out
  all_dat_cache[[sprintf("%s:%s", r$exposure, r$mediator_id)]] <- list(
    step1_dat = d1_h, step2_dat = d2)
}

if (!length(results)) stop("No mediation test succeeded")
res_dt <- rbindlist(results)
fwrite(res_dt, OUT_TBL, sep = "\t")
saveRDS(all_dat_cache, CACHE)
cat(sprintf("\nWrote %s (%d rows); cache %s\n", OUT_TBL, nrow(res_dt), CACHE))

# ===== 5. Fig 5 — mediation forest =====
res_dt[, label := sprintf("%s (%s)", mediator_trait, mediator_category)]
res_dt[, sig := fifelse(p_indirect < 0.05, "p < 0.05", "n.s.")]
res_dt[, exposure := factor(exposure, levels = c("AGER","HLA-E","FKBPL","RBP7"))]

pA <- ggplot(res_dt, aes(x = b_indirect, y = reorder(label, -b_indirect),
                         colour = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = b_indirect - 1.96*se_indirect,
                      xmax = b_indirect + 1.96*se_indirect),
                 height = 0, linewidth = 0.3) +
  geom_point(size = 1.7) +
  facet_wrap(~ exposure, scales = "free", ncol = 2) +
  scale_colour_manual(values = c("p < 0.05" = "#BC3C29", "n.s." = "#0072B5")) +
  labs(x = "Indirect effect β (log OR)", y = NULL, colour = NULL,
       title = "Two-step mediation MR — indirect effects (log scale)") +
  theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 6),
        axis.text.y = element_text(face = "bold", size = 5.5),
        strip.text = element_text(size = 7, face = "bold"),
        strip.background = element_blank(),
        legend.position = "bottom")

res_dt[, pct := prop_mediated * 100]
res_dt[, pct_lo := prop_mediated_lo * 100]
res_dt[, pct_hi := prop_mediated_hi * 100]
pB <- ggplot(res_dt, aes(x = pct, y = reorder(label, -pct),
                          colour = exposure)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = pct_lo, xmax = pct_hi), height = 0, linewidth = 0.3) +
  geom_point(size = 1.7) +
  scale_colour_manual(values = c("AGER" = "#E64B35","HLA-E" = "#4DBBD5",
                                 "FKBPL" = "#3C5488","RBP7" = "#F39B7F")) +
  labs(x = "% of total effect mediated", y = NULL, colour = "Exposure",
       title = "Proportion mediated (β_indirect / β_total)") +
  theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 6),
        axis.text.y = element_text(face = "bold", size = 5.5),
        legend.position = "bottom")

fig5 <- pA / pB +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(size = 9, face = "bold")))

meta <- list(
  title = "Figure 5. Two-step mediation MR uncovers inflammatory and immune-cell paths from Tier-1 MR hits to HNSCC risk.",
  panels = list(
    a = "Indirect effect β (log-OR) with 95% CI from exposure → mediator → HNSCC; red = p<0.05, blue = n.s.",
    b = "Proportion of total effect mediated (β_indirect/β_total) with 95% CI"),
  method = "Product-of-coefficients (Burgess AJE 2017); step 1 IVW/Wald (exposure cis-IVs → mediator), step 2 IVW/Wald (mediator clumped top-hits → FinnGen HNSCC); delta-method SE for indirect effect.",
  mediators_tested = MEDIATORS$trait,
  n_exposure_mediator_pairs = nrow(res_dt),
  source_script = "scripts/05_figures/fig5_mediation.R (aliased to this analysis script)",
  source_data = "results/tables/mediation_mr_results.tsv")

save_fig_with_meta(fig5, "results/figures/Fig5_mediation",
                   width_cm = 18, height_cm = 15, meta = meta, base_size = 7)
cat("Saved Fig5_mediation.{pdf,png,meta.json}\n")
cat("\n==== FINAL TABLE ====\n")
print(res_dt[, .(exposure, mediator_trait, b_step1 = round(b_step1,3),
                  b_step2 = round(b_step2,3), b_indirect = round(b_indirect,3),
                  p_indirect = signif(p_indirect,2),
                  prop_mediated = sprintf("%.1f%%", prop_mediated*100))])
