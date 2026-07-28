#!/usr/bin/env Rscript
# 04_gtex_tissue_concordance.R    (perio Stage A'-1)
#
# For each Tier-2 candidate (FGF2, SUSD1, TANK, FGR, DNMBP, TIMD4):
#   (a) DIRECTION CONCORDANCE: extract the gene's UKB-PPP cis-pQTL lead SNP(s),
#       look up the same SNP(s) in GTEx Minor_Salivary_Gland + Esophagus_Mucosa
#       signif eQTL set; report β-sign concordance + tissue eQTL p.
#   (b) EXPLORATORY coloc.abf using GTEx signif-only data (carries known signif-only
#       inflation bias — HNSCC HLA-DRB5 lesson; reported with explicit caveat).
#
# GTEx variant_id format: chrN_pos_ref_alt_b38   (already hg38, no liftover needed)
# GTEx slope = β of alt allele on expression.  pval_nominal, slope_se, maf provided.

suppressPackageStartupMessages({
  library(data.table); library(coloc); library(yaml)
})

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

# ---------------- Inputs ----------------
TIER2 <- c("FGF2","SUSD1","TANK","FGR","DNMBP","TIMD4")
TISSUES <- list(
  salivary = list(
    label   = "GTEx_Minor_Salivary_Gland",
    signif  = cfg$data$eqtl$gtex_v8$salivary_gland,
    egenes  = cfg$data$eqtl$gtex_v8$salivary_egenes,
    N       = cfg$data$eqtl$gtex_v8$N$salivary_gland
  ),
  esophagus = list(
    label   = "GTEx_Esophagus_Mucosa",
    signif  = cfg$data$eqtl$gtex_v8$esophagus_mucosa,
    egenes  = cfg$data$eqtl$gtex_v8$esophagus_egenes,
    N       = cfg$data$eqtl$gtex_v8$N$esophagus_mucosa
  )
)

ENDPOINTS <- list(
  primary = list(
    bgz   = cfg$processed$finngen_primary,
    Ncase = cfg$data$gwas$finngen_r12$primary$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$primary$n_controls
  ),
  sensitivity = list(
    bgz   = cfg$processed$finngen_sensitivity,
    Ncase = cfg$data$gwas$finngen_r12$sensitivity$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$sensitivity$n_controls
  ),
  hard_endpoint = list(
    bgz   = cfg$processed$finngen_hard_endpoint,
    Ncase = cfg$data$gwas$finngen_r12$hard_endpoint$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$hard_endpoint$n_controls
  )
)
for (r in names(ENDPOINTS)) {
  ENDPOINTS[[r]]$Nout <- ENDPOINTS[[r]]$Ncase + ENDPOINTS[[r]]$Nctrl
  ENDPOINTS[[r]]$Sout <- ENDPOINTS[[r]]$Ncase / ENDPOINTS[[r]]$Nout
}

# ---------------- Load UKB-PPP pQTL panel + Tier-2 lead SNPs ----------------
pq <- fread(cfg$data$pqtl$ukb_ppp$clumped_001)
setnames(pq, c("SNP","Chr","BP","A1","A2","Freq","Gene","b","SE","p","UniProt","ensembl_id","gene_start","gene_end"))
pq[, Chr := as.character(Chr)]
pq_t2 <- pq[Gene %in% TIER2]
cat(sprintf("UKB-PPP cis-pQTL IVs for Tier-2 (%d genes): %d SNPs\n",
            length(TIER2), nrow(pq_t2)))
print(pq_t2[, .N, by = Gene])

# ---------------- Load GTEx eGenes (gene_id ↔ gene_name) ----------------
gene_map <- list()
for (k in names(TISSUES)) {
  eg <- fread(TISSUES[[k]]$egenes, select = c("gene_id","gene_name"))
  gene_map[[k]] <- eg
  cat(sprintf("  %s eGenes: %d (Tier-2 in eGenes: %d)\n",
              TISSUES[[k]]$label, nrow(eg),
              sum(eg$gene_name %in% TIER2)))
}

# ---------------- Helpers ----------------
gtex_var_to_pos <- function(vid) {
  # chr1_12345_A_G_b38 → list(chr="chr1", pos=12345, ref="A", alt="G")
  parts <- tstrsplit(vid, "_", fixed = TRUE)
  data.table(chr = parts[[1]], pos = as.integer(parts[[2]]),
             ref = parts[[3]], alt = parts[[4]])
}

query_fg <- function(bgz, chr, pos_lo, pos_hi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), pos_lo, pos_hi)
  txt <- tryCatch(system2(TABIX, c(bgz, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt,
        col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

# ---------------- Phase A: direction concordance (lead SNP lookup) ----------------
cat("\n=== Phase A: pQTL lead SNP × tissue eQTL direction concordance ===\n")
dir_results <- list()
for (tk in names(TISSUES)) {
  ti <- TISSUES[[tk]]
  cat(sprintf("\n--- %s (n=%d) ---\n", ti$label, ti$N))
  # eGene map
  gene_to_id <- setNames(gene_map[[tk]]$gene_id, gene_map[[tk]]$gene_name)
  # We need to grep the signif file for SNPs of interest. Build a SNP id-set.
  # GTEx variant_id has format chrN_pos_ref_alt_b38. We need to match against
  # our pQTL SNPs which are by rsID — so we can't directly key by rsID.
  # Strategy: for each Tier-2 pQTL SNP, awk-grep the GTEx signif file for the
  # gene_id of interest, then merge by chr:pos:alleles.
  for (g in TIER2) {
    iv <- pq_t2[Gene == g]
    if (!nrow(iv)) next
    gid <- gene_to_id[g]
    if (is.na(gid) || !nzchar(gid)) {
      cat(sprintf("  %-7s : not in %s eGenes (no measurable eQTL in this tissue)\n",
                  g, ti$label))
      dir_results[[length(dir_results)+1]] <- data.table(
        gene = g, tissue = ti$label, status = "not_egene")
      next
    }
    # Stream GTEx signif for this gene only
    tmp <- tempfile()
    cmd <- sprintf("zcat %s | awk -F'\\t' 'NR==1 || $2 ~ /^%s($|\\.)/'",
                   ti$signif, sub("\\..*$", "", gid))
    eqtl <- fread(cmd = cmd, showProgress = FALSE)
    unlink(tmp)
    if (!nrow(eqtl)) {
      cat(sprintf("  %-7s : 0 signif eQTL SNPs in %s\n", g, ti$label))
      dir_results[[length(dir_results)+1]] <- data.table(
        gene = g, tissue = ti$label, status = "no_signif_eqtl")
      next
    }
    # Parse variant_id
    parts <- gtex_var_to_pos(eqtl$variant_id)
    eqtl <- cbind(eqtl, parts)
    # Try matching to pQTL IVs by chr+pos+alleles
    iv2 <- copy(iv)
    iv2[, chr := paste0("chr", Chr)]
    iv2[, ak := pmin(A1, A2)]; iv2[, bk := pmax(A1, A2)]
    eqtl[, ak := pmin(ref, alt)]; eqtl[, bk := pmax(ref, alt)]
    j <- merge(iv2[, .(SNP, chr, pos = BP, ak, bk, ea_p = A1, b_p = b, p_p = p)],
               eqtl[, .(chr, pos, ak, bk, ea_e = alt, b_e = slope, se_e = slope_se,
                        p_e = pval_nominal, maf_e = maf)],
               by = c("chr","pos","ak","bk"))
    if (!nrow(j)) {
      cat(sprintf("  %-7s : pQTL IVs not found in tissue signif eQTLs of %s\n",
                  g, gid))
      dir_results[[length(dir_results)+1]] <- data.table(
        gene = g, tissue = ti$label, gene_id = gid,
        status = "iv_not_in_signif")
      next
    }
    # Harmonize allele
    j[, flip := toupper(ea_e) != toupper(ea_p)]
    j[(flip), b_e := -b_e]
    j[, dir_match := sign(b_p) == sign(b_e)]
    cat(sprintf("  %-7s : %d shared SNP(s); dir match = %d/%d  (eQTL p<0.05: %d)\n",
                g, nrow(j), sum(j$dir_match), nrow(j),
                sum(j$p_e < 0.05)))
    print(j[, .(SNP, chr, pos,
                pQTL_b = signif(b_p,3), pQTL_p = signif(p_p,3),
                eQTL_b = signif(b_e,3), eQTL_p = signif(p_e,3),
                dir_match)])
    j[, gene := g]; j[, tissue := ti$label]; j[, gene_id := gid]
    j[, status := "matched"]
    dir_results[[length(dir_results)+1]] <- j[, .(gene, tissue, gene_id, status,
      SNP, chr, pos, pQTL_b = b_p, pQTL_p = p_p,
      eQTL_b = b_e, eQTL_p = p_e, dir_match)]
  }
}
dir_dt <- rbindlist(dir_results, fill = TRUE)
fwrite(dir_dt, "results/tables/stageAprime1_direction_concordance.tsv", sep = "\t")
cat(sprintf("\nSaved direction concordance: %d rows → results/tables/stageAprime1_direction_concordance.tsv\n",
            nrow(dir_dt)))

# ---------------- Phase B: signif-only coloc (exploratory, with caveat) ----------------
cat("\n=== Phase B: tissue-eQTL × FinnGen coloc.abf (signif-only — biased) ===\n")
cat("Caveat: GTEx public release is signif-only (FDR<0.05). Per HNSCC HLA-DRB5\n")
cat("lesson, signif-only coloc tends to inflate PP.H4. Treat as exploratory only.\n\n")

coloc_results <- list()
for (tk in names(TISSUES)) {
  ti <- TISSUES[[tk]]
  gene_to_id <- setNames(gene_map[[tk]]$gene_id, gene_map[[tk]]$gene_name)
  for (g in TIER2) {
    gid <- gene_to_id[g]
    if (is.na(gid) || !nzchar(gid)) next
    cmd <- sprintf("zcat %s | awk -F'\\t' 'NR==1 || $2 ~ /^%s($|\\.)/'",
                   ti$signif, sub("\\..*$", "", gid))
    eqtl <- fread(cmd = cmd, showProgress = FALSE)
    if (!nrow(eqtl)) next
    parts <- gtex_var_to_pos(eqtl$variant_id)
    eqtl <- cbind(eqtl, parts)
    eqtl <- eqtl[!is.na(pos)]
    if (nrow(eqtl) < 30) next
    chr  <- eqtl$chr[1]
    plo  <- min(eqtl$pos); phi <- max(eqtl$pos)
    eqtl[, ak := pmin(ref, alt)]; eqtl[, bk := pmax(ref, alt)]
    eqtl[, varbeta_e := slope_se^2]
    for (er in names(ENDPOINTS)) {
      ep <- ENDPOINTS[[er]]
      out <- query_fg(ep$bgz, chr, plo, phi)
      if (is.null(out) || !nrow(out)) next
      out[, pos := as.integer(pos)]
      out[, ak := pmin(effect_allele, other_allele)]
      out[, bk := pmax(effect_allele, other_allele)]
      both <- merge(
        eqtl[, .(pos, ak, bk, ea_e = alt, b_e = slope, varbeta_e, MAF_e = maf, SNP_e = variant_id)],
        out [, .(SNP, pos, ak, bk, ea_o = effect_allele, b_o = beta, se_o = se,
                 eaf_o = eaf, p_o = pval)],
        by = c("pos","ak","bk"))
      if (nrow(both) < 30) next
      flip <- both$ea_e != both$ea_o
      both[flip, b_e := -b_e]
      both <- unique(both, by = "SNP")
      D1 <- list(beta = both$b_e, varbeta = both$varbeta_e, snp = both$SNP,
                 N = ti$N, MAF = both$MAF_e, type = "quant", sdY = 1)
      D2 <- list(beta = both$b_o, varbeta = both$se_o^2, snp = both$SNP,
                 N = ep$Nout, s = ep$Sout, type = "cc",
                 MAF = pmin(both$eaf_o, 1 - both$eaf_o))
      res <- tryCatch(suppressMessages(coloc.abf(D1, D2)),
                      error = function(e) NULL)
      if (is.null(res)) next
      tag <- ""
      if (res$summary[["PP.H4.abf"]] >= 0.8)      tag <- "  *** HIGH (caveat: signif-only) ***"
      else if (res$summary[["PP.H4.abf"]] >= 0.5) tag <- "  ** suggestive **"
      cat(sprintf("  %-7s × %-25s × %-13s  PP.H4=%.3f H3=%.3f n=%d%s\n",
                  g, ti$label, er, res$summary[["PP.H4.abf"]],
                  res$summary[["PP.H3.abf"]], nrow(both), tag))
      coloc_results[[length(coloc_results)+1]] <- data.table(
        gene = g, tissue = ti$label, gene_id = gid, role = er,
        n_snp = nrow(both),
        PP_H0 = res$summary[["PP.H0.abf"]],
        PP_H1 = res$summary[["PP.H1.abf"]],
        PP_H2 = res$summary[["PP.H2.abf"]],
        PP_H3 = res$summary[["PP.H3.abf"]],
        PP_H4 = res$summary[["PP.H4.abf"]],
        signif_only_caveat = TRUE)
    }
  }
}
coloc_dt <- rbindlist(coloc_results, fill = TRUE)
if (nrow(coloc_dt)) {
  fwrite(coloc_dt, "results/tables/stageAprime1_gtex_coloc_signif_only.tsv", sep = "\t")
  cat(sprintf("\n=== Tissue eQTL coloc summary (signif-only, %d tests) ===\n",
              nrow(coloc_dt)))
  print(coloc_dt[order(-PP_H4)][, .(gene, tissue, role, n_snp,
    PP_H4 = round(PP_H4,3), PP_H3 = round(PP_H3,3))])
} else {
  cat("\nNo tissue coloc results produced.\n")
}
cat("\nDone.\n")
