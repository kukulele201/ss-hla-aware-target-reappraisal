#!/usr/bin/env Rscript
# 04b_gtex_tissue_cxcl8.R — Stage A'-1 direction concordance for CXCL8.
# CXCL8 was not in the original 6-candidate Tier-2 run (17:00); adding it here.
# Also re-run FGF2 as internal positive control.
# Outputs go to *_cxcl8.tsv to avoid overwriting existing Tier-2 tables.

suppressPackageStartupMessages({ library(data.table); library(coloc); library(yaml) })
ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"); setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)
TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

TIER2 <- c("CXCL8","FGF2")          # CXCL8 primary + FGF2 positive control
TISSUES <- list(
  salivary = list(
    label  = "GTEx_Minor_Salivary_Gland",
    signif = cfg$data$eqtl$gtex_v8$salivary_gland,
    egenes = cfg$data$eqtl$gtex_v8$salivary_egenes,
    N      = cfg$data$eqtl$gtex_v8$N$salivary_gland),
  esophagus = list(
    label  = "GTEx_Esophagus_Mucosa",
    signif = cfg$data$eqtl$gtex_v8$esophagus_mucosa,
    egenes = cfg$data$eqtl$gtex_v8$esophagus_egenes,
    N      = cfg$data$eqtl$gtex_v8$N$esophagus_mucosa))

ENDPOINTS <- list(
  primary       = list(bgz=cfg$processed$finngen_primary,
                       Ncase=cfg$data$gwas$finngen_r12$primary$n_cases,
                       Nctrl=cfg$data$gwas$finngen_r12$primary$n_controls),
  sensitivity   = list(bgz=cfg$processed$finngen_sensitivity,
                       Ncase=cfg$data$gwas$finngen_r12$sensitivity$n_cases,
                       Nctrl=cfg$data$gwas$finngen_r12$sensitivity$n_controls),
  hard_endpoint = list(bgz=cfg$processed$finngen_hard_endpoint,
                       Ncase=cfg$data$gwas$finngen_r12$hard_endpoint$n_cases,
                       Nctrl=cfg$data$gwas$finngen_r12$hard_endpoint$n_controls),
  parodon_oper  = list(bgz=cfg$processed$finngen_parodon_oper,
                       Ncase=cfg$data$gwas$finngen_r12$parodon_oper$n_cases,
                       Nctrl=cfg$data$gwas$finngen_r12$parodon_oper$n_controls))
ENDPOINTS <- ENDPOINTS[sapply(ENDPOINTS, function(e) file.exists(e$bgz))]
for (r in names(ENDPOINTS)) {
  ENDPOINTS[[r]]$Nout <- ENDPOINTS[[r]]$Ncase + ENDPOINTS[[r]]$Nctrl
  ENDPOINTS[[r]]$Sout <- ENDPOINTS[[r]]$Ncase / ENDPOINTS[[r]]$Nout
}

pq <- fread(cfg$data$pqtl$ukb_ppp$clumped_001)
setnames(pq, c("SNP","Chr","BP","A1","A2","Freq","Gene","b","SE","p","UniProt",
               "ensembl_id","gene_start","gene_end"))
pq[, Chr := as.character(Chr)]
pq_t2 <- pq[Gene %in% TIER2]
cat(sprintf("UKB-PPP cis-pQTL IVs for %s: %d SNPs\n",
            paste(TIER2, collapse="+"), nrow(pq_t2)))
print(pq_t2[, .N, by = Gene])

gene_map <- list()
for (k in names(TISSUES)) {
  eg <- fread(TISSUES[[k]]$egenes, select = c("gene_id","gene_name"))
  gene_map[[k]] <- eg
  cat(sprintf("  %s eGenes: %d (targets in eGenes: %s)\n",
              TISSUES[[k]]$label, nrow(eg),
              paste(intersect(eg$gene_name, TIER2), collapse=",")))
}

gtex_var_to_pos <- function(vid) {
  parts <- tstrsplit(vid, "_", fixed = TRUE)
  data.table(chr=parts[[1]], pos=as.integer(parts[[2]]),
             ref=parts[[3]], alt=parts[[4]])
}
query_fg <- function(bgz, chr, plo, phi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), plo, phi)
  txt <- tryCatch(system2(TABIX, c(bgz, reg), stdout=TRUE),
                  error=function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text=txt, sep="\t",
        col.names=c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

cat("\n=== Phase A: pQTL lead SNP × tissue eQTL direction concordance ===\n")
dir_rows <- list()
for (tk in names(TISSUES)) {
  ti <- TISSUES[[tk]]
  cat(sprintf("\n--- %s (n=%d) ---\n", ti$label, ti$N))
  gene_to_id <- setNames(gene_map[[tk]]$gene_id, gene_map[[tk]]$gene_name)
  for (g in TIER2) {
    iv <- pq_t2[Gene == g]
    if (!nrow(iv)) next
    gid <- gene_to_id[g]
    if (is.na(gid) || !nzchar(gid)) {
      cat(sprintf("  %-7s : not in %s eGenes\n", g, ti$label))
      dir_rows[[length(dir_rows)+1]] <- data.table(
        gene=g, tissue=ti$label, status="not_egene")
      next
    }
    eqtl <- fread(cmd=sprintf("zcat %s | awk -F'\\t' 'NR==1 || $2 ~ /^%s($|\\.)/'",
                              ti$signif, sub("\\..*$","",gid)),
                  showProgress=FALSE)
    if (!nrow(eqtl)) {
      cat(sprintf("  %-7s : 0 signif eQTL in %s (eGene exists)\n", g, ti$label))
      dir_rows[[length(dir_rows)+1]] <- data.table(
        gene=g, tissue=ti$label, gene_id=gid, status="no_signif_eqtl")
      next
    }
    eqtl <- cbind(eqtl, gtex_var_to_pos(eqtl$variant_id))
    iv2 <- copy(iv)
    iv2[, chr := paste0("chr", Chr)]
    iv2[, `:=`(ak = pmin(A1,A2), bk = pmax(A1,A2))]
    eqtl[, `:=`(ak = pmin(ref,alt), bk = pmax(ref,alt))]
    j <- merge(
      iv2[, .(SNP, chr, pos=BP, ak, bk, ea_p=A1, b_p=b, p_p=p)],
      eqtl[, .(chr, pos, ak, bk, ea_e=alt, b_e=slope, se_e=slope_se,
               p_e=pval_nominal, maf_e=maf)],
      by=c("chr","pos","ak","bk"))
    if (!nrow(j)) {
      cat(sprintf("  %-7s : 0 IV ∩ signif eQTL in %s\n", g, ti$label))
      dir_rows[[length(dir_rows)+1]] <- data.table(
        gene=g, tissue=ti$label, gene_id=gid, status="iv_not_in_signif")
      next
    }
    j[, flip := toupper(ea_e) != toupper(ea_p)]
    j[(flip), b_e := -b_e]
    j[, dir_match := sign(b_p) == sign(b_e)]
    cat(sprintf("  %-7s : %d shared SNP(s); dir match = %d/%d  (eQTL p<0.05: %d)\n",
                g, nrow(j), sum(j$dir_match), nrow(j), sum(j$p_e < 0.05)))
    for (r in seq_len(nrow(j))) {
      dir_rows[[length(dir_rows)+1]] <- data.table(
        gene=g, tissue=ti$label, gene_id=gid, status="matched",
        SNP=j$SNP[r], b_p=j$b_p[r], p_p=j$p_p[r],
        b_e=j$b_e[r], se_e=j$se_e[r], p_e=j$p_e[r], maf_e=j$maf_e[r],
        dir_match=j$dir_match[r])
    }
  }
}
dir_dt <- rbindlist(dir_rows, fill=TRUE)
fwrite(dir_dt, "results/tables/stageAprime1_cxcl8_direction_concordance.tsv", sep="\t")
cat(sprintf("\nSaved direction concordance: %d rows\n", nrow(dir_dt)))

# ---------------- Phase B: exploratory coloc with GTEx signif-only ----------------
cat("\n=== Phase B: exploratory GTEx signif-only coloc × FinnGen (for CXCL8/FGF2) ===\n")
cat("    (signif-only inflation bias flagged per project rule)\n")
coloc_rows <- list()
for (tk in names(TISSUES)) {
  ti <- TISSUES[[tk]]; N_e <- ti$N
  gene_to_id <- setNames(gene_map[[tk]]$gene_id, gene_map[[tk]]$gene_name)
  for (g in TIER2) {
    iv <- pq_t2[Gene == g]; if (!nrow(iv)) next
    gid <- gene_to_id[g]; if (is.na(gid) || !nzchar(gid)) next
    # Get gene cis window from IV data
    chr <- iv$Chr[1]; lo <- min(iv$BP) - 500000; hi <- max(iv$BP) + 500000
    eqtl <- fread(cmd=sprintf("zcat %s | awk -F'\\t' 'NR==1 || $2 ~ /^%s($|\\.)/'",
                              ti$signif, sub("\\..*$","",gid)),
                  showProgress=FALSE)
    if (!nrow(eqtl)) next
    eqtl <- cbind(eqtl, gtex_var_to_pos(eqtl$variant_id))
    eqtl[, pos := as.integer(pos)]
    eqtl <- eqtl[pos >= lo & pos <= hi]
    if (!nrow(eqtl)) next
    eqtl[, `:=`(ak=pmin(ref,alt), bk=pmax(ref,alt),
                varbeta_e=slope_se^2)]
    for (er in names(ENDPOINTS)) {
      ep <- ENDPOINTS[[er]]
      out <- query_fg(ep$bgz, chr, lo, hi)
      if (is.null(out) || !nrow(out)) next
      out[, `:=`(pos=as.integer(pos),
                 ak=pmin(effect_allele, other_allele),
                 bk=pmax(effect_allele, other_allele))]
      both <- merge(
        eqtl[, .(chr, pos, ak, bk, ea_e=alt, b_e=slope, varbeta_e, maf_e=maf)],
        out [, .(SNP, pos, ak, bk, ea_o=effect_allele, b_o=beta, se_o=se,
                 eaf_o=eaf, p_o=pval)],
        by=c("pos","ak","bk"))
      if (!nrow(both)) next
      flip <- both$ea_e != both$ea_o
      both[(flip), b_e := -b_e]
      both <- unique(both, by="SNP")
      if (nrow(both) < 20) next
      D1 <- list(beta=both$b_e, varbeta=both$varbeta_e, snp=both$SNP,
                 N=N_e, MAF=both$maf_e, type="quant", sdY=1)
      D2 <- list(beta=both$b_o, varbeta=both$se_o^2, snp=both$SNP,
                 N=ep$Nout, s=ep$Sout, type="cc",
                 MAF=pmin(both$eaf_o, 1-both$eaf_o))
      res <- tryCatch(suppressMessages(coloc.abf(D1, D2)),
                      error=function(e){cat("  coloc err ",g," ",er,":",
                                            conditionMessage(e),"\n"); NULL})
      if (is.null(res)) next
      pp4 <- res$summary[["PP.H4.abf"]]; pp3 <- res$summary[["PP.H3.abf"]]
      tag <- ifelse(pp4 >= 0.8, "***HIGH***",
             ifelse(pp4 >= 0.5, "**suggestive**", ""))
      cat(sprintf("  %s × %s × %s: n=%d PP.H4=%.3f PP.H3=%.3f %s\n",
                  g, ti$label, er, nrow(both), pp4, pp3, tag))
      coloc_rows[[length(coloc_rows)+1]] <- data.table(
        gene=g, tissue=ti$label, endpoint=er, n_snp=nrow(both),
        PP_H0=res$summary[["PP.H0.abf"]], PP_H1=res$summary[["PP.H1.abf"]],
        PP_H2=res$summary[["PP.H2.abf"]], PP_H3=pp3, PP_H4=pp4,
        note="signif-only — interpret with caution")
    }
  }
}
coloc_dt <- rbindlist(coloc_rows, fill=TRUE)
if (nrow(coloc_dt)) {
  fwrite(coloc_dt, "results/tables/stageAprime1_cxcl8_gtex_coloc_signif_only.tsv", sep="\t")
  cat(sprintf("\nSaved coloc (signif-only) for CXCL8/FGF2: %d rows\n", nrow(coloc_dt)))
} else {
  cat("\nNo coloc rows produced — likely missing signif data for CXCL8/FGF2 in both tissues.\n")
}
cat("\nDone.\n")
