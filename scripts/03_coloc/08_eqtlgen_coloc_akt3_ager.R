#!/usr/bin/env Rscript
# 08_eqtlgen_coloc_akt3_ager.R — ad-hoc eQTLGen × FinnGen perio coloc
# for AKT3 + AGER (surfaced by K11_PARODON_OPER Stage A but not in prior eQTLGen
# cache). UKB-PPP full pQTL tars not yet downloaded for these two; eQTLGen blood
# cis-eQTL serves as Stage B first-layer evidence (same approach that first
# flagged FGF2 Tier-1 at H4=0.694 in eQTLGen before pQTL closure).

suppressPackageStartupMessages({
  library(data.table); library(coloc); library(yaml)
  library(rtracklayer); library(GenomicRanges)
})
ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"); setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
EQTL_FULL <- cfg$data$eqtl$eqtlgen$full
AF_FILE   <- cfg$data$eqtl$eqtlgen$snp_af
CHAIN     <- import.chain(cfg$data$reference$hg19_to_hg38)

TARGETS   <- c("AKT3","AGER")       # plus optional AKT1 sanity check
CACHE_OUT <- "data/processed/eqtlgen_akt3_ager_subset.tsv"

# ---------------- Extract 2 target genes (single awk pass) ----------------
if (!file.exists(CACHE_OUT) ||
    file.info(CACHE_OUT)$size < 1000) {
  cat(sprintf("Awk-extracting %s from eQTLGen full...\n",
              paste(TARGETS, collapse=",")))
  t0 <- Sys.time()
  pat <- paste(TARGETS, collapse="|")
  cmd <- sprintf(
    "zcat %s | awk -F'\\t' 'NR==1 || $9 ~ /^(%s)$/' > %s",
    EQTL_FULL, pat, CACHE_OUT)
  rc <- system(cmd)
  cat(sprintf("  done %.1f min exit=%d\n",
              as.numeric(difftime(Sys.time(), t0, units="mins")), rc))
}
eqtl <- fread(CACHE_OUT, showProgress=FALSE)
cat(sprintf("eQTLGen subset rows: %d ; genes: %s\n",
            nrow(eqtl),
            paste(unique(eqtl$GeneSymbol), collapse=",")))
cat(sprintf("Cis-eQTL counts per gene:\n"))
print(eqtl[, .N, by=GeneSymbol])

# ---------------- MAF ----------------
cat("Reading MAF...\n")
af <- fread(cmd=paste("zcat", AF_FILE), showProgress=FALSE)
maf_col <- names(af)[grepl("MAF|AlleleB_all", names(af), ignore.case=TRUE)][1]
if (is.na(maf_col)) maf_col <- names(af)[ncol(af)]
af[, MAF := pmin(as.numeric(get(maf_col)), 1-as.numeric(get(maf_col)))]
af <- af[!is.na(MAF) & MAF > 0 & MAF < 1, .(SNP, MAF)]

# ---------------- Endpoints ----------------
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

query_fg <- function(bgz, chr, plo, phi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), plo, phi)
  txt <- tryCatch(system2(TABIX, c(bgz, reg), stdout=TRUE),
                  error=function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text=txt, sep="\t",
        col.names=c("SNP","chr","pos","effect_allele","other_allele",
                    "eaf","beta","se","pval","N"))
}

# ---------------- Per-gene coloc ----------------
results <- list()
for (g in TARGETS) {
  sub <- eqtl[GeneSymbol == g]
  if (!nrow(sub)) { cat(sprintf("\n[%s] no eQTLGen data — skip\n", g)); next }
  # hg19 → hg38 liftover
  gr <- GRanges(seqnames=paste0("chr", sub$SNPChr), IRanges(sub$SNPPos, sub$SNPPos))
  lifted <- unlist(liftOver(gr, CHAIN))
  if (!length(lifted)) next
  # keep only SNPs with 1:1 lift
  sub_lift <- sub[match(as.character(seqnames(lifted)), paste0("chr", sub$SNPChr)),]
  sub$pos_hg38 <- NA_integer_
  for (i in seq_along(lifted)) {
    # simple: ith hg19 → ith lifted (not perfect if multi-map)
  }
  # Redo properly: per-row lift
  lift_map <- setNames(vector("list", nrow(sub)), sub$SNP)
  gr_each <- GRanges(seqnames=paste0("chr", sub$SNPChr), IRanges(sub$SNPPos, sub$SNPPos))
  lifted_each <- liftOver(gr_each, CHAIN)
  sub$pos_hg38 <- sapply(lifted_each, function(x) if (length(x)==1) start(x) else NA_integer_)
  sub <- sub[!is.na(pos_hg38)]
  chr <- sub$SNPChr[1]
  lo  <- min(sub$pos_hg38); hi <- max(sub$pos_hg38)
  cat(sprintf("\n=== %s (chr%s:%d-%d, %d cis-eQTL SNPs) ===\n",
              g, chr, lo, hi, nrow(sub)))
  sub <- merge(sub, af, by="SNP")
  cat(sprintf("  with MAF: %d\n", nrow(sub)))
  sub[, `:=`(ak = pmin(AssessedAllele, OtherAllele),
             bk = pmax(AssessedAllele, OtherAllele),
             varbeta_e = (Zscore^2 > 0) * 1 / (2 * MAF * (1-MAF) * NrSamples),
             b_e = Zscore / sqrt(2 * MAF * (1-MAF) * NrSamples))]
  sub <- sub[is.finite(varbeta_e) & varbeta_e > 0]
  cat(sprintf("  after variance derivation: %d\n", nrow(sub)))
  N_eqtl <- median(sub$NrSamples, na.rm=TRUE)

  for (er in names(ENDPOINTS)) {
    ep <- ENDPOINTS[[er]]
    out <- query_fg(ep$bgz, chr, lo-50000, hi+50000)
    if (is.null(out) || !nrow(out)) next
    out[, `:=`(pos=as.integer(pos),
               ak=pmin(effect_allele, other_allele),
               bk=pmax(effect_allele, other_allele))]
    both <- merge(
      sub[, .(SNP, pos=pos_hg38, ak, bk, ea_e=AssessedAllele,
              b_e, varbeta_e, MAF_e=MAF)],
      out [, .(pos, ak, bk, ea_o=effect_allele, b_o=beta, se_o=se,
               eaf_o=eaf, p_o=pval)],
      by=c("pos","ak","bk"))
    if (!nrow(both)) { cat(sprintf("  %s: 0 merged with %s\n", g, er)); next }
    flip <- both$ea_e != both$ea_o
    both[(flip), b_e := -b_e]
    both <- unique(both, by="SNP")
    if (nrow(both) < 50) {
      cat(sprintf("  %s × %s: only %d merged — skip\n", g, er, nrow(both))); next
    }
    D1 <- list(beta=both$b_e, varbeta=both$varbeta_e, snp=both$SNP,
               N=N_eqtl, MAF=both$MAF_e, type="quant", sdY=1)
    D2 <- list(beta=both$b_o, varbeta=both$se_o^2, snp=both$SNP,
               N=ep$Nout, s=ep$Sout, type="cc",
               MAF=pmin(both$eaf_o, 1-both$eaf_o))
    res <- tryCatch(suppressMessages(coloc.abf(D1, D2)),
                    error=function(e){cat("   err:",conditionMessage(e),"\n"); NULL})
    if (is.null(res)) next
    pp4 <- res$summary[["PP.H4.abf"]]; pp3 <- res$summary[["PP.H3.abf"]]
    tag <- ifelse(pp4>=0.8, "***HIGH***",
           ifelse(pp4>=0.5, "**suggestive**", ""))
    cat(sprintf("  %s × %s: n=%d PP.H4=%.3f PP.H3=%.3f %s\n",
                g, er, nrow(both), pp4, pp3, tag))
    results[[length(results)+1]] <- data.table(
      gene=g, source="eQTLGen_full", role=er, n_snp=nrow(both),
      PP_H0=res$summary[["PP.H0.abf"]], PP_H1=res$summary[["PP.H1.abf"]],
      PP_H2=res$summary[["PP.H2.abf"]], PP_H3=pp3, PP_H4=pp4)
  }
}
res_dt <- rbindlist(results, fill=TRUE)
fwrite(res_dt, "results/tables/eqtlgen_coloc_akt3_ager.tsv", sep="\t")
cat(sprintf("\nSaved: results/tables/eqtlgen_coloc_akt3_ager.tsv  (%d rows)\n",
            nrow(res_dt)))
