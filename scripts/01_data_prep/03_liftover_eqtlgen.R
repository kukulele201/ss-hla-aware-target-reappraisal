#!/usr/bin/env Rscript
# 03_liftover_eqtlgen.R
# eQTLGen significant cis-eQTLs are on GRCh37. LiftOver to GRCh38 for coloc
# vs FinnGen (GRCh38). Also attach effect-allele frequency from the companion
# SNP_AF file and compute SE from Z-score + sample size proxy.

suppressPackageStartupMessages({
  library(data.table); library(rtracklayer); library(GenomicRanges)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

chain_path <- file.path("data/reference/hg19ToHg38.over.chain")
if (!file.exists(chain_path)) stop("chain file not found: ", chain_path)
chain <- import.chain(chain_path)

cat("Reading eQTLGen signif ...\n")
eq <- fread(cfg$data$eqtl$eqtlgen$signif)
cat(sprintf("  rows=%d  genes=%d\n", nrow(eq), uniqueN(eq$Gene)))
# cols: Pvalue SNP SNPChr SNPPos AssessedAllele OtherAllele Zscore Gene GeneSymbol GeneChr GenePos NrCohorts NrSamples FDR BonferroniP

cat("Reading SNP_AF ...\n")
af <- fread(cfg$data$eqtl$eqtlgen$snp_af)  # SNP hg19_chr hg19_pos AlleleA AlleleB ... AlleleB_all (= AF of B)
setnames(af, c("SNP","hg19_chr","hg19_pos","AlleleA","AlleleB","allA_total","allAB_total","allB_total","AF_B"))
af_min <- af[, .(SNP, AlleleA, AlleleB, AF_B)]

eq <- merge(eq, af_min, by = "SNP", all.x = TRUE)
# Effect allele freq: if AssessedAllele == AlleleB, eaf = AF_B; else 1 - AF_B
eq[, eaf := fifelse(AssessedAllele == AlleleB, AF_B,
             fifelse(AssessedAllele == AlleleA, 1 - AF_B, NA_real_))]
# Convert Z-score to beta/SE given eaf and N (eQTLGen gene-level per-SNP N):
#   beta_hat ≈ Z / sqrt(2 * eaf * (1 - eaf) * (N + Z^2))
#   SE       ≈ 1 / sqrt(2 * eaf * (1 - eaf) * (N + Z^2))   (Zhu 2016 SMR Appendix)
eq[, beta := Zscore / sqrt(2 * eaf * (1 - eaf) * (NrSamples + Zscore^2))]
eq[, se   := 1      / sqrt(2 * eaf * (1 - eaf) * (NrSamples + Zscore^2))]

# LiftOver SNP position
gr37 <- GRanges(seqnames = paste0("chr", eq$SNPChr),
                ranges   = IRanges(eq$SNPPos, width = 1),
                idx = seq_len(nrow(eq)))
gr38 <- liftOver(gr37, chain)
n_kept <- sum(lengths(gr38) == 1)
cat(sprintf("LiftOver kept %d / %d SNP rows (%.2f%%)\n",
            n_kept, nrow(eq), 100*n_kept/nrow(eq)))

idx_ok  <- which(lengths(gr38) == 1)
gr38_ok <- unlist(gr38[idx_ok])
eq_out  <- eq[idx_ok][, `:=`(
  chr_hg38 = as.character(seqnames(gr38_ok)),
  pos_hg38 = start(gr38_ok)
)]

keep <- c("SNP","chr_hg38","pos_hg38","AssessedAllele","OtherAllele","eaf",
          "beta","se","Pvalue","Zscore","NrSamples","Gene","GeneSymbol","GeneChr","GenePos","FDR","BonferroniP")
eq_out <- eq_out[, ..keep]
setnames(eq_out,
         c("chr_hg38","pos_hg38","AssessedAllele","OtherAllele","Pvalue","NrSamples","GeneSymbol"),
         c("chr","pos","effect_allele","other_allele","pval","N","gene_symbol"))

out_gz <- cfg$processed$eqtlgen_grch38
fwrite(eq_out, out_gz, sep = "\t", compress = "gzip")
cat(sprintf("Wrote %s (rows=%d)\n", out_gz, nrow(eq_out)))
