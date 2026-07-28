#!/usr/bin/env Rscript
# 05b_build_1kg_hg38_lookup.R
# 1000G EUR panel (mrcieu v3) is on GRCh37; GTEx v8 cis-eQTLs are GRCh38.
# LiftOver the 1000G bim positions GRCh37 -> GRCh38 once, and persist a
# compact lookup (chr38_pos38_alleles -> rsid) for the GTEx clump step.

suppressPackageStartupMessages({
  library(data.table); library(rtracklayer); library(GenomicRanges)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

BIM  <- file.path(cfg$project$root, "data/reference/1000G_EUR/EUR.bim")
CHAIN <- file.path(cfg$project$root, "data/reference/hg19ToHg38.over.chain")
OUT   <- file.path(cfg$project$root, "data/reference/1000G_EUR/EUR_hg38_lookup.tsv.gz")
stopifnot(file.exists(BIM), file.exists(CHAIN))

cat("Reading bim ...\n")
bim <- fread(BIM, col.names = c("chr_raw","rsid","cm","pos37","a1","a2"))
bim[, chr := suppressWarnings(as.integer(sub("^chr","", chr_raw)))]
bim <- bim[!is.na(chr) & chr %in% 1:22]
cat(sprintf("  %d autosomal variants\n", nrow(bim)))

chain <- import.chain(CHAIN)
gr37 <- GRanges(seqnames = paste0("chr", bim$chr),
                ranges   = IRanges(bim$pos37, width = 1))
mcols(gr37)$idx <- seq_len(length(gr37))
cat("Lifting over ...\n")
gr38 <- unlist(liftOver(gr37, chain))
cat(sprintf("  %d / %d lifted\n", length(gr38), length(gr37)))

bim38 <- bim[mcols(gr38)$idx, ]
bim38[, pos38 := start(gr38)]
bim38[, chr38 := sub("^chr","", as.character(seqnames(gr38)))]
bim38 <- bim38[chr38 == as.character(chr)]   # drop cross-chromosome lifts
bim38[, ak := pmin(a1, a2)]; bim38[, bk := pmax(a1, a2)]
bim38[, key38 := paste(chr38, pos38, ak, bk, sep = "_")]
bim38 <- unique(bim38, by = "key38")
cat(sprintf("  %d unique chr38_pos38_allele keys\n", nrow(bim38)))

fwrite(bim38[, .(key38, rsid, chr38, pos38, a1, a2)],
       OUT, sep = "\t", compress = "gzip")
cat(sprintf("Wrote %s\n", OUT))
