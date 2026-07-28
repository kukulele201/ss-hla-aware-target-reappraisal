#!/usr/bin/env Rscript
# 01_annotate_druggable_genes.R
# Attach GRCh38 gene coordinates (chr, start, end, TSS, strand) to Open Targets
# druggable gene list. Tries biomaRt (Ensembl 110 GRCh38); falls back to
# AnnotationHub Ensembl GFF3 if biomaRt is unreachable.

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(readr)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

tier1 <- fread(cfg$data$druggable_genes$tier1_tsv)
all_g <- fread(cfg$data$druggable_genes$all_tsv)
cat(sprintf("Tier 1: %d genes; all tiers: %d genes\n", nrow(tier1), nrow(all_g)))

strip_ver <- function(x) sub("\\..*$", "", x)
tier1[, ensembl_clean := strip_ver(ensembl_id)]
all_g[, ensembl_clean := strip_ver(ensembl_id)]

get_gencode_local <- function(gtf_gz = "data/reference/gencode.v44.basic.annotation.gtf.gz") {
  if (!file.exists(gtf_gz)) stop("GENCODE GTF not found: ", gtf_gz)
  cat("Parsing GENCODE v44 basic GTF ...\n")
  tmp <- tempfile(fileext = ".tsv")
  py <- "
import gzip, re, sys
gx, gn, gt = re.compile(r'gene_id \"([^\"]+)\"'), re.compile(r'gene_name \"([^\"]+)\"'), re.compile(r'gene_type \"([^\"]+)\"')
with gzip.open(sys.argv[1],'rt') as fh, open(sys.argv[2],'w') as out:
    out.write('chr\\tstart\\tend\\tstrand\\tensembl_ver\\thgnc\\tbiotype\\n')
    for ln in fh:
        if ln.startswith('#'): continue
        f = ln.rstrip('\\n').split('\\t')
        if len(f) < 9 or f[2] != 'gene': continue
        m1, m2, m3 = gx.search(f[8]), gn.search(f[8]), gt.search(f[8])
        out.write('\\t'.join([f[0], f[3], f[4], f[6],
                              m1.group(1) if m1 else '',
                              m2.group(1) if m2 else '',
                              m3.group(1) if m3 else '']) + '\\n')
"
  py_sh <- tempfile(fileext = ".py"); writeLines(py, py_sh)
  system2("python3", c(py_sh, gtf_gz, tmp))
  raw <- fread(tmp)
  raw[, ensembl_gene_id := sub("\\..*$","", ensembl_ver)]
  raw[, tss := ifelse(strand == "+", start, end)]
  raw[]
}

cat("Using local GENCODE v44 GTF (skipping biomaRt network call) ...\n")
ann <- get_gencode_local()
cat(sprintf("  GENCODE genes: %d\n", nrow(ann)))

setnames(ann, "ensembl_gene_id", "ensembl_clean")
setkey(ann, ensembl_clean)

tier1_out <- merge(tier1, ann, by = "ensembl_clean", all.x = TRUE)
all_out   <- merge(all_g, ann, by = "ensembl_clean", all.x = TRUE)

keep_chr <- c(paste0("chr", 1:22), "chrX", "chrY")
tier1_out[, has_coords := !is.na(chr) & chr %in% keep_chr]
all_out[,   has_coords := !is.na(chr) & chr %in% keep_chr]

cat(sprintf("\nTier 1 annotated: %d / %d (%.1f%%) on autosomes+XY\n",
            sum(tier1_out$has_coords), nrow(tier1_out),
            100*mean(tier1_out$has_coords)))

fwrite(tier1_out[has_coords == TRUE],
       cfg$processed$druggable_gr38, sep = "\t")
fwrite(all_out[has_coords == TRUE],
       sub("tier1", "all", cfg$processed$druggable_gr38), sep = "\t")

cat(sprintf("Wrote %s\n", cfg$processed$druggable_gr38))
