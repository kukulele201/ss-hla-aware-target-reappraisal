#!/usr/bin/env Rscript
# 08_merge_clumped_manifest.R
# After the 3 per-source clump jobs finish, merge their per-source manifests
# into the unified instruments_manifest_clumped_hg38.tsv used by MR.
suppressPackageStartupMessages({ library(data.table) })
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

inst_dir <- cfg$processed$instruments_dir
srcs <- c("eqtlgen","gtex_esophagus","gtex_salivary")
parts <- lapply(srcs, function(s) {
  f <- file.path(inst_dir, sprintf("instruments_manifest_clumped_hg38_%s.tsv", s))
  if (!file.exists(f)) { message("  missing: ", f); return(NULL) }
  fread(f)
})
names(parts) <- srcs
all <- rbindlist(parts, fill = TRUE)
out <- file.path(inst_dir, "instruments_manifest_clumped_hg38.tsv")
fwrite(all, out, sep = "\t")

cat(sprintf("Unified: %d gene-source rows  -> %s\n", nrow(all), out))
print(all[, .(n_genes = .N,
              median_preclump = as.integer(median(n_iv_preclump, na.rm=TRUE)),
              median_matched  = as.integer(median(n_iv_matched,  na.rm=TRUE)),
              median_clumped  = as.integer(median(n_iv_clumped,  na.rm=TRUE))),
         by = source])
cat(sprintf("Weak IVs (F<10): %d / %d\n", sum(all$F_stat_top < 10, na.rm=TRUE), nrow(all)))
