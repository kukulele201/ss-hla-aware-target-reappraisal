#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(WGCNA)
})
source("/mnt/data3t/ss综合征/layer1/scripts/l1_utils.R")
ensure_l1_dirs()

obj <- readRDS(layer1_path("results/objects/01_wgcna_primary.rds"))
refExpr0 <- obj$datExpr
gm <- read_tsv(layer1_path("results/tables/01_gene_module_primary.tsv"))
cd40_primary <- read_tsv(layer1_path("results/tables/03_cd40_module_primary.tsv"))

test <- load_processed("GSE40611")
expr406 <- test$expr
traits406 <- test$traits
common <- intersect(colnames(refExpr0), rownames(expr406))
stopifnot(length(common) >= 3000)
refExpr <- refExpr0[, common, drop = FALSE]
testExpr <- t(expr406[common, traits406$sample_id, drop = FALSE])
labels <- gm$module_color[match(common, gm$gene)]
names(labels) <- common

soft <- pick_power(testExpr)
write_tsv(soft$fit, layer1_path("results/tables/04_softpower_GSE40611.tsv"))

pdf(layer1_path("results/figures/04_softthreshold_GSE40611.pdf"), width = 7, height = 4)
par(mfrow = c(1, 2))
plot(soft$fit$Power, soft$fit$SFT.R.sq, type = "b", xlab = "Power",
     ylab = "Scale-free R2", main = "GSE40611")
abline(h = 0.8, col = "red", lty = 2)
plot(soft$fit$Power, soft$fit$mean.k., type = "b", xlab = "Power",
     ylab = "Mean connectivity", main = "Connectivity")
dev.off()

multiData <- list(primary = list(data = refExpr), GSE40611 = list(data = testExpr))
multiColor <- list(primary = labels, GSE40611 = labels)
set.seed(20260702)
pres <- modulePreservation(
  multiData,
  multiColor,
  referenceNetworks = 1,
  nPermutations = 200,
  networkType = "signed",
  randomSeed = 20260702,
  quickCor = 0,
  verbose = 2
)
saveRDS(pres, layer1_path("results/objects/04_module_preservation.rds"))

zlist <- pres$preservation$Z[[1]][[2]]
obslist <- pres$preservation$observed[[1]][[2]]
mods <- rownames(zlist)
pres_df <- data.frame(
  module = mods,
  Zsummary = zlist$Zsummary.pres,
  medianRank = obslist$medianRank.pres,
  size = zlist$moduleSize,
  stringsAsFactors = FALSE
)
pres_df$preserved <- cut(pres_df$Zsummary, breaks = c(-Inf, 2, 10, Inf),
                         labels = c("none", "weak", "strong"), right = FALSE)
write_tsv(pres_df, layer1_path("results/tables/04_module_preservation.tsv"))

pdf(layer1_path("results/figures/04_preservation_Zsummary.pdf"), width = 7, height = 5)
plot(pres_df$size, pres_df$Zsummary, log = "x", pch = 16,
     xlab = "Module size", ylab = "Zsummary preservation",
     main = "Primary labial modules in GSE40611")
abline(h = c(2, 10), col = c("grey50", "red"), lty = 2)
text(pres_df$size, pres_df$Zsummary, labels = pres_df$module, pos = 3, cex = 0.7)
dev.off()

cd40_module <- cd40_primary$module[1]
cd40_present <- "CD40" %in% rownames(expr406)
cd40_cor <- cd40_partial <- c(rho = NA_real_, p = NA_real_, n = NA_real_, df = NA_real_)
cd40_kme <- NA_real_
if (cd40_present) {
  cd40_expr <- as.numeric(expr406["CD40", traits406$sample_id])
  cd40_cor <- safe_cor(cd40_expr, traits406$is_pSS, method = "spearman")
  covar <- traits406[, c("frac_B", "frac_T", "frac_Myeloid", "frac_Plasma", "frac_Endo", "frac_Fib", "frac_Epi")]
  cd40_partial <- partial_spearman(cd40_expr, traits406$is_pSS, covar)
  if (cd40_module != "grey") {
    module_genes <- intersect(gm$gene[gm$module_color == cd40_module], rownames(expr406))
    if (length(module_genes) >= 5) {
      me <- moduleEigengenes(t(expr406[module_genes, traits406$sample_id, drop = FALSE]),
                             colors = rep(cd40_module, length(module_genes)))$eigengenes[, 1]
      cd40_kme <- suppressWarnings(cor(cd40_expr, me, method = "spearman", use = "complete.obs"))
    }
  }
}
cd40_pres <- pres_df[pres_df$module == cd40_module, ]
if (nrow(cd40_pres) == 0) cd40_pres <- data.frame(module = cd40_module, Zsummary = NA, medianRank = NA, preserved = NA)
rep <- data.frame(
  gene = "CD40",
  primary_module = cd40_module,
  cd40_present_GSE40611 = cd40_present,
  primary_module_Zsummary = cd40_pres$Zsummary[1],
  primary_module_medianRank = cd40_pres$medianRank[1],
  primary_module_preserved = as.character(cd40_pres$preserved[1]),
  cd40_kME_GSE40611_to_primary_module = cd40_kme,
  cd40_cor_pSS_vs_all_nonpSS = cd40_cor["r"],
  cd40_p_pSS_vs_all_nonpSS = cd40_cor["p"],
  cd40_partial_all_lineage_rho = cd40_partial["rho"],
  cd40_partial_all_lineage_p = cd40_partial["p"],
  note = "GSE40611 is parotid Affymetrix and has weaker fraction QC; used as cross-platform anchor, not primary labial evidence.",
  stringsAsFactors = FALSE
)
write_tsv(rep, layer1_path("results/tables/04_cd40_replication.tsv"))

append_provenance("L1-4_common_genes", length(common), "layer1/results/tables/04_module_preservation.tsv",
                  "common_genes", "script-derived", "Rscript layer1/scripts/04_preservation.R", "04_preservation.R")
append_provenance("L1-4_GSE40611_soft_power", soft$power, "layer1/results/tables/04_softpower_GSE40611.tsv",
                  "Power", "chosen first R2>=0.8", "Rscript layer1/scripts/04_preservation.R", "04_preservation.R")
append_provenance("L1-4_CD40_primary_module_Zsummary", signif(rep$primary_module_Zsummary, 4),
                  "layer1/results/tables/04_cd40_replication.tsv", "primary_module_Zsummary",
                  "gene==CD40", "Rscript layer1/scripts/04_preservation.R", "04_preservation.R")

message("Task 4 complete: common genes=", length(common), " CD40 module=", cd40_module)

