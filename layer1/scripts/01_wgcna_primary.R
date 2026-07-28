#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(WGCNA)
})
source("/mnt/data3t/ss综合征/layer1/scripts/l1_utils.R")
ensure_l1_dirs()

dat <- load_processed("GSE173808", tissue = "labial")
expr <- dat$expr
traits <- dat$traits
stopifnot(ncol(expr) == nrow(traits), all(colnames(expr) == traits$sample_id))
stopifnot(sum(traits$disease == "pSS") == 38, sum(traits$disease == "sicca") == 19)

expr_w <- select_wgcna_genes(expr, n_top = 7000)
datExpr <- t(expr_w)
gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) {
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
  traits <- traits[match(rownames(datExpr), traits$sample_id), ]
}
stopifnot(ncol(datExpr) >= 3000, "CD40" %in% colnames(datExpr))

soft <- pick_power(datExpr)
power <- soft$power
write_tsv(soft$fit, layer1_path("results/tables/01_softpower_primary.tsv"))

pdf(layer1_path("results/figures/01_softthreshold_primary.pdf"), width = 7, height = 4)
par(mfrow = c(1, 2))
plot(soft$fit$Power, soft$fit$SFT.R.sq, type = "b", xlab = "Power",
     ylab = "Scale-free R2", main = "Primary labial")
abline(h = 0.8, col = "red", lty = 2)
plot(soft$fit$Power, soft$fit$mean.k., type = "b", xlab = "Power",
     ylab = "Mean connectivity", main = "Connectivity")
dev.off()

net <- blockwiseModules(
  datExpr,
  power = power,
  networkType = "signed hybrid",
  TOMType = "signed",
  minModuleSize = 30,
  mergeCutHeight = 0.25,
  deepSplit = 2,
  numericLabels = FALSE,
  maxBlockSize = 5000,
  saveTOMs = FALSE,
  verbose = 3
)

colors <- net$colors
names(colors) <- colnames(datExpr)
MEs <- orderMEs(net$MEs)
kme <- signedKME(datExpr, MEs, outputColumnName = "kME")
own_kme <- sapply(names(colors), function(g) {
  col <- paste0("kME", colors[g])
  if (col %in% colnames(kme)) kme[g, col] else NA_real_
})

gene_module <- data.frame(
  gene = names(colors),
  module_color = unname(colors),
  kME_own = as.numeric(own_kme),
  stringsAsFactors = FALSE
)
write_tsv(gene_module, layer1_path("results/tables/01_gene_module_primary.tsv"))

me_df <- data.frame(sample_id = rownames(MEs), MEs, check.names = FALSE)
write_tsv(me_df, layer1_path("results/tables/01_module_eigengenes_primary.tsv"))
saveRDS(list(net = net, datExpr = datExpr, traits = traits, gene_module = gene_module),
        layer1_path("results/objects/01_wgcna_primary.rds"))

pdf(layer1_path("results/figures/01_dendro_modules_primary.pdf"), width = 10, height = 5)
plotDendroAndColors(net$dendrograms[[1]], colors[net$blockGenes[[1]]],
                    "Module colors", dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()

n_modules <- length(setdiff(unique(colors), "grey"))
grey_fraction <- mean(colors == "grey")
qc <- data.frame(
  cohort = "GSE173808",
  tissue = "labial",
  samples = nrow(datExpr),
  genes_input = ncol(datExpr),
  soft_power = power,
  n_modules = n_modules,
  grey_fraction = grey_fraction,
  stringsAsFactors = FALSE
)
write_tsv(qc, layer1_path("results/tables/01_wgcna_primary_qc.tsv"))
stopifnot(n_modules >= 6, grey_fraction < 0.5)

append_provenance("L1-1_primary_soft_power", power, "layer1/results/tables/01_wgcna_primary_qc.tsv",
                  "soft_power", "cohort==GSE173808&tissue==labial",
                  "Rscript layer1/scripts/01_wgcna_primary.R", "01_wgcna_primary.R")
append_provenance("L1-1_primary_n_modules", n_modules, "layer1/results/tables/01_wgcna_primary_qc.tsv",
                  "n_modules", "cohort==GSE173808&tissue==labial",
                  "Rscript layer1/scripts/01_wgcna_primary.R", "01_wgcna_primary.R")
append_provenance("L1-1_primary_grey_fraction", signif(grey_fraction, 4), "layer1/results/tables/01_wgcna_primary_qc.tsv",
                  "grey_fraction", "cohort==GSE173808&tissue==labial",
                  "Rscript layer1/scripts/01_wgcna_primary.R", "01_wgcna_primary.R")

message("Task 1 complete: power=", power, " modules=", n_modules)

