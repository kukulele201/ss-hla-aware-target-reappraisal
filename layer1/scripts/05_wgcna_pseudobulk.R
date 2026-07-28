#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(WGCNA)
})
source("/mnt/data3t/ss综合征/layer1/scripts/l1_utils.R")
ensure_l1_dirs()

expr <- read_matrix_tsv(layer1_path("data/processed/pseudobulk_cngb_cxg.tsv"), row_col = 1)
traits <- read_tsv(layer1_path("data/processed/pseudobulk_cngb_cxg_traits.tsv"))
expr <- expr[, traits$sample_id, drop = FALSE]
stopifnot(ncol(expr) == 41, all(colnames(expr) == traits$sample_id), "CD40" %in% rownames(expr))

expr_w <- select_wgcna_genes(expr, n_top = 5000)
datExpr <- t(expr_w)
gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
soft <- pick_power(datExpr)
net <- blockwiseModules(datExpr, power = soft$power, networkType = "signed hybrid",
                        TOMType = "signed", minModuleSize = 20,
                        mergeCutHeight = 0.25, deepSplit = 2,
                        numericLabels = FALSE, maxBlockSize = 5000,
                        saveTOMs = FALSE, verbose = 2)
colors <- net$colors
names(colors) <- colnames(datExpr)
MEs <- orderMEs(net$MEs)
kme <- signedKME(datExpr, MEs, outputColumnName = "kME")
cd40_module <- colors["CD40"]
cd40_kme <- if (paste0("kME", cd40_module) %in% colnames(kme)) kme["CD40", paste0("kME", cd40_module)] else NA_real_
cd40_expr <- datExpr[, "CD40"]
raw <- safe_cor(cd40_expr, traits$is_pSS, method = "spearman")
partial <- partial_spearman(cd40_expr, traits$is_pSS,
                            traits[, c("frac_B", "frac_T", "frac_Myeloid", "frac_Plasma", "frac_Endo", "frac_Fib", "frac_Epi")])

out <- data.frame(
  gene = "CD40",
  analysis_class = "sensitivity_composition_dominated",
  n_samples = nrow(datExpr),
  soft_power = soft$power,
  n_modules = length(setdiff(unique(colors), "grey")),
  module = unname(cd40_module),
  kME_own = cd40_kme,
  cor_SS = raw["r"],
  p_SS = raw["p"],
  partial_all_lineage_rho = partial["rho"],
  partial_all_lineage_p = partial["p"],
  caveat = "Pseudobulk is derived from L3 single-cell data and is composition-dominated; excluded from main L1 verdict.",
  stringsAsFactors = FALSE
)
write_tsv(out, layer1_path("results/tables/05_cd40_pseudobulk_module.tsv"))
write_tsv(data.frame(gene = names(colors), module = unname(colors)),
          layer1_path("results/tables/05_gene_module_pseudobulk.tsv"))

append_provenance("L1-5_pseudobulk_samples", nrow(datExpr), "layer1/results/tables/05_cd40_pseudobulk_module.tsv",
                  "n_samples", "gene==CD40", "Rscript layer1/scripts/05_wgcna_pseudobulk.R", "05_wgcna_pseudobulk.R")
append_provenance("L1-5_CD40_pseudobulk_module", unname(cd40_module),
                  "layer1/results/tables/05_cd40_pseudobulk_module.tsv", "module", "gene==CD40",
                  "Rscript layer1/scripts/05_wgcna_pseudobulk.R", "05_wgcna_pseudobulk.R")

message("Task 5 complete: CD40 pseudobulk module=", cd40_module)

