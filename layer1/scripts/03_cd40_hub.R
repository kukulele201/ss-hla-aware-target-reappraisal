#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(WGCNA)
})
source("/mnt/data3t/ss综合征/layer1/scripts/l1_utils.R")
ensure_l1_dirs()

gm <- read_tsv(layer1_path("results/tables/01_gene_module_primary.tsv"))
mt <- read_tsv(layer1_path("results/tables/02_module_trait_primary.tsv"))
obj <- readRDS(layer1_path("results/objects/01_wgcna_primary.rds"))
datExpr <- obj$datExpr
traits <- obj$traits
stopifnot("CD40" %in% colnames(datExpr))

cd40_row <- gm[gm$gene == "CD40", ]
stopifnot(nrow(cd40_row) == 1)
cd40_module <- cd40_row$module_color
cd40_expr <- datExpr[, "CD40"]

raw <- safe_cor(cd40_expr, traits$is_pSS, method = "spearman")
partial_B <- partial_spearman(cd40_expr, traits$is_pSS, traits[, "frac_B", drop = FALSE])
nonB <- data.frame(nonB_immune = traits$frac_T + traits$frac_Myeloid + traits$frac_Plasma)
partial_nonB <- partial_spearman(cd40_expr, traits$is_pSS, nonB)
all_lineage <- traits[, c("frac_B", "frac_T", "frac_Myeloid", "frac_Plasma", "frac_Endo", "frac_Fib", "frac_Epi")]
partial_all <- partial_spearman(cd40_expr, traits$is_pSS, all_lineage)
focus_adj <- partial_spearman(cd40_expr, traits$is_pSS, data.frame(focus_score = traits$focus_score))

mod_info <- mt[mt$module == cd40_module, ]
module_composition_flag <- if (nrow(mod_info)) mod_info$composition_flag else NA
module_padj_SS <- if (nrow(mod_info)) mod_info$padj_SS else NA_real_
module_annotation <- if (nrow(mod_info)) mod_info$celltype_annotation else "unassigned"

is_hub <- FALSE
intramodular_rank <- NA_integer_
partners <- data.frame()
if (!is.na(cd40_module) && cd40_module != "grey") {
  genes <- gm$gene[gm$module_color == cd40_module]
  expr_mod <- datExpr[, intersect(genes, colnames(datExpr)), drop = FALSE]
  conn <- intramodularConnectivity.fromExpr(expr_mod, colors = rep(cd40_module, ncol(expr_mod)),
                                            networkType = "signed hybrid")
  ranks <- rank(-conn$kWithin, ties.method = "min")
  names(ranks) <- rownames(conn)
  intramodular_rank <- as.integer(ranks["CD40"])
  is_hub <- isTRUE(cd40_row$kME_own >= 0.8 && intramodular_rank <= 20)
  cors <- cor(expr_mod, cd40_expr, method = "spearman", use = "pairwise.complete.obs")
  cors <- sort(cors[, 1], decreasing = TRUE)
  partners <- data.frame(gene = names(cors), spearman_to_CD40 = as.numeric(cors),
                         module = cd40_module)
  partners <- partners[partners$gene != "CD40", ][seq_len(min(50, nrow(partners) - 1)), ]
} else {
  cors <- cor(datExpr, cd40_expr, method = "spearman", use = "pairwise.complete.obs")
  cors <- sort(cors[, 1], decreasing = TRUE)
  partners <- data.frame(gene = names(cors), spearman_to_CD40 = as.numeric(cors),
                         module = gm$module_color[match(names(cors), gm$gene)])
  partners <- partners[partners$gene != "CD40", ][seq_len(50), ]
}

partials <- c(partial_B["p"], partial_nonB["p"], partial_all["p"])
survive_all <- all(partials < 0.05, na.rm = FALSE)
drop_all <- all(partials >= 0.05, na.rm = FALSE)
gene_level <- if (survive_all) "survives_all_covariates" else if (drop_all) "drops_all_covariates" else "ambiguous"

if (cd40_module == "grey" || is.na(module_padj_SS) || module_padj_SS >= 0.05 || abs(cd40_row$kME_own) < 0.3) {
  verdict <- "co-expression-silent"
} else if (!isTRUE(module_composition_flag) && survive_all && is_hub) {
  verdict <- "genuine-hub"
} else if (isTRUE(module_composition_flag) && survive_all && is_hub) {
  verdict <- "immune-module-hub"
} else if (isTRUE(module_composition_flag) && drop_all) {
  verdict <- "composition-associated"
} else {
  verdict <- "ambiguous"
}
allowed <- c("genuine-hub", "immune-module-hub", "composition-associated",
             "co-expression-silent", "below_expression_filter", "ambiguous")
stopifnot(verdict %in% allowed)

out <- data.frame(
  gene = "CD40",
  module = cd40_module,
  kME_own = cd40_row$kME_own,
  intramodular_rank = intramodular_rank,
  is_hub = is_hub,
  module_padj_SS = module_padj_SS,
  module_composition_flag = module_composition_flag,
  celltype_annotation = module_annotation,
  cd40_raw_cor_SS = raw["r"],
  cd40_raw_p_SS = raw["p"],
  partial_B_frac_rho = partial_B["rho"],
  partial_B_frac_p = partial_B["p"],
  partial_nonB_immune_rho = partial_nonB["rho"],
  partial_nonB_immune_p = partial_nonB["p"],
  partial_all_lineage_rho = partial_all["rho"],
  partial_all_lineage_p = partial_all["p"],
  partial_focus_rho = focus_adj["rho"],
  partial_focus_p = focus_adj["p"],
  gene_level_deconfound = gene_level,
  verdict = verdict,
  note = ifelse(cd40_module == "grey",
                "CD40 is present but unassigned to a WGCNA module in the primary labial network; direct multi-covariate partials are still reported.",
                "CD40 assigned to a non-grey module; verdict follows module-composition x gene-partial grid."),
  stringsAsFactors = FALSE
)
write_tsv(out, layer1_path("results/tables/03_cd40_module_primary.tsv"))
write_tsv(partners, layer1_path("results/tables/03_cd40_module_partners.tsv"))

stopifnot(all(c("partial_B_frac_p", "partial_nonB_immune_p", "partial_all_lineage_p") %in% names(out)))

append_provenance("L1-3_CD40_module", cd40_module, "layer1/results/tables/03_cd40_module_primary.tsv",
                  "module", "gene==CD40", "Rscript layer1/scripts/03_cd40_hub.R", "03_cd40_hub.R")
append_provenance("L1-3_CD40_kME", signif(cd40_row$kME_own, 4), "layer1/results/tables/03_cd40_module_primary.tsv",
                  "kME_own", "gene==CD40", "Rscript layer1/scripts/03_cd40_hub.R", "03_cd40_hub.R")
append_provenance("L1-3_CD40_raw_cor_SS", signif(raw["r"], 4), "layer1/results/tables/03_cd40_module_primary.tsv",
                  "cd40_raw_cor_SS", "gene==CD40", "Rscript layer1/scripts/03_cd40_hub.R", "03_cd40_hub.R")
append_provenance("L1-3_CD40_verdict_primary", verdict, "layer1/results/tables/03_cd40_module_primary.tsv",
                  "verdict", "gene==CD40", "Rscript layer1/scripts/03_cd40_hub.R", "03_cd40_hub.R")

message("Task 3 complete: CD40 module=", cd40_module, " verdict=", verdict)

