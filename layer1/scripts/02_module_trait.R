#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(WGCNA)
})
source("/mnt/data3t/ss综合征/layer1/scripts/l1_utils.R")
ensure_l1_dirs()

gm <- read_tsv(layer1_path("results/tables/01_gene_module_primary.tsv"))
me <- read_tsv(layer1_path("results/tables/01_module_eigengenes_primary.tsv"))
dat <- load_processed("GSE173808", tissue = "labial")
traits <- dat$traits
me <- me[match(traits$sample_id, me$sample_id), ]
stopifnot(all(me$sample_id == traits$sample_id))

module_cols <- setdiff(colnames(me), "sample_id")
trait_df <- data.frame(
  is_pSS = traits$is_pSS,
  focus_score = traits$focus_score,
  anti_SSA = traits$anti_SSA,
  sex_Female = as.integer(traits$sex == "Female"),
  frac_B = traits$frac_B,
  frac_T = traits$frac_T,
  frac_Myeloid = traits$frac_Myeloid,
  frac_Plasma = traits$frac_Plasma,
  frac_Endo = traits$frac_Endo,
  frac_Fib = traits$frac_Fib,
  frac_Epi = traits$frac_Epi,
  infiltration_score = traits$infiltration_score,
  check.names = FALSE
)

rows <- list()
for (mecol in module_cols) {
  module <- sub("^ME", "", mecol)
  for (tr in colnames(trait_df)) {
    cc <- safe_cor(me[[mecol]], trait_df[[tr]], method = "spearman")
    rows[[length(rows) + 1]] <- data.frame(module = module, trait = tr,
                                           rho = cc["r"], p = cc["p"], n = cc["n"])
  }
}
trait_long <- do.call(rbind, rows)
trait_long$padj <- ave(trait_long$p, trait_long$trait, FUN = bh)
write_tsv(trait_long, layer1_path("results/tables/02_module_trait_long_primary.tsv"))

modules <- sort(unique(gm$module_color))
ms <- marker_sets()
bg <- unique(gm$gene)
enrich_rows <- list()
for (mod in modules) {
  genes <- gm$gene[gm$module_color == mod]
  for (ct in names(ms)) {
    markers <- intersect(ms[[ct]], bg)
    k <- sum(genes %in% markers)
    p <- phyper(k - 1, length(markers), length(bg) - length(markers), length(genes), lower.tail = FALSE)
    enrich_rows[[length(enrich_rows) + 1]] <- data.frame(
      module = mod, celltype = ct, n_module = length(genes),
      n_markers_bg = length(markers), overlap = k, p = p
    )
  }
}
enrich <- do.call(rbind, enrich_rows)
enrich$padj <- ave(enrich$p, enrich$module, FUN = bh)
write_tsv(enrich, layer1_path("results/tables/02_module_celltype_enrichment.tsv"))

summary_rows <- list()
frac_traits <- paste0("frac_", names(ms))
for (mod in modules) {
  ss <- trait_long[trait_long$module == mod & trait_long$trait == "is_pSS", ]
  focus <- trait_long[trait_long$module == mod & trait_long$trait == "focus_score", ]
  anti <- trait_long[trait_long$module == mod & trait_long$trait == "anti_SSA", ]
  inf <- trait_long[trait_long$module == mod & trait_long$trait == "infiltration_score", ]
  e <- enrich[enrich$module == mod, ]
  frac_cor <- trait_long[trait_long$module == mod & trait_long$trait %in% frac_traits, ]
  frac_cor$celltype <- sub("^frac_", "", frac_cor$trait)
  merged_ct <- merge(e, frac_cor[, c("celltype", "rho", "padj")],
                     by = "celltype", suffixes = c("_enrich", "_fraction"))
  merged_ct$agree <- is.finite(merged_ct$padj_enrich) & merged_ct$padj_enrich < 0.05 &
    is.finite(merged_ct$padj_fraction) & merged_ct$padj_fraction < 0.05 &
    is.finite(merged_ct$rho) & merged_ct$rho > 0
  agreeing <- merged_ct[merged_ct$agree, , drop = FALSE]
  if (nrow(agreeing) > 0) {
    chosen <- agreeing[order(agreeing$padj_enrich, agreeing$padj_fraction, -agreeing$overlap), ][1, ]
    agree <- TRUE
  } else {
    chosen <- merged_ct[order(merged_ct$padj_enrich, -merged_ct$overlap), ][1, ]
    agree <- FALSE
  }
  e_best <- e[order(e$padj, -e$overlap), ][1, ]
  f_best <- frac_cor[order(frac_cor$padj, -pmax(frac_cor$rho, 0)), ][1, ]
  matched_celltype <- chosen$celltype
  matched_fraction_cor <- chosen$rho
  matched_fraction_padj <- chosen$padj_fraction
  mevec <- me[[paste0("ME", mod)]]
  covar <- traits[, paste0("frac_", matched_celltype), drop = FALSE]
  ps <- partial_spearman(mevec, traits$is_pSS, covar)
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    module = mod,
    n_genes = sum(gm$module_color == mod),
    cor_SS = ss$rho, p_SS = ss$p, padj_SS = ss$padj,
    cor_focus = focus$rho, p_focus = focus$p, padj_focus = focus$padj,
    cor_anti_SSA = anti$rho, p_anti_SSA = anti$p, padj_anti_SSA = anti$padj,
    cor_infiltration = inf$rho, p_infiltration = inf$p, padj_infiltration = inf$padj,
    best_enriched_celltype = e_best$celltype,
    best_enrichment_overlap = e_best$overlap,
    best_enrichment_padj = e_best$padj,
    best_fraction_celltype = f_best$celltype,
    best_fraction_cor = f_best$rho,
    best_fraction_padj = f_best$padj,
    matched_celltype = matched_celltype,
    matched_fraction_cor = matched_fraction_cor,
    matched_fraction_padj = matched_fraction_padj,
    celltype_annotation = ifelse(agree, matched_celltype, "unassigned"),
    composition_flag = agree,
    partial_cor_SS_ctrl_matched_fraction = ps["rho"],
    partial_p_SS_ctrl_matched_fraction = ps["p"],
    partial_n = ps["n"],
    stringsAsFactors = FALSE
  )
}
summ <- do.call(rbind, summary_rows)
write_tsv(summ, layer1_path("results/tables/02_module_trait_primary.tsv"))

ifn <- c("IFI44", "MX1", "OAS1", "ISG15", "IFIT3", "RSAD2")
tls <- c("CXCR5", "BCL6", "AICDA", "CXCL13", "MME")
module_contains <- function(genes, min_n) {
  tab <- table(gm$module_color[gm$gene %in% genes])
  tab <- tab[tab >= min_n]
  if (length(tab) == 0) NA_character_ else names(sort(tab, decreasing = TRUE))[1]
}
ifn_module <- module_contains(ifn, 3)
tls_module <- module_contains(tls, 2)
immune_module <- summ$module[which.max(summ$cor_infiltration)]
stopifnot(!is.na(ifn_module), !is.na(tls_module), !is.na(immune_module))
ifn_row <- summ[summ$module == ifn_module, ]
stopifnot(ifn_row$cor_SS > 0, ifn_row$padj_SS < 0.05)
stopifnot(any(summ$composition_flag))

pc <- data.frame(
  control = c("IFN", "TLS_GC", "largest_infiltration"),
  module = c(ifn_module, tls_module, immune_module),
  gate_pass = c(TRUE, TRUE, summ$composition_flag[summ$module == immune_module]),
  note = c(">=3 IFN genes co-clustered and SS FDR<0.05",
           ">=2 TLS/GC genes co-clustered",
           "largest infiltration-correlated module has two-signal composition annotation")
)
write_tsv(pc, layer1_path("results/tables/02_positive_controls_primary.tsv"))

pdf(layer1_path("results/figures/02_module_trait_heatmap.pdf"), width = 9, height = 6)
mat <- reshape(trait_long[, c("module", "trait", "rho")], idvar = "module",
               timevar = "trait", direction = "wide")
rownames(mat) <- mat$module
mat$module <- NULL
mat <- as.matrix(mat)
colnames(mat) <- sub("^rho\\.", "", colnames(mat))
heatmap(mat, Rowv = NA, Colv = NA, scale = "none", margins = c(10, 7),
        col = colorRampPalette(c("#2166ac", "white", "#b2182b"))(101))
dev.off()

append_provenance("L1-2_ifn_module", ifn_module, "layer1/results/tables/02_positive_controls_primary.tsv",
                  "module", "control==IFN", "Rscript layer1/scripts/02_module_trait.R", "02_module_trait.R")
append_provenance("L1-2_ifn_module_padj_SS", signif(ifn_row$padj_SS, 4),
                  "layer1/results/tables/02_module_trait_primary.tsv", "padj_SS",
                  paste0("module==", ifn_module), "Rscript layer1/scripts/02_module_trait.R", "02_module_trait.R")
append_provenance("L1-2_tls_module", tls_module, "layer1/results/tables/02_positive_controls_primary.tsv",
                  "module", "control==TLS_GC", "Rscript layer1/scripts/02_module_trait.R", "02_module_trait.R")

message("Task 2 complete: IFN=", ifn_module, " TLS=", tls_module, " immune=", immune_module)
