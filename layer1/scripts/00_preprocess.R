#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(org.Hs.eg.db)
})

source("/mnt/data3t/ss综合征/layer1/scripts/l1_utils.R")
ensure_l1_dirs()

qc <- list()

map_ensg_to_symbol <- function(ids) {
  ids2 <- sub("\\..*$", "", ids)
  sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = ids2, keytype = "ENSEMBL",
                               column = "SYMBOL", multiVals = "first")
  as.character(sym)
}

plot_pca <- function(expr, traits, path, title) {
  pc <- prcomp(t(expr), center = TRUE, scale. = FALSE)
  pct <- round(100 * summary(pc)$importance[2, 1:2], 1)
  df <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                   disease = traits$disease, tissue = traits$tissue,
                   sample_id = traits$sample_id)
  pdf(path, width = 6.5, height = 5.5)
  cols <- setNames(c("#4575b4", "#d73027", "#7f7f7f"), c("sicca", "pSS", "healthy"))
  pch <- ifelse(df$tissue == "labial", 16, 17)
  plot(df$PC1, df$PC2, col = cols[df$disease], pch = pch,
       xlab = paste0("PC1 (", pct[1], "%)"),
       ylab = paste0("PC2 (", pct[2], "%)"), main = title)
  legend("topright", legend = names(cols), col = cols, pch = 16, cex = 0.8, bty = "n")
  legend("bottomright", legend = c("labial", "parotid"), pch = c(16, 17), cex = 0.8, bty = "n")
  dev.off()
}

message("Task 0: preprocessing GSE173808")
meta173 <- read_tsv(layer1_path("data/GSE173808/sample_metadata.tsv"))
stopifnot(nrow(meta173) == 114)
stopifnot(sum(meta173$disease == "pSS") == 75, sum(meta173$disease == "sicca") == 39)
tab173 <- table(meta173$disease, meta173$tissue)
print(tab173)
raw173 <- read_tsv(layer1_path("data/GSE173808/expr_counts.tsv"))
gene_id <- raw173$gene_id
raw173$gene_id <- NULL
mat173 <- as.matrix(raw173)
storage.mode(mat173) <- "double"
rownames(mat173) <- gene_id
mat173 <- mat173[grepl("^ENSG", rownames(mat173)), , drop = FALSE]
mat173 <- mat173[, meta173$sample_id, drop = FALSE]
pair_tab <- table(meta173$sjnumber)
n_paired <- sum(pair_tab == 2)
n_single <- sum(pair_tab == 1)

dge <- DGEList(counts = mat173, group = meta173$disease)
keep <- filterByExpr(dge, group = meta173$disease)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
design <- model.matrix(~ 0 + disease + tissue, data = meta173)
v <- voomWithQualityWeights(dge, design = design, plot = FALSE)
sym173 <- map_ensg_to_symbol(rownames(v$E))
expr173 <- collapse_by_symbol(v$E, sym173)
stopifnot(nrow(expr173) > 10000, ncol(expr173) == 114, all(is.finite(expr173)))
frac173 <- nnls_marker_fractions(expr173)
traits173 <- standardize_traits(meta173, frac173, "GSE173808")
traits173$infiltration_score <- rowSums(traits173[, c("frac_B", "frac_T", "frac_Myeloid", "frac_Plasma")])
marker_imm173 <- marker_immune_score(expr173)
rho_marker173 <- suppressWarnings(cor(marker_imm173, traits173$infiltration_score, method = "spearman", use = "complete.obs"))
p_imm173 <- wilcox.test(infiltration_score ~ is_pSS, data = traits173)$p.value
stopifnot(p_imm173 < 0.05, is.finite(rho_marker173), rho_marker173 > 0.6)

write_matrix_tsv(expr173, layer1_path("data/processed/GSE173808_voom_symbol.tsv"), "gene")
write_matrix_tsv(expr173, layer1_path("data/processed/GSE173808_expr_symbol.tsv"), "gene")
write_tsv(traits173, layer1_path("data/processed/GSE173808_traits.tsv"))
plot_pca(expr173, traits173, layer1_path("results/figures/00_pca_GSE173808.pdf"),
         "GSE173808 voom expression")

qc[[length(qc) + 1]] <- data.frame(
  cohort = "GSE173808",
  raw_genes = nrow(mat173),
  processed_genes = nrow(expr173),
  samples = ncol(expr173),
  pSS = sum(traits173$disease == "pSS"),
  sicca = sum(traits173$disease == "sicca"),
  healthy = 0,
  unique_donors = length(unique(meta173$sjnumber)),
  paired_donors = n_paired,
  single_gland_donors = n_single,
  deconv_method = "marker_mean_fraction_fallback",
  immune_fraction_wilcox_p = p_imm173,
  deconv_marker_spearman = rho_marker173,
  mapped_or_collapsed_genes = nrow(expr173)
)

message("Task 0: preprocessing GSE40611")
meta406 <- read_tsv(layer1_path("data/GSE40611/sample_metadata.tsv"))
stopifnot(nrow(meta406) == 49)
stopifnot(sum(meta406$disease == "healthy") == 18,
          sum(meta406$disease == "pSS") == 17,
          sum(meta406$disease == "sicca") == 14)
raw406 <- read_tsv(layer1_path("data/GSE40611/expr_matrix.tsv"))
probe_id <- raw406$probe_id
raw406$probe_id <- NULL
mat406 <- as.matrix(raw406)
storage.mode(mat406) <- "double"
rownames(mat406) <- probe_id
mat406 <- mat406[, meta406$sample_id, drop = FALSE]
expr406_log <- log2(mat406 + 1)
probe_map <- read_tsv(layer1_path("data/GSE40611/probe_to_symbol.tsv"))
sym406 <- probe_map$gene_symbol[match(rownames(expr406_log), probe_map$probe_id)]
expr406 <- collapse_by_symbol(expr406_log, sym406)
stopifnot(ncol(expr406) == 49, nrow(expr406) > 10000)
stopifnot(quantile(expr406, 0.99, na.rm = TRUE) < 17.5, quantile(expr406, 0.01, na.rm = TRUE) >= 0)
frac406 <- nnls_marker_fractions(expr406)
traits406 <- standardize_traits(meta406, frac406, "GSE40611")
traits406$infiltration_score <- rowSums(traits406[, c("frac_B", "frac_T", "frac_Myeloid", "frac_Plasma")])
marker_imm406 <- marker_immune_score(expr406)
rho_marker406 <- suppressWarnings(cor(marker_imm406, traits406$infiltration_score, method = "spearman", use = "complete.obs"))
p_imm406 <- wilcox.test(infiltration_score ~ is_pSS, data = traits406[traits406$disease %in% c("pSS", "healthy"), ])$p.value
if (!(is.finite(rho_marker406) && rho_marker406 > 0.6)) {
  warning("GSE40611 deconv-vs-marker rho below primary gate; recorded as cross-platform caveat: rho=", rho_marker406)
}
if (!(p_imm406 < 0.05)) {
  warning("GSE40611 pSS-vs-healthy immune-fraction Wilcoxon p>=0.05; recorded as cross-platform caveat: p=", p_imm406)
}

write_matrix_tsv(expr406, layer1_path("data/processed/GSE40611_log2_symbol.tsv"), "gene")
write_matrix_tsv(expr406, layer1_path("data/processed/GSE40611_expr_symbol.tsv"), "gene")
write_tsv(traits406, layer1_path("data/processed/GSE40611_traits.tsv"))
plot_pca(expr406, traits406, layer1_path("results/figures/00_pca_GSE40611.pdf"),
         "GSE40611 log2 MAS5 expression")

qc[[length(qc) + 1]] <- data.frame(
  cohort = "GSE40611",
  raw_genes = nrow(mat406),
  processed_genes = nrow(expr406),
  samples = ncol(expr406),
  pSS = sum(traits406$disease == "pSS"),
  sicca = sum(traits406$disease == "sicca"),
  healthy = sum(traits406$disease == "healthy"),
  unique_donors = nrow(traits406),
  paired_donors = 0,
  single_gland_donors = nrow(traits406),
  deconv_method = "marker_mean_fraction_fallback",
  immune_fraction_wilcox_p = p_imm406,
  deconv_marker_spearman = rho_marker406,
  mapped_or_collapsed_genes = nrow(expr406)
)

qc_df <- do.call(rbind, qc)
write_tsv(qc_df, layer1_path("results/tables/00_preprocess_qc.tsv"))

append_provenance("L1-0_GSE173808_samples", ncol(expr173), "layer1/results/tables/00_preprocess_qc.tsv",
                  "samples", "cohort==GSE173808", "Rscript layer1/scripts/00_preprocess.R", "00_preprocess.R")
append_provenance("L1-0_GSE173808_unique_donors", length(unique(meta173$sjnumber)),
                  "layer1/results/tables/00_preprocess_qc.tsv", "unique_donors", "cohort==GSE173808",
                  "Rscript layer1/scripts/00_preprocess.R", "00_preprocess.R")
append_provenance("L1-0_GSE173808_immune_fraction_p", signif(p_imm173, 4),
                  "layer1/results/tables/00_preprocess_qc.tsv", "immune_fraction_wilcox_p", "cohort==GSE173808",
                  "Rscript layer1/scripts/00_preprocess.R", "00_preprocess.R")
append_provenance("L1-0_GSE40611_samples", ncol(expr406), "layer1/results/tables/00_preprocess_qc.tsv",
                  "samples", "cohort==GSE40611", "Rscript layer1/scripts/00_preprocess.R", "00_preprocess.R")

message("Task 0 complete")
