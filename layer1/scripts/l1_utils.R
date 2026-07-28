suppressPackageStartupMessages({
  library(WGCNA)
})

options(stringsAsFactors = FALSE)
allowWGCNAThreads()

project_root <- function() {
  "/mnt/data3t/ss综合征"
}

layer1_path <- function(...) {
  file.path(project_root(), "layer1", ...)
}

ensure_l1_dirs <- function() {
  dirs <- c(
    layer1_path("data/processed"),
    layer1_path("results/tables"),
    layer1_path("results/figures"),
    layer1_path("results/objects"),
    layer1_path("logs")
  )
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
}

read_tsv <- function(path, ...) {
  if (requireNamespace("data.table", quietly = TRUE)) {
    as.data.frame(data.table::fread(path, data.table = FALSE, ...))
  } else {
    read.delim(path, check.names = FALSE, ...)
  }
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

write_matrix_tsv <- function(mat, path, row_name = "gene") {
  out <- data.frame(row_name = rownames(mat), mat, check.names = FALSE)
  names(out)[1] <- row_name
  write_tsv(out, path)
}

read_matrix_tsv <- function(path, row_col = 1) {
  x <- read_tsv(path)
  rn <- x[[row_col]]
  x[[row_col]] <- NULL
  mat <- as.matrix(x)
  storage.mode(mat) <- "double"
  rownames(mat) <- rn
  mat
}

collapse_by_symbol <- function(mat, symbols) {
  symbols <- as.character(symbols)
  ok <- !is.na(symbols) & symbols != "" & !duplicated(symbols)
  if (!all(ok)) {
    # Keep the highest-mean row per symbol.
    means <- rowMeans(mat, na.rm = TRUE)
    ord <- order(symbols, -means, na.last = TRUE)
    mat2 <- mat[ord, , drop = FALSE]
    sym2 <- symbols[ord]
    keep <- !is.na(sym2) & sym2 != "" & !duplicated(sym2)
    mat2 <- mat2[keep, , drop = FALSE]
    rownames(mat2) <- sym2[keep]
    return(mat2)
  }
  rownames(mat) <- symbols
  mat
}

marker_sets <- function() {
  list(
    B = c("MS4A1", "CD19", "CD79A", "CD79B", "BANK1", "CD74"),
    T = c("CD3D", "CD3E", "CD2", "TRAC", "IL7R", "CD8A", "CD4"),
    Myeloid = c("LYZ", "CD68", "CD14", "FCGR3A", "LST1", "TYROBP"),
    Plasma = c("MZB1", "XBP1", "JCHAIN", "SDC1", "DERL3", "IGHG1"),
    Endo = c("PECAM1", "VWF", "KDR", "ACKR1", "EMCN"),
    Fib = c("COL1A1", "COL1A2", "DCN", "LUM", "PDGFRB", "THY1"),
    Epi = c("AQP5", "PRR4", "MUC7", "KRT19", "KRT7", "EPCAM", "KRT8")
  )
}

control_genes <- function() {
  unique(c(
    "CD40", "CD40LG", "SH2B3", "STAT4", "IL12B",
    "IFI44", "MX1", "OAS1", "ISG15", "IFIT1", "IFIT3", "RSAD2",
    "CXCR5", "BCL6", "AICDA", "CXCL13", "MME",
    unlist(marker_sets(), use.names = FALSE)
  ))
}

nnls_marker_fractions <- function(expr) {
  stopifnot(is.matrix(expr))
  ms <- marker_sets()
  celltypes <- names(ms)
  scores <- sapply(celltypes, function(ct) {
    present <- intersect(ms[[ct]], rownames(expr))
    if (length(present) < 2) {
      rep(NA_real_, ncol(expr))
    } else {
      colMeans(expr[present, , drop = FALSE], na.rm = TRUE)
    }
  })
  rownames(scores) <- colnames(expr)
  scores <- apply(scores, 2, function(v) {
    v <- v - min(v, na.rm = TRUE)
    v <- v + 1e-6
    v
  })
  scores[is.na(scores)] <- 1e-6
  fit <- scores / rowSums(scores)
  as.data.frame(fit)
}

marker_immune_score <- function(expr) {
  ms <- marker_sets()
  immune <- unique(unlist(ms[c("B", "T", "Myeloid", "Plasma")], use.names = FALSE))
  present <- intersect(immune, rownames(expr))
  if (length(present) < 5) return(rep(NA_real_, ncol(expr)))
  colMeans(expr[present, , drop = FALSE], na.rm = TRUE)
}

trait_focus_score <- function(meta) {
  if (!"tissue" %in% names(meta)) return(rep(NA_real_, nrow(meta)))
  lab <- suppressWarnings(as.numeric(meta$labial_focus_score))
  par <- suppressWarnings(as.numeric(meta$parotid_focus_score))
  ifelse(meta$tissue == "labial", lab, ifelse(meta$tissue == "parotid", par, NA_real_))
}

standardize_traits <- function(meta, fractions, gse) {
  stopifnot(all(meta$sample_id == rownames(fractions)))
  out <- data.frame(
    sample_id = meta$sample_id,
    donor_id = if ("sjnumber" %in% names(meta)) meta$sjnumber else meta$sample_id,
    disease = meta$disease,
    is_pSS = as.integer(meta$disease == "pSS"),
    is_healthy = as.integer(meta$disease == "healthy"),
    tissue = if ("tissue" %in% names(meta)) meta$tissue else NA_character_,
    sex = if ("sex" %in% names(meta)) meta$sex else NA_character_,
    batch = if ("batch" %in% names(meta)) meta$batch else NA_character_,
    focus_score = if (gse == "GSE173808") trait_focus_score(meta) else NA_real_,
    anti_SSA = if ("ssa" %in% names(meta)) as.integer(meta$ssa == "Positive") else NA_real_,
    stringsAsFactors = FALSE
  )
  colnames(fractions) <- paste0("frac_", colnames(fractions))
  cbind(out, fractions)
}

load_processed <- function(gse, tissue = NULL) {
  expr_path <- layer1_path("data/processed", paste0(gse, "_expr_symbol.tsv"))
  traits_path <- layer1_path("data/processed", paste0(gse, "_traits.tsv"))
  expr <- read_matrix_tsv(expr_path, row_col = 1)
  traits <- read_tsv(traits_path)
  rownames(traits) <- traits$sample_id
  common <- intersect(colnames(expr), traits$sample_id)
  expr <- expr[, common, drop = FALSE]
  traits <- traits[common, , drop = FALSE]
  if (!is.null(tissue)) {
    keep <- traits$tissue == tissue
    keep[is.na(keep)] <- FALSE
    expr <- expr[, keep, drop = FALSE]
    traits <- traits[keep, , drop = FALSE]
  }
  list(expr = expr, traits = traits)
}

select_wgcna_genes <- function(expr, n_top = 7000) {
  keep <- apply(expr, 1, function(v) sd(v, na.rm = TRUE) > 0)
  expr <- expr[keep, , drop = FALSE]
  vars <- apply(expr, 1, mad, na.rm = TRUE)
  ranked <- names(sort(vars, decreasing = TRUE))
  selected <- unique(c(head(ranked, min(n_top, length(ranked))), intersect(control_genes(), rownames(expr))))
  expr[selected, , drop = FALSE]
}

pick_power <- function(datExpr, network_type = "signed hybrid") {
  powers <- c(1:20, 22, 24, 26, 28, 30)
  sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = network_type, verbose = 0)
  fit <- sft$fitIndices
  ok <- fit$SFT.R.sq >= 0.80
  if (any(ok, na.rm = TRUE)) {
    p <- fit$Power[which(ok)[1]]
  } else {
    p <- fit$Power[which.max(fit$SFT.R.sq)]
    warning("No soft power reached R2>=0.80; using maximum observed R2 power=", p)
  }
  list(power = p, fit = fit)
}

partial_spearman <- function(x, y, covar) {
  df <- data.frame(x = x, y = y, covar, check.names = FALSE)
  df <- df[complete.cases(df), , drop = FALSE]
  k <- ncol(df) - 2
  if (nrow(df) <= k + 4) {
    return(c(rho = NA_real_, p = NA_real_, n = nrow(df), df = nrow(df) - k - 2))
  }
  rx <- rank(df$x, ties.method = "average")
  ry <- rank(df$y, ties.method = "average")
  if (k > 0) {
    C <- as.data.frame(lapply(df[, -(1:2), drop = FALSE], rank, ties.method = "average"))
    rx <- resid(lm(rx ~ ., data = C))
    ry <- resid(lm(ry ~ ., data = C))
  }
  ct <- suppressWarnings(cor.test(rx, ry, method = "pearson"))
  c(rho = unname(ct$estimate), p = ct$p.value, n = nrow(df), df = nrow(df) - k - 2)
}

append_provenance <- function(result_id, value, source_file, column = "", row_filter = "",
                              command = "", script = "") {
  path <- layer1_path("number_provenance_layer1.md")
  if (!file.exists(path)) {
    writeLines(c(
      "# Layer 1 number provenance",
      "",
      "result_id\tvalue\tsource_file\tcolumn\trow_filter\tcommand\tscript"
    ), path)
  }
  line <- paste(result_id, value, source_file, column, row_filter, command, script, sep = "\t")
  cat(line, "\n", file = path, append = TRUE)
}

safe_cor <- function(x, y, method = "spearman") {
  ok <- complete.cases(x, y)
  if (sum(ok) < 4 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(c(r = NA_real_, p = NA_real_, n = sum(ok)))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = method, exact = FALSE))
  c(r = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}

bh <- function(p) {
  out <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  out[ok] <- p.adjust(p[ok], method = "BH")
  out
}
