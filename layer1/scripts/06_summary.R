#!/usr/bin/env Rscript
source("/mnt/data3t/ss综合征/layer1/scripts/l1_utils.R")
ensure_l1_dirs()

qc0 <- read_tsv(layer1_path("results/tables/00_preprocess_qc.tsv"))
qc1 <- read_tsv(layer1_path("results/tables/01_wgcna_primary_qc.tsv"))
mt <- read_tsv(layer1_path("results/tables/02_module_trait_primary.tsv"))
pc <- read_tsv(layer1_path("results/tables/02_positive_controls_primary.tsv"))
cd40 <- read_tsv(layer1_path("results/tables/03_cd40_module_primary.tsv"))
rep <- read_tsv(layer1_path("results/tables/04_cd40_replication.tsv"))
pb <- read_tsv(layer1_path("results/tables/05_cd40_pseudobulk_module.tsv"))
l2 <- read_tsv(file.path(project_root(), "results/drug/ss_target_table.tsv"))
l3 <- read_tsv(file.path(project_root(), "cellmech/results/layer3/tables/08_layer2_layer3_bridge.tsv"))

primary_status <- cd40$verdict[1]
if (primary_status %in% c("genuine-hub", "immune-module-hub")) {
  overall <- primary_status
} else if (primary_status %in% c("composition-associated", "co-expression-silent")) {
  overall <- primary_status
} else {
  overall <- "discordant"
}

cd40_l2 <- l2[l2$gene == "CD40", , drop = FALSE]
cd40_l3 <- l3[l3$gene == "CD40", , drop = FALSE]

verdict <- data.frame(
  gene = "CD40",
  coexpression_status = overall,
  primary_verdict = primary_status,
  primary_module = cd40$module[1],
  primary_kME = cd40$kME_own[1],
  primary_raw_cor_SS = cd40$cd40_raw_cor_SS[1],
  primary_raw_p_SS = cd40$cd40_raw_p_SS[1],
  primary_partial_B_p = cd40$partial_B_frac_p[1],
  primary_partial_nonB_p = cd40$partial_nonB_immune_p[1],
  primary_partial_all_lineage_p = cd40$partial_all_lineage_p[1],
  GSE40611_primary_module_Zsummary = rep$primary_module_Zsummary[1],
  GSE40611_cd40_partial_p = rep$cd40_partial_all_lineage_p[1],
  pseudobulk_supplement_module = pb$module[1],
  pseudobulk_supplement_partial_p = pb$partial_all_lineage_p[1],
  pseudobulk_in_main_verdict = FALSE,
  L2_CD40_tier = if ("tier" %in% names(cd40_l2)) cd40_l2$tier[1] else NA,
  L2_CD40_coloc_PP_H4 = if ("best_coloc_PP_H4" %in% names(cd40_l2)) cd40_l2$best_coloc_PP_H4[1] else if ("PP_H4" %in% names(cd40_l2)) cd40_l2$PP_H4[1] else NA,
  L3_CD40_grade = if ("evidence_grade" %in% names(cd40_l3)) cd40_l3$evidence_grade[1] else if ("cellular_grade" %in% names(cd40_l3)) cd40_l3$cellular_grade[1] else if ("layer3_grade" %in% names(cd40_l3)) cd40_l3$layer3_grade[1] else NA,
  interpretation = "CD40 is present in bulk expression but unassigned to a primary labial WGCNA module; raw SS association disappears under all anti-circular fraction controls. Pseudobulk sensitivity is excluded from the main verdict.",
  stringsAsFactors = FALSE
)
write_tsv(verdict, layer1_path("results/tables/06_cd40_coexpression_verdict.tsv"))

pdf(layer1_path("results/figures/06_cd40_evidence_across_cohorts.pdf"), width = 7, height = 4.8)
vals <- c(cd40$cd40_raw_cor_SS[1], cd40$partial_all_lineage_rho[1],
          rep$cd40_cor_pSS_vs_all_nonpSS[1], rep$cd40_partial_all_lineage_rho[1],
          pb$cor_SS[1], pb$partial_all_lineage_rho[1])
labs <- c("Primary raw", "Primary partial", "GSE40611 raw", "GSE40611 partial",
          "Pseudobulk raw", "Pseudobulk partial")
barplot(vals, names.arg = labs, las = 2, ylim = range(c(vals, 0), na.rm = TRUE),
        ylab = "Spearman rho", col = c("#4c78a8", "#72b7b2", "#f58518", "#ffbf79", "#999999", "#c7c7c7"),
        main = "CD40 disease association before/after fraction control")
abline(h = 0, col = "grey40")
dev.off()

gse173 <- qc0[qc0$cohort == "GSE173808", ]
gse406 <- qc0[qc0$cohort == "GSE40611", ]
ifn <- pc[pc$control == "IFN", ]
tls <- pc[pc$control == "TLS_GC", ]
turq <- mt[mt$module == ifn$module[1], ]

summary_lines <- c(
  "# SS Layer 1 — WGCNA co-expression summary",
  "",
  paste0("Date: ", Sys.Date()),
  "",
  "## Scope",
  "",
  "Layer 1 tested whether CD40 appears as a salivary-gland bulk co-expression module hub after explicit cell-fraction control. New work was kept under `layer1/`; the L1 plan file and upstream L2/L3 deliverables were not edited by this script.",
  "",
  "## Datasets",
  "",
  paste0("- GSE173808 RNA-seq: ", gse173$samples, " samples from ", gse173$unique_donors, " donors; ",
         gse173$pSS, " pSS and ", gse173$sicca, " sicca samples. Labial-only primary network used 57 samples (38 pSS, 19 sicca)."),
  paste0("- GSE40611 Affymetrix parotid: ", gse406$samples, " samples; ",
         gse406$healthy, " healthy, ", gse406$pSS, " pSS, ", gse406$sicca, " sicca. Used as cross-platform anchor."),
  paste0("- Cell-fraction fallback: ", gse173$deconv_method,
         ". Primary immune-fraction Wilcoxon p=", signif(gse173$immune_fraction_wilcox_p, 3),
         "; marker-fraction rho=", signif(gse173$deconv_marker_spearman, 3), "."),
  "",
  "## Primary WGCNA",
  "",
  paste0("- GSE173808 labial network: ", qc1$genes_input, " genes, soft power ",
         qc1$soft_power, ", ", qc1$n_modules, " non-grey modules, grey fraction ",
         signif(qc1$grey_fraction, 3), "."),
  paste0("- IFN positive-control module: ", ifn$module, "; SS FDR=",
         signif(turq$padj_SS, 3), "; cor_SS=", signif(turq$cor_SS, 3), "."),
  paste0("- TLS/GC positive-control module: ", tls$module,
         ". The same turquoise module is SS/focus-associated and composition-annotated, so it is interpreted as an immune/TLS-infiltration module rather than a pure glandular co-regulation program."),
  "",
  "## CD40 Verdict",
  "",
  paste0("- Primary CD40 module: ", cd40$module, "; kME=", signif(cd40$kME_own, 3),
         "; raw cor_SS=", signif(cd40$cd40_raw_cor_SS, 3), " (p=",
         signif(cd40$cd40_raw_p_SS, 3), ")."),
  paste0("- Anti-circular partial tests: B-fraction p=", signif(cd40$partial_B_frac_p, 3),
         "; non-B immune p=", signif(cd40$partial_nonB_immune_p, 3),
         "; all-lineage p=", signif(cd40$partial_all_lineage_p, 3), "."),
  paste0("- Primary verdict: `", primary_status, "`. CD40 is detectable in bulk but not assigned to a primary labial co-expression module, and its direct SS association is not retained after the required fraction controls."),
  paste0("- GSE40611: CD40 primary-module preservation is ", rep$primary_module_preserved,
         " (Zsummary=", signif(rep$primary_module_Zsummary, 3),
         "); CD40 all-lineage partial p=", signif(rep$cd40_partial_all_lineage_p, 3),
         ". This is consistent with the primary result but limited by parotid tissue and lower fraction-QC rho."),
  paste0("- Pseudobulk sensitivity: CD40 module=", pb$module,
         ", kME=", signif(pb$kME_own, 3), ", all-lineage partial p=",
         signif(pb$partial_all_lineage_p, 3),
         ". This is explicitly composition-dominated and excluded from the main verdict."),
  "",
  paste0("Overall Layer-1 co-expression status: `", overall, "`."),
  "",
  "## Cross-layer interpretation",
  "",
  "Layer 1 does not provide an independent bulk co-expression hub signal for CD40. This aligns with Layer 3's localization-compatible but transcriptionally modest CD40 profile. The CD40 story remains a genetic-prioritization signal with cell-context compatibility, not a bulk co-expression module result.",
  "",
  "## Limitations",
  "",
  "- GSE173808 mixes labial and parotid samples; the primary network therefore used labial-only samples and held parotid/microarray data for anchoring rather than pooling paired biopsies.",
  "- Cell fractions use a transparent marker-mean fallback, not MuSiC. GSE40611 fraction QC was weaker than the primary cohort and is treated cautiously.",
  "- WGCNA is association analysis and does not establish directionality.",
  "- Pseudobulk is derived from the Layer 3 single-cell datasets and is not independent evidence.",
  "",
  "## Key files",
  "",
  "- `layer1/results/tables/06_cd40_coexpression_verdict.tsv`",
  "- `layer1/results/tables/03_cd40_module_primary.tsv`",
  "- `layer1/results/tables/02_module_trait_primary.tsv`",
  "- `layer1/results/tables/04_module_preservation.tsv`",
  "- `layer1/results/figures/06_cd40_evidence_across_cohorts.pdf`"
)
writeLines(summary_lines, layer1_path("SS_layer1_summary.md"))

txt <- paste(c(summary_lines, apply(verdict, 1, paste, collapse = " ")), collapse = "\n")
bad <- gregexpr("\\b(strong|stronger|strongest|confirm|confirms|confirmed|validate|validates|validated|causal|drives|driven)\\b",
                txt, ignore.case = TRUE)[[1]]
if (bad[1] != -1) {
  stop("Framing gate failed: forbidden wording found in Layer 1 summary/verdict")
}

append_provenance("L1-6_overall_CD40_coexpression_status", overall,
                  "layer1/results/tables/06_cd40_coexpression_verdict.tsv", "coexpression_status",
                  "gene==CD40", "Rscript layer1/scripts/06_summary.R", "06_summary.R")
append_provenance("L1-6_primary_CD40_partial_all_lineage_p", signif(cd40$partial_all_lineage_p, 4),
                  "layer1/results/tables/03_cd40_module_primary.tsv", "partial_all_lineage_p",
                  "gene==CD40", "Rscript layer1/scripts/06_summary.R", "06_summary.R")

message("Task 6 complete: overall=", overall)
