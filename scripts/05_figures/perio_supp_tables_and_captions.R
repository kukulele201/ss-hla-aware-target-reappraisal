#!/usr/bin/env Rscript
# perio_supp_tables_and_captions.R
# (a) Assemble supplementary table bundle from existing result TSVs
# (b) Auto-generate figure captions from .meta.json siblings

suppressPackageStartupMessages({
  library(data.table); library(jsonlite)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

FIG_DIR <- "results/figures_manuscript"
ST_DIR  <- "results/supp_tables"
dir.create(ST_DIR, recursive=TRUE, showWarnings=FALSE)

# ============================================================================
# (a) Supplementary Tables — copy + rename to ST1–ST11
# ============================================================================
st_index <- data.table(
  id   = sprintf("ST%d", 1:11),
  title = c(
    "Stage A pQTL-MR results for 2,091 UKB-PPP proteins across 4 FinnGen endpoints",
    "4-endpoint MR direction concordance and tier assignment",
    "NEW druggable candidates surfaced by K11_PARODON_OPER re-analysis (10 OT Tier-1 drug targets)",
    "Full-data coloc.abf results (pQTL × FinnGen + eQTLGen × FinnGen)",
    "CellChat communication probability tables (FGF, CXCL, IGF, RAGE pathways)",
    "LIANA+ multi-method ensemble L-R results per disease state",
    "Bulk GEO (GSE10334 + GSE16134) differential expression meta-analysis",
    "Cross-disease classical drug-target MR recall (positive/negative controls)",
    "Shungin 2019 cross-cohort Wald-ratio replication",
    "MR-anchored CCC concordance (FGF2, CXCL8, AKT3, AGER) — Stage K Column 7",
    "Open Targets druggability + AdverseEvents for AKT3 and related AKT inhibitors"),
  source_files = c(
    "mr_pqtl_ukbppp_{primary,sensitivity,hard_endpoint,parodon_oper}.tsv",
    "mr_pqtl_4endpoint_concordance.tsv",
    "mr_pqtl_new_druggable.tsv; mr_pqtl_new_in_parodon_oper.tsv",
    "pqtl_coloc_{fgf2,akt3,cxcl8,ager,dnmbp,dsg3,fgf21,susd1}.tsv; coloc_abf_eqtlgen_full_perio.tsv; eqtlgen_coloc_akt3_ager.tsv; susie_ager_credible_sets.tsv",
    "cellchat_byrd_trim01_fgf2_cxcl8.tsv; cellchat_byrd_rage_wide.tsv; cellchat_byrd_igf_wide.tsv; cellchat_byrd_comm_strength.tsv",
    "liana_byrd_{normal,gingivitis,periodontitis}_ensemble.tsv; liana_byrd_tier1_perio_vs_normal.tsv",
    "stageE_bulk_de_{gse10334,gse16134}.tsv; stageE_bulk_de_meta.tsv",
    "cross_disease_positive_control.tsv",
    "shungin2019_tier12_wald.tsv; shungin2019_tier12_meta.tsv",
    "cellchat_byrd_mr_anchored_concordance.tsv; stage_k_column7_ccc_concordance.tsv",
    "akt3_opentargets_pheWAS.tsv; akt3_known_drugs.tsv; akt3_drug_adverse_events.tsv"))
fwrite(st_index, file.path(ST_DIR, "supp_table_index.tsv"), sep="\t")

# Copy files to ST_DIR with renamed prefixes
copy_map <- list(
  "ST01a_mr_primary.tsv"         = "results/tables/mr_pqtl_ukbppp_primary.tsv",
  "ST01b_mr_sensitivity.tsv"     = "results/tables/mr_pqtl_ukbppp_sensitivity.tsv",
  "ST01c_mr_hard_endpoint.tsv"   = "results/tables/mr_pqtl_ukbppp_hard_endpoint.tsv",
  "ST01d_mr_parodon_oper.tsv"    = "results/tables/mr_pqtl_ukbppp_parodon_oper.tsv",
  "ST02_mr_4endpoint_concordance.tsv" = "results/tables/mr_pqtl_4endpoint_concordance.tsv",
  "ST03_new_druggable.tsv"       = "results/tables/mr_pqtl_new_druggable.tsv",
  "ST04a_pqtl_coloc_fgf2.tsv"    = "results/tables/pqtl_coloc_fgf2.tsv",
  "ST04b_pqtl_coloc_akt3.tsv"    = "results/tables/pqtl_coloc_akt3.tsv",
  "ST04c_pqtl_coloc_cxcl8.tsv"   = "results/tables/pqtl_coloc_cxcl8.tsv",
  "ST04d_pqtl_coloc_ager.tsv"    = "results/tables/pqtl_coloc_ager.tsv",
  "ST04e_eqtlgen_coloc_full.tsv" = "results/tables/coloc_abf_eqtlgen_full_perio.tsv",
  "ST04f_eqtlgen_coloc_akt3_ager.tsv" = "results/tables/eqtlgen_coloc_akt3_ager.tsv",
  "ST04g_susie_ager_credible_sets.tsv" = "results/tables/susie_ager_credible_sets.tsv",
  "ST05a_cellchat_fgf2_cxcl8.tsv" = "results/tables/cellchat_byrd_trim01_fgf2_cxcl8.tsv",
  "ST05b_cellchat_rage.tsv"      = "results/tables/cellchat_byrd_rage_wide.tsv",
  "ST05c_cellchat_igf.tsv"       = "results/tables/cellchat_byrd_igf_wide.tsv",
  "ST06a_liana_normal.tsv"       = "results/tables/liana_byrd_normal_ensemble.tsv",
  "ST06b_liana_perio.tsv"        = "results/tables/liana_byrd_periodontitis_ensemble.tsv",
  "ST06c_liana_tier1_filtered.tsv" = "results/tables/liana_byrd_tier1_lr_filtered.tsv",
  "ST07a_bulk_de_gse10334.tsv"   = "results/tables/stageE_bulk_de_gse10334.tsv",
  "ST07b_bulk_de_gse16134.tsv"   = "results/tables/stageE_bulk_de_gse16134.tsv",
  "ST07c_bulk_de_meta.tsv"       = "results/tables/stageE_bulk_de_meta.tsv",
  "ST08_positive_control_recall.tsv" = "results/tables/cross_disease_positive_control.tsv",
  "ST09a_shungin_wald.tsv"       = "results/tables/shungin2019_tier12_wald.tsv",
  "ST09b_shungin_meta.tsv"       = "results/tables/shungin2019_tier12_meta.tsv",
  "ST10_stageK_col7_ccc.tsv"     = "results/tables/stage_k_column7_ccc_concordance.tsv",
  "ST11a_akt3_opentargets_pheWAS.tsv" = "results/tables/akt3_opentargets_pheWAS.tsv",
  "ST11b_akt3_known_drugs.tsv"   = "results/tables/akt3_known_drugs.tsv",
  "ST11c_akt3_drug_AE.tsv"       = "results/tables/akt3_drug_adverse_events.tsv"
)
for (out_name in names(copy_map)) {
  src <- copy_map[[out_name]]
  if (file.exists(src)) file.copy(src, file.path(ST_DIR, out_name), overwrite=TRUE)
  else cat(sprintf("  [missing] %s\n", src))
}
cat(sprintf("\nSupp tables copied to %s (%d files)\n",
            ST_DIR, length(list.files(ST_DIR, pattern="^ST"))))

# ============================================================================
# (b) Figure captions from .meta.json
# ============================================================================
cap_out <- file.path(FIG_DIR, "captions.md")
meta_files <- list.files(FIG_DIR, pattern="\\.meta\\.json$", full.names=TRUE)
meta_files <- sort(meta_files)

con <- file(cap_out, "w")
writeLines(c("# Manuscript Figure + Supplementary Figure Captions",
             sprintf("_Auto-generated from .meta.json on %s_",
                     format(Sys.time(), "%Y-%m-%d %H:%M")),
             "", "## Main figures", ""),
           con)

format_caption <- function(meta_path) {
  m <- fromJSON(meta_path)
  fid <- m$figure_id %||% basename(meta_path)
  ttl <- m$title %||% ""
  panels <- m$panels %||% list()
  kv    <- m$key_values %||% list()
  key_claims <- m$key_claims %||% NULL

  lines <- c(
    sprintf("### **%s — %s.**", fid, ttl)
  )
  # Panel descriptions
  if (length(panels)) {
    for (p in names(panels)) {
      pd <- panels[[p]]
      desc <- if (is.list(pd) && !is.null(pd$desc)) pd$desc
              else if (is.character(pd)) pd
              else paste(names(pd), pd, collapse=", ")
      lines <- c(lines, sprintf("**(%s)** %s", p, desc))
    }
  }
  # Summary values
  if (length(kv)) {
    kv_txt <- paste(sapply(names(kv), function(n) sprintf("%s=%s", n, kv[[n]])),
                    collapse="; ")
    lines <- c(lines, sprintf("Key values: %s.", kv_txt))
  }
  if (!is.null(key_claims) && length(key_claims)) {
    lines <- c(lines, "Supported claims:",
               paste0("- ", unlist(key_claims)))
  }
  # Technical footer
  lines <- c(lines,
    sprintf("_Figure rendered %s at %d×%d mm, %d dpi; Helvetica 7pt; PDF/PNG pair with %s.meta.json._",
            m$saved_at, m$width_cm * 10, m$height_cm * 10, m$dpi %||% 300,
            sub("\\.meta\\.json$","", basename(meta_path))),
    "")
  lines
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

main_files <- grep("Fig[0-9]_", meta_files, value=TRUE)
supp_files <- grep("SFig[0-9]", meta_files, value=TRUE)

for (f in main_files) writeLines(format_caption(f), con)
writeLines(c("", "## Supplementary figures", ""), con)
for (f in supp_files) writeLines(format_caption(f), con)

writeLines(c("", "## Supplementary tables", "",
             sprintf("See `supp_tables/` directory. Each ST* file maps to the index at `supp_tables/supp_table_index.tsv`.")),
           con)

close(con)
cat(sprintf("\nCaption file: %s\n", cap_out))
cat("Preview (first 40 lines):\n")
preview <- readLines(cap_out)
cat(paste(head(preview, 40), collapse="\n"), "\n...\n")
