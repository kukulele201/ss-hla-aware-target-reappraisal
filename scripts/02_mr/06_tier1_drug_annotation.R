#!/usr/bin/env Rscript
# 06_tier1_drug_annotation.R
# Build the drug-annotation table for the 6 Tier-1 pQTL triple-validated hits.
# Sources:
#   (a) OpenTargets 26.03 tractability TSV (already in data/druggable_genes/)
#   (b) DrugBank full XML at
#       /data/sequencing/hnscforgemini/drugbank_docking/drugbank_all_full_database.xml.zip
#   (c) Hand-curated clinical-drug notes (literature-known drugs by symbol)
# Output: results/tables/tier1_drug_annotation.tsv and
#         results/tables/tier1_drugbank_hits.tsv (per-drug rows).

suppressPackageStartupMessages({
  library(data.table); library(xml2); library(dplyr)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))

# --- Tier-1 candidates (pQTL triple-validated) ---
tier1 <- data.table(
  gene_symbol = c("AGER",  "HLA-E",  "FKBPL",  "CHMP1A", "MESD",   "RBP7"),
  uniprot     = c("Q15109","P13747","Q9UIM3","Q9HD42", "Q14696", "Q9NQ38"),
  ensembl     = c("ENSG00000204305","ENSG00000204592","ENSG00000204315",
                  "ENSG00000131165","ENSG00000117899","ENSG00000162444"),
  clinical_known = c(
    "AGER: azeliragon (TTP488; RAGE antagonist, phase II Alzheimer/cancer); FPS-ZM1 (preclinical); RAP (endogenous inhibitor)",
    "HLA-E: monalizumab (IPH2201; anti-NKG2A mAb targeting HLA-E/NKG2A axis, phase II/III HNSCC in combo with cetuximab)",
    "FKBPL: AD-01 / ALM201 (FKBPL-derived peptide, phase I anti-angiogenic, AdmedUS/Almac)",
    "CHMP1A: no approved drug (ESCRT machinery); targeted by research-grade compounds affecting endosomal sorting",
    "MESD: no approved drug (LRP chaperone); boost Wnt/LRP signalling via recombinant MESD-based Wnt agonists (preclinical)",
    "RBP7: no approved drug (retinol-binding protein, retinoid pathway)"
  )
)

# --- Open Targets tractability join ---
ot <- fread("data/druggable_genes/druggable_genes_opentargets_26.03.tsv")
tier1_ot <- ot[gene_symbol %in% tier1$gene_symbol]
tier1 <- merge(tier1,
               tier1_ot[, .(gene_symbol, approved_name, ot_tier = tier,
                            modalities, evidence)],
               by = "gene_symbol", all.x = TRUE)

setcolorder(tier1, c("gene_symbol","approved_name","uniprot","ensembl",
                     "ot_tier","modalities","evidence","clinical_known"))
cat("=== Tier-1 drug tractability summary ===\n")
print(tier1[, .(gene_symbol, approved_name, ot_tier, modalities,
                evidence = substr(evidence, 1, 60))])

fwrite(tier1, "results/tables/tier1_drug_annotation.tsv", sep = "\t")

# --- DrugBank XML extraction (per-drug rows) ---
drugbank_zip <- "/data/sequencing/hnscforgemini/drugbank_docking/drugbank_all_full_database.xml.zip"
out_drugs <- "results/tables/tier1_drugbank_hits.tsv"

if (!file.exists(drugbank_zip)) {
  cat("\n[SKIP] DrugBank XML not found at ", drugbank_zip, "\n")
} else {
  cat("\n[DrugBank] Parsing full XML (~1-2 min)...\n")
  tmpd <- tempfile(); dir.create(tmpd)
  unzip(drugbank_zip, exdir = tmpd, overwrite = TRUE)
  xml_file <- list.files(tmpd, pattern = "\\.xml$", full.names = TRUE)[1]
  stopifnot(!is.na(xml_file))
  doc <- read_xml(xml_file); ns <- xml_ns(doc)
  drug_nodes <- xml_find_all(doc, "//d1:drugbank/d1:drug", ns)
  cat(sprintf("  DrugBank drugs: %d\n", length(drug_nodes)))

  target_symbols <- toupper(tier1$gene_symbol)
  target_uniprots <- tier1$uniprot

  extract_one <- function(dn) {
    id   <- xml_text(xml_find_first(dn, "./d1:drugbank-id[@primary='true']", ns))
    nm   <- xml_text(xml_find_first(dn, "./d1:name", ns))
    tp   <- xml_attr(dn, "type")
    grp  <- xml_text(xml_find_all(dn, "./d1:groups/d1:group", ns))
    status <- dplyr::case_when(
      "approved" %in% grp ~ "Approved",
      "investigational" %in% grp ~ "Investigational",
      "experimental" %in% grp ~ "Experimental",
      TRUE ~ "Other")
    # external: PubChem CID
    ext <- xml_find_all(dn, "./d1:external-identifiers/d1:external-identifier", ns)
    pubchem <- ""
    for (e in ext) {
      r <- xml_text(xml_find_first(e, "./d1:resource", ns))
      if (!is.na(r) && r == "PubChem Compound") {
        pubchem <- xml_text(xml_find_first(e, "./d1:identifier", ns)); break
      }
    }
    results <- list()
    tp_paths <- list(target = "./d1:targets/d1:target",
                     enzyme = "./d1:enzymes/d1:enzyme",
                     carrier = "./d1:carriers/d1:carrier",
                     transporter = "./d1:transporters/d1:transporter")
    for (tt in names(tp_paths)) {
      tns <- xml_find_all(dn, tp_paths[[tt]], ns)
      for (tn in tns) {
        poly <- xml_find_first(tn, "./d1:polypeptide", ns)
        uid  <- if (!is.na(poly)) xml_attr(poly, "id") else NA
        gnm  <- if (!is.na(poly)) xml_text(xml_find_first(poly, "./d1:gene-name", ns)) else NA
        match_by <- NA
        matched_symbol <- NA
        if (!is.na(uid) && uid %in% target_uniprots) {
          match_by <- "UniProt"
          matched_symbol <- target_symbols[match(uid, target_uniprots)]
        } else if (!is.na(gnm) && toupper(gnm) %in% target_symbols) {
          match_by <- "GeneSymbol"; matched_symbol <- toupper(gnm)
        }
        if (is.na(match_by)) next
        acts <- paste(xml_text(xml_find_all(tn, "./d1:actions/d1:action", ns)),
                      collapse = ", ")
        results[[length(results)+1]] <- data.table(
          matched_gene = matched_symbol, role = tt,
          drugbank_id = id, drug_name = nm, drug_type = tp, fda_status = status,
          action = acts, match = match_by, pubchem_cid = pubchem,
          target_uniprot = ifelse(is.na(uid),"",uid),
          target_gene_raw = ifelse(is.na(gnm),"",gnm)
        )
      }
    }
    if (!length(results)) return(NULL)
    rbindlist(results, fill = TRUE)
  }

  hits <- list(); t0 <- Sys.time()
  for (i in seq_along(drug_nodes)) {
    r <- tryCatch(extract_one(drug_nodes[[i]]), error = function(e) NULL)
    if (!is.null(r) && nrow(r)) hits[[length(hits)+1]] <- r
    if (i %% 2000 == 0) {
      cat(sprintf("  scanned %d/%d (%.0fs, hits=%d)\n", i, length(drug_nodes),
                  as.numeric(difftime(Sys.time(), t0, units = "secs")),
                  length(hits)))
      flush.console()
    }
  }
  hits_dt <- if (length(hits)) unique(rbindlist(hits, fill = TRUE)) else data.table()
  cat(sprintf("\n  unique drug-target rows: %d\n", nrow(hits_dt)))
  fwrite(hits_dt, out_drugs, sep = "\t")

  cat("\n=== DrugBank hit count per Tier-1 gene ===\n")
  if (nrow(hits_dt)) {
    print(hits_dt[, .N, by = .(matched_gene, fda_status)][order(matched_gene)])
  }
}
