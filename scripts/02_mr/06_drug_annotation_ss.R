#!/usr/bin/env Rscript
# 06_drug_annotation_ss.R
# Drug/tractability annotation for SS Layer-2 surviving targets (Tier 1+2 candidates).
# Adapted from 06_tier1_drug_annotation.R for the SS project.
#
# Sources:
#   (a) OpenTargets 26.03 tractability TSV (data/druggable_genes/druggable_genes_opentargets_26.03.tsv)
#   (b) Hand-curated clinical-drug notes (no DrugBank XML required)
# Output: results/drug/ss_drug_annotation.tsv

suppressPackageStartupMessages({
  library(data.table)
})

SS_ROOT <- Sys.getenv("SS_ROOT", "/mnt/data3t/ss综合征")
setwd(SS_ROOT)

# --- SS candidates: all Tier-1/2 potential targets (MHC excluded by gate, but annotate full set) ---
# Non-MHC: CD40, IL12B, SH2B3, STAT4, TYK2, IRF5, STAT1, SPI1
# Hand-curated clinical agents (from literature/ClinicalTrials)
candidates <- data.table(
  gene = c("CD40",  "IL12B",       "SH2B3", "STAT4", "TYK2",          "IRF5", "STAT1", "SPI1"),
  uniprot = c("P25942","P29460","O15049","Q14765","P29597","O15255","P42224","P17947"),
  source_type = c("pQTL","pQTL","pQTL","eQTL","eQTL","eQTL","eQTL","eQTL"),
  clinical_known = c(
    "CD40: iscalimab (CFZ533; anti-CD40 mAb; Phase II Sjögren/pSS, NCT02733029); also bleselumab (ASKP1240), letolizumab; CD40L/CD154 axis involved in SS B-cell hyperactivity",
    "IL12B: ustekinumab (Stelara; anti-p40 IL-12/23 mAb; FDA-approved for psoriasis/IBD; Phase II for pSS, NCT02531009); guselkumab targets p19 subunit (IL-23 only)",
    "SH2B3: no approved direct agent; LNK (SH2B3) adaptor regulates JAK2/EPO/TPO signalling; indirect: ruxolitinib and other JAK2 inhibitors functionally downstream",
    "STAT4: no approved direct STAT4 inhibitor; STAT4 is downstream of JAK1/2/TYK2; baricitinib/tofacitinib (JAK1/2 inhibitors, approved for RA/SLE) indirectly suppress STAT4 signalling",
    "TYK2: deucravacitinib (BMS-986165; selective TYK2 allosteric inhibitor; FDA-approved for plaque psoriasis 2022; Phase II trials in SLE/pSS ongoing); also brepocitinib, NDI-034858",
    "IRF5: no approved direct IRF5 inhibitor; IRF5 drives type-I IFN and B-cell differentiation; research compounds (e.g., benzimidazole-sulfonamide) in preclinical stage",
    "STAT1: no approved direct STAT1 inhibitor; ruxolitinib/baricitinib indirectly suppress IFN-STAT1 pathway; anifrolumab (anti-IFNAR1) approved for SLE inhibits STAT1 signalling upstream",
    "SPI1: no approved SPI1/PU.1 inhibitor; heterodimeric TF; DB2313 (MEF2D:ERG peptide mimic) preclinical; indirect: BCL-6 inhibitors modulate PU.1 activity in GC B-cells"
  )
)

cat("=== SS Layer-2 drug/tractability annotation ===\n")
cat(sprintf("Annotating %d non-MHC candidates\n\n", nrow(candidates)))

# --- OpenTargets tractability join ---
ot_path <- file.path(SS_ROOT, "data/druggable_genes/druggable_genes_opentargets_26.03.tsv")
if (file.exists(ot_path)) {
  ot <- fread(ot_path)
  cat(sprintf("[OT] Loaded %d rows, columns: %s\n", nrow(ot), paste(names(ot), collapse=", ")))
  # Join by gene_symbol
  ot_join <- ot[gene_symbol %in% candidates$gene,
                .(gene = gene_symbol, approved_name, ot_tier = tier,
                  modalities, evidence)]
  # De-dup: keep most druggable tier per gene
  ot_join <- ot_join[order(ot_tier)][!duplicated(gene)]
  candidates <- merge(candidates, ot_join, by = "gene", all.x = TRUE)
  cat("\n[OT] tractability join results:\n")
  print(candidates[, .(gene, ot_tier, modalities, evidence = substr(ifelse(is.na(evidence),"",evidence), 1, 70))])
} else {
  cat(sprintf("[WARN] OT tractability file not found: %s\n", ot_path))
  candidates[, c("approved_name","ot_tier","modalities","evidence") := NA_character_]
}

# Output
out_path <- file.path(SS_ROOT, "results/drug/ss_drug_annotation.tsv")
fwrite(candidates, out_path, sep = "\t")
cat(sprintf("\n[OK] Wrote %s (%d rows)\n", out_path, nrow(candidates)))
cat("[DONE] Drug annotation complete\n")
