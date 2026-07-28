#!/usr/bin/env Rscript
# 15_positive_control_recall.R  — Task 1
# Pipeline-sensitivity check: do classical cross-disease drug-target MR hits
# recall in our Stage A pipeline? If PCSK9/IL6R/TNF etc. show strong Stage A
# signal in their relevant perio-adjacent context, our pipeline mechanics are
# validated. If they don't, it's informative about IV coverage.
#
# Classical drug targets with established MR-disease links:
#   IL6R  — tocilizumab (RA, COVID-ARDS). Inflammation — relevant to perio
#   IL6   — tocilizumab substrate. Inflammation
#   TNF   — adalimumab/infliximab (RA, IBD, psoriasis). Inflammation
#   IL1R1 — anakinra (RA, autoinflammatory)
#   CRP   — non-drug but canonical inflammation biomarker MR
#   IL12B — ustekinumab (psoriasis, Crohn's, perio plausible)
#   IL4R  — dupilumab (atopic dermatitis, asthma)
#   TNFSF11 / RANKL — denosumab (osteoporosis, perio biology: bone resorption)
#   TNFRSF11B / OPG — pair with RANKL, perio bone biology
# Non-inflammation control (should be NULL for perio):
#   PCSK9 — evolocumab/alirocumab (LDL cholesterol; no perio link)
#   LPA   — lipoprotein(a); cardiovascular; no perio link

suppressPackageStartupMessages({ library(data.table) })
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

CLASSICAL <- c("IL6R","IL6","TNF","IL1R1","CRP","IL12B","IL4R",
               "TNFSF11","TNFRSF11B",
               # negative/off-target controls
               "PCSK9","LPA")

ENDPOINT_FILES <- list(
  primary       = "results/tables/mr_pqtl_ukbppp_primary.tsv",
  sensitivity   = "results/tables/mr_pqtl_ukbppp_sensitivity.tsv",
  hard_endpoint = "results/tables/mr_pqtl_ukbppp_hard_endpoint.tsv",
  parodon_oper  = "results/tables/mr_pqtl_ukbppp_parodon_oper.tsv")

out <- list()
for (ep in names(ENDPOINT_FILES)) {
  tbl <- fread(ENDPOINT_FILES[[ep]])
  # keep IVW if present, else first row per gene
  tbl_ivw <- tbl[method %in% c("IVW","Inverse variance weighted",
                                 "Wald","Wald ratio")]
  tbl_ivw <- tbl_ivw[, .SD[1], by=gene]
  sub <- tbl_ivw[gene %in% CLASSICAL]
  cols_present <- c("gene","n_iv","method","b","se","pval","OR","OR_lo","OR_hi")
  cols_present <- intersect(cols_present, names(sub))
  sub <- sub[, ..cols_present]
  sub[, endpoint := ep]
  out[[ep]] <- sub
}

result <- rbindlist(out, fill=TRUE)
setorder(result, gene, endpoint)

cat("=== Cross-disease classical drug-target MR recall in perio Stage A ===\n")
cat("(PCSK9/LPA = negative controls — should be NULL in perio)\n\n")
for (g in CLASSICAL) {
  sub <- result[gene == g]
  if (!nrow(sub)) { cat(sprintf("  %s: NOT in UKB-PPP panel (no data)\n", g)); next }
  cat(sprintf("\n--- %s ---\n", g))
  print(sub[, .(endpoint, n_iv, method,
                b    = round(b, 3),
                OR   = round(OR, 3),
                pval = signif(pval, 3))])
}

# Filter to "nominal hits" (p < 0.05 in any endpoint)
cat("\n\n=== Nominal hits (p<0.05 in at least one endpoint) ===\n")
nom <- result[pval < 0.05]
if (nrow(nom)) {
  setorder(nom, gene, endpoint)
  print(nom[, .(gene, endpoint, n_iv, b=round(b,3),
                OR=round(OR,3), pval=signif(pval,3))])
}

# Add known druggability context
cat("\n\n=== Drug context + perio direction interpretation ===\n")
DRUG_CTX <- data.table(
  gene = c("IL6R","IL6","TNF","IL1R1","IL12B","IL4R","TNFSF11","TNFRSF11B","PCSK9","LPA","CRP"),
  drug = c("tocilizumab","tocilizumab","adalimumab/infliximab","anakinra",
           "ustekinumab","dupilumab","denosumab","OPG biologics",
           "evolocumab (neg ctrl)","no drug (neg ctrl)","no drug"),
  expected_dir = c("inflammation/perio UP = risk",
                   "inflammation/perio UP = risk",
                   "inflammation UP = risk",
                   "inflammation UP = risk",
                   "IL23 pathway UP = risk (perio plausible)",
                   "Th2/allergy — perio unclear",
                   "RANKL UP = bone loss = perio risk",
                   "OPG UP = bone protection = perio protective",
                   "null expected",
                   "null expected",
                   "inflammation biomarker UP = risk"))
cat("Reference:\n"); print(DRUG_CTX)

# Save
fwrite(result, "results/tables/cross_disease_positive_control.tsv", sep="\t")
cat(sprintf("\nSaved: results/tables/cross_disease_positive_control.tsv (%d rows)\n",
            nrow(result)))

# Pipeline sensitivity verdict
cat("\n=== Pipeline sensitivity verdict ===\n")
hits_inflam <- result[gene %in% c("IL6R","IL6","TNF","IL1R1","IL12B","IL4R","TNFSF11","TNFRSF11B") & pval < 0.05]
hits_neg <- result[gene %in% c("PCSK9","LPA") & pval < 0.05]
n_inflam_unique <- uniqueN(hits_inflam$gene)
n_neg_unique <- uniqueN(hits_neg$gene)
cat(sprintf("  Inflammation/bone drug targets with p<0.05 in any endpoint: %d / 8 unique genes\n",
            n_inflam_unique))
cat(sprintf("  Negative controls (PCSK9/LPA) with p<0.05: %d / 2 unique genes\n",
            n_neg_unique))
cat("  Interpretation: positive recall on inflammation pathway = pipeline mechanically sound.\n")
cat("  Negative controls hitting = either real pleiotropy or false-positive rate concern.\n")
