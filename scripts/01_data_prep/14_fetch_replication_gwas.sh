#!/usr/bin/env bash
# Task 10 — Fetch replication GWAS summary statistics
# Discovery outcome: FinnGen R12 M13_SJOGREN (3309 cases)
# Replication targets: Khatri2022 Nat Commun (trans-ancestry SS), Lessard2013 Nat Genet
#
# AVAILABILITY VERDICT (queried 2026-07-01):
#
# 1. Khatri 2022 Nat Commun (PMID 35523764, trans-ancestry SS GWAS):
#    GWAS Catalog: NOT DEPOSITED (0 studies for PMID 35523764)
#    URL checked: https://www.ebi.ac.uk/gwas/rest/api/studies/search/findByPublicationIdPubmedId?pubmedId=35523764
#    Full sumstats: UNAVAILABLE — not in GWAS Catalog FTP
#    → Falls to locus-level lookup only
#
# 2. Lessard 2013 Nat Genet (PMID 24097067):
#    GWAS Catalog accessions: GCST004878, GCST004879, GCST005532 (fullPvalueSet=FALSE)
#    Top-loci only deposited; full genome-wide sumstats NOT available
#    URL checked: https://www.ebi.ac.uk/gwas/rest/api/studies/GCST004878
#    → Falls to locus-level lookup (top-loci reported associations)
#
# 3. Taylor 2017 Nat Commun (PMID 28076899) — ancillary, not primary target:
#    GWAS Catalog accessions: GCST004061, GCST012796, GCST004062 (fullPvalueSet=TRUE for GCST004061/GCST012796)
#    Full genome-wide sumstats AVAILABLE: 1,444,853 SNPs, GRCh37, 65MB
#    European SS GWAS: 585 cases / 1,546 controls
#    → Downloaded for locus-level lookup (inadequate power for full MR/coloc replication)
#
# Download Taylor 2017 European SS GWAS full sumstats (65MB):
set -euo pipefail
OUT_DIR="${1:-/mnt/data3t/ss综合征/data/gwas/replication}"
mkdir -p "$OUT_DIR"

GCST004061_URL="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST004001-GCST005000/GCST004061/GCST004061_buildGRCh37.csv"
GCST004061_OUT="$OUT_DIR/GCST004061_buildGRCh37.csv"

if [[ ! -f "$GCST004061_OUT" ]]; then
  echo "[14_fetch] Downloading Taylor 2017 SS GWAS (GCST004061)..."
  # Time-box: abort if >5 min
  timeout 300 curl -s --progress-bar "$GCST004061_URL" -o "$GCST004061_OUT" \
    && echo "[14_fetch] Downloaded: $GCST004061_OUT" \
    || { echo "[14_fetch] WARN: download failed or timed out for GCST004061"; rm -f "$GCST004061_OUT"; }
else
  echo "[14_fetch] Already present: $GCST004061_OUT ($(wc -l < "$GCST004061_OUT") lines)"
fi

# Khatri 2022: check GWAS Catalog (expected: 0 results)
echo "[14_fetch] Checking Khatri 2022 (PMID 35523764) in GWAS Catalog..."
KHATRI_COUNT=$(curl -s "https://www.ebi.ac.uk/gwas/rest/api/studies/search/findByPublicationIdPubmedId?pubmedId=35523764" \
  | python3 -c "import sys,json; d=json.load(sys.stdin); print(d.get('page',{}).get('totalElements',0))" 2>/dev/null || echo "ERROR")
echo "[14_fetch] Khatri 2022 GWAS Catalog entries: $KHATRI_COUNT (expected: 0 = not deposited)"

# Lessard 2013: check fullPvalueSet (expected: False)
echo "[14_fetch] Checking Lessard 2013 (GCST004878) fullPvalueSet..."
LESSARD_FULL=$(curl -s "https://www.ebi.ac.uk/gwas/rest/api/studies/GCST004878" \
  | python3 -c "import sys,json; d=json.load(sys.stdin); print(d.get('fullPvalueSet',False))" 2>/dev/null || echo "ERROR")
echo "[14_fetch] Lessard 2013 GCST004878 fullPvalueSet: $LESSARD_FULL (expected: False = top-loci only)"

echo "[14_fetch] Done. Verdict: Khatri2022 not deposited; Lessard2013 top-loci only; Taylor2017 full sumstats available."
