#!/usr/bin/env bash
# 09_download_finngen_k11.sh
# Download the 3 FinnGen R12 perio-relevant endpoints + their tabix indices.
# Targets ~2.4 GB total via aria2c (16 connections per file).
#
# Endpoints (verified to exist in GCS bucket on 2026-04-21):
#   K11_PERIODON_CHRON               primary  (~813 MB)  chronic perio, ICD-10 K05.3, NOT in public manifest.tsv
#   K11_GINGIVITIS_PERIODONTAL       sensitivity (~820 MB)  broad K05.x, 137,839 cases (Pheweb API)
#   K11_MISS_TEETH_ACCID_EXTR_PAROD  hard endpoint (~812 MB)  4,597 cases
#
# v5 plan named K11_PERIODON_CHRON_INCLAVO as primary (54,916 cases per Risteys)
# but that "_INCLAVO" variant is not in the public release.

set -euo pipefail

ROOT="${ROOT:-/mnt/data3t/periodontistMR}"
OUT_DIR="${ROOT}/data/gwas/finngen_r12"
LOG_DIR="${ROOT}/logs"
mkdir -p "$OUT_DIR" "$LOG_DIR"

ENDPOINTS=(
  "K11_PERIODON_CHRON"
  "K11_GINGIVITIS_PERIODONTAL"
  "K11_MISS_TEETH_ACCID_EXTR_PAROD"
)

BASE="https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release"

ARIA="aria2c -x 16 -s 16 -k 1M --file-allocation=none --max-tries=5 --retry-wait=5 --console-log-level=warn --summary-interval=30"

for ep in "${ENDPOINTS[@]}"; do
  for ext in gz gz.tbi; do
    fname="finngen_R12_${ep}.${ext}"
    url="${BASE}/${fname}"
    if [[ -s "${OUT_DIR}/${fname}" ]]; then
      echo "[skip] ${fname} already present (size $(du -h "${OUT_DIR}/${fname}" | cut -f1))"
      continue
    fi
    echo "[download] ${fname}"
    $ARIA -d "$OUT_DIR" -o "$fname" "$url"
  done
done

echo ""
echo "=== Done. Files in ${OUT_DIR}: ==="
ls -lh "${OUT_DIR}"
