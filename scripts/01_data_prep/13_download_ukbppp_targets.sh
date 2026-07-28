#!/usr/bin/env bash
# Task 4 — download per-protein UKB-PPP discovery sumstats from Baidu netdisk
# (replaces Synapse syn51365303; user provided baidupcs access + listing).
# Downloads the 18 targets in MANIFEST.tsv (3 others — AGER/HLA-E/FKBPL — are
# symlinked from drugableMR and skipped). Each .tar extracts to a per-protein
# dir containing discovery_chr<cis>_*.gz, matching what coloc/SuSiE glob.
set -uo pipefail
cd /mnt/data3t/ss综合征
BASE="/01_科研_Research/数据集_Datasets/European (discovery)"
DEST="data/pqtl/ukb_ppp_full"
TARS="$DEST/_tars"
mkdir -p "$TARS"
LOG="logs/13_download_ukbppp.log"
mkdir -p logs
echo "=== UKB-PPP target download start $(date) ===" | tee -a "$LOG"

ok=0; fail=0
# skip header, iterate manifest
tail -n +2 "$DEST/MANIFEST.tsv" | while IFS=$'\t' read -r gene uniprot chr tar; do
  [ -z "$tar" ] && continue
  # already have a discovery file for this cis chr in a matching dir? skip
  if find "$DEST" -ipath "*${gene}_*/discovery_chr${chr}_*" 2>/dev/null | grep -q .; then
    echo "SKIP $gene (discovery_chr${chr} already present)" | tee -a "$LOG"; continue
  fi
  echo "--- $gene ($uniprot, chr$chr) <- $tar ---" | tee -a "$LOG"
  if [ ! -s "$TARS/$tar" ]; then
    baidupcs download "$BASE/$tar" --saveto "$TARS" >>"$LOG" 2>&1
  fi
  if [ ! -s "$TARS/$tar" ]; then
    echo "FAIL download $gene ($tar)" | tee -a "$LOG"; continue
  fi
  # extract into DEST (tar contains its own per-protein dir)
  tar -xf "$TARS/$tar" -C "$DEST" >>"$LOG" 2>&1
  if find "$DEST" -ipath "*${gene}_*/discovery_chr${chr}_*" 2>/dev/null | grep -q .; then
    echo "OK $gene -> discovery_chr${chr} extracted" | tee -a "$LOG"
    rm -f "$TARS/$tar"   # free space after successful extract
  else
    echo "WARN $gene extracted but no discovery_chr${chr} found — inspect" | tee -a "$LOG"
  fi
done

echo "=== download run complete $(date) ===" | tee -a "$LOG"
echo "Present discovery dirs:" | tee -a "$LOG"
find "$DEST" -maxdepth 2 -name "discovery_chr*" 2>/dev/null | sed 's#.*/ukb_ppp_full/##' | tee -a "$LOG"
