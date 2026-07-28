#!/usr/bin/env bash
# run_susie_remaining.sh — Run remaining 16 MHC proteins (after FKBPL and MICA)
# Uses 09_susie_mhc_generic.R with the precomputed LD fast path for L=5 sensitivity.
set -euo pipefail

SS_ROOT="/mnt/data3t/ss综合征"
SCRIPT="$SS_ROOT/scripts/03_coloc/09_susie_mhc_generic.R"
LOGDIR="$SS_ROOT/logs"

export SS_ROOT

source ~/miniconda3/etc/profile.d/conda.sh
conda activate bindeath

echo "===============================" >> "$LOGDIR/susie_remaining.log"
echo " Remaining MHC SuSiE: $(date)" >> "$LOGDIR/susie_remaining.log"
echo "===============================" >> "$LOGDIR/susie_remaining.log"

# Remaining genes (AGER through DDR1; MICA and FKBPL already done)
declare -a REMAINING_GENES=("AGER" "AIF1" "TNF" "LTB" "HLA-DRA" "BTN2A1" "CDSN" "ATP6V1G2" "BRD2" "HCG22" "APOM" "HLA-A" "BTN3A2" "HSPA1A" "DDR1")

declare -A MHC_GENES
MHC_GENES=(
  ["AGER"]="6:32180968"
  ["AIF1"]="6:31615217"
  ["TNF"]="6:31575565"
  ["LTB"]="6:31580525"
  ["HLA-DRA"]="6:32439878"
  ["BTN2A1"]="6:26457904"
  ["CDSN"]="6:31115087"
  ["ATP6V1G2"]="6:31544444"
  ["BRD2"]="6:32968594"
  ["HCG22"]="6:31053450"
  ["APOM"]="6:31652416"
  ["HLA-A"]="6:29941260"
  ["BTN3A2"]="6:26365159"
  ["HSPA1A"]="6:31815543"
  ["DDR1"]="6:30876421"
)

N_OK=0; N_FAIL=0; FAILED=()

for GENE in "${REMAINING_GENES[@]}"; do
  # Skip if already completed (has a summary row)
  if grep -q "^${GENE}"$'\t' "$SS_ROOT/results/coloc/ss_mhc_susie_summary.tsv" 2>/dev/null; then
    echo "[SKIP] $GENE — already in summary" >> "$LOGDIR/susie_remaining.log"
    N_OK=$((N_OK+1)); continue
  fi

  CHR_TSS="${MHC_GENES[$GENE]}"
  CHR="${CHR_TSS%%:*}"; TSS="${CHR_TSS##*:}"
  PQTL_DIR=$(ls -d "$SS_ROOT/data/pqtl/ukb_ppp_full/${GENE}_"* 2>/dev/null | head -1)
  if [ -z "$PQTL_DIR" ]; then
    PQTL_DIR=$(ls -d "$SS_ROOT/data/pqtl/ukb_ppp_full/MICB_${GENE}_"* 2>/dev/null | head -1)
  fi
  if [ -z "$PQTL_DIR" ]; then
    echo "[FAIL] $GENE — no PQTL_DIR" >> "$LOGDIR/susie_remaining.log"
    N_FAIL=$((N_FAIL+1)); FAILED+=("$GENE"); continue
  fi

  LOG="$LOGDIR/susie_mhc_${GENE}.log"
  echo "[START] $GENE $(date)" >> "$LOGDIR/susie_remaining.log"

  if GENE_SYM="$GENE" GENE_CHR="$CHR" GENE_TSS_HG38="$TSS" PQTL_DIR="$PQTL_DIR" SS_ROOT="$SS_ROOT" \
     Rscript "$SCRIPT" > "$LOG" 2>&1; then
    echo "[DONE] $GENE $(date)" >> "$LOGDIR/susie_remaining.log"
    tail -3 "$LOG" >> "$LOGDIR/susie_remaining.log"
    N_OK=$((N_OK+1))
  else
    echo "[FAIL] $GENE exit $? $(date)" >> "$LOGDIR/susie_remaining.log"
    tail -5 "$LOG" >> "$LOGDIR/susie_remaining.log"
    N_FAIL=$((N_FAIL+1)); FAILED+=("$GENE")
  fi
done

echo "" >> "$LOGDIR/susie_remaining.log"
echo "DONE: $N_OK OK, $N_FAIL FAIL, failed: ${FAILED[*]:-none}" >> "$LOGDIR/susie_remaining.log"
echo "$(date)" >> "$LOGDIR/susie_remaining.log"
