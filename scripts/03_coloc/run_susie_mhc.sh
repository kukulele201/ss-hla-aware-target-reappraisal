#!/usr/bin/env bash
# run_susie_mhc.sh — Driver: MHC-aware SuSiE over all 18 MHC pQTL-MR hits
# Loops targets.mhc_proteins from config.yaml, resolves PQTL_DIR by glob,
# runs 09_susie_mhc_generic.R per protein.
#
# Usage:
#   bash scripts/03_coloc/run_susie_mhc.sh 2>&1 | tee logs/susie_mhc.log
#
# EXPECTED OUTCOME: most/all proteins FAIL cs_agreement (HLA linkage) — that is CORRECT.

set -euo pipefail

SS_ROOT="/mnt/data3t/ss综合征"
SCRIPT="$SS_ROOT/scripts/03_coloc/09_susie_mhc_generic.R"
LOGDIR="$SS_ROOT/logs"
mkdir -p "$LOGDIR"

export SS_ROOT

# Activate bindeath conda environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate bindeath

echo "==============================="
echo " MHC SuSiE batch run"
echo " $(date)"
echo "==============================="

# 18 MHC proteins from config.yaml targets.mhc_proteins
# Format: GENE  CHR  TSS_HG38
# Special: MICA directory is MICB_MICA_* so use glob
declare -A MHC_GENES
MHC_GENES=(
  ["FKBPL"]="6:32128707"
  ["MICA"]="6:31399784"
  ["HLA-E"]="6:30489509"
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

# Ordered list to maintain consistent processing order
GENE_ORDER=(
  FKBPL MICA HLA-E AGER AIF1 TNF LTB HLA-DRA
  BTN2A1 CDSN ATP6V1G2 BRD2 HCG22 APOM HLA-A BTN3A2 HSPA1A DDR1
)

N_OK=0
N_FAIL=0
FAILED_GENES=()

for GENE in "${GENE_ORDER[@]}"; do
  CHR_TSS="${MHC_GENES[$GENE]}"
  CHR="${CHR_TSS%%:*}"
  TSS="${CHR_TSS##*:}"

  # Resolve PQTL_DIR: glob matches <GENE>_* or MICB_<GENE>_* for MICA
  PQTL_DIR=$(ls -d "$SS_ROOT/data/pqtl/ukb_ppp_full/${GENE}_"* 2>/dev/null | head -1)
  if [ -z "$PQTL_DIR" ]; then
    # Try MICB_MICA style (joint protein)
    PQTL_DIR=$(ls -d "$SS_ROOT/data/pqtl/ukb_ppp_full/MICB_${GENE}_"* 2>/dev/null | head -1)
  fi
  if [ -z "$PQTL_DIR" ]; then
    echo "ERROR: No PQTL_DIR found for $GENE — skipping"
    N_FAIL=$((N_FAIL + 1))
    FAILED_GENES+=("$GENE:no_pqtl_dir")
    continue
  fi

  # Verify chr6 file exists
  CHR6_FILE=$(ls "$PQTL_DIR"/discovery_chr6_*.gz 2>/dev/null | head -1)
  if [ -z "$CHR6_FILE" ]; then
    echo "ERROR: No chr6 pQTL file in $PQTL_DIR — skipping $GENE"
    N_FAIL=$((N_FAIL + 1))
    FAILED_GENES+=("$GENE:no_chr6_file")
    continue
  fi

  echo ""
  echo "--- [$GENE] chr$CHR TSS=$TSS ---"
  echo "    PQTL_DIR: $PQTL_DIR"
  echo "    chr6:     $CHR6_FILE"
  echo "    Start: $(date)"

  LOG="$LOGDIR/susie_mhc_${GENE}.log"

  if GENE_SYM="$GENE" \
     GENE_CHR="$CHR" \
     GENE_TSS_HG38="$TSS" \
     PQTL_DIR="$PQTL_DIR" \
     SS_ROOT="$SS_ROOT" \
     Rscript "$SCRIPT" > "$LOG" 2>&1; then
    echo "    DONE: $(date)"
    tail -3 "$LOG" | sed 's/^/    /'
    N_OK=$((N_OK + 1))
  else
    echo "    FAILED (exit $?): $(date)"
    echo "    Last log lines:"
    tail -5 "$LOG" | sed 's/^/    /'
    N_FAIL=$((N_FAIL + 1))
    FAILED_GENES+=("$GENE")
  fi

done

echo ""
echo "==============================="
echo " DONE: $N_OK succeeded, $N_FAIL failed"
echo " $(date)"
if [ ${#FAILED_GENES[@]} -gt 0 ]; then
  echo " Failed genes: ${FAILED_GENES[*]}"
fi
echo "==============================="

# Verification assertion
SUMM="$SS_ROOT/results/coloc/ss_mhc_susie_summary.tsv"
if [ -f "$SUMM" ]; then
  n=$(awk -F'\t' 'NR>1' "$SUMM" | wc -l)
  test "$n" -ge 1 && echo "SuSiE produced $n MHC summaries" || echo "WARNING: 0 summary rows"
  echo ""
  column -t "$SUMM"
else
  echo "WARNING: Summary file not found: $SUMM"
fi
