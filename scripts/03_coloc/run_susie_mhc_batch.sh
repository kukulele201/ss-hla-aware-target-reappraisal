#!/usr/bin/env bash
# run_susie_mhc_batch.sh — robust batch driver (no set -e; continue on error).
# Runs corrected 09_susie_mhc_generic.R over all 18 MHC pQTL hits.
SS_ROOT="/mnt/data3t/ss综合征"
SCRIPT="$SS_ROOT/scripts/03_coloc/09_susie_mhc_generic.R"
export SS_ROOT
source ~/miniconda3/etc/profile.d/conda.sh
conda activate bindeath
cd "$SS_ROOT" || exit 1
mkdir -p logs

# gene:tss (all chr6)
GENES=(
  "FKBPL:32128707" "MICA:31399784" "HLA-E:30489509" "AGER:32180968"
  "AIF1:31615217" "TNF:31575565" "LTB:31580525" "HLA-DRA:32439878"
  "BTN2A1:26457904" "CDSN:31115087" "ATP6V1G2:31544444" "BRD2:32968594"
  "HCG22:31053450" "APOM:31652416" "HLA-A:29941260" "BTN3A2:26365159"
  "HSPA1A:31815543" "DDR1:30876421"
)

echo "=== MHC SuSiE corrected batch: $(date) ==="
for entry in "${GENES[@]}"; do
  g="${entry%%:*}"; tss="${entry##*:}"
  if [ "$g" = "MICA" ]; then pat="MICB_MICA_*"; else pat="${g}_*"; fi
  pqdir=$(ls -d "$SS_ROOT"/data/pqtl/ukb_ppp_full/$pat 2>/dev/null | head -1)
  if [ -z "$pqdir" ]; then
    echo "!!! $g: no PQTL_DIR match for pattern $pat — SKIP"
    continue
  fi
  echo ""
  echo "########## $g (tss=$tss) dir=$(basename "$pqdir") ##########"
  GENE_SYM="$g" GENE_CHR=6 GENE_TSS_HG38="$tss" PQTL_DIR="$pqdir" \
    Rscript "$SCRIPT" > "logs/susie_mhc_${g}.log" 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then
    echo "!!! $g: Rscript exited rc=$rc (see logs/susie_mhc_${g}.log) — continuing"
  else
    echo "--- $g: done (rc=0)"
  fi
done
echo ""
echo "=== BATCH COMPLETE: $(date) ==="
