#!/usr/bin/env bash
# run_coloc_nonmhc.sh — Stage 2.2a: cis-pQTL coloc for non-MHC candidates
# Loops CD40 (chr20), IL12B (chr5), SH2B3 (chr12)
set -euo pipefail

SS_ROOT=/mnt/data3t/ss综合征
cd "$SS_ROOT"

source ~/miniconda3/etc/profile.d/conda.sh
conda activate bindeath

mkdir -p logs results/coloc results/tables

# Gene-specific parameters
# Format: CHR:TSS:PQTL_DIR
declare -A GENE_CHR=( [CD40]="20" [IL12B]="5" [SH2B3]="12" )
declare -A GENE_TSS=( [CD40]="46118316" [IL12B]="159314943" [SH2B3]="111405000" )
declare -A GENE_DIR=(
  [CD40]="data/pqtl/ukb_ppp_full/CD40_P25942_OID20724_v1_Inflammation"
  [IL12B]="data/pqtl/ukb_ppp_full/IL12B_P29460_OID20666_v1_Inflammation"
  [SH2B3]="data/pqtl/ukb_ppp_full/SH2B3_Q9UQQ2_OID21222_v1_Oncology"
)

for GENE in CD40 IL12B SH2B3; do
  echo ""
  echo "============================================================"
  echo "Running coloc for ${GENE}  (chr${GENE_CHR[$GENE]}:${GENE_TSS[$GENE]} ±1Mb)"
  echo "============================================================"
  SS_ROOT="$SS_ROOT" \
  GENE_SYM="$GENE" \
  GENE_CHR="${GENE_CHR[$GENE]}" \
  GENE_TSS_HG38="${GENE_TSS[$GENE]}" \
  PQTL_DIR="${GENE_DIR[$GENE]}" \
  WIN_BP=1000000 \
  Rscript scripts/03_coloc/06_pqtl_coloc_ss.R 2>&1 | tee "logs/coloc_${GENE}.log"
done

echo ""
echo "============================================================"
echo "All three genes done. Combined coloc table:"
echo "============================================================"
cat results/coloc/ss_pqtl_coloc.tsv

echo ""
echo "============================================================"
echo "PP sum check (should all be ~1.0):"
echo "============================================================"
awk -F'\t' 'NR>1{s=$5+$6+$7+$8+$9; if(s<0.99||s>1.01) print "BAD SUM",$0; else print "OK",$1,$5,$6,$7,$8,$9}' \
  results/coloc/ss_pqtl_coloc.tsv && echo "PP sums check complete"
