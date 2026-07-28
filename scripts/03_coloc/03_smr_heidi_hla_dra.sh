#!/bin/bash
# 03_smr_heidi_hla_dra.sh — Run SMR + HEIDI on HLA-DRA UKB-PPP chr-6 vs FinnGen HNSCC,
# as a defensive methodological cross-check to the full-data coloc.abf result.
#
# Outputs:
#   data/processed/smr_hla_dra.smr    (SMR OR + SE + p + HEIDI p)
#   logs/26_smr_hla_dra.log

set -euo pipefail
ROOT="/mnt/data3t/drugableMR"
cd "$ROOT"

SMR="$ROOT/tools/smr/smr-1.3.1-linux-x86_64/smr"
LD_BFILE="$ROOT/data/reference/1000G_EUR_hg38/EUR"
FG_BGZ="$ROOT/data/processed/finngen_primary_harmonized.tsv.bgz"
PQTL_GZ="$ROOT/data/pqtl/ukb_ppp/hla_dra/HLA-DRA_P01903_OID20520_v1_Inflammation/discovery_chr6_HLA-DRA:P01903:OID20520:v1:Inflammation.gz"

OUT_DIR="$ROOT/data/processed/smr_hla_dra"
mkdir -p "$OUT_DIR"
cd "$OUT_DIR"

# ---- 1. Build SMR-format GWAS sumstats (chr6 only, ±500 kb of HLA-DRA TSS) ----
# HLA-DRA TSS hg38: chr6:32439878; window ±500 kb → 31939878 – 32939878
TSS=32439878
LO=$((TSS - 500000))
HI=$((TSS + 500000))
# ---- 1a. Build a chr:pos → bim_ID lookup for the cis window ----
echo "[1/4] Build bim lookup for chr6 cis window ..."
awk -v OFS='\t' -v LO=$LO -v HI=$HI '$1==6 && $4>=LO && $4<=HI {print $4, $2, $5, $6}' \
    "$LD_BFILE.bim" > bim_pos_lookup.tsv
echo "  bim lookup rows: $(wc -l < bim_pos_lookup.tsv)"

# ---- 1b. Extract FinnGen cis-window + rewrite SNP with bim ID ----
TABIX=/home/xu2/miniconda3/envs/star_env/bin/tabix
$TABIX $FG_BGZ chr6:$LO-$HI > finngen_chr6.tmp
echo "  finngen rows in window: $(wc -l < finngen_chr6.tmp)"

awk -v OFS='\t' 'FNR==NR{bim[$1]=$2; a1[$1]=$3; a2[$1]=$4; next}
  {
    pos = $3; ea = $4; oa = $5; eaf = $6; beta = $7; se = $8; pv = $9; N = $10
    if (pos in bim) {
      # Harmonize alleles: only keep SNPs where {ea,oa} == {a1,a2}
      if ((ea==a1[pos] && oa==a2[pos]) || (ea==a2[pos] && oa==a1[pos])) {
        print bim[pos], ea, oa, eaf, beta, se, pv, N
      }
    }
  }' bim_pos_lookup.tsv finngen_chr6.tmp > finngen_ma_body.tsv

echo -e "SNP\tA1\tA2\tfreq\tb\tse\tp\tN" > finngen_hla_dra.ma
cat finngen_ma_body.tsv >> finngen_hla_dra.ma
echo "  finngen .ma rows after bim match: $(($(wc -l < finngen_hla_dra.ma) - 1))"

# ---- 2. Build pQTL query file (SMR plain format) using bim IDs ----
echo "[2/4] Build pQTL query file + BESD ..."
zcat "$PQTL_GZ" | awk -v OFS='\t' -v TSS=$TSS 'NR>1 && $7>0.8 && $2>=TSS-1000000 && $2<=TSS+1000000 {
  p = 10^(-$13); if (p<1e-300) p=1e-300
  print $2, $5, $4, $6, $10, $11, p
}' > pqtl_chr6.tmp

awk -v OFS='\t' -v TSS=$TSS 'FNR==NR{bim[$1]=$2; a1[$1]=$3; a2[$1]=$4; next}
  BEGIN { print "SNP","Chr","Bp","A1","A2","Freq","Probe","Probe_Chr","Probe_bp","Gene","Orientation","b","se","p" }
  {
    pos = $1; ea = $2; oa = $3; eaf = $4; beta = $5; se = $6; pv = $7
    if (pos in bim) {
      if ((ea==a1[pos] && oa==a2[pos]) || (ea==a2[pos] && oa==a1[pos])) {
        print bim[pos], 6, pos, ea, oa, eaf, "HLA-DRA_probe", 6, TSS, "HLA-DRA", "+", beta, se, pv
      }
    }
  }' bim_pos_lookup.tsv pqtl_chr6.tmp > pqtl_hla_dra.query
echo "  pQTL query rows after bim match: $(($(wc -l < pqtl_hla_dra.query) - 1))"

# SMR make-besd
$SMR --qfile pqtl_hla_dra.query --make-besd --out pqtl_hla_dra 2>&1 | tail -20 || true
ls -lh pqtl_hla_dra.* 2>&1

# ---- 3. Run SMR + HEIDI ----
echo "[3/4] Run SMR + HEIDI ..."
$SMR \
  --bfile $LD_BFILE \
  --gwas-summary finngen_hla_dra.ma \
  --beqtl-summary pqtl_hla_dra \
  --peqtl-smr 5e-8 \
  --peqtl-heidi 1.57e-3 \
  --out smr_hla_dra \
  --thread-num 4 2>&1 | tee smr_run.log

# ---- 4. Report ----
echo "[4/4] Result summary:"
if [[ -f smr_hla_dra.smr ]]; then
  cat smr_hla_dra.smr
else
  echo "  no .smr output produced"
fi
