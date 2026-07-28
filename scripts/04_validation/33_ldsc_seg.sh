#!/bin/bash
# Task11: 对每细胞型跑 stratified LDSC (annotation conditional on baselineLD)
cd /mnt/data3t/periodontistMR
PY2=/home/xu2/miniconda3/envs/ldsc/bin/python2
LDSC=/home/xu2/miniconda3/envs/ldsc/bin/ldsc.py
AD=results/scdrs_perio/ldsc_annot
BASE=data/ldsc_ref/baselineLD/baselineLD.
W=data/ldsc_ref/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.
FRQ=data/ldsc_ref/1000G_Phase3_frq/1000G.EUR.QC.
SS=results/scdrs_perio/meta_ldsc.sumstats.gz
mkdir -p results/scdrs_perio/ldsc_seg
run_seg(){
  ct="$1"
  $PY2 $LDSC --h2 $SS \
    --ref-ld-chr ${BASE},${AD}/${ct}. \
    --w-ld-chr $W --overlap-annot --frqfile-chr $FRQ \
    --print-coefficients --out results/scdrs_perio/ldsc_seg/$ct >/dev/null 2>&1
  # 取该细胞型 annotation 行的 coefficient z (.results 最后一个 annotation = 我们加的 ct)
  echo -e "$ct\t$(tail -1 results/scdrs_perio/ldsc_seg/$ct.results 2>/dev/null | awk '{print $(NF-1)"\t"$NF}')"
}
export -f run_seg
> results/scdrs_perio/ldsc_seg_results.tsv
for ct in $(ls $AD/*.1.annot.gz | xargs -n1 basename | sed 's/\.1\.annot\.gz//'); do
  run_seg "$ct" >> results/scdrs_perio/ldsc_seg_results.tsv
done
echo "[sLDSC done]"; cat results/scdrs_perio/ldsc_seg_results.tsv
