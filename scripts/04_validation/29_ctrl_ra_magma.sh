#!/bin/bash
set -e; cd /mnt/data3t/periodontistMR
D=results/scdrs_perio; G=data/gwas/finngen_r12_ctrl
echo "[1] download M13_RHEUMA $(date)"
[ -f $G/finngen_R12_M13_RHEUMA.gz ] || curl -s -o $G/finngen_R12_M13_RHEUMA.gz \
  "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_M13_RHEUMA.gz"
echo "[2] build pval (tab FS)"
zcat $G/finngen_R12_M13_RHEUMA.gz | awk -F'\t' 'BEGIN{OFS="\t";print "SNP","P"} NR>1 && $7+0>0 && $7+0<=1 {print "chr"$1":"$2":"$3":"$4,$7}' > $D/ra.pval
wc -l $D/ra.pval
echo "[3] MAGMA gene analysis $(date)"
tools/magma/magma --bfile data/reference/1000G_EUR_hg38/EUR --pval $D/ra.pval N=400000 \
  --gene-annot $D/perio.genes.annot --out $D/ra
echo "[done RA genes] $(date)"; awk 'NR>1' $D/ra.genes.out|sort -k9,9g|head -8
