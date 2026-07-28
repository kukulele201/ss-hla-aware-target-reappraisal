#!/bin/bash
set -e; cd /mnt/data3t/periodontistMR; D=results/scdrs_perio
tools/magma/magma --bfile data/reference/1000G_EUR_hg38/EUR \
  --pval $D/meta_perio.pval use=SNP,P N=600000 \
  --gene-annot $D/perio.genes.annot --out $D/meta_perio
echo "[done]"; echo "过显著基因(<2.7e-6): $(awk 'NR>1 && $9<2.7e-6' $D/meta_perio.genes.out|wc -l)"
awk 'NR>1' $D/meta_perio.genes.out|sort -k9,9g|head -10
