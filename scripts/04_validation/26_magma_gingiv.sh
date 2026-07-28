#!/bin/bash
set -e; cd /mnt/data3t/periodontistMR
D=results/scdrs_perio
tools/magma/magma --bfile data/reference/1000G_EUR_hg38/EUR \
  --pval $D/gingiv.pval N=453733 --gene-annot $D/perio.genes.annot --out $D/gingiv
echo "[gingiv genes done]"; awk 'NR>1' $D/gingiv.genes.out | sort -k9,9g | head -10
