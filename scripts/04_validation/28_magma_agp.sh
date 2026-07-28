#!/bin/bash
set -e; cd /mnt/data3t/periodontistMR; D=results/scdrs_perio
tools/magma/magma --bfile data/reference/1000G_EUR_hg38/EUR \
  --pval $D/periodontosis.pval N=350000 --gene-annot $D/perio.genes.annot --out $D/periodontosis
echo "[AgP genes done]"; awk 'NR>1' $D/periodontosis.genes.out | sort -k9,9g | head -8
