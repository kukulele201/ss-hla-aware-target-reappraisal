#!/bin/bash
set -e; cd /mnt/data3t/periodontistMR
tools/magma/magma --bfile data/reference/1000G_EUR_hg38/EUR \
  --pval results/scdrs_perio/perio_chron.pval N=453733 \
  --gene-annot results/scdrs_perio/perio.genes.annot \
  --out results/scdrs_perio/perio_chron
echo "[done]"; sort -k8,8g results/scdrs_perio/perio_chron.genes.out | head -20
