#!/bin/bash
set -e
cd /mnt/data3t/periodontistMR
M=tools/magma/magma
D=results/scdrs_perio
echo "[1] annotate $(date)"
$M --annotate window=10,10 --snp-loc $D/snploc.txt --gene-loc $D/genes.loc --out $D/perio
echo "[2] gene analysis $(date)"
$M --bfile data/reference/1000G_EUR_hg38/EUR \
   --pval $D/perio_chron.pval N=453733 \
   --gene-annot $D/perio.genes.annot --out $D/perio_chron
echo "[done] $(date)"
head -5 $D/perio_chron.genes.out
wc -l $D/perio_chron.genes.out
