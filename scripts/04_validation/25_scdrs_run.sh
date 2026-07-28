#!/bin/bash
set -e
cd /mnt/data3t/periodontistMR
D=results/scdrs_perio
echo "[1] MAGMA genes.out -> zscore tsv (GENE + ZSTAT col8)"
awk 'NR==1{print "GENE\tPERIO"; next} NF>=9 && $8!="NA"{print $1"\t"$8}' $D/perio_chron.genes.out > $D/perio_zscore.tsv
wc -l $D/perio_zscore.tsv
echo "[2] munge-gs: top 1000 risk genes, zscore weight"
scdrs munge-gs $D/perio.gs --zscore_file $D/perio_zscore.tsv --weight zscore --n_max 1000
head -2 $D/perio.gs
mkdir -p $D/score_out $D/down_out
echo "[3] compute-score over 105,918 cells (n_ctrl=1000)"
scdrs compute-score $D/byrd_scdrs.h5ad human $D/perio.gs human $D/score_out \
  --cov_file $D/cov.tsv --flag_filter_data True --flag_raw_count False --n_ctrl 1000
echo "[4] group-analysis by cell_type"
scdrs perform-downstream $D/byrd_scdrs.h5ad $D/score_out/PERIO.full_score.gz $D/down_out \
  --group_analysis cell_type --flag_filter_data True --flag_raw_count False
echo "[DONE] cell-type enrichment:"
column -t $D/down_out/PERIO.scdrs_group.cell_type | sort -k... 2>/dev/null || cat $D/down_out/PERIO.scdrs_group.cell_type
