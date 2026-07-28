#!/bin/bash
set -e; cd /mnt/data3t/periodontistMR; D=results/scdrs_perio
PREFIX=$1   # e.g. gingiv / periodontosis  (expects $D/${PREFIX}.genes.out)
NAME=$2     # gs trait name, e.g. GINGIV / AGP
awk -v n="$NAME" 'NR==1{print "GENE\t"n; next} NF>=9 && $8!="NA"{print $1"\t"$8}' $D/${PREFIX}.genes.out > $D/${PREFIX}_zscore.tsv
scdrs munge-gs $D/${PREFIX}.gs --zscore_file $D/${PREFIX}_zscore.tsv --weight zscore --n_max 1000
mkdir -p $D/score_${PREFIX} $D/down_${PREFIX}
scdrs compute-score $D/byrd_scdrs.h5ad human $D/${PREFIX}.gs human $D/score_${PREFIX} \
  --cov_file $D/cov.tsv --flag_filter_data True --flag_raw_count False --n_ctrl 1000
scdrs perform-downstream $D/byrd_scdrs.h5ad $D/score_${PREFIX}/${NAME}.full_score.gz $D/down_${PREFIX} \
  --group_analysis cell_type --flag_filter_data True --flag_raw_count False
echo "[DONE $NAME]"; cat $D/down_${PREFIX}/${NAME}.scdrs_group.cell_type
