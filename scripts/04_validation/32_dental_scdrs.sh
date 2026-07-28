#!/bin/bash
set -e; cd /mnt/data3t/periodontistMR; D=results/scdrs_perio
mkdir -p $D/dental/score $D/dental/down
scdrs compute-score $D/dental/dental_scdrs.h5ad human $D/meta_perio.gs human $D/dental/score \
  --cov_file $D/dental/cov.tsv --flag_filter_data True --flag_raw_count False --n_ctrl 1000
scdrs perform-downstream $D/dental/dental_scdrs.h5ad $D/dental/score/METAPERIO.full_score.gz $D/dental/down \
  --group_analysis consensus_broad --flag_filter_data True --flag_raw_count False
echo "[DONE]"; cat $D/dental/down/METAPERIO.scdrs_group.consensus_broad
