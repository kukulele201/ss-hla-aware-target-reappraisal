#!/usr/bin/env bash
# 06_build_eur_hg38_ldref.sh
# Build a GRCh38 EUR LD reference PLINK1 bfile from the NYGC 30x 1000G VCFs.
#  - 525 unrelated EUR samples (CEU+FIN+GBR+IBS+TSI, founders only)
#  - biallelic SNVs, MAF >= 1% (within EUR subset)
#  - variant IDs set to chr{chr}:{pos}:{ref}:{alt} (matches GTEx native format)
#  - outputs per-chr bfile under per_chr/, then merges to EUR.{bed,bim,fam}
set -euo pipefail

ROOT=/mnt/data3t/drugableMR
SRC_DIR=$ROOT/data/reference/1000G_GRCh38_hc/vcf
SAMPLES=$ROOT/data/reference/1000G_GRCh38_hc/samples_eur_unrelated_plink.txt  # FID=0, IID=sample
OUT_DIR=$ROOT/data/reference/1000G_EUR_hg38
TMP_DIR=$OUT_DIR/per_chr
mkdir -p "$TMP_DIR"

PLINK2=$ROOT/data/reference/plink2/plink2
NPARALLEL=${NPARALLEL:-4}
THREADS_PER_JOB=${THREADS_PER_JOB:-4}

process_chr() {
  local c=$1
  local vcf=$SRC_DIR/1kGP_high_coverage_Illumina.chr${c}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
  local out=$TMP_DIR/chr${c}
  [[ -f "${out}.bed" && -f "${out}.bim" && -f "${out}.fam" ]] && { echo "  chr${c} already done, skipping"; return; }
  echo "  [$(date +%H:%M:%S)] chr${c}: filter + convert ..."
  $PLINK2 --vcf "$vcf" \
    --keep "$SAMPLES" \
    --snps-only just-acgt --max-alleles 2 --min-alleles 2 --maf 0.01 \
    --set-all-var-ids 'chr@:#:$r:$a' --new-id-max-allele-len 100 missing \
    --make-bed \
    --threads "$THREADS_PER_JOB" --memory 8000 \
    --out "$out" --silent
  local n=$(wc -l < "${out}.bim")
  echo "  [$(date +%H:%M:%S)] chr${c} done, $n SNPs"
}
export -f process_chr
export SRC_DIR TMP_DIR SAMPLES PLINK2 THREADS_PER_JOB

echo "[$(date +%H:%M:%S)] Per-chr processing (${NPARALLEL} parallel × ${THREADS_PER_JOB} threads)"
seq 1 22 | xargs -n 1 -P "$NPARALLEL" -I {} bash -c 'process_chr "$@"' _ {}

echo "[$(date +%H:%M:%S)] Merging chr1..22"
MERGE_LIST=$TMP_DIR/merge_list.txt
: > "$MERGE_LIST"
# plink2 pmerge-list: first entry is the base, remaining are merged in
for c in $(seq 1 22); do echo "$TMP_DIR/chr${c}" >> "$MERGE_LIST"; done

$PLINK2 --pmerge-list "$MERGE_LIST" bfile \
        --make-bed \
        --threads 8 --memory 32000 \
        --out "$OUT_DIR/EUR" --silent

n_final=$(wc -l < "$OUT_DIR/EUR.bim")
n_samp_final=$(wc -l < "$OUT_DIR/EUR.fam")
echo "[$(date +%H:%M:%S)] Final EUR GRCh38 bfile: ${n_final} SNPs x ${n_samp_final} samples"
echo "  -> ${OUT_DIR}/EUR.{bed,bim,fam}"
