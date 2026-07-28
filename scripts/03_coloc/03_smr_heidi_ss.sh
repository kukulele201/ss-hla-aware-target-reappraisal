#!/bin/bash
# 03_smr_heidi_ss.sh  (SS Stage 2.4 — Task 8)
#
# Run SMR + HEIDI for 3 coloc survivors: CD40 (pSMR), SH2B3 (pSMR), STAT4 (eSMR)
# Adapted from /mnt/data3t/periodontistMR/scripts/03_coloc/03_smr_heidi_hla_dra.sh
#
# Output: results/validation/ss_smr_heidi.tsv
#   cols: gene, kind, b_SMR, se_SMR, p_SMR, p_HEIDI, n_snp_heidi, heidi_linkage, smr_status
#
# Discipline: if BESD build fails for any target → smr_status="besd_unavailable", NA for SMR cols.
# SMR strengthens, does not gate (§3.5). Never fabricate.

set -uo pipefail
ROOT="/mnt/data3t/ss综合征"
cd "$ROOT"

SMR="/mnt/data3t/drugableMR/tools/smr/smr-1.3.1-linux-x86_64/smr"
LD_BFILE="$ROOT/data/reference/1000G_EUR_hg38/EUR"
FG_BGZ="$ROOT/data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz"
TABIX="/home/xu2/miniconda3/envs/star_env/bin/tabix"
OUT_DIR="$ROOT/data/processed/besd"
RES_DIR="$ROOT/results/validation"
mkdir -p "$OUT_DIR" "$RES_DIR"

# FinnGen constants (from results/audit/ss_outcome_meta.tsv, verified Task 1)
FG_N=487569

# TSV output header
OUTTSV="$RES_DIR/ss_smr_heidi.tsv"
echo -e "gene\tkind\tb_SMR\tse_SMR\tp_SMR\tp_HEIDI\tn_snp_heidi\theidi_linkage\tsmr_status" > "$OUTTSV"

# ============================================================
# Helper: parse a .smr result file and append one row to OUTTSV
# Usage: parse_smr_result <gene> <kind> <smr_prefix>
# .smr format (from SMR docs/observed output):
#   probeID    ProbeChr  Gene  Probe_bp  topSNP  topSNP_chr  topSNP_bp  A1  A2  Freq
#   b_GWAS  se_GWAS  p_GWAS  b_eQTL  se_eQTL  p_eQTL  b_SMR  se_SMR  p_SMR  p_HEIDIxxx
# (columns may vary by version; we parse by header)
parse_smr_result() {
    local gene="$1"
    local kind="$2"
    local prefix="$3"
    local smr_file="${prefix}.smr"

    if [[ ! -f "$smr_file" ]]; then
        echo "  [parse_smr] $smr_file not found → besd_unavailable"
        echo -e "${gene}\t${kind}\tNA\tNA\tNA\tNA\tNA\tNA\tbesd_unavailable" >> "$OUTTSV"
        return
    fi

    # Get header and data line
    local header; header=$(head -1 "$smr_file")
    local ndata; ndata=$(tail -n +2 "$smr_file" | wc -l)
    if [[ "$ndata" -eq 0 ]]; then
        echo "  [parse_smr] $smr_file has no data rows → smr_no_result"
        echo -e "${gene}\t${kind}\tNA\tNA\tNA\tNA\tNA\tNA\tsmr_no_result" >> "$OUTTSV"
        return
    fi

    # Parse columns from header (awk field search)
    local data_line; data_line=$(tail -n +2 "$smr_file" | head -1)

    # Use awk to find column indices and extract values
    local b_SMR se_SMR p_SMR p_HEIDI n_snp_heidi
    # SMR 1.3.1 .smr column names (verified from actual output):
    # probeID ProbeChr Gene Probe_bp topSNP topSNP_chr topSNP_bp A1 A2 Freq
    # b_GWAS se_GWAS p_GWAS b_eQTL se_eQTL p_eQTL b_SMR se_SMR p_SMR p_HEIDI nsnp_HEIDI
    b_SMR=$(echo -e "$header\n$data_line" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="b_SMR") col=i} NR==2{print $col}')
    se_SMR=$(echo -e "$header\n$data_line" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="se_SMR") col=i} NR==2{print $col}')
    p_SMR=$(echo -e "$header\n$data_line" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="p_SMR") col=i} NR==2{print $col}')
    # SMR 1.3.1 uses "p_HEIDI" and "nsnp_HEIDI" (capital H in HEIDI, capital H in nsnp_HEIDI)
    p_HEIDI=$(echo -e "$header\n$data_line" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="p_HEIDI") col=i} NR==2{print $col}')
    n_snp_heidi=$(echo -e "$header\n$data_line" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="nsnp_HEIDI") col=i} NR==2{print $col}')

    # If any column not found, set NA
    [[ -z "$b_SMR" ]]      && b_SMR="NA"
    [[ -z "$se_SMR" ]]     && se_SMR="NA"
    [[ -z "$p_SMR" ]]      && p_SMR="NA"
    [[ -z "$p_HEIDI" ]]    && p_HEIDI="NA"
    [[ -z "$n_snp_heidi" ]] && n_snp_heidi="NA"

    # heidi_linkage: p_HEIDI < 0.05 → TRUE (likely linkage → downgrade)
    local heidi_link="NA"
    if [[ "$p_HEIDI" != "NA" && "$p_HEIDI" != "nan" && "$p_HEIDI" != "" ]]; then
        heidi_link=$(awk -v p="$p_HEIDI" 'BEGIN{print (p+0 < 0.05) ? "TRUE" : "FALSE"}')
    fi

    echo "  [parse_smr] b_SMR=$b_SMR  se_SMR=$se_SMR  p_SMR=$p_SMR  p_HEIDI=$p_HEIDI  heidi_linkage=$heidi_link"
    echo -e "${gene}\t${kind}\t${b_SMR}\t${se_SMR}\t${p_SMR}\t${p_HEIDI}\t${n_snp_heidi}\t${heidi_link}\tok" >> "$OUTTSV"
}

# ============================================================
# Build the SS GWAS .ma file (once; reused for all 3 genes)
# FinnGen bgz internal cols (verified): SNP chr pos effect_allele other_allele eaf beta se pval N
# Bim cols: chr  SNP_ID  0  pos  A1  A2  (format: chrN:pos:ref:alt)
# .ma format: SNP A1 A2 freq b se p N

build_ss_ma() {
    local chr="$1"
    local lo="$2"
    local hi="$3"
    local out_prefix="$4"
    local ma_file="${out_prefix}_finngen.ma"

    echo "[build_ss_ma] chr${chr}:${lo}-${hi} → ${ma_file}"

    # 1a. BIM lookup for this window (chr column = numeric, no "chr" prefix)
    awk -v OFS='\t' -v CHR="$chr" -v LO="$lo" -v HI="$hi" \
        '$1==CHR && $4>=LO && $4<=HI {print $4, $2, $5, $6}' \
        "${LD_BFILE}.bim" > "${out_prefix}_bim_lookup.tsv"
    local nbim; nbim=$(wc -l < "${out_prefix}_bim_lookup.tsv")
    echo "  bim lookup rows: $nbim"
    if [[ "$nbim" -eq 0 ]]; then
        echo "  ERROR: no bim SNPs in window" >&2
        return 1
    fi

    # 1b. Extract FinnGen rows from bgz
    $TABIX "$FG_BGZ" "chr${chr}:${lo}-${hi}" > "${out_prefix}_fg_raw.tmp"
    local nfg; nfg=$(wc -l < "${out_prefix}_fg_raw.tmp")
    echo "  finngen raw rows: $nfg"
    if [[ "$nfg" -eq 0 ]]; then
        echo "  ERROR: no FinnGen rows in window" >&2
        return 1
    fi

    # 1c. Join bim + FinnGen, build .ma
    # FinnGen cols (0-indexed in awk): SNP(1) chr(2) pos(3) effect_allele(4) other_allele(5) eaf(6) beta(7) se(8) pval(9) N(10)
    awk -v OFS='\t' -v FG_N="$FG_N" '
    FNR==NR {
        # bim lookup: pos → bim_id, a1, a2
        bim_id[$1]=$2; bim_a1[$1]=$3; bim_a2[$1]=$4
        next
    }
    {
        pos=$3; ea=$4; oa=$5; eaf=$6; beta=$7; se=$8; pv=$9
        if (pos in bim_id) {
            b1=bim_a1[pos]; b2=bim_a2[pos]
            # only keep if allele pair matches (order-insensitive)
            if ((toupper(ea)==toupper(b1) && toupper(oa)==toupper(b2)) ||
                (toupper(ea)==toupper(b2) && toupper(oa)==toupper(b1))) {
                # Use actual N from FinnGen col 10 if available, else FG_N
                n_val = ($10+0 > 0) ? $10 : FG_N
                print bim_id[pos], ea, oa, eaf, beta, se, pv, n_val
            }
        }
    }' "${out_prefix}_bim_lookup.tsv" "${out_prefix}_fg_raw.tmp" > "${out_prefix}_ma_body.tsv"

    local nma; nma=$(wc -l < "${out_prefix}_ma_body.tsv")
    echo "  .ma body rows (after bim match): $nma"
    if [[ "$nma" -lt 100 ]]; then
        echo "  WARNING: only $nma SNPs in .ma — BESD may fail"
    fi

    echo -e "SNP\tA1\tA2\tfreq\tb\tse\tp\tN" > "$ma_file"
    cat "${out_prefix}_ma_body.tsv" >> "$ma_file"
    echo "  .ma written: $ma_file  ($(wc -l < "$ma_file") rows incl header)"
}

# ============================================================
# Build pQTL query file + BESD from UKB-PPP discovery gz
# UKB-PPP cols: CHROM GENPOS(hg38) ID ALLELE0(other) ALLELE1(effect) A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA
build_pqtl_besd() {
    local gene="$1"
    local chr="$2"
    local tss="$3"
    local gz="$4"
    local prefix="$5"

    echo "[build_pqtl_besd] gene=$gene chr=$chr tss=$tss"
    local lo=$((tss - 1000000))
    local hi=$((tss + 1000000))

    # Build bim lookup for the cis window
    awk -v OFS='\t' -v CHR="$chr" -v LO="$lo" -v HI="$hi" \
        '$1==CHR && $4>=LO && $4<=HI {print $4, $2, $5, $6}' \
        "${LD_BFILE}.bim" > "${prefix}_bim.tsv"
    echo "  bim rows: $(wc -l < "${prefix}_bim.tsv")"

    # Extract pQTL data: filter INFO>0.8, cis window, convert to query format
    # UKB-PPP col indices (1-based): 1=CHROM 2=GENPOS 3=ID 4=ALLELE0(other) 5=ALLELE1(effect) 6=A1FREQ 7=INFO 8=N 9=TEST 10=BETA 11=SE 12=CHISQ 13=LOG10P
    zcat "$gz" | awk -v OFS='\t' -v LO="$lo" -v HI="$hi" \
        'NR>1 && $7>0.8 && $2>=LO && $2<=HI {
            p = 10^(-$13); if (p<1e-300) p=1e-300
            print $2, $5, $4, $6, $10, $11, p
        }' > "${prefix}_pqtl_raw.tmp"
    echo "  pQTL raw rows (INFO>0.8, cis): $(wc -l < "${prefix}_pqtl_raw.tmp")"

    # Join with bim, build query file
    # Query cols: SNP Chr Bp A1 A2 Freq Probe Probe_Chr Probe_bp Gene Orientation b se p
    awk -v OFS='\t' -v CHR="$chr" -v TSS="$tss" -v GENE="$gene" '
    FNR==NR {
        bim_id[$1]=$2; bim_a1[$1]=$3; bim_a2[$1]=$4
        next
    }
    BEGIN { print "SNP","Chr","Bp","A1","A2","Freq","Probe","Probe_Chr","Probe_bp","Gene","Orientation","b","se","p" }
    {
        pos=$1; ea=$2; oa=$3; eaf=$4; beta=$5; se=$6; pv=$7
        if (pos in bim_id) {
            b1=bim_a1[pos]; b2=bim_a2[pos]
            if ((toupper(ea)==toupper(b1) && toupper(oa)==toupper(b2)) ||
                (toupper(ea)==toupper(b2) && toupper(oa)==toupper(b1))) {
                print bim_id[pos], CHR, pos, ea, oa, eaf, \
                      GENE"_probe", CHR, TSS, GENE, "+", beta, se, pv
            }
        }
    }' "${prefix}_bim.tsv" "${prefix}_pqtl_raw.tmp" > "${prefix}_query.tsv"

    local nq; nq=$(($(wc -l < "${prefix}_query.tsv") - 1))
    echo "  pQTL query rows (after bim match): $nq"
    if [[ "$nq" -lt 10 ]]; then
        echo "  ERROR: too few SNPs in query ($nq) for BESD build" >&2
        return 1
    fi

    # make-besd
    echo "  Running smr --make-besd ..."
    "$SMR" --qfile "${prefix}_query.tsv" --make-besd --out "${prefix}_besd" 2>&1 | tail -10
    if [[ ! -f "${prefix}_besd.besd" ]]; then
        echo "  ERROR: BESD file not created" >&2
        return 1
    fi
    echo "  BESD created: $(ls -lh ${prefix}_besd.besd)"
}

# ============================================================
# Build eSMR query + BESD from eQTLGen full-cis cache
# eQTLGen cache cols: SNP chr pos effect_allele other_allele eaf MAF beta_e se_e varbeta_e Zscore Pvalue NrSamples gene_symbol Gene FDR BonferroniP
build_eqtl_besd() {
    local gene="$1"
    local chr="$2"
    local tss="$3"
    local gz="$4"
    local prefix="$5"

    echo "[build_eqtl_besd] gene=$gene chr=$chr tss=$tss"

    # Build bim lookup for chr (full chr — eQTLGen cis window already restricted in cache)
    awk -v OFS='\t' -v CHR="$chr" \
        '$1==CHR {print $4, $2, $5, $6}' \
        "${LD_BFILE}.bim" > "${prefix}_bim.tsv"
    echo "  bim rows for chr${chr}: $(wc -l < "${prefix}_bim.tsv")"

    # Extract eQTLGen full-cis data
    zcat "$gz" | awk -v OFS='\t' '
    NR>1 {
        # cols: SNP chr pos effect_allele other_allele eaf MAF beta_e se_e varbeta_e Zscore Pvalue NrSamples ...
        # $3=pos, $4=effect_allele, $5=other_allele, $6=eaf, $8=beta_e, $9=se_e, $12=Pvalue
        print $3, $4, $5, $6, $8, $9, $12
    }' > "${prefix}_eqtl_raw.tmp"
    echo "  eQTL raw rows: $(wc -l < "${prefix}_eqtl_raw.tmp")"

    # Join with bim, build query file
    awk -v OFS='\t' -v CHR="$chr" -v TSS="$tss" -v GENE="$gene" '
    FNR==NR {
        bim_id[$1]=$2; bim_a1[$1]=$3; bim_a2[$1]=$4
        next
    }
    BEGIN { print "SNP","Chr","Bp","A1","A2","Freq","Probe","Probe_Chr","Probe_bp","Gene","Orientation","b","se","p" }
    {
        pos=$1; ea=$2; oa=$3; eaf=$4; beta=$5; se=$6; pv=$7
        if (pos in bim_id) {
            b1=bim_a1[pos]; b2=bim_a2[pos]
            if ((toupper(ea)==toupper(b1) && toupper(oa)==toupper(b2)) ||
                (toupper(ea)==toupper(b2) && toupper(oa)==toupper(b1))) {
                print bim_id[pos], CHR, pos, ea, oa, eaf, \
                      GENE"_probe", CHR, TSS, GENE, "+", beta, se, pv
            }
        }
    }' "${prefix}_bim.tsv" "${prefix}_eqtl_raw.tmp" > "${prefix}_query.tsv"

    local nq; nq=$(($(wc -l < "${prefix}_query.tsv") - 1))
    echo "  eQTL query rows (after bim match): $nq"
    if [[ "$nq" -lt 10 ]]; then
        echo "  ERROR: too few SNPs in query ($nq) for BESD build" >&2
        return 1
    fi

    # make-besd
    echo "  Running smr --make-besd ..."
    "$SMR" --qfile "${prefix}_query.tsv" --make-besd --out "${prefix}_besd" 2>&1 | tail -10
    if [[ ! -f "${prefix}_besd.besd" ]]; then
        echo "  ERROR: BESD file not created" >&2
        return 1
    fi
    echo "  BESD created: $(ls -lh ${prefix}_besd.besd)"
}

# ============================================================
# Run SMR + HEIDI for one gene
run_smr() {
    local gene="$1"
    local prefix="$2"
    local ma_file="$3"
    local besd_prefix="${prefix}_besd"

    echo "[run_smr] gene=$gene"
    "$SMR" \
        --bfile "$LD_BFILE" \
        --gwas-summary "$ma_file" \
        --beqtl-summary "$besd_prefix" \
        --peqtl-smr 5e-8 \
        --peqtl-heidi 1.57e-3 \
        --thread-num 4 \
        --out "${prefix}_smr" 2>&1 | tee "${prefix}_smr_run.log"

    ls -lh "${prefix}_smr".* 2>/dev/null || echo "  No SMR output files found"
}

# ============================================================
# === GENE 1: CD40 (pSMR) chr20, TSS=46118316 ===
echo ""
echo "============================================"
echo "=== CD40 (pSMR) chr20 tss=46118316 ==="
echo "============================================"
GENE="CD40"; CHR=20; TSS=46118316; KIND="pSMR"
LO=$((TSS - 1000000)); HI=$((TSS + 1000000))
PREFIX="$OUT_DIR/${GENE}"
CD40_GZ="$ROOT/data/pqtl/ukb_ppp_full/CD40_P25942_OID20724_v1_Inflammation/discovery_chr20_CD40:P25942:OID20724:v1:Inflammation.gz"
MA_FILE="${PREFIX}_finngen.ma"

if build_ss_ma "$CHR" "$LO" "$HI" "$PREFIX" && \
   build_pqtl_besd "$GENE" "$CHR" "$TSS" "$CD40_GZ" "$PREFIX"; then
    run_smr "$GENE" "$PREFIX" "$MA_FILE" || true
    parse_smr_result "$GENE" "$KIND" "${PREFIX}_smr"
else
    echo "  BESD build failed for $GENE → besd_unavailable"
    echo -e "${GENE}\t${KIND}\tNA\tNA\tNA\tNA\tNA\tNA\tbesd_unavailable" >> "$OUTTSV"
fi

# ============================================================
# === GENE 2: SH2B3 (pSMR) chr12, TSS=111405000 ===
echo ""
echo "============================================"
echo "=== SH2B3 (pSMR) chr12 tss=111405000 ==="
echo "============================================"
GENE="SH2B3"; CHR=12; TSS=111405000; KIND="pSMR"
LO=$((TSS - 1000000)); HI=$((TSS + 1000000))
PREFIX="$OUT_DIR/${GENE}"
SH2B3_GZ="$ROOT/data/pqtl/ukb_ppp_full/SH2B3_Q9UQQ2_OID21222_v1_Oncology/discovery_chr12_SH2B3:Q9UQQ2:OID21222:v1:Oncology.gz"
MA_FILE="${PREFIX}_finngen.ma"

if build_ss_ma "$CHR" "$LO" "$HI" "$PREFIX" && \
   build_pqtl_besd "$GENE" "$CHR" "$TSS" "$SH2B3_GZ" "$PREFIX"; then
    run_smr "$GENE" "$PREFIX" "$MA_FILE" || true
    parse_smr_result "$GENE" "$KIND" "${PREFIX}_smr"
else
    echo "  BESD build failed for $GENE → besd_unavailable"
    echo -e "${GENE}\t${KIND}\tNA\tNA\tNA\tNA\tNA\tNA\tbesd_unavailable" >> "$OUTTSV"
fi

# ============================================================
# === GENE 3: STAT4 (eSMR) chr2, TSS=191099907 ===
echo ""
echo "============================================"
echo "=== STAT4 (eSMR) chr2 tss=191099907 ==="
echo "============================================"
GENE="STAT4"; CHR=2; TSS=191099907; KIND="eSMR"
LO=$((TSS - 1000000)); HI=$((TSS + 1000000))
PREFIX="$OUT_DIR/${GENE}"
STAT4_GZ="$ROOT/data/processed/eqtlgen_full_cis_hg38/STAT4_cis_hg38.tsv.gz"
MA_FILE="${PREFIX}_finngen.ma"

if build_ss_ma "$CHR" "$LO" "$HI" "$PREFIX" && \
   build_eqtl_besd "$GENE" "$CHR" "$TSS" "$STAT4_GZ" "$PREFIX"; then
    run_smr "$GENE" "$PREFIX" "$MA_FILE" || true
    parse_smr_result "$GENE" "$KIND" "${PREFIX}_smr"
else
    echo "  BESD build failed for $GENE → besd_unavailable"
    echo -e "${GENE}\t${KIND}\tNA\tNA\tNA\tNA\tNA\tNA\tbesd_unavailable" >> "$OUTTSV"
fi

# ============================================================
echo ""
echo "=== SMR/HEIDI results ==="
column -t "$OUTTSV"
echo ""
echo "Done: $OUTTSV"
