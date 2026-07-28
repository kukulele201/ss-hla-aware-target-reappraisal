"""
Task 3 - Stage 2.1: Proteome-wide cis-pQTL MR (UKB-PPP plasma proteins -> Sjogren's syndrome)

Exposure : data/synapse/ukb-e5-0.001.csv   (UKB-PPP cis-pQTL instruments, hg38)
             cols: SNP,Chr,BP,A1,A2,Freq,Gene,b,SE,p,UniProt,ensembl_id,gene_start,gene_end
             A1 = effect allele; Chr is NUMERIC
Outcome  : data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz  (Task-2 output, hg38)
             cols: SNP chr pos effect_allele other_allele eaf beta se pval N
             chr is chrN-prefixed; effect_allele = alt; tabix-indexed -s2 -b3 -e3

Palindrome policy: replicates harmonize_pair.R exactly (resolve by AF; no blanket skip).
F-stat filter: F=(b/SE)^2; drop instruments with F<10 BEFORE IVW.
"""
import os, sys, subprocess, warnings
import pandas as pd
import numpy as np
from scipy import stats
warnings.filterwarnings('ignore')

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
ROOT        = '/mnt/data3t/ss综合征'
TABIX       = '/home/xu2/miniconda3/envs/ldref/bin/tabix'
EXPOSURE    = os.path.join(ROOT, 'data/synapse/ukb-e5-0.001.csv')
OUTCOME_BGZ = os.path.join(ROOT, 'data/processed/finngen_M13_SJOGREN_harmonized.tsv.bgz')
OUT_TSV     = os.path.join(ROOT, 'results/mr/ss_pqtl_mr.tsv')
REGION_FILE = os.path.join(ROOT, 'results/mr/_tabix_regions.bed')

# MHC region (hg38)
MHC_CHR  = 6
MHC_LO   = 25_000_000
MHC_HI   = 34_000_000

# Palindrome MAF thresholds (from config.yaml + harmonize_pair.R defaults)
MAF_LO    = 0.42
MAF_HI    = 0.58
AF_TOL    = 0.20   # max |eaf_e - eaf_o| after alignment for palindromic SNPs
F_MIN     = 10     # per-IV F-stat threshold

# ---------------------------------------------------------------------------
# 1. Load exposure instruments
# ---------------------------------------------------------------------------
print("Loading exposure instruments...")
e = pd.read_csv(EXPOSURE)
e['A1']  = e.A1.str.upper()
e['A2']  = e.A2.str.upper()
e['Chr'] = e.Chr.astype(int)   # numeric chromosome
print(f"  Exposure: {len(e)} instruments, {e.UniProt.nunique()} proteins")

# ---------------------------------------------------------------------------
# 2. Build per-position tabix region file (BED format: chrN \t start0 \t end1)
# ---------------------------------------------------------------------------
print("Building tabix regions (chrN prefix, BED format)...")
os.makedirs(os.path.dirname(REGION_FILE), exist_ok=True)
reg = e[['Chr', 'BP']].drop_duplicates().copy()

with open(REGION_FILE, 'w') as fh:
    for _, row in reg.iterrows():
        chrom = f"chr{int(row['Chr'])}"
        bp    = int(row['BP'])
        fh.write(f"{chrom}\t{bp - 1}\t{bp}\n")

# ---------------------------------------------------------------------------
# 3. Fetch outcome summary stats via tabix -R (BED region file)
# ---------------------------------------------------------------------------
print("Fetching outcome data via tabix...")
result = subprocess.run(
    [TABIX, OUTCOME_BGZ, '-R', REGION_FILE],
    capture_output=True, text=True
)
if result.returncode != 0:
    print(f"tabix stderr: {result.stderr[:500]}", file=sys.stderr)
if not result.stdout.strip():
    print("ERROR: No outcome data retrieved from tabix!", file=sys.stderr)
    sys.exit(1)

# Parse outcome tabix output
# cols: SNP chr pos effect_allele other_allele eaf beta se pval N
OUT_COLS = ['SNP', 'chr', 'pos', 'effect_allele', 'other_allele', 'eaf', 'beta', 'se', 'pval', 'N']
o_lines = [l.split('\t') for l in result.stdout.strip().split('\n') if l]
o = pd.DataFrame(o_lines, columns=OUT_COLS[:len(o_lines[0])])

# Standardize dtypes
o['pos']           = o['pos'].astype(int)
o['beta']          = o['beta'].astype(float)
o['se']            = o['se'].astype(float)
o['pval']          = o['pval'].astype(float)
o['eaf']           = o['eaf'].astype(float)
o['effect_allele'] = o['effect_allele'].str.upper()
o['other_allele']  = o['other_allele'].str.upper()
# chr in bgz is "chrN" - strip for key building to match numeric Chr from exposure
o['chr_num'] = o['chr'].str.replace('^chr', '', regex=True)
o['key'] = o['chr_num'] + ':' + o['pos'].astype(str)
o = o.drop_duplicates('key')
print(f"  Outcome positions retrieved: {len(o)}")

# Build outcome lookup dict (key = "chrNum:pos")
out_dict = {row['key']: row.to_dict() for _, row in o.iterrows()}

# ---------------------------------------------------------------------------
# 4. Harmonize: replicate harmonize_pair.R logic in pandas
# ---------------------------------------------------------------------------
COMP = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}

def complement(allele):
    return COMP.get(allele, allele)


def harmonize_instruments(exp_df, out_lookup):
    """
    Apply the harmonize_pair.R policy in pandas:
      Non-palindromic: align by allele label (strand complement OK); flip => negate beta_o
      Palindromic (A/T or C/G): resolve by AF concordance
        * drop if either MAF in [MAF_LO, MAF_HI] (ambiguous)
        * flip if label mismatch; then check |eaf_e - eaf_o| <= AF_TOL; drop if discordant
    """
    rows = []
    n_nokey = n_unresol = n_pal_amb = 0

    for r in exp_df.itertuples():
        key = f"{r.Chr}:{r.BP}"
        if key not in out_lookup:
            n_nokey += 1
            continue

        out_row  = out_lookup[key]
        effect_o = out_row['effect_allele']
        other_o  = out_row['other_allele']
        beta_o   = out_row['beta']
        se_o     = out_row['se']
        pval_o   = out_row['pval']
        eaf_o    = out_row['eaf']

        A1 = r.A1   # exposure effect allele
        A2 = r.A2   # exposure other allele

        # Is this SNP palindromic? (A/T or C/G pairs)
        palindromic = (A1 == complement(A2))

        if not palindromic:
            # Non-palindromic: resolve by allele label (including strand complement)
            if   A1 == effect_o and A2 == other_o:
                action = 'aligned'
            elif A1 == other_o  and A2 == effect_o:
                action = 'flipped'
            elif A1 == complement(effect_o) and A2 == complement(other_o):
                action = 'aligned'
            elif A1 == complement(other_o)  and A2 == complement(effect_o):
                action = 'flipped'
            else:
                n_unresol += 1
                continue

            if action == 'flipped':
                beta_o = -beta_o
                eaf_o  = 1.0 - eaf_o

        else:
            # Palindromic: resolve by allele frequency
            maf_e = min(r.Freq, 1.0 - r.Freq)
            maf_o = min(eaf_o,  1.0 - eaf_o)

            # Drop if either AF is ambiguous (near 0.5)
            if (MAF_LO <= maf_e <= MAF_HI) or (MAF_LO <= maf_o <= MAF_HI):
                n_pal_amb += 1
                continue

            # Label match check: if labels mismatch, flip
            label_flip = (A1 != effect_o)
            if label_flip:
                beta_o = -beta_o
                eaf_o  = 1.0 - eaf_o
                action = 'flipped_pal'
            else:
                action = 'aligned_pal'

            # AF concordance check AFTER alignment: discard if discordant
            if abs(r.Freq - eaf_o) > AF_TOL:
                n_pal_amb += 1
                continue

        rows.append({
            'UniProt':    r.UniProt,
            'Gene':       r.Gene,
            'snp':        r.SNP,
            'chr':        int(r.Chr),
            'BP':         int(r.BP),
            'A1':         A1,
            'A2':         A2,
            'b_exp':      float(r.b),
            'se_exp':     float(r.SE),
            'eaf_exp':    float(r.Freq),
            'b_out':      float(beta_o),
            'se_out':     float(se_o),
            'p_out':      float(pval_o),
            'eaf_out':    float(eaf_o),
            'action':     action,
            'gene_start': int(r.gene_start),
        })

    print(f"  Dropped (no outcome position): {n_nokey}")
    print(f"  Dropped (unresolvable alleles): {n_unresol}")
    print(f"  Dropped (palindrome ambiguous/AF-discordant): {n_pal_amb}")
    return rows


print("Harmonizing instruments...")
harm_rows = harmonize_instruments(e, out_dict)
d = pd.DataFrame(harm_rows)
print(f"  Harmonized IVs: {len(d)} across {d['UniProt'].nunique()} proteins")

# ---------------------------------------------------------------------------
# 5. Compute per-IV F-stat; drop F < 10
# ---------------------------------------------------------------------------
print("Computing F-stats and filtering F >= 10...")
d['F'] = (d['b_exp'] / d['se_exp']) ** 2
n_before = len(d)
d = d[d['F'] >= F_MIN].copy()
n_after  = len(d)
print(f"  Dropped {n_before - n_after} IVs with F<10; retained {n_after} across {d['UniProt'].nunique()} proteins")

# ---------------------------------------------------------------------------
# 6. MHC flag per instrument
# ---------------------------------------------------------------------------
d['mhc_flag'] = (d['chr'] == MHC_CHR) & (d['BP'] >= MHC_LO) & (d['BP'] <= MHC_HI)

# ---------------------------------------------------------------------------
# 7. Per-protein IVW MR
# ---------------------------------------------------------------------------
print("Running per-protein IVW MR...")
out_rows = []
for up, g in d.groupby('UniProt'):
    gene       = g['Gene'].iloc[0]
    chrom      = g['chr'].iloc[0]
    gene_start = g['gene_start'].iloc[0]
    mhc_flag   = bool(g['mhc_flag'].any())
    n_iv       = len(g)
    f_min      = g['F'].min()

    # IVW: weights = b_exp^2 / se_out^2
    w      = g['b_exp'] ** 2 / g['se_out'] ** 2
    bivw   = (g['b_exp'] * g['b_out'] / g['se_out'] ** 2).sum() / w.sum()
    se_ivw = np.sqrt(1.0 / w.sum())
    z      = bivw / se_ivw
    pval   = 2.0 * stats.norm.sf(abs(z))
    OR     = np.exp(bivw)

    out_rows.append({
        'UniProt':    up,
        'Gene':       gene,
        'chr':        chrom,
        'gene_start': gene_start,
        'n_iv':       n_iv,
        'F_min':      round(f_min, 2),
        'b':          bivw,
        'se':         se_ivw,
        'OR':         OR,
        'pval':       pval,
        'mhc_flag':   mhc_flag,
    })

m = pd.DataFrame(out_rows).sort_values('pval').reset_index(drop=True)

# ---------------------------------------------------------------------------
# 8. Significance annotation
# ---------------------------------------------------------------------------
n_proteins = len(m)
bonf_thr   = 0.05 / n_proteins
m['sig'] = np.where(
    m['pval'] < bonf_thr, 'BONF',
    np.where(m['pval'] < 0.05, 'nom', '')
)

print(f"\nproteins tested: {n_proteins} | Bonferroni threshold = {bonf_thr:.2e}")
print(f"Bonferroni-significant: {(m['sig'] == 'BONF').sum()} | nominal p<0.05: {(m['sig'].isin(['BONF','nom'])).sum()}")

# ---------------------------------------------------------------------------
# 9. Write output (required columns per Task 3 spec)
# ---------------------------------------------------------------------------
OUT_COLS_FINAL = ['UniProt', 'Gene', 'chr', 'n_iv', 'F_min', 'b', 'se', 'OR', 'pval', 'sig', 'mhc_flag']
m[OUT_COLS_FINAL].to_csv(OUT_TSV, sep='\t', index=False)
print(f"\nResults written to: {OUT_TSV}")

# ---------------------------------------------------------------------------
# 10. Diagnostic output
# ---------------------------------------------------------------------------
print("\n=== TOP 25 ===")
print(m[OUT_COLS_FINAL].head(25).to_string(index=False))

print("\n=== BONFERRONI HITS ===")
bonf = m[m['sig'] == 'BONF']
print(bonf[OUT_COLS_FINAL].to_string(index=False))

print("\n=== NON-MHC NOMINAL CANDIDATES ===")
non_mhc_nom = m[(m['sig'].isin(['BONF', 'nom'])) & ~m['mhc_flag']]
print(non_mhc_nom[OUT_COLS_FINAL].to_string(index=False))

print("\n=== CD40 / IL12B / SH2B3 ===")
cands = m[m['Gene'].isin(['CD40', 'IL12B', 'SH2B3'])]
print(cands[OUT_COLS_FINAL].to_string(index=False))

# Cleanup temp file
try:
    os.remove(REGION_FILE)
except FileNotFoundError:
    pass

print("\nDone.")
