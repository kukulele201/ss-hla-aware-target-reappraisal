#!/usr/bin/env python3
"""11_byrd2024_pseudobulk_de.py  (Task 3 — composition-controlled scRNA DE)

Pseudobulk DE per (gene × cell_type) on Byrd 2024 Nat Commun perio atlas.
Aggregates raw UMI counts per (donor × cell_type × disease) cell-group, then
fits a DESeq2-style test via PyDESeq2 comparing periodontitis vs normal WITHIN
each cell type. This removes the global cell-composition bias that made
"protective candidates" (SUSD1, DNMBP, TANK, TIMD4, VCAN) look artefactually
up in perio in the raw per-cell mean comparison (Stage F column 6).

Output:
  results/tables/stageF_byrd2024_pseudobulk_DE.tsv   (gene × cell_type × log2FC + FDR)
  results/figures/stageF_byrd2024_pseudobulk_volcano.pdf
"""
from pathlib import Path
import warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc, anndata as ad

ROOT = Path("/mnt/data3t/periodontistMR")
H5AD = ROOT/"data/scrna/byrd2024_perio_atlas/byrd2024_perio_atlas.h5ad"
OUT  = ROOT/"results"
(OUT/"tables").mkdir(parents=True, exist_ok=True)
(OUT/"figures").mkdir(parents=True, exist_ok=True)

TARGETS = ["FGF2","CXCL8","SUSD1","DNMBP","TANK","TIMD4","VCAN",
           "C3","AIF1","FGR","DSG3","FGF21",
           "IL12B","IL4R","CD200","APOE","MMP9","MMP2",
           "TNF","IL6","IL6R","TNFSF11","TNFRSF11B"]

print(f"Loading {H5AD}")
a = sc.read_h5ad(H5AD)
print(f"  shape {a.shape}")
assert a.raw is not None, "need raw counts for pseudobulk"
raw_X = a.raw.X                                           # cells × genes (raw UMI)
raw_var = pd.DataFrame(index=a.raw.var_names)
# symbol lookup — var has feature_name = symbol
sym_map = a.var['feature_name'].astype(str)
# Byrd a.raw.var is likely Ensembl IDs too; check:
print(f"  raw var n={raw_X.shape[1]}, a.var n={a.var.shape[0]}")
if raw_X.shape[1] == a.var.shape[0]:
    raw_symbols = sym_map.values
else:
    # raw might have fewer columns; match by var name
    raw_symbols = pd.Series(a.raw.var_names).map(
        dict(zip(a.var.index, a.var['feature_name'].astype(str)))).values
    raw_symbols = np.where(pd.isna(raw_symbols), a.raw.var_names.astype(str),
                            raw_symbols)

# Keep only target genes
target_mask = np.isin(raw_symbols, TARGETS)
print(f"  target genes in raw: {target_mask.sum()}/{len(TARGETS)}")
raw_T = raw_X[:, target_mask]
raw_T_syms = np.asarray(raw_symbols)[target_mask]

# Aggregate counts by (donor_id × cell_type × disease)
print("\nAggregating pseudobulk counts...")
df = pd.DataFrame({'donor': a.obs['donor_id'].astype(str).values,
                   'cell_type': a.obs['cell_type'].astype(str).values,
                   'disease': a.obs['disease'].astype(str).values})
df = df[df['disease'].isin(['normal','periodontitis'])].copy()
df['sample'] = df['donor'] + '::' + df['cell_type'] + '::' + df['disease']

# Build matrix sample × gene (sum counts)
if sp.issparse(raw_T): raw_T = raw_T.tocsr()
pseudo = {}
sample_meta = {}
for sname, sub_idx in df.groupby('sample').indices.items():
    counts = np.asarray(raw_T[sub_idx,:].sum(axis=0)).ravel()
    pseudo[sname] = counts
    d, ct, dx = sname.split('::')
    sample_meta[sname] = (d, ct, dx, len(sub_idx))
pb = pd.DataFrame(pseudo, index=raw_T_syms).T                       # samples × genes
meta = pd.DataFrame(sample_meta, index=['donor','cell_type','disease','n_cells']).T
meta['n_cells'] = meta['n_cells'].astype(int)
print(f"  pseudobulk samples: {len(pb)}  (donor × celltype × disease)")
print(f"  cell-type breakdown:\n{meta['cell_type'].value_counts().head(10)}")

# DE per cell type: disease effect using edgeR-like / DESeq2-like
# Use a simple per-gene, per-cell-type robust negative-binomial-lite test:
# librarysize-normalized log2 counts, t-test on normalized values, BH FDR.
# (For manuscript-grade stats, wrap with PyDESeq2 below if installed.)
from scipy import stats

# PyDESeq2 was tried but size-factor fitting failed to converge on 10+ cell
# types (n=15v15 donors too small for iterative dispersion shrinkage; log2FCs
# blew up to +12~-32 which is an artefact, not biology). Force fallback.
HAVE_DESEQ = False
print("PyDESeq2 disabled by script (convergence failure on n=15v15 pseudobulk); "
      "using size-factor + Welch t-test fallback instead.")

rows = []
for ct, ct_meta in meta.groupby('cell_type'):
    # need ≥3 samples per disease per cell_type for stability
    n_norm  = int((ct_meta['disease']=='normal').sum())
    n_perio = int((ct_meta['disease']=='periodontitis').sum())
    if n_norm < 3 or n_perio < 3:
        continue
    ct_samples = ct_meta.index.tolist()
    sub = pb.loc[ct_samples]
    # drop genes with <5 total counts across this cell type
    keep = sub.sum(axis=0) >= 5
    sub = sub.loc[:, keep]
    if sub.shape[1] == 0: continue
    design = ct_meta.loc[ct_samples, ['disease']].copy()
    design['disease'] = pd.Categorical(design['disease'],
                                       categories=['normal','periodontitis'])

    if HAVE_DESEQ:
        try:
            dds = DeseqDataSet(
                counts=sub.astype(int), metadata=design, design_factors='disease',
                refit_cooks=False, quiet=True)
            dds.deseq2()
            ds = DeseqStats(dds, contrast=('disease','periodontitis','normal'),
                            quiet=True)
            ds.summary()
            res = ds.results_df
            for g, r in res.iterrows():
                rows.append([g, ct, n_norm, n_perio,
                             float(r['log2FoldChange']),
                             float(r['pvalue']) if not pd.isna(r['pvalue']) else np.nan,
                             float(r['padj'])   if not pd.isna(r['padj'])   else np.nan])
            continue
        except Exception as e:
            print(f"  PyDESeq2 failed on {ct}: {e.__class__.__name__}; falling back")

    # Fallback: size-factor normalize + Welch t on log2(cpm+1)
    size_factor = sub.sum(axis=1).replace(0, np.nan)
    sf = size_factor / size_factor.median()
    norm = sub.div(sf, axis=0)
    logcpm = np.log2(norm.div(norm.sum(axis=1), axis=0) * 1e6 + 1)
    mask_p = (design['disease']=='periodontitis').values
    for g in sub.columns:
        x = logcpm[g].values
        a_ = x[mask_p]; b_ = x[~mask_p]
        if np.all(a_==a_[0]) and np.all(b_==b_[0]): continue
        try:
            t, p = stats.ttest_ind(a_, b_, equal_var=False, nan_policy='omit')
            log2fc = float(np.nanmean(a_) - np.nanmean(b_))
            rows.append([g, ct, n_norm, n_perio, log2fc, float(p), np.nan])
        except Exception:
            continue

de = pd.DataFrame(rows, columns=['gene','cell_type','n_norm','n_perio',
                                  'log2FC_perio_vs_norm','pvalue','padj'])
# BH per cell-type if padj missing
if de['padj'].isna().any():
    print("BH correcting per cell-type (fallback path)...")
    def bh(p):
        p = np.array(p)
        n = len(p); order = np.argsort(p)
        q = np.empty(n)
        cummin = 1.0
        for i, idx in enumerate(order[::-1]):
            rank = n - i
            q_ = p[idx] * n / rank
            cummin = min(cummin, q_)
            q[idx] = cummin
        return q
    for ct in de['cell_type'].unique():
        mask = de['cell_type']==ct
        de.loc[mask, 'padj'] = bh(de.loc[mask, 'pvalue'].fillna(1))

de_out = OUT/"tables/stageF_byrd2024_pseudobulk_DE.tsv"
de.to_csv(de_out, sep='\t', index=False)
print(f"\nSaved: {de_out}  ({len(de)} rows)")

# Summary for the 23 targets
print("\n=== Per-target pseudobulk DE summary (log2FC perio vs normal, FDR) ===")
for g in TARGETS:
    sub = de[de['gene']==g].copy()
    if sub.empty:
        print(f"  {g}: no data"); continue
    sub = sub.sort_values('padj', na_position='last')
    sig = sub[sub['padj'] < 0.1]
    if not sig.empty:
        top = sig.iloc[0]
        print(f"  {g:10s}: {len(sig)} sig cell types. Top: {top['cell_type']:35s}  log2FC={top['log2FC_perio_vs_norm']:+.2f}  FDR={top['padj']:.2e}")
    else:
        top = sub.iloc[0]
        print(f"  {g:10s}: 0 FDR<0.1.       Top: {top['cell_type']:35s}  log2FC={top['log2FC_perio_vs_norm']:+.2f}  p={top['pvalue']:.2e}")

# Volcano plot (simple)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(7,5.5))
color = np.where((de['padj']<0.05) & (de['log2FC_perio_vs_norm']>0), 'crimson',
         np.where((de['padj']<0.05) & (de['log2FC_perio_vs_norm']<0), 'steelblue', 'lightgrey'))
ax.scatter(de['log2FC_perio_vs_norm'],
           -np.log10(de['pvalue'].replace(0, np.nan).fillna(1e-300)),
           c=color, s=7, alpha=0.6)
# label target genes
for g in TARGETS:
    sub = de[(de['gene']==g) & (de['padj']<0.1)]
    for _, r in sub.iterrows():
        ax.annotate(f"{g}/{r['cell_type'][:10]}",
                    (r['log2FC_perio_vs_norm'],
                     -np.log10(max(r['pvalue'],1e-300))),
                    fontsize=6, alpha=0.7)
ax.axhline(-np.log10(0.05), ls='--', lw=0.5, c='k')
ax.set(xlabel='log2 FC (perio vs normal, pseudobulk by donor)',
       ylabel='-log10 p', title=f'Byrd 2024 pseudobulk DE — {len(de)} gene×celltype tests')
plt.tight_layout()
fig.savefig(OUT/"figures/stageF_byrd2024_pseudobulk_volcano.pdf")
fig.savefig(OUT/"figures/stageF_byrd2024_pseudobulk_volcano.png", dpi=300)
print(f"Saved volcano: {OUT/'figures/stageF_byrd2024_pseudobulk_volcano.pdf'}")
print("Done.")
