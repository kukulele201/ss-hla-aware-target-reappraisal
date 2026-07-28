#!/usr/bin/env python3
"""12_byrd2024_ager_akt3_scrna.py  (Stage F extension for AGER + AKT3)
Extends the Stage F per-cell-type expression analysis from 09_byrd2024_perio_scrna.py
to include AGER, AKT3, and AGER's canonical ligands (HMGB1, S100 family).

Outputs:
  results/tables/stageF_byrd2024_ager_akt3_celltype_expression.tsv
  results/figures/stageF_byrd2024_ager_akt3_dotplot.pdf
"""
import sys, warnings; warnings.filterwarnings('ignore')
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc

ROOT = Path("/mnt/data3t/periodontistMR")
H5AD = ROOT/"data/scrna/byrd2024_perio_atlas/byrd2024_perio_atlas.h5ad"
OUT  = ROOT/"results"
(OUT/"tables").mkdir(parents=True, exist_ok=True)
(OUT/"figures").mkdir(parents=True, exist_ok=True)

# Tier-1/2 new candidates + their canonical ligands/receptors for RAGE axis
# AKT3 is an intracellular kinase — no L-R partners. But we include upstream
# receptors and downstream effectors for context:
TARGETS = [
    # New candidates
    "AGER","AKT3",
    # Canonical RAGE ligands (DAMPs) — will need for Stage F CellChat extension
    "HMGB1","S100A8","S100A9","S100A12","S100B","S100A7","S100P","S100A4","S100A6",
    # AGER's other receptor partner (TLRs) for cross-talk
    "TLR4","TLR2",
    # AKT pathway upstream receptors (IGF / insulin / PI3K axis)
    "IGF1R","INSR","IGF1","IGF2","IRS1","IRS2",
    # AKT downstream (effectors)
    "AKT1","AKT2","PIK3CA","PIK3CB","MTOR","FOXO1","FOXO3","BAD","NFKB1",
    # Original targets for consistency (smaller subset)
    "FGF2","CXCL8"
]

print(f"Loading {H5AD}")
a = sc.read_h5ad(H5AD)
print(f"  shape {a.shape}")

# Gene symbols
sym_col = 'feature_name' if 'feature_name' in a.var.columns else None
sym = a.var[sym_col].astype(str) if sym_col else pd.Series(a.var.index.astype(str), index=a.var.index)
present = [g for g in TARGETS if g in set(sym)]
missing = [g for g in TARGETS if g not in set(sym)]
print(f"  targets present: {len(present)}/{len(TARGETS)}: {present}")
if missing: print(f"  missing: {missing}")

# Subset
mask = sym.isin(present).values
a_sub = a[:, mask].copy()
if sym_col:
    a_sub.var_names = sym[mask].values
# dedup by symbol
if a_sub.var_names.duplicated().any():
    means = np.asarray(a_sub.X.mean(axis=0)).ravel()
    keep = [np.where(a_sub.var_names == g)[0][np.argmax(means[np.where(a_sub.var_names == g)[0]])]
            for g in a_sub.var_names.unique()]
    a_sub = a_sub[:, sorted(keep)].copy()

# ----- Per cell-type × disease expression -----
ct = a.obs['cell_type'].astype(str).values
dx = a.obs['disease'].astype(str).values
import scipy.sparse as sp
X = a_sub.X.toarray() if sp.issparse(a_sub.X) else a_sub.X
df = pd.DataFrame(X, columns=a_sub.var.index.tolist())
df['cell_type'] = ct; df['disease'] = dx
df = df[df['cell_type'].notna() & (df['cell_type']!='nan') &
        df['disease'].notna() & (df['disease']!='nan')]

rows = []
for ct_ in df['cell_type'].unique():
    for dx_ in df['disease'].unique():
        sub = df[(df['cell_type']==ct_)&(df['disease']==dx_)]
        if len(sub) < 5: continue
        for g in a_sub.var.index:
            v = sub[g].values
            rows.append([g, ct_, dx_, len(sub), float((v>0).mean()), float(v.mean())])
expr = pd.DataFrame(rows, columns=['gene','cell_type','disease','n_cells','pct_expr','mean_expr'])
expr.to_csv(OUT/'tables/stageF_byrd2024_ager_akt3_celltype_expression.tsv',
            sep='\t', index=False)
print(f"Wrote {len(expr)} rows.")

# ----- AGER: top cells + perio-vs-normal delta -----
print("\n=== AGER cell-type localization ===")
for g in ['AGER','AKT3','HMGB1','S100A8','S100A9','S100A12','S100B','TLR4','IGF1R']:
    if g not in expr['gene'].values: continue
    sub = expr[expr['gene']==g]
    w = sub.pivot_table(index='cell_type', columns='disease',
                        values='mean_expr', fill_value=0)
    pct_w = sub.pivot_table(index='cell_type', columns='disease',
                            values='pct_expr', fill_value=0)
    if 'periodontitis' in w.columns and 'normal' in w.columns:
        w['delta']   = w['periodontitis'] - w['normal']
        w['pct_pn']  = pct_w['periodontitis'] if 'periodontitis' in pct_w.columns else 0
        top = w.sort_values('periodontitis', ascending=False).head(5)
        print(f"\n  --- {g} (top by perio mean_expr) ---")
        print(top[['normal','periodontitis','delta']].round(3))

# ----- Dotplot -----
print("\nGenerating dotplot...")
import matplotlib; matplotlib.use('Agg')
sc.settings.set_figure_params(dpi=300, fontsize=8, format='pdf')
priority = [g for g in ['AGER','AKT3','HMGB1','S100A8','S100A9','S100A12','S100B',
                         'TLR4','IGF1R','IRS1','FOXO1','PIK3CA','FGF2','CXCL8']
            if g in a_sub.var.index]
fig = sc.pl.dotplot(
    adata=a, var_names=priority, groupby='cell_type',
    gene_symbols=sym_col if sym_col else None,
    return_fig=True,
    figsize=(max(5, 0.4*len(priority)+2), max(4, 0.3*a.obs['cell_type'].nunique())),
    title='AGER + AKT3 + canonical RAGE/PI3K axis — Byrd 2024')
fig.savefig(OUT/"figures/stageF_byrd2024_ager_akt3_dotplot.pdf", bbox_inches='tight')
fig.savefig(OUT/"figures/stageF_byrd2024_ager_akt3_dotplot.png", bbox_inches='tight', dpi=300)
print(f"Saved: {OUT/'figures/stageF_byrd2024_ager_akt3_dotplot.pdf'}")
print("Done.")
