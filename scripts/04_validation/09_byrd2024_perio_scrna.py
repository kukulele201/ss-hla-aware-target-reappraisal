#!/usr/bin/env python3
"""
09_byrd2024_perio_scrna.py    (Stage F entry, perio NEW)

Single-cell localization + perio-vs-healthy expression of Stage A/B candidates
in the Byrd 2024 Nat Commun integrated periodontitis atlas (CELLxGENE
collection 71f4bccf-..., dataset 9fcb0b73-..., n=105,918 cells, gingiva,
healthy + gingivitis + periodontitis).

Question 1: Which cell types express our Tier-1 (FGF2) and Stage A targets?
Question 2: Is expression UP in periodontitis vs healthy at the relevant cell type?
            (direction concordance with Stage A pQTL MR direction)

Output:
  results/tables/stageF_byrd2024_celltype_expression.tsv  — per gene × celltype × disease % expressed + mean
  results/figures/stageF_byrd2024_dotplot.{pdf,png}       — Tier-1 + nearest-Tier-2 dotplot
"""
import sys
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path("/mnt/data3t/periodontistMR")
H5AD = ROOT / "data/scrna/byrd2024_perio_atlas/byrd2024_perio_atlas.h5ad"
OUT_DIR = ROOT / "results"
(OUT_DIR / "tables").mkdir(parents=True, exist_ok=True)
(OUT_DIR / "figures").mkdir(parents=True, exist_ok=True)

assert H5AD.exists(), f"missing {H5AD}"

print(f"=== Loading {H5AD} ({H5AD.stat().st_size/1024/1024:.0f} MB) ===")
adata = sc.read_h5ad(H5AD)
print(f"  shape: {adata.shape}  (cells × genes)")
print(f"  obs columns: {list(adata.obs.columns)[:30]}")
print(f"  var columns: {list(adata.var.columns)[:10]}")
print(f"  raw shape: {adata.raw.shape if adata.raw else 'no raw'}")
print(f"  layers: {list(adata.layers.keys()) if adata.layers else 'none'}")

# Identify cell type column
ct_col = None
for c in ['cell_type','cell_type_ontology_term_id','celltype','cluster','leiden','seurat_clusters']:
    if c in adata.obs.columns:
        ct_col = c; break
print(f"  cell-type column: {ct_col}")

# Identify disease column
dx_col = None
for c in ['disease','disease_state','diagnosis','condition']:
    if c in adata.obs.columns:
        dx_col = c; break
print(f"  disease column: {dx_col}")

print(f"\n=== Cell type breakdown ===")
if ct_col:
    print(adata.obs[ct_col].value_counts().head(20))
print(f"\n=== Disease breakdown ===")
if dx_col:
    print(adata.obs[dx_col].value_counts())
print(f"\n=== Cross-tab (cell type × disease) ===")
if ct_col and dx_col:
    print(pd.crosstab(adata.obs[ct_col], adata.obs[dx_col]).head(20))

# ---------------- Look up Stage A/B candidates ----------------
TARGETS = ["FGF2",                 # Tier-1
           "SUSD1","DNMBP","TANK","FGR","TIMD4",   # Tier-2 tested
           "C3","CXCL8","AIF1",                    # Stage A primary p<0.01 + Stage B-supportive
           "IL12B","IL4R","CD200","APOE","VCAN",
           "MMP9","MMP2","TNF","IL6","IL6R",       # classical perio biology priors
           "TNFSF11","TNFRSF11B"]                  # RANKL / OPG bone axis

# Find gene names — could be Ensembl IDs or symbols depending on dataset
gene_col_candidates = ['feature_name','gene_symbols','gene_name','symbol']
gname_col = None
for c in gene_col_candidates:
    if c in adata.var.columns:
        gname_col = c; break
if gname_col is None:
    # try index as gene symbol
    gname_col = '__index'

print(f"\n  gene name column: {gname_col}")
if gname_col == '__index':
    var_genes = adata.var.index.astype(str)
else:
    var_genes = adata.var[gname_col].astype(str)

available = [g for g in TARGETS if g in set(var_genes)]
missing  = [g for g in TARGETS if g not in set(var_genes)]
print(f"\n  Targets found in var: {len(available)}/{len(TARGETS)}: {available}")
print(f"  Missing: {missing}")

if not available:
    print("ERROR: no targets found — check gene name annotation in this h5ad")
    sys.exit(1)

# Subset for speed
if gname_col == '__index':
    target_idx = adata.var.index.isin(available)
else:
    target_idx = adata.var[gname_col].isin(available)
ad_sub = adata[:, target_idx].copy()
if gname_col != '__index':
    ad_sub.var.set_index(gname_col, inplace=True)

# Make sure we have raw counts or normalized; .X assumed log-normalized for CELLxGENE
print(f"\n  X dtype: {ad_sub.X.dtype}, min={ad_sub.X.min():.2f}, max={ad_sub.X.max():.2f}")

# ---------------- Per cell-type × disease expression ----------------
if ct_col and dx_col:
    print("\n=== Computing per cell-type × disease expression ===")
    rows = []
    X = ad_sub.X.toarray() if hasattr(ad_sub.X, 'toarray') else ad_sub.X
    df = pd.DataFrame(X, columns=ad_sub.var.index, index=ad_sub.obs.index)
    df['cell_type'] = adata.obs[ct_col].values
    df['disease']   = adata.obs[dx_col].values
    for ct in df['cell_type'].dropna().unique():
        for dx in df['disease'].dropna().unique():
            sub = df[(df['cell_type']==ct) & (df['disease']==dx)]
            if len(sub) < 5: continue
            for g in ad_sub.var.index:
                v = sub[g].values
                pct = float((v > 0).mean())
                m  = float(v.mean())
                rows.append([g, str(ct), str(dx), len(sub), pct, m])
    expr = pd.DataFrame(rows, columns=['gene','cell_type','disease','n_cells','pct_expr','mean_expr'])
    out_tsv = OUT_DIR / "tables/stageF_byrd2024_celltype_expression.tsv"
    expr.to_csv(out_tsv, sep='\t', index=False)
    print(f"  saved: {out_tsv}  ({len(expr)} rows)")

    # Headlines for FGF2
    print("\n=== FGF2 by cell type × disease ===")
    fgf2 = expr[expr['gene']=='FGF2'].sort_values(['cell_type','disease'])
    print(fgf2.to_string(index=False))

    # Top FGF2-expressing cell types overall
    print("\n=== Top 5 cell types by FGF2 percent expressed ===")
    top = (expr[expr['gene']=='FGF2']
           .groupby('cell_type')['pct_expr'].max()
           .sort_values(ascending=False).head(5))
    print(top)

    # Direction in perio vs healthy for each detected gene
    print("\n=== Perio vs healthy mean-expression delta (for FGF2 and C3) ===")
    for g in ['FGF2','C3','AIF1']:
        if g not in expr['gene'].values: continue
        sub = expr[expr['gene']==g]
        wide = sub.pivot_table(index='cell_type', columns='disease', values='mean_expr', fill_value=0)
        if 'periodontitis' in wide.columns and 'normal' in wide.columns:
            wide['delta_perio_minus_normal'] = wide['periodontitis'] - wide['normal']
            print(f"\n  --- {g} ---")
            print(wide.sort_values('delta_perio_minus_normal', ascending=False).head(8).round(3))

# ---------------- Save dotplot ----------------
print("\n=== Generating dotplot ===")
sc.settings.set_figure_params(dpi=300, fontsize=8, format='pdf')
import matplotlib
matplotlib.use('Agg')
priority_genes = [g for g in ['FGF2','C3','AIF1','TIMD4','TNF','IL6','MMP9','TNFSF11','TNFRSF11B','APOE'] if g in ad_sub.var.index]

if ct_col:
    fig = sc.pl.dotplot(
        adata=adata if gname_col!='__index' else adata,
        var_names=priority_genes,
        groupby=ct_col,
        gene_symbols=None if gname_col=='__index' else gname_col,
        return_fig=True,
        figsize=(max(5, 0.4*len(priority_genes)+2),
                 max(4, 0.3*adata.obs[ct_col].nunique())),
        title='Stage A/B candidates × cell type (Byrd 2024)',
    )
    fig_path = OUT_DIR / "figures/stageF_byrd2024_dotplot.pdf"
    fig.savefig(fig_path, bbox_inches='tight')
    fig.savefig(str(fig_path).replace('.pdf','.png'), bbox_inches='tight', dpi=300)
    print(f"  saved: {fig_path}")

    # And split by disease
    if dx_col:
        for dx in adata.obs[dx_col].dropna().unique():
            mask = (adata.obs[dx_col]==dx).values
            ad_dx = adata[mask].copy()
            try:
                fig = sc.pl.dotplot(
                    adata=ad_dx, var_names=priority_genes, groupby=ct_col,
                    gene_symbols=None if gname_col=='__index' else gname_col,
                    return_fig=True,
                    figsize=(max(5, 0.4*len(priority_genes)+2),
                             max(4, 0.3*ad_dx.obs[ct_col].nunique())),
                    title=f'{dx} only — Byrd 2024',
                )
                p = OUT_DIR / f"figures/stageF_byrd2024_dotplot_{str(dx).replace(' ','_')}.pdf"
                fig.savefig(p, bbox_inches='tight')
                print(f"  saved: {p}")
            except Exception as e:
                print(f"  dotplot for {dx} failed: {e}")

print("\nDone.")
