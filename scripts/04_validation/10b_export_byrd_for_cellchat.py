#!/usr/bin/env python3
"""10b_export_byrd_for_cellchat.py
Subset Byrd 2024 h5ad to CellChatDB genes and dump a sparse MM + metadata for R.

Inputs:
  data/scrna/byrd2024_perio_atlas/byrd2024_perio_atlas.h5ad
  data/processed/scrna/cellchatdb_genes.txt    (from 10a)

Outputs (under data/processed/scrna/byrd_cellchat_input/):
  X_log.mtx          — log-normalized sparse matrix (genes x cells), Matrix Market
  features.tsv       — gene symbol per row of X
  barcodes.tsv       — cell id per column of X
  obs_meta.tsv       — cell_id, cell_type, disease, donor_id, Sample_ID

X layer: the CELLxGENE standard log-normalized `.X`. CellChat wants log-normalized.
"""
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scipy.io import mmwrite

ROOT = Path("/mnt/data3t/periodontistMR")
H5AD = ROOT / "data/scrna/byrd2024_perio_atlas/byrd2024_perio_atlas.h5ad"
GENE_LIST = ROOT / "data/processed/scrna/cellchatdb_genes.txt"
OUT_DIR = ROOT / "data/processed/scrna/byrd_cellchat_input"
OUT_DIR.mkdir(parents=True, exist_ok=True)

target_genes = set(l.strip() for l in open(GENE_LIST) if l.strip())
print(f"CellChatDB genes requested: {len(target_genes)}")

print(f"Loading h5ad: {H5AD}")
a = sc.read_h5ad(H5AD)
print(f"  raw shape: {a.shape}  disease: {dict(a.obs['disease'].value_counts())}")

# Resolve gene symbols (CELLxGENE uses Ensembl IDs in var.index, symbols in var['feature_name'])
if 'feature_name' in a.var.columns:
    sym = a.var['feature_name'].astype(str)
else:
    sym = pd.Series(a.var.index.astype(str), index=a.var.index)

gene_mask = sym.isin(target_genes).values
n_present = int(gene_mask.sum())
print(f"  genes present in Byrd atlas: {n_present}/{len(target_genes)}")
print(f"  FGF2 present: {'FGF2' in set(sym)}   CXCL8 present: {'CXCL8' in set(sym)}")

a_sub = a[:, gene_mask].copy()
a_sub.var_names = sym[gene_mask].values       # swap Ensembl id → HGNC symbol

# Some genes have duplicate symbols (feature_is_filtered etc.). Keep highest-mean rows per symbol.
if a_sub.var_names.duplicated().any():
    dup = a_sub.var_names[a_sub.var_names.duplicated(keep=False)].unique()
    print(f"  dedup {len(dup)} duplicated symbols by mean-expression")
    means = np.asarray(a_sub.X.mean(axis=0)).ravel()
    keep_idx = []
    for g in a_sub.var_names.unique():
        idx = np.where(a_sub.var_names == g)[0]
        keep_idx.append(idx[np.argmax(means[idx])])
    a_sub = a_sub[:, sorted(keep_idx)].copy()
print(f"  final sub shape: {a_sub.shape}")

# Drop cells with missing cell_type / disease
keep = a_sub.obs['cell_type'].notna() & a_sub.obs['disease'].notna()
if not keep.all():
    print(f"  dropping {int((~keep).sum())} cells with NA cell_type/disease")
    a_sub = a_sub[keep, :].copy()

# Enforce sparse CSC for efficient column writes and mmwrite
X = a_sub.X
if not sp.isspmatrix_csc(X):
    X = sp.csc_matrix(X)
# CellChat expects genes × cells; transpose.
X_gc = X.T.tocoo()
print(f"  sparse fill: {X_gc.nnz / (X_gc.shape[0]*X_gc.shape[1]) * 100:.2f}%  nnz={X_gc.nnz}")

# ---- write ----
print(f"Writing MM to {OUT_DIR}/X_log.mtx ...")
mmwrite(str(OUT_DIR/'X_log.mtx'), X_gc, field='real', precision=4)

with open(OUT_DIR/'features.tsv','w') as fh:
    for g in a_sub.var_names: fh.write(g+'\n')
with open(OUT_DIR/'barcodes.tsv','w') as fh:
    for b in a_sub.obs_names: fh.write(b+'\n')

meta_cols = [c for c in ['cell_type','disease','donor_id','Sample ID','Study'] if c in a_sub.obs.columns]
meta = a_sub.obs[meta_cols].copy()
meta.columns = [c.replace(' ','_') for c in meta.columns]
meta.insert(0,'cell_id', a_sub.obs_names)
meta.to_csv(OUT_DIR/'obs_meta.tsv', sep='\t', index=False)

print(f"Wrote: {OUT_DIR}")
print(f"  X_log.mtx    {(OUT_DIR/'X_log.mtx').stat().st_size/1e6:.1f} MB")
print(f"  features.tsv {len(a_sub.var_names)} rows")
print(f"  barcodes.tsv {a_sub.n_obs} rows")
print(f"  obs_meta.tsv {len(meta)} rows   cols: {list(meta.columns)}")
print("Disease counts:", dict(meta['disease'].value_counts()))
print("Top 10 cell_types:", dict(meta['cell_type'].value_counts().head(10)))
