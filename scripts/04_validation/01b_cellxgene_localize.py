#!/usr/bin/env python3
"""CellxGENE HPV-neg HNSCC atlas + oropharynx/gingivo-buccal panels.
Per-cell-type mean expression + % expressing for Tier-1/2 MR targets.

Inputs: 5 .h5ad files at /data/sequencing/hnscforgemini/hnsc/scRNA/*.h5ad
Outputs:
  results/tables/scrna_tier1_expression_cellxgene.tsv  (per file × cell-type × gene)
  results/tables/scrna_tier1_expression_cellxgene_hpv.tsv  (oropharynx file only)
"""
from __future__ import annotations
import os, gc, sys
import numpy as np
import pandas as pd
import scanpy as sc

os.chdir(os.environ.get("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))

TIER1   = ["AGER", "HLA-E", "FKBPL", "CHMP1A", "MESD", "RBP7"]
TIER2   = ["HLA-DRB5", "ALDH2"]
CONTROL = ["HLA-DRA", "TXNRD1", "EGFR"]
TARGETS = TIER1 + TIER2 + CONTROL

H5AD_DIR = "/data/sequencing/hnscforgemini/hnsc/scRNA"
H5ADS = sorted([os.path.join(H5AD_DIR, f)
                for f in os.listdir(H5AD_DIR) if f.endswith(".h5ad")])

def find_col(adata, candidates, kind="cell_type", min_unique=2):
    """First obs column whose name contains any candidate AND has >= min_unique values."""
    # First pass: exact match
    for pat in candidates:
        if pat in adata.obs.columns and adata.obs[pat].nunique() >= min_unique:
            return pat
    # Second pass: substring match, but still require >= min_unique and avoid obvious non-cell-type columns
    BLOCKLIST = {"gene_annotation_version", "assay", "assay_ontology_term_id",
                 "organism_ontology_term_id", "tissue_ontology_term_id",
                 "sex_ontology_term_id", "development_stage_ontology_term_id"}
    for c in adata.obs.columns:
        if c in BLOCKLIST:
            continue
        lc = c.lower()
        for pat in candidates:
            if pat.lower() in lc and adata.obs[c].nunique() >= min_unique:
                return c
    return None

def summarize(adata, grouping_col, targets, dataset_tag, extra_group_col=None):
    """Per (grouping[, extra_group]) × gene summary of mean expression and %-expressed."""
    # Restrict to targets present in var_names. CellxGENE uses symbol in adata.var_names or adata.var['feature_name'].
    var_idx = None
    if all(g in adata.var_names for g in targets if g in adata.var_names):
        pass
    # Resolve gene symbol -> var index
    sym_col = None
    for c in adata.var.columns:
        if c.lower() in ("feature_name", "gene_symbol", "gene_symbols", "symbol", "hgnc_symbol"):
            sym_col = c; break
    if sym_col is not None:
        sym_vec = adata.var[sym_col].astype(str)
    else:
        sym_vec = pd.Series(adata.var_names, index=adata.var_names)
    # Build gene -> var-index map
    gene_to_idx = {}
    for g in targets:
        hits = np.where(sym_vec.values == g)[0]
        if len(hits):
            gene_to_idx[g] = int(hits[0])
    if not gene_to_idx:
        print(f"  [WARN] no TARGETS in var for {dataset_tag}; var has {adata.n_vars} genes. Sample: {list(adata.var_names[:5])}")
        return None
    g_idx = np.array(list(gene_to_idx.values()))
    g_names = list(gene_to_idx.keys())
    print(f"  genes matched in var: {len(g_names)}/{len(targets)} -> {g_names}")

    X = adata.X
    # Use .X directly; if it's .raw counts, we still compute mean & pct>0 which is robust to normalization
    # Subset columns (genes) once to avoid repeated slicing
    Xg = X[:, g_idx]                  # sparse n_cells × n_genes
    # Normalize to CSC for column ops? Actually row-subsetting via bool is faster in CSR.
    if not hasattr(Xg, "tocsr"):
        Xg = np.asarray(Xg)

    grp = adata.obs[grouping_col].astype(str).values
    if extra_group_col:
        grp2 = adata.obs[extra_group_col].astype(str).values
        combo = pd.Series([f"{a}|{b}" for a, b in zip(grp, grp2)])
    else:
        combo = pd.Series(grp)
    rows = []
    for ct in combo.unique():
        if ct == "nan|nan" or ct == "nan":
            continue
        mask = (combo.values == ct)
        n = int(mask.sum())
        if n == 0:
            continue
        sub = Xg[mask, :]
        # sub is still sparse potentially
        if hasattr(sub, "toarray"):
            # Do column ops without full dense expansion: sub.mean(axis=0) works on sparse
            mean_expr = np.array(sub.mean(axis=0)).flatten()
            # pct_expr: count nonzeros per column / n
            nnz = (sub != 0).sum(axis=0)
            pct = np.array(nnz).flatten() / n
        else:
            mean_expr = sub.mean(axis=0)
            pct = (sub > 0).mean(axis=0)
        for gi, g in enumerate(g_names):
            rows.append({
                "gene": g,
                "cell_type": ct.split("|")[0] if extra_group_col else ct,
                "hpv_status": ct.split("|")[1] if extra_group_col else "",
                "n_cells": n,
                "mean_expr": float(mean_expr[gi]),
                "pct_expr": float(pct[gi]),
                "dataset": dataset_tag,
            })
    return pd.DataFrame(rows)

CT_CANDIDATES = ["cell_type", "author_cell_type", "cellsubtype", "cell_subtype",
                 "celltype", "cell_type_ontology_term_id", "cluster", "louvain", "leiden"]
HPV_CANDIDATES = ["hpv", "disease"]

all_rows = []
hpv_rows = []
for f in H5ADS:
    tag = os.path.basename(f).replace(".h5ad", "")[:40]
    print(f"\n=== {tag} ===")
    try:
        adata = sc.read_h5ad(f, backed=None)
    except Exception as e:
        print(f"  [ERR] read failed: {e}")
        continue
    print(f"  shape: {adata.n_obs} obs × {adata.n_vars} var")
    print(f"  obs columns: {list(adata.obs.columns)[:15]}...")

    ct_col = find_col(adata, CT_CANDIDATES)
    if ct_col is None:
        print(f"  [WARN] no cell_type column found; skipping")
        del adata; gc.collect(); continue
    print(f"  using cell-type column: {ct_col}  ({adata.obs[ct_col].nunique()} values)")

    summary = summarize(adata, ct_col, TARGETS, tag)
    if summary is not None and len(summary):
        all_rows.append(summary)

    # HPV-stratified if annotated
    hpv_col = find_col(adata, HPV_CANDIDATES)
    if hpv_col is not None:
        uvals = set(map(str, adata.obs[hpv_col].unique()))
        print(f"  HPV-ish column: {hpv_col} values {list(uvals)[:6]}")
        # Only treat as HPV-stratifying if values look like HPV+/- or positive/negative
        if any(v.lower().startswith(("hpv", "pos", "neg", "human papill")) for v in uvals):
            s_hpv = summarize(adata, ct_col, TARGETS, tag, extra_group_col=hpv_col)
            if s_hpv is not None and len(s_hpv):
                hpv_rows.append(s_hpv)

    del adata; gc.collect()

os.makedirs("results/tables", exist_ok=True)
if all_rows:
    df = pd.concat(all_rows, ignore_index=True)
    df.to_csv("results/tables/scrna_tier1_expression_cellxgene.tsv", sep="\t", index=False)
    print(f"\nWrote scrna_tier1_expression_cellxgene.tsv ({len(df)} rows)")
if hpv_rows:
    dfh = pd.concat(hpv_rows, ignore_index=True)
    dfh.to_csv("results/tables/scrna_tier1_expression_cellxgene_hpv.tsv", sep="\t", index=False)
    print(f"Wrote scrna_tier1_expression_cellxgene_hpv.tsv ({len(dfh)} rows)")

print("\n=== DONE ===")
