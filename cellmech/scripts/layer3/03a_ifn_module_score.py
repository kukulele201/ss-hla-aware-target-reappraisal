#!/usr/bin/env python3
"""
03a_ifn_module_score.py
-----------------------
Compute per-cell type-I IFN module score for each harmonized h5ad object,
aggregate to per-donor mean per celltype, and export TSV for downstream
Wilcoxon testing in 03_pathway_ifn.R.

Score method: mean expression of ISGs minus mean of control genes
(same logic as Seurat AddModuleScore but in scanpy/numpy directly).
"""

import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
import os

BASE   = "/mnt/data3t/ss综合征/cellmech"
OUTDIR = os.path.join(BASE, "results/layer3/tables")
OBJS   = os.path.join(BASE, "results/layer3/objects")

DATASETS = ["zen20588865", "cngb10884425", "cxg_gzmk"]

# Curated Type-I ISG list (identical to R script)
ISG_LIST = [
    "IFIT1","IFIT2","IFIT3","IFIT1B",
    "MX1","MX2",
    "OAS1","OAS2","OAS3","OASL",
    "IFI6","IFI16","IFI27","IFI35","IFI44","IFI44L",
    "STAT1","STAT2","IRF7","IRF9",
    "ISG15","ISG20",
    "RSAD2",
    "BST2",
    "IFITM1","IFITM2","IFITM3",
    "HERC5","HERC6",
    "CXCL10","CXCL9",
    "DDX58",
    "TRIM22","TRIM25",
    "SAMD9","SAMD9L",
    "XAF1",
    "PARP9","PARP14",
    "USP18",
    "ADAR",
    "SP100",
    "EIF2AK2",
    "LGALS3BP"
]
ISG_LIST = list(dict.fromkeys(ISG_LIST))  # deduplicate preserving order
print(f"ISG list: {len(ISG_LIST)} genes")

def module_score(adata, gene_list, ctrl_size=100, seed=42):
    """
    Compute a module score for gene_list following Seurat's AddModuleScore logic:
      score = mean(module_genes) - mean(ctrl_genes)
    Control genes: sample ctrl_size genes per module gene from genes binned
    by average expression, excluding module genes.
    Returns per-cell scores as numpy array.
    """
    rng = np.random.default_rng(seed)

    # Genes present in this dataset
    genes_present = [g for g in gene_list if g in adata.var_names]
    if len(genes_present) < 5:
        print(f"  WARNING: only {len(genes_present)} ISGs present, skipping")
        return None, genes_present

    var_names = adata.var_names.tolist()
    gene_idx = [var_names.index(g) for g in genes_present]

    # Get expression matrix (cells × genes) as dense float32
    X = adata.X
    if sp.issparse(X):
        X = X.toarray()
    X = X.astype(np.float32)

    # Average expression per gene (for binning)
    avg_expr = X.mean(axis=0)  # shape: (n_genes,)

    # Bin all genes by avg_expr into 25 bins (Seurat default)
    n_bins = 25
    bin_edges = np.quantile(avg_expr, np.linspace(0, 1, n_bins + 1))
    bin_edges[-1] += 1e-6  # ensure last bin captures max
    gene_bins = np.digitize(avg_expr, bin_edges) - 1
    gene_bins = np.clip(gene_bins, 0, n_bins - 1)

    # Module gene bins
    module_bins = gene_bins[gene_idx]

    # For each module gene, sample ctrl_size control genes from same bin
    # (excluding module genes themselves)
    module_set = set(gene_idx)
    ctrl_idx_list = []
    for mb in module_bins:
        candidates = [i for i in np.where(gene_bins == mb)[0] if i not in module_set]
        if len(candidates) == 0:
            # Fall back to adjacent bins
            candidates = [i for i in range(len(var_names)) if i not in module_set]
        n_sample = min(ctrl_size, len(candidates))
        sampled = rng.choice(candidates, size=n_sample, replace=False)
        ctrl_idx_list.extend(sampled.tolist())
    ctrl_idx_unique = list(set(ctrl_idx_list))

    # Scores
    module_score_vals = X[:, gene_idx].mean(axis=1)
    ctrl_score_vals   = X[:, ctrl_idx_unique].mean(axis=1)
    score = module_score_vals - ctrl_score_vals
    return score, genes_present


all_donor_means = []

for ds in DATASETS:
    h5ad_path = os.path.join(OBJS, f"{ds}_harmonized.h5ad")
    print(f"\n=== {ds} ===")
    adata = ad.read_h5ad(h5ad_path)
    print(f"  Shape: {adata.shape}")

    # Compute per-cell IFN score
    scores, genes_used = module_score(adata, ISG_LIST, ctrl_size=100, seed=42)
    if scores is None:
        continue
    print(f"  ISGs used: {len(genes_used)}: {genes_used[:10]} ...")

    # Build per-cell dataframe
    obs = adata.obs.copy()
    obs['IFN_score'] = scores
    obs['dataset'] = ds

    # Determine disease_original column
    if 'disease_original' in obs.columns:
        do_col = obs['disease_original'].astype(str)
    else:
        do_col = obs['disease'].astype(str)
    obs['disease_original'] = do_col

    # Aggregate to per-donor per-celltype mean
    donor_agg = obs.groupby(
        ['sample_id', 'celltype_harmonized', 'disease', 'disease_original'],
        observed=True
    ).agg(
        IFN_score_mean=('IFN_score', 'mean'),
        n_cells=('IFN_score', 'count')
    ).reset_index()
    donor_agg = donor_agg.rename(columns={'celltype_harmonized': 'celltype'})
    donor_agg['dataset'] = ds

    print(f"  Donor-celltype rows: {len(donor_agg)}")
    print(f"  Diseases: {obs['disease'].unique().tolist()}")
    all_donor_means.append(donor_agg)

# Combine and write
if all_donor_means:
    combined = pd.concat(all_donor_means, ignore_index=True)
    out_path = os.path.join(OUTDIR, "03_ifn_donor_means.tsv")
    combined.to_csv(out_path, sep='\t', index=False)
    print(f"\nWrote {out_path} ({len(combined)} rows)")
    print("Columns:", combined.columns.tolist())
    print("Summary:")
    print(combined.groupby(['dataset','disease'])['IFN_score_mean'].describe())
else:
    print("ERROR: No IFN scores computed!")
