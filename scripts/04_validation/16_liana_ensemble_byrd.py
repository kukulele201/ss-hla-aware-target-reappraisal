#!/usr/bin/env python3
"""16_liana_ensemble_byrd.py  — Task E
Multi-method L-R inference ensemble via LIANA+ on Byrd 2024 perio atlas.
Methods: CellPhoneDB, NATMI, SingleCellSignalR, Connectome, LogFC, CellChat, GeometricMean.
Aggregates via robust rank aggregation (RRA) per disease state; filters to
Tier-1/2 candidates (FGF2 / CXCL8 / AKT3 upstream IGF / AGER ligands).

Output:
  results/tables/liana_byrd_{normal,gingivitis,periodontitis}_ensemble.tsv
  results/tables/liana_byrd_tier1_top_pairs.tsv
  results/figures/liana_byrd_top_pairs_{normal,perio}.pdf
"""
from pathlib import Path
import warnings; warnings.filterwarnings('ignore')
import pandas as pd, numpy as np, scanpy as sc, liana as li

ROOT = Path("/mnt/data3t/periodontistMR")
H5AD = ROOT/"data/scrna/byrd2024_perio_atlas/byrd2024_perio_atlas.h5ad"
OUT  = ROOT/"results"
(OUT/"tables").mkdir(parents=True, exist_ok=True)
(OUT/"figures").mkdir(parents=True, exist_ok=True)

print(f"LIANA+ v{li.__version__}")
print(f"Loading {H5AD}")
a = sc.read_h5ad(H5AD)
# Swap var names to symbols (LIANA matches by symbol)
if 'feature_name' in a.var.columns:
    a.var_names = a.var['feature_name'].astype(str)
a.var_names_make_unique()
print(f"  shape {a.shape}")
print(f"  disease: {dict(a.obs['disease'].value_counts())}")

# Force proper symbol assignment (a.var_names = series doesn't always update index)
if 'feature_name' in a.var.columns:
    a.var.index = pd.Index(a.var['feature_name'].astype(str).values)
    a.var_names_make_unique()
print(f"  sample var_names: {list(a.var_names[:5])}")
print(f"  contains FGF2? {'FGF2' in a.var_names}")
print(f"  contains AKT3? {'AKT3' in a.var_names}")

# X is already log-normalized (CELLxGENE standard). LIANA uses .X by default.
# For each disease, subset and run the multi-method ensemble.
results = {}
for dx in ['normal','gingivitis','periodontitis']:
    print(f"\n=== Running LIANA+ ensemble on {dx} ===")
    mask = (a.obs['disease']==dx).values
    ad = a[mask,:].copy()
    print(f"  cells={ad.n_obs}")
    # Drop cell types with < 10 cells
    ct_counts = ad.obs['cell_type'].value_counts()
    keep_cts = ct_counts[ct_counts >= 10].index
    ad = ad[ad.obs['cell_type'].isin(keep_cts),:].copy()
    ad.obs['cell_type'] = ad.obs['cell_type'].astype('category').cat.remove_unused_categories()
    print(f"  after cell-type filter: {ad.n_obs} cells, {len(keep_cts)} cell types")

    # Run rank_aggregate: runs CellPhoneDB, NATMI, SingleCellSignalR, Connectome, LogFC
    # and aggregates ranks.
    # use_raw=False: our a.X is already log-normalized (CELLxGENE standard) AND
    # we've swapped var_names to symbols. adata.raw still has Ensembl-indexed counts
    # which would fail resource gene matching.
    li.mt.rank_aggregate(
        ad,
        groupby='cell_type',
        resource_name='consensus',
        expr_prop=0.1,
        min_cells=5,
        use_raw=False,
        verbose=False,
        return_all_lrs=False)
    res = ad.uns['liana_res'].copy()
    res['disease'] = dx
    results[dx] = res
    out_path = OUT/f"tables/liana_byrd_{dx}_ensemble.tsv"
    res.to_csv(out_path, sep='\t', index=False)
    print(f"  rows: {len(res)}  saved: {out_path}")

# ---- Filter to Tier-1/2 candidate L-R pairs ----
# FGF2 ligand pairs, CXCL8 ligand pairs, IGF1/IGF2 (AKT3 upstream), RAGE ligands (AGER)
TIER_LIGANDS = {
    'FGF2':     'FGF2',      # Tier-1
    'CXCL8':    'CXCL8',     # Tier-2
    'IGF1':     'AKT3_upstream',
    'IGF2':     'AKT3_upstream',
    'HMGB1':    'AGER_ligand',
    'S100A8':   'AGER_ligand',
    'S100A9':   'AGER_ligand',
    'S100A12':  'AGER_ligand',
    'S100B':    'AGER_ligand',
}
combined = pd.concat([df for df in results.values()], ignore_index=True)
# LIANA output columns typically: source, target, ligand_complex, receptor_complex,
#   ligand_means, receptor_means, cellphone_pvals, lr_probs, natmi_edge_specificity,
#   sca_LRscore, spec_weight, expr_prod, magnitude_rank, specificity_rank, ...
print(f"\nTotal LIANA rows across conditions: {len(combined)}")
print(f"LIANA columns: {combined.columns.tolist()[:20]}")

combined['tier'] = combined['ligand_complex'].map(TIER_LIGANDS).fillna('other')
tier_hits = combined[combined['tier'] != 'other'].copy()
print(f"\nTier candidate L-R rows: {len(tier_hits)}")
print(f"  by ligand:\n{tier_hits['ligand_complex'].value_counts()}")
tier_hits.to_csv(OUT/"tables/liana_byrd_tier1_lr_filtered.tsv", sep='\t', index=False)

# ---- Top pairs per tier ligand × disease (ranked by aggregate rank) ----
print("\n=== Top LIANA edges per Tier ligand × disease (magnitude_rank ascending = best) ===")
rank_col = next((c for c in combined.columns if 'magnitude_rank' in c or c=='aggregate_rank'),
                None)
if rank_col is None:
    rank_col = 'cellphone_pvals'   # fallback
print(f"  using rank column: {rank_col}")
for lig, tag in TIER_LIGANDS.items():
    for dx in ['normal','gingivitis','periodontitis']:
        sub = tier_hits[(tier_hits['ligand_complex']==lig) & (tier_hits['disease']==dx)]
        if not len(sub): continue
        top = sub.nsmallest(5, rank_col) if sub[rank_col].notna().any() else sub.head(5)
        print(f"\n  {lig} ({tag}) × {dx} — top 5 by {rank_col}:")
        cols_to_show = ['source','target','receptor_complex',rank_col]
        for c in ['lr_means','expr_prod','specificity_rank']:
            if c in top.columns: cols_to_show.append(c)
        print(top[cols_to_show].to_string(index=False))

# ---- Perio-vs-normal Δ per (sender, receiver, ligand, receptor) ----
print("\n=== Perio vs Normal Δ for Tier pairs ===")
piv_cols = ['source','target','ligand_complex','receptor_complex']
pn = tier_hits.pivot_table(index=piv_cols, columns='disease',
                            values=rank_col, aggfunc='min').reset_index()
for dx in ['normal','gingivitis','periodontitis']:
    if dx not in pn.columns: pn[dx] = np.nan
# lower rank = better; delta_rank = normal_rank - perio_rank  (positive = better in perio)
pn['delta_rank_perio_vs_normal'] = pn['normal'].fillna(9999) - pn['periodontitis'].fillna(9999)
pn = pn.sort_values('delta_rank_perio_vs_normal', ascending=False)
pn.to_csv(OUT/"tables/liana_byrd_tier1_perio_vs_normal.tsv", sep='\t', index=False)
print(f"Top 15 edges with biggest perio improvement (normal rank minus perio rank):")
print(pn.head(15).to_string(index=False))

print("\nDone.")
