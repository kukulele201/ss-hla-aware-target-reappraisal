#!/usr/bin/env python3
"""
04a_extract_lr_data.py
Pre-processing step for 04_cellchat.R:
  - Extracts per-cell LR gene expression (keeping sparse)
  - Computes per-donor LR-product scores
  - Computes gap-closing co-expression data (CD4_T)
  - Computes donor-level bridge metrics (CXCL13 pb, TLS-score, CD40LG_Tfh_frac)

Saves everything as TSVs for R to consume without large matrix transfers.
"""
import anndata
import numpy as np
import scipy.sparse as sp
import pandas as pd
import os
import sys

ROOT = "/mnt/data3t/ss综合征"
OBJECTS = os.path.join(ROOT, "cellmech/results/layer3/objects")
TABLES  = os.path.join(ROOT, "cellmech/results/layer3/tables")
os.makedirs(TABLES, exist_ok=True)

DATASETS = ["cngb10884425", "cxg_gzmk"]

# Target LR pairs (from CellChatDB — we will use these exact gene names)
# Format: (ligand, receptor, pair_name, pathway)
TARGET_PAIRS = [
    ("CD40LG", "CD40",         "CD40LG_CD40",              "CD40"),
    ("CD40LG", "ITGA2B",       "CD40LG_ITGA2B_ITGB3",      "CD40"),  # complex
    ("CD40LG", "ITGAM",        "CD40LG_ITGAM_ITGB2",       "CD40"),  # complex
    ("CXCL13", "CXCR5",        "CXCL13_CXCR5",             "CXCL"),
    ("CXCL13", "CXCR3",        "CXCL13_CXCR3",             "CXCL"),
    ("CXCL13", "ACKR1",        "CXCL13_ACKR1",             "CXCL"),
    ("CCL19",  "CCR7",         "CCL19_CCR7",               "CCL"),
    ("CCL21",  "CCR7",         "CCL21_CCR7",               "CCL"),
    ("IFNG",   "IFNGR1",       "IFNG_IFNGR1_IFNGR2",       "IFN-II"),
    ("IFNB1",  "IFNAR1",       "IFNB1_IFNAR1_IFNAR2",      "IFN-I"),
    ("HLA-E",  "KLRC1",        "HLA-E_KLRC1",              "MHC-I"),
    ("HLA-E",  "KLRD1",        "HLA-E_KLRD1",              "MHC-I"),
]

TFH_MARKERS = ["CXCR5", "PDCD1", "BCL6", "ICOS"]

def get_gene_vec(adata, gene):
    """Get expression vector for a gene (dense 1D)."""
    if gene not in adata.var_names:
        return None
    idx = adata.var_names.get_loc(gene)
    X = adata.X
    if sp.issparse(X):
        vec = np.asarray(X[:, idx].todense()).ravel()
    else:
        vec = np.asarray(X[:, idx]).ravel()
    return vec.astype(np.float32)

def get_genes_matrix(adata, genes):
    """Return (cells x genes) dense array for requested genes that exist."""
    avail = [g for g in genes if g in adata.var_names]
    if not avail:
        return pd.DataFrame(index=adata.obs_names)
    idxs = [adata.var_names.get_loc(g) for g in avail]
    X = adata.X
    if sp.issparse(X):
        mat = np.asarray(X[:, idxs].todense()).astype(np.float32)
    else:
        mat = np.asarray(X[:, idxs]).astype(np.float32)
    return pd.DataFrame(mat, index=adata.obs_names, columns=avail)

def lr_product_per_donor(adata, pairs):
    """
    For each donor × source_ct × target_ct × pair: mean(lig in src) × mean(rec in tgt)
    Returns DataFrame.
    """
    obs = adata.obs.copy()
    obs['cell_id'] = adata.obs_names
    donors = obs['sample_id'].unique()
    cell_types = obs['celltype_harmonized'].unique()

    # Prefetch all gene vectors needed
    all_genes = set()
    for (lig, rec, pname, path) in pairs:
        all_genes.add(lig)
        all_genes.add(rec)
    gene_vecs = {}
    for g in all_genes:
        v = get_gene_vec(adata, g)
        if v is not None:
            gene_vecs[g] = v

    rows = []
    for don in donors:
        don_mask = obs['sample_id'] == don
        don_idx  = np.where(don_mask)[0]
        don_obs  = obs.iloc[don_idx]
        grp = don_obs['disease'].iloc[0]
        cts_in_donor = don_obs['celltype_harmonized'].unique()

        for (lig, rec, pname, path) in pairs:
            if lig not in gene_vecs or rec not in gene_vecs:
                continue
            lig_vec = gene_vecs[lig]
            rec_vec = gene_vecs[rec]
            for src_ct in cts_in_donor:
                src_idx = don_idx[don_obs['celltype_harmonized'] == src_ct]
                if len(src_idx) < 3:
                    continue
                lig_mean = float(lig_vec[src_idx].mean())
                for tgt_ct in cts_in_donor:
                    tgt_idx = don_idx[don_obs['celltype_harmonized'] == tgt_ct]
                    if len(tgt_idx) < 3:
                        continue
                    rec_mean = float(rec_vec[tgt_idx].mean())
                    rows.append({
                        'sample_id': don,
                        'disease': grp,
                        'source_celltype': src_ct,
                        'target_celltype': tgt_ct,
                        'interaction_name': pname,
                        'ligand': lig,
                        'receptor': rec,
                        'pathway': path,
                        'lig_mean': lig_mean,
                        'rec_mean': rec_mean,
                        'lr_product': lig_mean * rec_mean
                    })
    return pd.DataFrame(rows)

def coexpression_cd4t(adata):
    """
    Within CD4_T compartment: co-expression of CD40LG, CXCL13, Tfh-score.
    Returns summary rows (per disease group) + per-cell DataFrame for correlation.
    """
    obs = adata.obs.copy()
    cd4_mask = obs['celltype_harmonized'] == 'CD4_T'
    if cd4_mask.sum() < 10:
        return pd.DataFrame(), pd.DataFrame()

    cd4_adata = adata[cd4_mask].copy()
    cd4_obs   = cd4_adata.obs.copy()

    core_genes = ['CD40LG', 'CXCL13']
    tfh_avail  = [g for g in TFH_MARKERS if g in cd4_adata.var_names]
    all_needed = core_genes + tfh_avail
    expr_df    = get_genes_matrix(cd4_adata, all_needed)

    if 'CD40LG' not in expr_df.columns or 'CXCL13' not in expr_df.columns:
        return pd.DataFrame(), pd.DataFrame()

    # Tfh score = mean of available markers
    if tfh_avail:
        expr_df['tfh_score'] = expr_df[tfh_avail].mean(axis=1)
    else:
        expr_df['tfh_score'] = 0.0

    # Tfh threshold = 75th percentile of all CD4_T
    tfh_thresh = float(np.percentile(expr_df['tfh_score'].values, 75))
    expr_df['CD40LG_pos'] = expr_df['CD40LG'] > 0
    expr_df['CXCL13_pos'] = expr_df['CXCL13'] > 0
    expr_df['Tfh_pos']    = expr_df['tfh_score'] > tfh_thresh
    expr_df['disease']    = cd4_obs['disease'].values
    expr_df['sample_id']  = cd4_obs['sample_id'].values

    # Summary per group
    summary_rows = []
    for grp in ['All', 'SS', 'Control']:
        sub = expr_df if grp == 'All' else expr_df[expr_df['disease'] == grp]
        n = len(sub)
        if n == 0:
            continue
        frac_cd40lg         = sub['CD40LG_pos'].mean()
        frac_cxcl13         = sub['CXCL13_pos'].mean()
        frac_tfh            = sub['Tfh_pos'].mean()
        frac_cd40lg_cxcl13 = (sub['CD40LG_pos'] & sub['CXCL13_pos']).mean()
        frac_cd40lg_tfh    = (sub['CD40LG_pos'] & sub['Tfh_pos']).mean()
        frac_cxcl13_tfh    = (sub['CXCL13_pos'] & sub['Tfh_pos']).mean()
        frac_triple        = (sub['CD40LG_pos'] & sub['CXCL13_pos'] & sub['Tfh_pos']).mean()
        cxcl13pos = sub[sub['CXCL13_pos']]
        frac_cd40lg_given_cxcl13 = cxcl13pos['CD40LG_pos'].mean() if len(cxcl13pos) > 0 else np.nan
        frac_tfh_given_cxcl13    = cxcl13pos['Tfh_pos'].mean()    if len(cxcl13pos) > 0 else np.nan

        # Spearman correlations
        from scipy.stats import spearmanr
        rho_cd40lg_cxcl13, _ = spearmanr(sub['CD40LG'], sub['CXCL13'])
        rho_cd40lg_tfh, _    = spearmanr(sub['CD40LG'], sub['tfh_score'])
        rho_cxcl13_tfh, _    = spearmanr(sub['CXCL13'], sub['tfh_score'])

        summary_rows.append({
            'disease_group': grp,
            'n_cells': n,
            'n_donors': sub['sample_id'].nunique(),
            'frac_CD40LG_pos': frac_cd40lg,
            'frac_CXCL13_pos': frac_cxcl13,
            'frac_Tfh_pos': frac_tfh,
            'frac_CD40LG_and_CXCL13': frac_cd40lg_cxcl13,
            'frac_CD40LG_and_Tfh': frac_cd40lg_tfh,
            'frac_CXCL13_and_Tfh': frac_cxcl13_tfh,
            'frac_triple_CD40LG_CXCL13_Tfh': frac_triple,
            'frac_CD40LG_given_CXCL13pos': frac_cd40lg_given_cxcl13,
            'frac_Tfh_given_CXCL13pos': frac_tfh_given_cxcl13,
            'spearman_CD40LG_CXCL13': rho_cd40lg_cxcl13,
            'spearman_CD40LG_Tfhscore': rho_cd40lg_tfh,
            'spearman_CXCL13_Tfhscore': rho_cxcl13_tfh,
            'Tfh_score_threshold': tfh_thresh,
            'Tfh_markers_used': ','.join(tfh_avail)
        })
    return pd.DataFrame(summary_rows), expr_df

def donor_bridge_metrics(adata):
    """
    Per-donor metrics for gap-closing correlation:
      - cd40lg_tfh_frac: CD4_T fraction that is CD40LG+ AND Tfh+
      - cxcl13_pb_cd4: mean CXCL13 in CD4_T
      - tls_score: (B + Plasma + Tfh_CD4T) / total
      - lr_cd40_cd40lg: CD40LG mean in CD4_T × CD40 mean in B
    """
    obs = adata.obs.copy()
    obs['cell_id'] = adata.obs_names

    # Tfh threshold on CD4_T across ALL donors
    cd4_mask  = obs['celltype_harmonized'] == 'CD4_T'
    tfh_avail = [g for g in TFH_MARKERS if g in adata.var_names]
    if tfh_avail and cd4_mask.sum() > 0:
        tfh_df    = get_genes_matrix(adata[cd4_mask], tfh_avail)
        tfh_all   = tfh_df.mean(axis=1).values
        tfh_thresh = float(np.percentile(tfh_all, 75))
    else:
        tfh_thresh = 0.0
        tfh_all    = np.zeros(cd4_mask.sum())
    print(f"  Tfh threshold (75th pct): {tfh_thresh:.4f}")

    # Prefetch needed genes
    gene_vecs = {}
    for g in ['CD40LG', 'CXCL13', 'CD40']:
        v = get_gene_vec(adata, g)
        if v is not None:
            gene_vecs[g] = v

    # Build CD4 Tfh score lookup: cell_id -> tfh_score
    cd4_indices = np.where(cd4_mask)[0]
    cd4_cell_ids = obs.index[cd4_indices]
    tfh_score_dict = {}
    if tfh_avail and len(cd4_indices) > 0:
        for i, cid in enumerate(cd4_cell_ids):
            tfh_score_dict[cid] = float(tfh_all[i])

    donors = obs['sample_id'].unique()
    rows = []
    for don in donors:
        don_mask = obs['sample_id'] == don
        don_obs  = obs[don_mask]
        grp      = don_obs['disease'].iloc[0]
        n_total  = len(don_obs)

        # CD4_T for this donor
        don_cd4_mask = don_mask & cd4_mask
        don_cd4_idx  = np.where(don_cd4_mask)[0]
        n_cd4        = len(don_cd4_idx)

        if n_cd4 < 5:
            print(f"  [SKIP {don}] too few CD4_T: {n_cd4}")
            continue

        # CD40LG expression in CD4_T
        cd40lg_vec = gene_vecs.get('CD40LG')
        cxcl13_vec = gene_vecs.get('CXCL13')
        cd40_vec   = gene_vecs.get('CD40')

        cd40lg_cd4 = cd40lg_vec[don_cd4_idx] if cd40lg_vec is not None else np.zeros(n_cd4)
        cxcl13_cd4 = cxcl13_vec[don_cd4_idx] if cxcl13_vec is not None else np.zeros(n_cd4)

        # Tfh score for this donor's CD4_T
        don_cd4_ids = don_obs.index[don_obs['celltype_harmonized'] == 'CD4_T']
        tfh_scores_don = np.array([tfh_score_dict.get(cid, 0.0) for cid in don_cd4_ids])
        n_tfh    = int((tfh_scores_don > tfh_thresh).sum())
        n_cd40lg_pos = int((cd40lg_cd4 > 0).sum())
        n_cd40lg_tfh = int(((cd40lg_cd4 > 0) & (tfh_scores_don > tfh_thresh)).sum())
        cd40lg_tfh_frac = n_cd40lg_tfh / n_cd4

        cxcl13_pb = float(cxcl13_cd4.mean())
        n_B      = int((don_obs['celltype_harmonized'] == 'B').sum())
        n_Plasma = int((don_obs['celltype_harmonized'] == 'Plasma').sum())
        tls_score = (n_B + n_Plasma + n_tfh) / n_total

        # LR product: CD40LG (ligand on CD4_T) × CD40 (receptor on B)
        don_b_mask = don_mask & (obs['celltype_harmonized'] == 'B')
        don_b_idx  = np.where(don_b_mask)[0]
        if cd40lg_vec is not None and cd40_vec is not None and len(don_b_idx) >= 3 and n_cd4 >= 3:
            lr_cd40 = float(cd40lg_cd4.mean()) * float(cd40_vec[don_b_idx].mean())
        else:
            lr_cd40 = np.nan

        rows.append({
            'sample_id': don,
            'disease': grp,
            'n_total_cells': n_total,
            'n_cd4': n_cd4,
            'n_B': n_B,
            'n_Plasma': n_Plasma,
            'n_Tfh_cd4': n_tfh,
            'cd40lg_tfh_frac': cd40lg_tfh_frac,
            'cd40lg_mean_cd4': float(cd40lg_cd4.mean()),
            'cxcl13_pb_cd4': cxcl13_pb,
            'tls_score': tls_score,
            'lr_cd40_cd40lg': lr_cd40,
            'tfh_thresh_used': tfh_thresh
        })
    return pd.DataFrame(rows)


# ============================================================
# MAIN
# ============================================================
all_lr_rows    = []
all_gap1_rows  = []
all_donor_rows = []

for ds in DATASETS:
    print(f"\n=== {ds} ===")
    h5_path = os.path.join(OBJECTS, f"{ds}_harmonized.h5ad")
    adata = anndata.read_h5ad(h5_path)
    print(f"  Shape: {adata.shape}")
    print(f"  Cell types: {sorted(adata.obs['celltype_harmonized'].unique())}")
    print(f"  Donors: {adata.obs['sample_id'].nunique()} "
          f"(SS={adata.obs[adata.obs['disease']=='SS']['sample_id'].nunique()}, "
          f"Control={adata.obs[adata.obs['disease']=='Control']['sample_id'].nunique()})")

    # 1. Per-donor LR product
    print("  Computing per-donor LR products...")
    lr_df = lr_product_per_donor(adata, TARGET_PAIRS)
    lr_df['dataset'] = ds
    all_lr_rows.append(lr_df)
    print(f"  -> {len(lr_df)} donor×ct×ct×pair rows")

    # 2. Gap-closing 1b-i: CD4_T co-expression
    print("  Computing CD4_T co-expression (gap 1b-i)...")
    summary_df, _ = coexpression_cd4t(adata)
    if len(summary_df) > 0:
        summary_df['dataset'] = ds
        all_gap1_rows.append(summary_df)
        print(summary_df[['disease_group','n_cells','frac_CD40LG_pos','frac_CXCL13_pos',
                           'frac_triple_CD40LG_CXCL13_Tfh','spearman_CD40LG_CXCL13']].to_string())

    # 3. Gap-closing 1b-ii: donor bridge metrics
    print("  Computing donor bridge metrics (gap 1b-ii)...")
    bridge_df = donor_bridge_metrics(adata)
    bridge_df['dataset'] = ds
    all_donor_rows.append(bridge_df)
    print(f"  -> {len(bridge_df)} donor rows")
    print(bridge_df[['sample_id','disease','cd40lg_tfh_frac','cxcl13_pb_cd4','tls_score','lr_cd40_cd40lg']].to_string())

    del adata
    import gc
    gc.collect()

# Save outputs
print("\n=== Saving outputs ===")

lr_all = pd.concat(all_lr_rows, ignore_index=True)
lr_all.to_csv(os.path.join(TABLES, "04_lr_product_raw.tsv"), sep="\t", index=False)
print(f"04_lr_product_raw.tsv: {len(lr_all)} rows")

gap1_all = pd.concat(all_gap1_rows, ignore_index=True)
gap1_all.to_csv(os.path.join(TABLES, "04b_cd40lg_cxcl13_tfh.tsv"), sep="\t", index=False)
print(f"04b_cd40lg_cxcl13_tfh.tsv: {len(gap1_all)} rows")
print(gap1_all[['dataset','disease_group','n_cells','n_donors',
                'frac_CD40LG_pos','frac_CXCL13_pos','frac_CXCL13_and_Tfh',
                'frac_triple_CD40LG_CXCL13_Tfh','frac_Tfh_given_CXCL13pos',
                'spearman_CD40LG_CXCL13']].to_string())

donor_all = pd.concat(all_donor_rows, ignore_index=True)
donor_all.to_csv(os.path.join(TABLES, "04c_donor_bridge_raw.tsv"), sep="\t", index=False)
print(f"04c_donor_bridge_raw.tsv: {len(donor_all)} rows")

print("\nDone.")
