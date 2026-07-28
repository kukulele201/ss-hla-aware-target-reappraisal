#!/usr/bin/env python3
"""
02a_make_pseudobulk.py
----------------------
Aggregate raw counts (`.layers['counts']`) to donor × gene pseudobulk matrices,
one TSV per (dataset, celltype).  Also exports a donor metadata TSV per dataset.

Replicate unit = donor (sample_id). Cells per donor per celltype are recorded
so the R script can apply the ≥20 cells/donor/celltype gate.

Outputs:
  cellmech/results/layer3/pseudobulk/<dataset>/<celltype>/counts.tsv
  cellmech/results/layer3/pseudobulk/<dataset>/<celltype>/donor_meta.tsv
  cellmech/results/layer3/pseudobulk/<dataset>/cell_counts.tsv  (cells per donor×celltype)
"""

import os
import sys
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

OUTDIR = "/mnt/data3t/ss综合征/cellmech/results/layer3/pseudobulk"

DATASETS = {
    "cngb10884425": {
        "path": "/mnt/data3t/ss综合征/cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad",
        "contrast": "SS_vs_Control",
        "case_label": "SS",
        "ctrl_label": "Control",
    },
    "cxg_gzmk": {
        "path": "/mnt/data3t/ss综合征/cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad",
        "contrast": "SS_vs_Control",
        "case_label": "SS",
        "ctrl_label": "Control",
    },
    "zen20588865": {
        "path": "/mnt/data3t/ss综合征/cellmech/results/layer3/objects/zen20588865_harmonized.h5ad",
        "contrast": "SS_vs_Sicca",
        "case_label": "SS",
        "ctrl_label": "Sicca",
    },
}

# Donor-level metadata columns to carry through (presence checked at runtime)
META_COLS_PRIORITY = ["disease", "tissue_source", "batch", "sex", "Sex"]


def aggregate_pseudobulk(adata, dataset_name, contrast_info):
    """
    For each celltype in adata, sum raw counts across cells per donor.
    Returns:
        pb_dict: {celltype -> DataFrame(donors × genes)}
        meta_df: DataFrame(donors × metadata)
        cellcounts: DataFrame(index=donor, columns=celltypes, values=n_cells)
    """
    obs = adata.obs.copy()
    genes = adata.var_names.tolist()

    # Donor-level metadata: one row per donor
    meta_cols = ["disease"]
    for c in META_COLS_PRIORITY[1:]:
        if c in obs.columns:
            # check it is donor-invariant (or we take the mode)
            meta_cols.append(c)
    meta_df = (
        obs.groupby("sample_id")[meta_cols]
        .first()
        .reset_index()
        .rename(columns={"sample_id": "donor_id"})
        .set_index("donor_id")
    )
    # Normalise sex column name
    if "Sex" in meta_df.columns and "sex" not in meta_df.columns:
        meta_df = meta_df.rename(columns={"Sex": "sex"})

    print(f"\n[{dataset_name}] {obs['sample_id'].nunique()} donors, "
          f"{obs['celltype_harmonized'].nunique()} celltypes", flush=True)
    print(f"  Contrast: {contrast_info['contrast']} "
          f"(case={contrast_info['case_label']}, ctrl={contrast_info['ctrl_label']})", flush=True)
    print(f"  Donor meta cols: {meta_df.columns.tolist()}", flush=True)

    # Cell counts per donor × celltype
    cellcounts = (
        obs.groupby(["sample_id", "celltype_harmonized"])
        .size()
        .unstack(fill_value=0)
    )

    pb_dict = {}
    for ct in sorted(obs["celltype_harmonized"].unique()):
        mask = (obs["celltype_harmonized"] == ct).values
        if mask.sum() == 0:
            continue

        X_sub = adata.layers["counts"][mask, :]
        donors_sub = obs.loc[mask, "sample_id"].values

        # Sum per donor using sparse or dense arithmetic
        donors_unique = np.unique(donors_sub)
        rows = []
        for d in donors_unique:
            d_mask = donors_sub == d
            X_d = X_sub[d_mask, :]
            if sp.issparse(X_d):
                row_sum = np.asarray(X_d.sum(axis=0)).flatten()
            else:
                row_sum = X_d.sum(axis=0)
            rows.append(row_sum)

        pb = pd.DataFrame(rows, index=donors_unique, columns=genes)
        pb.index.name = "donor_id"
        # Assert integer-ness (raw counts)
        if not np.allclose(pb.values, pb.values.astype(int)):
            print(f"  WARNING: non-integer counts in {ct} — rounding", flush=True)
        pb = pb.round(0).astype(int)

        pb_dict[ct] = pb
        print(f"  [{ct}] pseudobulk shape: {pb.shape}", flush=True)

    return pb_dict, meta_df, cellcounts


def write_outputs(pb_dict, meta_df, cellcounts, dataset_name):
    ds_dir = os.path.join(OUTDIR, dataset_name)
    os.makedirs(ds_dir, exist_ok=True)

    # Write cell counts matrix
    cc_path = os.path.join(ds_dir, "cell_counts.tsv")
    cellcounts.to_csv(cc_path, sep="\t")
    print(f"  Wrote cell_counts: {cc_path}", flush=True)

    # Write donor metadata
    meta_path = os.path.join(ds_dir, "donor_meta.tsv")
    meta_df.to_csv(meta_path, sep="\t")
    print(f"  Wrote donor_meta: {meta_path}", flush=True)

    # Write per-celltype pseudobulk
    for ct, pb in pb_dict.items():
        ct_safe = ct.replace("/", "_").replace(" ", "_")
        ct_dir = os.path.join(ds_dir, ct_safe)
        os.makedirs(ct_dir, exist_ok=True)
        pb_path = os.path.join(ct_dir, "counts.tsv")
        pb.to_csv(pb_path, sep="\t")
    print(f"  Wrote {len(pb_dict)} celltype pseudobulk matrices", flush=True)


def main():
    for ds_name, info in DATASETS.items():
        print(f"\n{'='*60}", flush=True)
        print(f"Processing dataset: {ds_name}", flush=True)
        adata = ad.read_h5ad(info["path"])
        print(f"  Loaded: {adata.shape}", flush=True)

        # Verify counts layer is raw integers
        X_check = adata.layers["counts"]
        if sp.issparse(X_check):
            sample_vals = X_check[0, :100].toarray().flatten()
        else:
            sample_vals = X_check[0, :100].flatten()
        if not np.allclose(sample_vals, np.round(sample_vals)):
            print(f"  ERROR: counts layer appears non-integer in {ds_name}!", flush=True)
            sys.exit(1)
        print(f"  counts layer integer check: PASS", flush=True)

        pb_dict, meta_df, cellcounts = aggregate_pseudobulk(adata, ds_name, info)
        write_outputs(pb_dict, meta_df, cellcounts, ds_name)

    print("\n=== 02a_make_pseudobulk.py DONE ===", flush=True)


if __name__ == "__main__":
    main()
