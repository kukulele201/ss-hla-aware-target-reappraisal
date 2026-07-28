#!/usr/bin/env python3
"""
06_export_spatial_data.py
L3-6 helper: Export CELLxGENE spatial h5ad data to TSV files for R consumption.
Per Global Constraint: Python → TSV/MTX → R (no zellkonverter/anndata in R).

Exports per capture:
  - cellmech/results/layer3/tables/06_cxg_obs_<uuid>.tsv
    (spot metadata + native cell type proportions + spatial coords)
  - cellmech/results/layer3/tables/06_cxg_expr_<uuid>.tsv
    (log1p CP10K expression for key genes)
  - cellmech/results/layer3/tables/06_cxg_manifest.tsv
    (uuid, disease, donor_id, file_path)

Also exports Zenodo slides:
  - cellmech/results/layer3/tables/06_zen_obs_slide<n>.tsv
  - cellmech/results/layer3/tables/06_zen_expr_slide<n>.tsv
  - cellmech/results/layer3/tables/06_zen_manifest.tsv

Also exports RCTD reference:
  - cellmech/results/layer3/tables/06_ref_counts.mtx.gz  (genes x cells)
  - cellmech/results/layer3/tables/06_ref_barcodes.tsv.gz
  - cellmech/results/layer3/tables/06_ref_features.tsv.gz
  - cellmech/results/layer3/tables/06_ref_celltypes.tsv
  - cellmech/results/layer3/tables/06_ref_marker_means.tsv
"""

import anndata
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse
import gzip
import os
import glob
import sys
import warnings
warnings.filterwarnings("ignore")

def _dense1d(x):
    """Flatten a matrix/array column to a 1-D dense float array (sparse-safe).
    np.array(<sparse>) does NOT densify — it wraps the object — so guard explicitly."""
    return (x.toarray() if scipy.sparse.issparse(x) else np.asarray(x)).ravel()

# ---- Config ----
PROJECT = "/mnt/data3t/ss综合征"
os.chdir(PROJECT)

CXG_DIR   = "cellmech/cellxgene_21bbfaec"
ZEN_DIR   = "cellmech/zenodo_20588865_natcomm2025"
REF_PATH  = "cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad"
OUT_DIR   = "cellmech/results/layer3/tables"
os.makedirs(OUT_DIR, exist_ok=True)

# Key genes to export expression for
KEY_GENES = [
    "CD40", "CD40LG",           # primary targets
    "CXCL13", "CCL19", "CCL21", # TLS chemokines (test targets, NOT TLS definition)
    "CD3E", "CD3D",              # T cell markers (positive spatial control)
    "CD19", "MS4A1",             # B cell markers (TLS positive control)
    "SDC1", "IGHG1",             # Plasma markers
    "ACTB", "GAPDH",             # housekeeping (negative spatial control)
]
KEY_GENES = list(dict.fromkeys(KEY_GENES))  # deduplicate

# Native cell type columns in CXG spatial
CXG_CT_COLS = [
    "Arterioles", "B Cells", "CD4+ T Cells", "CD8+ Effector T Cells",
    "CD8+ Exhausted T Cells", "Capillaries", "Dendritic Cells",
    "Ductal Cells", "Ductal Progenitors", "Fibroblasts",
    "High ZG16B SMACs", "IgA Plasma Cells", "IgG Plasma Cells",
    "Intermediate Epithelium", "Ionocytes", "M1 Macrophages", "M2 Macrophages",
    "Myoepithelium", "NK Cells", "PRR4+CST3+WFDC2+ SMACs",
    "PRR4+CST3+WFDC2- SMACs", "PRR4+CST3-WFDC2- SMACs",
    "PRR4- Transitioning SMACs", "PRR4-CST3-WFDC2- SMACs", "Pericytes",
    "Regulatory T Cells", "Smooth Muscle", "T Cell Progenitors",
    "Terminal Mucous Acini", "Transitioning Mucous Acini", "Venules"
]

# Ontology map: native CXG col → harmonized label
CXG_CT_TO_HARMONIZED = {
    "B Cells"                    : "B",
    "CD4+ T Cells"               : "CD4_T",
    "CD8+ Effector T Cells"      : "CD8_T",
    "CD8+ Exhausted T Cells"     : "CD8_T",
    "Regulatory T Cells"         : "CD4_T",
    "T Cell Progenitors"         : "T",
    "NK Cells"                   : "NK",
    "IgA Plasma Cells"           : "Plasma",
    "IgG Plasma Cells"           : "Plasma",
    "Dendritic Cells"            : "Myeloid",
    "M1 Macrophages"             : "Myeloid",
    "M2 Macrophages"             : "Myeloid",
    "Ductal Cells"               : "Ductal",
    "Ductal Progenitors"         : "Ductal",
    "Fibroblasts"                : "Fibroblast",
    "Myoepithelium"              : "Myoepithelial",
    "Arterioles"                 : "Endothelial",
    "Capillaries"                : "Endothelial",
    "Venules"                    : "Endothelial",
    "Pericytes"                  : "Mural",
    "Smooth Muscle"              : "Mural",
    "High ZG16B SMACs"           : "Acinar",
    "PRR4+CST3+WFDC2+ SMACs"    : "Acinar",
    "PRR4+CST3+WFDC2- SMACs"    : "Acinar",
    "PRR4+CST3-WFDC2- SMACs"    : "Acinar",
    "PRR4- Transitioning SMACs"  : "Acinar",
    "PRR4-CST3-WFDC2- SMACs"    : "Acinar",
    "Intermediate Epithelium"    : "Acinar",
    "Terminal Mucous Acini"      : "Acinar",
    "Transitioning Mucous Acini" : "Acinar",
    "Ionocytes"                  : "Other",
}

def get_gene_indices(var_df, genes, id_col=None):
    """Return dict gene -> index in var."""
    out = {}
    for g in genes:
        if g in var_df.index:
            out[g] = var_df.index.get_loc(g)
    if id_col and id_col in var_df.columns:
        fn = var_df[id_col].tolist()
        for g in genes:
            if g not in out and g in fn:
                out[g] = fn.index(g)
    return out

# ========================================================
# PART 1: Export RCTD reference (counts + cell types)
# ========================================================
print("=== Exporting RCTD reference ===")
ref = anndata.read_h5ad(REF_PATH)

# Use raw.X for actual integer counts (max=8195, proper UMI counts)
# raw.var.index = ENSG IDs
# raw.var has 'feature_name' = gene symbols
ref_raw_counts = ref.raw.X  # sparse (cells x genes)
ref_raw_var = ref.raw.var   # feature_name col
ref_obs = ref.obs

# RCTD needs: genes as rows, cells as columns (genes x cells)
counts_matrix = ref_raw_counts.T.tocsr()  # genes x cells

# Gene names (use gene symbols for concordance with Zenodo)
gene_symbols = ref_raw_var['feature_name'].tolist()

# Cell type labels
celltypes = ref_obs['celltype_harmonized'].values

# Cell barcodes (use obs index)
barcodes = ref_obs.index.tolist()

print(f"  Reference shape (cells x genes): {ref_raw_counts.shape}")
print(f"  counts_matrix (genes x cells): {counts_matrix.shape}")

# Subsample reference if very large (RCTD handles well, but >70k cells slow)
# Use stratified subsample per cell type: max 500 cells per type
np.random.seed(42)
MAX_PER_TYPE = 500
keep_mask = np.zeros(len(barcodes), dtype=bool)
for ct in np.unique(celltypes):
    ct_idx = np.where(celltypes == ct)[0]
    if len(ct_idx) <= MAX_PER_TYPE:
        keep_mask[ct_idx] = True
    else:
        chosen = np.random.choice(ct_idx, MAX_PER_TYPE, replace=False)
        keep_mask[chosen] = True

counts_sub = counts_matrix[:, keep_mask]  # genes x cells_sub
barcodes_sub = [barcodes[i] for i in np.where(keep_mask)[0]]
celltypes_sub = celltypes[keep_mask]

print(f"  After subsampling: {counts_sub.shape[1]} cells")
print(f"  Cell type distribution: {pd.Series(celltypes_sub).value_counts().to_dict()}")

# Write reference MTX (genes x cells)
ref_mtx_path = os.path.join(OUT_DIR, "06_ref_counts.mtx.gz")
ref_bar_path = os.path.join(OUT_DIR, "06_ref_barcodes.tsv.gz")
ref_feat_path = os.path.join(OUT_DIR, "06_ref_features.tsv.gz")
ref_ct_path  = os.path.join(OUT_DIR, "06_ref_celltypes.tsv")

with gzip.open(ref_mtx_path, 'wb') as f:
    scipy.io.mmwrite(f, scipy.sparse.csr_matrix(counts_sub))

with gzip.open(ref_bar_path, 'wt') as f:
    for b in barcodes_sub:
        f.write(b + "\n")

with gzip.open(ref_feat_path, 'wt') as f:
    for g in gene_symbols:
        f.write(g + "\n")

ct_df = pd.DataFrame({"barcode": barcodes_sub, "celltype": celltypes_sub})
ct_df.to_csv(ref_ct_path, sep="\t", index=False)

print(f"  Reference MTX → {ref_mtx_path}")
print(f"  Barcodes → {ref_bar_path}")
print(f"  Features → {ref_feat_path}")
print(f"  Cell types → {ref_ct_path}")

# ---- Reference marker means (for QC report) ----
print("  Computing marker means...")
ref_var = ref.var.copy()
symbol_in_ref_var = ref_var['feature_name'].tolist()
ref_gene_idx = {}
for g in KEY_GENES:
    if g in symbol_in_ref_var:
        ref_gene_idx[g] = symbol_in_ref_var.index(g)

ct_col = "celltype_harmonized"
celltypes_all = sorted(ref.obs[ct_col].unique())
rows = []
for ct in celltypes_all:
    mask = (ref.obs[ct_col] == ct).values
    ct_data = ref.X[mask]
    for gene, gidx in ref_gene_idx.items():
        vals = _dense1d(ct_data[:, gidx])
        n_cells = mask.sum()
        pct_expr = (vals > 0).sum() / n_cells * 100 if n_cells > 0 else 0
        mean_expr = vals.mean() if n_cells > 0 else 0
        rows.append({
            "celltype": ct, "gene": gene,
            "mean_expr_log1p": round(float(mean_expr), 4),
            "pct_expr": round(float(pct_expr), 2),
            "n_cells": int(n_cells),
            "detectability": "low/absent" if pct_expr < 1 else "detected"
        })
ref_marker_df = pd.DataFrame(rows)
ref_out = os.path.join(OUT_DIR, "06_ref_marker_means.tsv")
ref_marker_df.to_csv(ref_out, sep="\t", index=False)
print(f"  Reference marker means → {ref_out}")

# Write ENSG-to-symbol mapping for R
ensg_sym_df = pd.DataFrame({
    "ensg": ref.raw.var.index.tolist(),
    "symbol": ref.raw.var['feature_name'].tolist()
})
ensg_sym_df.to_csv(os.path.join(OUT_DIR, "06_ref_ensg_to_symbol.tsv"), sep="\t", index=False)

del ref

# ========================================================
# PART 2: Export CELLxGENE spatial captures
# ========================================================
print("\n=== Exporting CELLxGENE spatial captures ===")

sp_files = sorted(glob.glob(f"{CXG_DIR}/*sp*.h5ad"))
sp_files = [f for f in sp_files if "__scRNA" not in f]
print(f"  Found {len(sp_files)} spatial files")

manifest_rows = []

for fi, fpath in enumerate(sp_files):
    uuid = os.path.basename(fpath).split("__")[0]
    print(f"  [{fi+1}/{len(sp_files)}] {uuid}")

    adata = anndata.read_h5ad(fpath)
    obs = adata.obs.copy()
    disease = obs["disease"].values[0]
    donor_id_vals = obs["donor_id"].unique().tolist()
    donor_id = donor_id_vals[0] if len(donor_id_vals) == 1 else ";".join(str(x) for x in donor_id_vals[:2])

    # Filter to in_tissue spots
    in_tissue = obs["in_tissue"] == 1
    obs_tissue = obs[in_tissue].copy()
    n_spots = int(in_tissue.sum())

    if n_spots == 0:
        print(f"    WARNING: 0 in_tissue spots, skipping")
        continue

    # Spatial coordinates
    spatial = adata.obsm["spatial"][in_tissue.values]
    obs_tissue["spatial_x"] = spatial[:, 0]
    obs_tissue["spatial_y"] = spatial[:, 1]
    obs_tissue["capture_id"] = uuid
    obs_tissue["disease"] = disease

    # Native cell type proportions → harmonized
    ct_cols_present = [c for c in CXG_CT_COLS if c in obs_tissue.columns]

    # Aggregate to harmonized labels
    harmonized_prop = {}
    for h_label in sorted(set(CXG_CT_TO_HARMONIZED.values())):
        native_cols = [c for c, h in CXG_CT_TO_HARMONIZED.items() if h == h_label and c in ct_cols_present]
        if native_cols:
            harmonized_prop[f"prop_{h_label}"] = obs_tissue[native_cols].sum(axis=1).values.astype(float)
        else:
            harmonized_prop[f"prop_{h_label}"] = np.zeros(n_spots)

    prop_df = pd.DataFrame(harmonized_prop, index=obs_tissue.index)

    # Build obs export
    keep_cols = ["capture_id", "disease", "array_row", "array_col",
                 "spatial_x", "spatial_y", "n_genes", "total_counts"]
    keep_cols = [c for c in keep_cols if c in obs_tissue.columns]
    obs_keep = obs_tissue[keep_cols].copy()
    obs_keep = pd.concat([obs_keep, prop_df], axis=1)

    # Expression for key genes — use X (raw integer counts), normalize to log1p(CP10K)
    X_tissue = adata.X[in_tissue.values]
    totals = np.array(X_tissue.sum(axis=1)).flatten()
    total_safe = np.where(totals == 0, 1, totals)

    # Find gene indices (var.index = ENSG IDs, feature_name = symbols)
    sp_var = adata.var
    gene_idx = get_gene_indices(sp_var, KEY_GENES, id_col="feature_name")

    expr_data = {"barcode": obs_tissue.index.tolist()}
    for gene in KEY_GENES:
        if gene in gene_idx:
            raw_col = _dense1d(X_tissue[:, gene_idx[gene]]).astype(float)
            cp10k = raw_col / total_safe * 10000
            log_expr = np.log1p(cp10k)
            expr_data[gene] = log_expr.round(4)
        else:
            expr_data[gene] = np.zeros(n_spots)

    expr_df = pd.DataFrame(expr_data)

    # Also export raw count matrix for this capture for RCTD
    # (spatial: spots x genes, use same ENSG gene order as reference)
    # Write spot-level count matrix (key genes only, small)
    rctd_obs_path = os.path.join(OUT_DIR, f"06_cxg_rctd_obs_{uuid}.tsv")
    # Just write barcode + UMI sum + coords (RCTD takes full MTX)
    rctd_meta = pd.DataFrame({
        "barcode": obs_tissue.index.tolist(),
        "row": obs_tissue["array_row"].values,
        "col": obs_tissue["array_col"].values,
        "nUMI": totals
    })
    rctd_meta.to_csv(rctd_obs_path, sep="\t", index=False)

    # Write full count MTX (spots x genes) for RCTD
    rctd_mtx_path = os.path.join(OUT_DIR, f"06_cxg_counts_{uuid}.mtx.gz")
    # genes x spots format for RCTD (spacexr expects genes x spots)
    X_t = X_tissue.T.tocsr()
    with gzip.open(rctd_mtx_path, 'wb') as f_gz:
        scipy.io.mmwrite(f_gz, X_t)

    # Gene names file (for this capture — ENSG IDs; RCTD will map via feature_name)
    rctd_feat_path = os.path.join(OUT_DIR, f"06_cxg_features_{uuid}.tsv.gz")
    with gzip.open(rctd_feat_path, 'wt') as f:
        for ensg, sym in zip(sp_var.index, sp_var['feature_name']):
            f.write(f"{ensg}\t{sym}\n")

    # Save obs and expr
    obs_out  = os.path.join(OUT_DIR, f"06_cxg_obs_{uuid}.tsv")
    expr_out = os.path.join(OUT_DIR, f"06_cxg_expr_{uuid}.tsv")
    obs_keep.reset_index().rename(columns={"index": "barcode"}).to_csv(obs_out, sep="\t", index=False)
    expr_df.to_csv(expr_out, sep="\t", index=False)

    manifest_rows.append({
        "uuid": uuid,
        "disease": disease,
        "donor_id": donor_id,
        "n_spots_in_tissue": n_spots,
        "obs_file": obs_out,
        "expr_file": expr_out,
        "rctd_mtx_file": rctd_mtx_path,
        "rctd_feat_file": rctd_feat_path,
        "rctd_obs_file": rctd_obs_path,
        "dataset": "cellxgene",
        "unit": "capture"
    })
    print(f"    disease={disease} n_spots={n_spots} → exported")

manifest_df = pd.DataFrame(manifest_rows)
manifest_out = os.path.join(OUT_DIR, "06_cxg_manifest.tsv")
manifest_df.to_csv(manifest_out, sep="\t", index=False)
print(f"\n  Manifest → {manifest_out}")
print(f"  Total captures: {len(manifest_df)}")
print(f"  Disease counts: {manifest_df['disease'].value_counts().to_dict()}")

# ========================================================
# PART 3: Export Zenodo slides
# ========================================================
print("\n=== Exporting Zenodo spatial slides ===")

clinical = pd.read_csv(f"{ZEN_DIR}/clinical_information_Visium.csv")

zen_manifest_rows = []

for slide_n in range(1, 6):
    slide_id = f"slide{slide_n}"
    print(f"\n  Processing {slide_id}...")

    mtx_file  = f"{ZEN_DIR}/Visium_spatial_count_{slide_id}.mtx.gz"
    bar_file  = f"{ZEN_DIR}/Visium_spatial_count_{slide_id}_barcodes.tsv.gz"
    feat_file = f"{ZEN_DIR}/Visium_spatial_count_{slide_id}_features.tsv.gz"
    coord_file = f"{ZEN_DIR}/Visium_spatial_coordinates_{slide_id}.csv"

    # Guard: skip a corrupt/unreadable slide (disclose, don't kill the whole run)
    import subprocess as _sp
    if _sp.call(["gzip", "-t", mtx_file], stdout=_sp.DEVNULL, stderr=_sp.DEVNULL) != 0:
        print(f"    WARNING: {slide_id} count matrix failed gzip integrity check — SKIPPED (excluded from Zenodo sensitivity set)")
        continue

    with gzip.open(bar_file, 'rt') as f:
        barcodes_z = [l.strip() for l in f]
    with gzip.open(feat_file, 'rt') as f:
        features_z = [l.strip() for l in f]

    print(f"    genes={len(features_z)} spots={len(barcodes_z)}")

    mtx_z = scipy.io.mmread(mtx_file).tocsc()
    mtx_T = mtx_z.T.tocsr()  # spots x genes

    coords = pd.read_csv(coord_file)
    coords = coords.rename(columns={"Unnamed: 0": "barcode"})
    coords = coords.set_index("barcode")

    in_tissue_mask = coords["tissue"] == 1
    in_tissue_barcodes = coords[in_tissue_mask].index.tolist()
    barcode_idx_z = {b: i for i, b in enumerate(barcodes_z)}
    tissue_idx_z = [barcode_idx_z[b] for b in in_tissue_barcodes if b in barcode_idx_z]
    tissue_barcodes_z = [in_tissue_barcodes[i] for i, b in enumerate(in_tissue_barcodes) if b in barcode_idx_z]

    if len(tissue_idx_z) == 0:
        print(f"    WARNING: no in-tissue barcodes found")
        continue

    mtx_tissue_z = mtx_T[tissue_idx_z, :]
    n_spots = len(tissue_idx_z)
    print(f"    in_tissue spots: {n_spots}")

    slide_clinical = clinical[clinical["SlideID"] == slide_id]
    disease_list = slide_clinical["Disease"].tolist()
    disease_str  = "|".join(disease_list)

    tissue_coords_z = coords.loc[tissue_barcodes_z, ["row", "col", "imagerow", "imagecol"]]
    totals_z = np.array(mtx_tissue_z.sum(axis=1)).flatten()

    feat_idx_z = {g: i for i, g in enumerate(features_z)}
    gene_idx_zen = {g: feat_idx_z[g] for g in KEY_GENES if g in feat_idx_z}

    expr_data = {"barcode": tissue_barcodes_z}
    for gene in KEY_GENES:
        if gene in gene_idx_zen:
            raw_col = _dense1d(mtx_tissue_z[:, gene_idx_zen[gene]]).astype(float)
            total_safe = np.where(totals_z == 0, 1, totals_z)
            cp10k = raw_col / total_safe * 10000
            log_expr = np.log1p(cp10k)
            expr_data[gene] = log_expr.round(4)
        else:
            expr_data[gene] = np.zeros(n_spots)

    expr_df_z = pd.DataFrame(expr_data)

    obs_df_z = pd.DataFrame({
        "barcode": tissue_barcodes_z,
        "slide_id": slide_id,
        "disease_pooled": disease_str,
        "n_patients_pooled": len(disease_list),
        "row": tissue_coords_z["row"].values,
        "col": tissue_coords_z["col"].values,
        "imagerow": tissue_coords_z["imagerow"].values,
        "imagecol": tissue_coords_z["imagecol"].values,
        "total_counts": totals_z
    })

    obs_out_z  = os.path.join(OUT_DIR, f"06_zen_obs_{slide_id}.tsv")
    expr_out_z = os.path.join(OUT_DIR, f"06_zen_expr_{slide_id}.tsv")
    obs_df_z.to_csv(obs_out_z,  sep="\t", index=False)
    expr_df_z.to_csv(expr_out_z, sep="\t", index=False)

    zen_manifest_rows.append({
        "slide_id": slide_id,
        "disease_pooled": disease_str,
        "n_patients_pooled": len(disease_list),
        "n_spots_in_tissue": n_spots,
        "obs_file": obs_out_z,
        "expr_file": expr_out_z,
        "dataset": "zenodo",
        "unit": "slide"
    })
    print(f"    → exported ({n_spots} spots)")

zen_manifest = pd.DataFrame(zen_manifest_rows)
zen_manifest_out = os.path.join(OUT_DIR, "06_zen_manifest.tsv")
zen_manifest.to_csv(zen_manifest_out, sep="\t", index=False)
print(f"\n  Zenodo manifest → {zen_manifest_out}")
print(f"  Total slides: {len(zen_manifest)}")

# ---- Update ontology map ----
print("\n=== Updating ontology map with CXG spatial native labels ===")
onto_path = "cellmech/config/celltype_ontology_map.tsv"
onto_df = pd.read_csv(onto_path, sep="\t")

existing_cxg_sp = onto_df[onto_df["dataset"] == "cxg_sp"]["native_label"].tolist() \
    if "cxg_sp" in onto_df["dataset"].values else []

new_rows = []
for native, harmonized in CXG_CT_TO_HARMONIZED.items():
    if native not in existing_cxg_sp:
        new_rows.append({
            "dataset": "cxg_sp",
            "native_label": native,
            "harmonized_label": harmonized,
            "tissue_source": "gland"
        })

if new_rows:
    new_df = pd.DataFrame(new_rows)
    onto_df = pd.concat([onto_df, new_df], ignore_index=True)
    onto_df.to_csv(onto_path, sep="\t", index=False)
    print(f"  Added {len(new_rows)} new cxg_sp labels to ontology map")
else:
    print("  No new labels to add")

print("\n=== Export complete ===")
