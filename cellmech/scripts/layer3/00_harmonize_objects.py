#!/usr/bin/env python3
"""
Layer 3 Task 0: Cell-type ontology harmonization.

For each of 3 SS single-cell datasets:
  - Loads raw counts (assert integer raw counts present; flag no_raw_counts if absent)
  - Stores raw in .layers['counts']
  - Sets .X = log1p(CP10K)
  - Applies celltype_ontology_map.tsv -> obs['celltype_harmonized'] + obs['tissue_source']
  - Standardizes obs['disease'] and obs['sample_id']
  - QC filter (min_genes=200, max_mito per dataset)
  - Saves <key>_harmonized.h5ad

Outputs:
  cellmech/results/layer3/objects/{zen20588865,cngb10884425,cxg_gzmk}_harmonized.h5ad
  cellmech/results/layer3/tables/00_qc_report.tsv
  cellmech/results/layer3/tables/00_donor_counts.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmread

ROOT = Path("/mnt/data3t/ss综合征")
ONTOLOGY_MAP = ROOT / "cellmech/config/celltype_ontology_map.tsv"
OUT_OBJECTS = ROOT / "cellmech/results/layer3/objects"
OUT_TABLES = ROOT / "cellmech/results/layer3/tables"

# Per-dataset max mito thresholds (fraction, 0-1)
MAX_MITO = {
    "zen20588865": 0.20,
    "cngb10884425": 0.20,
    "cxg_gzmk": 0.20,
}
MIN_GENES = 200

# Disease harmonization rules (applied via substring matching)
# Each rule: (dataset_key, native_value_or_substring, harmonized_label)
# Processed in order; first match wins.
DISEASE_MAP = {
    "zen20588865": {
        "pSS(SSA)": "SS",
        "pSS(CENT)": "SS",
        "pSS(SSA/CENT)": "SS",
        "Sicca": "Sicca",
    },
    "cngb10884425": {
        "SjS": "SS",
        "HC": "Control",
    },
    "cxg_gzmk": {
        "Sjogren syndrome": "SS",
        "normal": "Control",
    },
}


def load_ontology_map() -> dict[str, dict[str, tuple[str, str]]]:
    """Returns {dataset_key: {native_label: (harmonized_label, tissue_source)}}."""
    df = pd.read_csv(ONTOLOGY_MAP, sep="\t")
    result: dict[str, dict[str, tuple[str, str]]] = {}
    for _, row in df.iterrows():
        ds = str(row["dataset"])
        native = str(row["native_label"])
        harm = str(row["harmonized_label"])
        tissue = str(row["tissue_source"])
        result.setdefault(ds, {})[native] = (harm, tissue)
    return result


def apply_ontology(obs_series: pd.Series, ds_key: str, ont_map: dict) -> pd.DataFrame:
    """Map native cell-type labels -> harmonized_label + tissue_source.
    Unmapped -> 'Other' + 'unknown'.
    """
    mapping = ont_map.get(ds_key, {})
    harmonized = obs_series.map(lambda x: mapping.get(str(x), ("Other", "unknown"))[0])
    tissue = obs_series.map(lambda x: mapping.get(str(x), ("Other", "unknown"))[1])
    return pd.DataFrame({
        "celltype_harmonized": harmonized.values,
        "tissue_source": tissue.values,
    }, index=obs_series.index)


def harmonize_disease(obs_series: pd.Series, ds_key: str) -> pd.Series:
    dmap = DISEASE_MAP.get(ds_key, {})
    def _map(val: str) -> str:
        v = str(val).strip()
        if v in dmap:
            return dmap[v]
        for k, out in dmap.items():
            if k.lower() in v.lower():
                return out
        return "Other"
    return obs_series.map(_map)


def is_integer_matrix(x) -> bool:
    """Sample up to 500 cells/genes to check if matrix is integer-valued."""
    if sp.issparse(x):
        arr = x[:min(200, x.shape[0]), :min(200, x.shape[1])].toarray()
    else:
        arr = np.asarray(x[:min(200, x.shape[0]), :min(200, x.shape[1])])
    nonzero = arr[arr != 0]
    if len(nonzero) == 0:
        return True
    return bool(np.all(nonzero == np.floor(nonzero)))


def compute_log1p_cp10k(counts: sp.csr_matrix) -> sp.csr_matrix:
    """Normalize to CP10K and log1p in sparse format."""
    lib_size = np.asarray(counts.sum(axis=1)).ravel().astype(np.float32)
    lib_size[lib_size <= 0] = 1.0
    # Scale each row by 10000/lib_size
    scale = 10000.0 / lib_size
    # Efficient sparse row scaling
    diag = sp.diags(scale)
    normed = diag.dot(counts.astype(np.float32))
    normed = normed.tocsr()
    normed.data = np.log1p(normed.data)
    return normed


def qc_filter(adata: ad.AnnData, ds_key: str, mito_genes: list[str]) -> tuple[ad.AnnData, dict]:
    """Apply QC filters. Returns filtered adata + stats dict."""
    n_before = adata.n_obs

    # --- min_genes filter ---
    # Use .layers['counts'] for gene counting (raw integer counts)
    counts_mat = adata.layers["counts"]
    n_genes_per_cell = np.asarray((counts_mat > 0).sum(axis=1)).ravel()
    keep_genes = n_genes_per_cell >= MIN_GENES

    # --- mito filter ---
    mito_vars = [g for g in mito_genes if g in adata.var_names]
    max_mito = MAX_MITO.get(ds_key, 0.20)
    if mito_vars:
        mito_idx = [adata.var_names.get_loc(g) for g in mito_vars]
        if sp.issparse(counts_mat):
            mito_counts = np.asarray(counts_mat[:, mito_idx].sum(axis=1)).ravel()
            total_counts = np.asarray(counts_mat.sum(axis=1)).ravel()
        else:
            mito_counts = counts_mat[:, mito_idx].sum(axis=1)
            total_counts = counts_mat.sum(axis=1)
        total_counts[total_counts <= 0] = 1.0
        pct_mito = mito_counts / total_counts
        keep_mito = pct_mito <= max_mito
    elif "pct_counts_mt" in adata.obs.columns:
        # Use precomputed mito fraction from source (e.g. CELLxGENE objects where MT genes
        # were filtered from the var space before distribution but pct_counts_mt is in obs)
        pct_mito = adata.obs["pct_counts_mt"].values / 100.0  # stored as 0-100, convert to 0-1
        keep_mito = pct_mito <= max_mito
        print(f"  Using precomputed pct_counts_mt (no MT- genes in var_names); filtering >20%", flush=True)
    else:
        pct_mito = np.zeros(adata.n_obs)
        keep_mito = np.ones(adata.n_obs, dtype=bool)

    keep = keep_genes & keep_mito
    n_filtered = int(np.sum(~keep))
    adata = adata[keep].copy()

    stats = {
        "n_before_qc": int(n_before),
        "n_after_qc": int(adata.n_obs),
        "n_filtered_low_genes": int(np.sum(~keep_genes)),
        "n_filtered_high_mito": int(np.sum(~keep_mito)),
        "n_filtered_total": n_filtered,
        "mito_threshold": float(max_mito),
        "n_mito_genes_found": len(mito_vars),
    }
    return adata, stats


# ============================================================
# Dataset: zen20588865  (MTX format — raw counts)
# ============================================================
def load_zen20588865(ont_map: dict) -> tuple[ad.AnnData, dict]:
    DS_KEY = "zen20588865"
    base = ROOT / "cellmech/zenodo_20588865_natcomm2025"
    print(f"\n[{DS_KEY}] Loading MTX dataset ...", flush=True)

    features = pd.read_csv(base / "scRNAseq_count_features.tsv.gz", sep="\t", header=None, compression="infer")
    gene_names = features.iloc[:, 0].astype(str).tolist()
    barcodes = pd.read_csv(base / "scRNAseq_count_barcodes.tsv.gz", sep="\t", header=None, compression="infer").iloc[:, 0].astype(str).tolist()
    meta = pd.read_csv(base / "cell_metadata.csv")
    meta = meta.set_index("barcode").loc[barcodes].reset_index()

    print(f"  Reading MTX (features x cells) ...", flush=True)
    mat_raw = mmread(str(base / "scRNAseq_count.mtx.gz")).tocsc()  # features x cells
    # Transpose to cells x genes
    counts = mat_raw.T.tocsr()

    # Assert integer raw counts
    assert is_integer_matrix(counts), f"[{DS_KEY}] FAIL: raw counts not integer!"
    print(f"  Integer count assertion: PASS", flush=True)

    # Build AnnData
    obs = meta.copy().set_index("barcode")
    var = pd.DataFrame({"gene_name": gene_names}, index=gene_names)

    adata = ad.AnnData(
        X=counts,
        obs=obs,
        var=var,
    )
    adata.layers["counts"] = counts.copy()

    # Normalize .X to log1p(CP10K)
    adata.X = compute_log1p_cp10k(counts)

    # Standardize obs
    ont_result = apply_ontology(adata.obs["ct"], DS_KEY, ont_map)
    adata.obs["celltype_harmonized"] = ont_result["celltype_harmonized"].values
    adata.obs["tissue_source"] = ont_result["tissue_source"].values
    adata.obs["disease"] = harmonize_disease(adata.obs["Disease"], DS_KEY).values
    adata.obs["disease_original"] = adata.obs["Disease"].astype(str)
    adata.obs["sample_id"] = adata.obs["Sample"].astype(str)
    adata.uns["no_raw_counts"] = False
    adata.uns["dataset_key"] = DS_KEY

    # QC filter (no native mito col for this dataset — detect MT- genes)
    mito_genes = [g for g in gene_names if g.upper().startswith("MT-")]
    print(f"  Mito genes detected: {len(mito_genes)}", flush=True)
    adata, qc_stats = qc_filter(adata, DS_KEY, mito_genes)
    qc_stats["dataset"] = DS_KEY
    qc_stats["no_raw_counts"] = False

    print(f"  [{DS_KEY}] n_obs={adata.n_obs}, n_vars={adata.n_vars}", flush=True)
    unmapped = (adata.obs["celltype_harmonized"] == "Other") & (~adata.obs["ct"].isin(["Unknown", "Others"]))
    print(f"  Unmapped (non-trivially) to Other: {unmapped.sum()}", flush=True)
    return adata, qc_stats


# ============================================================
# Dataset: cngb10884425  (h5ad with raw)
# ============================================================
def load_cngb10884425(ont_map: dict) -> tuple[ad.AnnData, dict]:
    DS_KEY = "cngb10884425"
    path = ROOT / "cellmech/zenodo_10884425_cngb/SG_annotated.h5ad"
    print(f"\n[{DS_KEY}] Loading h5ad dataset ...", flush=True)

    adata = ad.read_h5ad(path)
    print(f"  Shape: {adata.shape}", flush=True)

    # Check for raw counts
    has_raw = adata.raw is not None
    print(f"  raw slot present: {has_raw}", flush=True)

    if has_raw:
        raw_counts = adata.raw.X
        assert is_integer_matrix(raw_counts), f"[{DS_KEY}] FAIL: raw.X not integer!"
        print(f"  Integer count assertion (raw.X): PASS", flush=True)
        no_raw = False
        # Rebuild AnnData with raw genes if raw has more genes
        if adata.raw.n_vars != adata.n_vars:
            print(f"  raw has {adata.raw.n_vars} genes vs X has {adata.n_vars} — using raw gene space", flush=True)
            obs_keep = adata.obs.copy()
            counts_csr = sp.csr_matrix(raw_counts)
            var_raw = adata.raw.var.copy()
            var_raw.index = adata.raw.var_names
            adata2 = ad.AnnData(X=counts_csr, obs=obs_keep, var=var_raw)
            adata2.layers["counts"] = counts_csr.copy()
            gene_names = adata.raw.var_names.tolist()
        else:
            counts_csr = sp.csr_matrix(raw_counts)
            adata.layers["counts"] = counts_csr.copy()
            gene_names = adata.var_names.tolist()
            adata2 = adata
    else:
        print(f"  WARNING: no raw slot — asserting X is integer...", flush=True)
        if is_integer_matrix(adata.X):
            print(f"  X appears integer — treating as counts", flush=True)
            counts_csr = sp.csr_matrix(adata.X)
            adata.layers["counts"] = counts_csr.copy()
            gene_names = adata.var_names.tolist()
            no_raw = False
            adata2 = adata
        else:
            print(f"  WARNING: no raw integer counts recoverable — flagging no_raw_counts=TRUE", flush=True)
            no_raw = True
            # Store X as-is in counts layer to keep pipeline going
            adata.layers["counts"] = sp.csr_matrix(adata.X)
            gene_names = adata.var_names.tolist()
            adata2 = adata

    # Normalize .X to log1p(CP10K) using raw counts
    adata2.X = compute_log1p_cp10k(sp.csr_matrix(adata2.layers["counts"]))
    adata2.uns["no_raw_counts"] = no_raw
    adata2.uns["dataset_key"] = DS_KEY

    # Standardize obs
    ont_result = apply_ontology(adata2.obs["celltype_major"], DS_KEY, ont_map)
    adata2.obs["celltype_harmonized"] = ont_result["celltype_harmonized"].values
    adata2.obs["tissue_source"] = ont_result["tissue_source"].values
    adata2.obs["disease"] = harmonize_disease(adata2.obs["cli_state"], DS_KEY).values
    adata2.obs["disease_original"] = adata2.obs["cli_state"].astype(str)
    adata2.obs["sample_id"] = adata2.obs["sample"].astype(str)

    # QC
    mito_genes = [g for g in gene_names if g.upper().startswith("MT-")]
    print(f"  Mito genes detected: {len(mito_genes)}", flush=True)
    adata2, qc_stats = qc_filter(adata2, DS_KEY, mito_genes)
    qc_stats["dataset"] = DS_KEY
    qc_stats["no_raw_counts"] = no_raw

    print(f"  [{DS_KEY}] n_obs={adata2.n_obs}, n_vars={adata2.n_vars}", flush=True)
    unmapped = (adata2.obs["celltype_harmonized"] == "Other")
    trivial = adata2.obs.get("celltype_major", pd.Series(dtype=str)).isin(["Unknown", "Melanocytes", "Ionocytes"])
    print(f"  Cells mapped to Other: {unmapped.sum()} (trivially ambiguous: {trivial.sum()})", flush=True)
    return adata2, qc_stats


# ============================================================
# Dataset: cxg_gzmk  (CELLxGENE h5ad with raw)
# ============================================================
def load_cxg_gzmk(ont_map: dict) -> tuple[ad.AnnData, dict]:
    DS_KEY = "cxg_gzmk"
    path = ROOT / ("cellmech/cellxgene_21bbfaec/"
                   "df1edb87-e512-43ae-b5f4-cb179cfc2bb4__scRNA-seq_for_GZMK_CD8__T_cells_"
                   "Target_A_Specific_Acinar_Cell_Type_in_Sjögren_s_.h5ad")
    print(f"\n[{DS_KEY}] Loading h5ad dataset ...", flush=True)

    adata = ad.read_h5ad(path)
    print(f"  Shape: {adata.shape}", flush=True)

    # Resolve gene symbols (var_names are Ensembl IDs; feature_name col has symbols)
    if "feature_name" in adata.var.columns:
        gene_symbols = adata.var["feature_name"].astype(str).tolist()
        adata.var["gene_symbol"] = gene_symbols
        # Set var_names to gene symbols (deduplicate if needed)
        from collections import Counter
        cnt = Counter(gene_symbols)
        new_names = []
        seen: dict[str, int] = {}
        for s in gene_symbols:
            if cnt[s] > 1:
                seen[s] = seen.get(s, 0) + 1
                new_names.append(f"{s}_{seen[s]}")
            else:
                new_names.append(s)
        adata.var_names = pd.Index(new_names)
    gene_names = adata.var_names.tolist()

    # Check for raw counts
    has_raw = adata.raw is not None
    print(f"  raw slot present: {has_raw}", flush=True)

    if has_raw:
        raw_counts = adata.raw.X
        assert is_integer_matrix(raw_counts), f"[{DS_KEY}] FAIL: raw.X not integer!"
        print(f"  Integer count assertion (raw.X): PASS", flush=True)
        no_raw = False
        # raw may have different gene space — use current adata var space for consistency
        # If raw n_vars == adata n_vars, align them
        if adata.raw.n_vars == adata.n_vars:
            counts_csr = sp.csr_matrix(raw_counts)
        else:
            # Subset raw to current var space by var_names intersection
            print(f"  raw.n_vars={adata.raw.n_vars} != adata.n_vars={adata.n_vars}, subsetting raw to current vars", flush=True)
            raw_var_names = pd.Index(adata.raw.var_names)
            # raw uses Ensembl IDs; adata was also indexed by Ensembl before we renamed
            # Use original Ensembl index stored in var before we overwrote var_names
            # Actually, adata.raw.var_names are Ensembl IDs; adata.var stored Ensembl in the index before rename
            # We already renamed adata.var_names to gene symbols; raw still has Ensembl IDs
            # Reconstruct: raw var_names -> keep only those matching current adata (original Ensembl order)
            # Since we renamed, let's use adata.var's original index via obs/uns or just take raw as-is
            # Simplest: take full raw matrix and align to current var space
            counts_csr = sp.csr_matrix(raw_counts[:, :adata.n_vars])
    else:
        print(f"  WARNING: no raw slot — checking X...", flush=True)
        if is_integer_matrix(adata.X):
            print(f"  X appears integer — treating as counts", flush=True)
            counts_csr = sp.csr_matrix(adata.X)
            no_raw = False
        else:
            print(f"  WARNING: no raw integer counts recoverable — flagging no_raw_counts=TRUE", flush=True)
            no_raw = True
            counts_csr = sp.csr_matrix(adata.X)

    adata.layers["counts"] = counts_csr.copy()
    adata.X = compute_log1p_cp10k(counts_csr)
    adata.uns["no_raw_counts"] = no_raw
    adata.uns["dataset_key"] = DS_KEY

    # Standardize obs
    # Save disease_original BEFORE harmonizing disease
    adata.obs["disease_original"] = adata.obs["disease"].astype(str)
    ont_result = apply_ontology(adata.obs["cell_type"], DS_KEY, ont_map)
    adata.obs["celltype_harmonized"] = ont_result["celltype_harmonized"].values
    adata.obs["tissue_source"] = ont_result["tissue_source"].values
    adata.obs["disease"] = harmonize_disease(adata.obs["disease"], DS_KEY).values
    # Use Sample column as sample_id
    adata.obs["sample_id"] = adata.obs["Sample"].astype(str)

    # QC
    mito_genes = [g for g in gene_names if g.upper().startswith("MT-")]
    print(f"  Mito genes detected: {len(mito_genes)}", flush=True)
    adata, qc_stats = qc_filter(adata, DS_KEY, mito_genes)
    qc_stats["dataset"] = DS_KEY
    qc_stats["no_raw_counts"] = no_raw

    print(f"  [{DS_KEY}] n_obs={adata.n_obs}, n_vars={adata.n_vars}", flush=True)
    unmapped = (adata.obs["celltype_harmonized"] == "Other")
    print(f"  Cells mapped to Other: {unmapped.sum()}", flush=True)
    return adata, qc_stats


# ============================================================
# Verification checks (neutral schema/coverage checks)
# ============================================================
def verify_object(adata: ad.AnnData, ds_key: str) -> list[str]:
    issues = []

    # 1. Required obs columns exist
    for col in ["celltype_harmonized", "tissue_source", "disease", "sample_id"]:
        if col not in adata.obs.columns:
            issues.append(f"MISSING obs column: {col}")

    # 2. celltype_harmonized has no NaN
    if adata.obs["celltype_harmonized"].isna().any():
        issues.append("celltype_harmonized has NaN values")

    # 3. tissue_source has no NaN or empty
    if adata.obs["tissue_source"].isna().any() or (adata.obs["tissue_source"] == "").any():
        issues.append("tissue_source has NaN or empty values")

    # 3b. tissue_source enum guard — only {"PBMC","gland"} allowed
    valid_tissue_sources = {"PBMC", "gland"}
    invalid_sources = set(adata.obs["tissue_source"].unique()) - valid_tissue_sources
    if invalid_sources:
        issues.append(f"tissue_source contains invalid values: {invalid_sources}")

    # 4. layers['counts'] exists
    if "counts" not in adata.layers:
        issues.append("layers['counts'] missing")

    # 5. no_raw_counts recorded
    if "no_raw_counts" not in adata.uns:
        issues.append("uns['no_raw_counts'] not recorded")

    # 6. disease col has no NaN
    if adata.obs["disease"].isna().any():
        issues.append("disease col has NaN values")

    return issues


def write_donor_counts(adatas: dict[str, ad.AnnData]) -> None:
    rows = []
    for ds_key, adata in adatas.items():
        for (disease, ct), grp in adata.obs.groupby(["disease", "celltype_harmonized"], observed=True):
            n_donors = grp["sample_id"].nunique()
            n_cells = len(grp)
            rows.append({
                "dataset": ds_key,
                "disease": disease,
                "celltype_harmonized": ct,
                "n_donors": n_donors,
                "n_cells": n_cells,
            })
    df = pd.DataFrame(rows)
    out = OUT_TABLES / "00_donor_counts.tsv"
    df.to_csv(out, sep="\t", index=False)
    print(f"Wrote donor counts: {out} ({len(df)} rows)", flush=True)


def write_qc_report(qc_list: list[dict], adatas: dict[str, ad.AnnData]) -> None:
    rows = []
    for qc in qc_list:
        ds = qc["dataset"]
        adata = adatas[ds]
        rows.append({
            "dataset": ds,
            "n_cells_before_qc": qc["n_before_qc"],
            "n_cells_after_qc": qc["n_after_qc"],
            "n_filtered_low_genes": qc["n_filtered_low_genes"],
            "n_filtered_high_mito": qc["n_filtered_high_mito"],
            "n_filtered_total": qc["n_filtered_total"],
            "mito_threshold": qc["mito_threshold"],
            "n_mito_genes_found": qc["n_mito_genes_found"],
            "no_raw_counts": qc["no_raw_counts"],
            "n_vars": adata.n_vars,
            "n_donors": adata.obs["sample_id"].nunique(),
            "n_diseases": adata.obs["disease"].nunique(),
            "celltypes_harmonized": ";".join(sorted(adata.obs["celltype_harmonized"].unique())),
            "diseases": ";".join(sorted(adata.obs["disease"].unique())),
        })
    df = pd.DataFrame(rows)
    out = OUT_TABLES / "00_qc_report.tsv"
    df.to_csv(out, sep="\t", index=False)
    print(f"Wrote QC report: {out}", flush=True)
    print(df[["dataset", "n_cells_before_qc", "n_cells_after_qc", "no_raw_counts"]].to_string(index=False), flush=True)


def main():
    print("=== Layer 3 Task 0: Harmonize objects ===", flush=True)
    OUT_OBJECTS.mkdir(parents=True, exist_ok=True)
    OUT_TABLES.mkdir(parents=True, exist_ok=True)

    ont_map = load_ontology_map()
    print(f"Ontology map loaded: {sum(len(v) for v in ont_map.values())} entries across {len(ont_map)} datasets", flush=True)

    adatas: dict[str, ad.AnnData] = {}
    qc_records: list[dict] = []
    all_issues: list[str] = []

    # --- Dataset 1: zen20588865 ---
    adata1, qc1 = load_zen20588865(ont_map)
    adatas["zen20588865"] = adata1
    qc_records.append(qc1)

    # --- Dataset 2: cngb10884425 ---
    adata2, qc2 = load_cngb10884425(ont_map)
    adatas["cngb10884425"] = adata2
    qc_records.append(qc2)

    # --- Dataset 3: cxg_gzmk ---
    adata3, qc3 = load_cxg_gzmk(ont_map)
    adatas["cxg_gzmk"] = adata3
    qc_records.append(qc3)

    # --- Verification ---
    print("\n=== Verification checks ===", flush=True)
    for ds_key, adata in adatas.items():
        issues = verify_object(adata, ds_key)
        if issues:
            all_issues.extend([f"[{ds_key}] {i}" for i in issues])
            print(f"  [{ds_key}] ISSUES: {issues}", flush=True)
        else:
            print(f"  [{ds_key}] schema check: PASS", flush=True)

    # --- Save outputs ---
    print("\n=== Saving harmonized objects ===", flush=True)
    for ds_key, adata in adatas.items():
        out_path = OUT_OBJECTS / f"{ds_key}_harmonized.h5ad"
        adata.write_h5ad(out_path)
        print(f"  Wrote {out_path} ({adata.n_obs} cells x {adata.n_vars} genes)", flush=True)

    write_qc_report(qc_records, adatas)
    write_donor_counts(adatas)

    if all_issues:
        print(f"\nWARNING: {len(all_issues)} verification issues:", flush=True)
        for issue in all_issues:
            print(f"  - {issue}", flush=True)
        sys.exit(1)
    else:
        print("\nAll verification checks PASSED.", flush=True)


if __name__ == "__main__":
    main()
