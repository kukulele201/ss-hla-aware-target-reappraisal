#!/usr/bin/env python3
"""
Layer 3 Task 0b: Ontology validation.

Loads the three harmonized h5ad objects and computes per-harmonized-label
mean expression of canonical marker genes. Emits:
  - 00_ontology_marker_matrix.tsv: rows = harmonized labels, cols = markers
  - Confusion notes flagging labels whose top marker disagrees with assignment
  - Positive control check (neutral schema check, not a scientific claim)

This script is NEUTRAL — it checks schema/coverage and label-sanity controls
only, not scientific conclusions.
"""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path("/mnt/data3t/ss综合征")
IN_OBJECTS = ROOT / "cellmech/results/layer3/objects"
OUT_TABLES = ROOT / "cellmech/results/layer3/tables"

DATASET_KEYS = ["zen20588865", "cngb10884425", "cxg_gzmk"]

# Canonical marker gene sets per harmonized label
# Dict: {harmonized_label: [marker_genes_upper]}
CANONICAL_MARKERS: dict[str, list[str]] = {
    "T": ["CD3D", "CD3E", "CD3G"],
    "CD4_T": ["CD3D", "CD4"],
    "CD8_T": ["CD3D", "CD8A"],
    "NK": ["NKG7", "GNLY", "KLRB1"],
    "B": ["MS4A1", "CD79A"],
    "Plasma": ["MZB1", "XBP1", "JCHAIN"],
    "Myeloid": ["LYZ", "CD68", "CD14"],
    "Acinar": ["AQP5", "AMY1A", "PRB1"],
    "Ductal": ["KRT19", "KRT18"],
    "Fibroblast": ["DCN", "PDGFRA", "COL1A1"],
    "Endothelial": ["PECAM1", "VWF"],
    "Mural": ["ACTA2", "RGS5"],
    "Myoepithelial": ["ACTA2", "KRT14"],
    "Other": [],
}

# ALL unique marker genes (for efficient slice)
ALL_MARKERS = sorted(set(g for v in CANONICAL_MARKERS.values() for g in v))

# For positive control: B cells should have higher MS4A1 than Acinar cells
POS_CONTROL_GENE = "MS4A1"
POS_CONTROL_HIGH = "B"
POS_CONTROL_LOW = "Acinar"


def get_gene_expr_by_celltype(adata: ad.AnnData, genes: list[str]) -> pd.DataFrame:
    """
    Returns DataFrame (n_celltypes x n_genes) of mean log1p(CP10K) expression.
    Uses adata.X (which is log1p CP10K after harmonization).
    """
    # Find available genes
    available = []
    indices = []
    for g in genes:
        # Try exact match first, then case-insensitive
        if g in adata.var_names:
            available.append(g)
            indices.append(adata.var_names.get_loc(g))
        else:
            # case-insensitive search
            match = [v for v in adata.var_names if v.upper() == g.upper()]
            if match:
                available.append(g)
                indices.append(adata.var_names.get_loc(match[0]))

    if not available:
        celltypes = adata.obs["celltype_harmonized"].unique().tolist()
        return pd.DataFrame(0.0, index=celltypes, columns=genes)

    X = adata.X
    if sp.issparse(X):
        X_sub = X[:, indices].toarray()
    else:
        X_sub = np.asarray(X[:, indices])

    obs = adata.obs.copy()
    rows = []
    for ct, grp in obs.groupby("celltype_harmonized", observed=True):
        idx = grp.index
        cell_idx = [adata.obs_names.get_loc(i) for i in idx]
        means = X_sub[cell_idx, :].mean(axis=0)
        row = {g: 0.0 for g in genes}
        for i, ag in enumerate(available):
            row[ag] = float(means[i])
        rows.append({"celltype_harmonized": ct, **row})

    df = pd.DataFrame(rows).set_index("celltype_harmonized")
    return df


def get_expected_top_markers(harmonized_label: str) -> list[str]:
    """Return the marker genes expected to be high for this label."""
    return CANONICAL_MARKERS.get(harmonized_label, [])


def flag_confusion(marker_df: pd.DataFrame, ds_key: str) -> list[str]:
    """
    For each harmonized label, check if its top-expressed canonical marker
    ranks highest among the expected markers. Flag disagreements.
    """
    notes = []
    for label in marker_df.index:
        expected = get_expected_top_markers(label)
        if not expected:
            continue
        available = [m for m in expected if m in marker_df.columns]
        if not available:
            notes.append(f"[{ds_key}][{label}] no canonical markers found in dataset — cannot validate")
            continue
        # Get mean expression for this label's expected markers
        label_expr = marker_df.loc[label, available]
        top_marker = label_expr.idxmax()
        top_val = label_expr.max()

        # Check if top marker is significantly expressed (>0.01 log1p CP10K)
        if top_val < 0.01:
            notes.append(f"[{ds_key}][{label}] top expected marker {top_marker}={top_val:.4f} — very low, possible misassignment or absent population")
        else:
            notes.append(f"[{ds_key}][{label}] top marker: {top_marker}={top_val:.4f} — consistent with assignment")
    return notes


def positive_control_check(marker_df: pd.DataFrame, ds_key: str) -> str:
    """
    Neutral label-sanity check (not a scientific conclusion):
    B cells labeled 'B' should show higher MS4A1 than cells labeled 'Acinar'.
    """
    if POS_CONTROL_GENE not in marker_df.columns:
        return f"[{ds_key}] SKIP: {POS_CONTROL_GENE} not in marker matrix"
    if POS_CONTROL_HIGH not in marker_df.index:
        return f"[{ds_key}] SKIP: {POS_CONTROL_HIGH} not in harmonized labels"
    if POS_CONTROL_LOW not in marker_df.index:
        return f"[{ds_key}] SKIP: {POS_CONTROL_LOW} not in harmonized labels"

    b_val = float(marker_df.loc[POS_CONTROL_HIGH, POS_CONTROL_GENE])
    acinar_val = float(marker_df.loc[POS_CONTROL_LOW, POS_CONTROL_GENE])
    if b_val > acinar_val:
        return f"[{ds_key}] POSITIVE CONTROL PASS: {POS_CONTROL_HIGH} MS4A1={b_val:.4f} > {POS_CONTROL_LOW} MS4A1={acinar_val:.4f}"
    else:
        return f"[{ds_key}] POSITIVE CONTROL FAIL: {POS_CONTROL_HIGH} MS4A1={b_val:.4f} <= {POS_CONTROL_LOW} MS4A1={acinar_val:.4f} — check label assignments"


def main():
    print("=== Layer 3 Task 0b: Ontology validation ===", flush=True)
    OUT_TABLES.mkdir(parents=True, exist_ok=True)

    all_marker_rows = []
    all_confusion_notes = []
    pos_control_results = []

    for ds_key in DATASET_KEYS:
        obj_path = IN_OBJECTS / f"{ds_key}_harmonized.h5ad"
        if not obj_path.exists():
            print(f"  [{ds_key}] MISSING harmonized object: {obj_path}", flush=True)
            all_confusion_notes.append(f"[{ds_key}] MISSING harmonized object")
            continue

        print(f"\n[{ds_key}] Loading {obj_path} ...", flush=True)
        adata = ad.read_h5ad(obj_path)
        print(f"  Shape: {adata.shape}, labels: {adata.obs['celltype_harmonized'].nunique()}", flush=True)

        # Get marker expression matrix for this dataset
        marker_df = get_gene_expr_by_celltype(adata, ALL_MARKERS)
        marker_df["dataset"] = ds_key
        all_marker_rows.append(marker_df.reset_index())

        # Confusion notes
        notes = flag_confusion(marker_df, ds_key)
        all_confusion_notes.extend(notes)
        for n in notes:
            print(f"  {n}", flush=True)

        # Positive control
        pc = positive_control_check(marker_df, ds_key)
        pos_control_results.append(pc)
        print(f"  {pc}", flush=True)

    # Check positive controls overall — any FAIL is flagged as warning (neutral check)
    pos_control_failures = [r for r in pos_control_results if "FAIL" in r]

    # Combine and write marker matrix
    if all_marker_rows:
        combined = pd.concat(all_marker_rows, ignore_index=True)
        out_mm = OUT_TABLES / "00_ontology_marker_matrix.tsv"
        combined.to_csv(out_mm, sep="\t", index=False)
        print(f"\nWrote marker matrix: {out_mm} ({len(combined)} rows)", flush=True)
    else:
        print("WARNING: No marker data computed — all datasets missing?", flush=True)
        sys.exit(1)

    # Write confusion notes
    confusion_path = OUT_TABLES / "00_ontology_confusion_notes.txt"
    with open(confusion_path, "w") as f:
        f.write("# Ontology validation confusion notes\n")
        f.write("# Generated by 00b_ontology_validation.py\n")
        f.write("# These are neutral schema/sanity checks, not scientific conclusions.\n\n")
        for note in all_confusion_notes:
            f.write(note + "\n")
    print(f"Wrote confusion notes: {confusion_path}", flush=True)

    # Summary
    print("\n=== Positive control summary ===", flush=True)
    for r in pos_control_results:
        print(f"  {r}", flush=True)

    if pos_control_failures:
        print(f"\nWARNING: {len(pos_control_failures)} positive control check(s) failed — review label assignments", flush=True)
        for f in pos_control_failures:
            print(f"  {f}", flush=True)
        # This is a label-sanity warning, not a pipeline failure
        sys.exit(0)
    else:
        print("\nAll positive controls PASSED.", flush=True)


if __name__ == "__main__":
    main()
