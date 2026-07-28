#!/usr/bin/env python3
"""
L3-1: Target-gene localization across harmonized SS datasets.

Consumes the 3 harmonized AnnData objects from Task L3-0 and emits:
  - Long table: dataset x gene x celltype_harmonized x disease
    columns: dataset, gene, celltype_harmonized, disease, n_cells, pct_expr, mean_expr, detectability
  - Heatmap PDF: genes x celltypes, faceted by dataset, color = pct_expr

Verification (NEUTRAL):
  - Positive control: MS4A1 localizes to B > Acinar (where B cells exist)
  - Negative control: ACTB shows no strong cell-type specificity
  - No NaN in pct_expr
  - CD40 localization is treated as a RESULT, not a pass/fail criterion
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
import seaborn as sns

ROOT = Path("/mnt/data3t/ss综合征")
CONFIG_PATH = ROOT / "cellmech/config/target_genes.json"
OBJECTS_DIR = ROOT / "cellmech/results/layer3/objects"
OUT_TABLES = ROOT / "cellmech/results/layer3/tables"
OUT_FIGURES = ROOT / "cellmech/results/layer3/figures"
LOG_DIR = ROOT / "cellmech/logs"

# Control genes for verification (not in target panel — add them to the run only for verification)
CTRL_GENES = ["MS4A1", "ACTB"]

DATASET_PATHS = {
    "zen20588865": OBJECTS_DIR / "zen20588865_harmonized.h5ad",
    "cngb10884425": OBJECTS_DIR / "cngb10884425_harmonized.h5ad",
    "cxg_gzmk": OBJECTS_DIR / "cxg_gzmk_harmonized.h5ad",
}


def load_target_genes(config_path: Path) -> list[str]:
    with config_path.open() as f:
        cfg = json.load(f)
    genes: list[str] = []
    seen: set[str] = set()
    for key in ("primary_targets", "ifn_hubs", "interaction_context"):
        for g in cfg.get(key, []):
            gu = g.strip().upper()
            if gu and gu not in seen:
                seen.add(gu)
                genes.append(g.strip())  # preserve original case
    return genes


def compute_localization(
    adata: ad.AnnData,
    genes: list[str],
    dataset: str,
) -> pd.DataFrame:
    """
    For each (gene x celltype_harmonized x disease) group compute:
      n_cells, pct_expr, mean_expr from .X (log1p CP10K).
    Returns long-format DataFrame.
    """
    # Map gene name -> column index in adata
    var_index = {g: i for i, g in enumerate(adata.var_names)}
    found_genes = [g for g in genes if g in var_index]
    missing_genes = [g for g in genes if g not in var_index]
    if missing_genes:
        print(f"  [{dataset}] WARNING: genes not in var_names: {missing_genes}", flush=True)

    # Subset to found genes only, keep as sparse (cells x genes)
    gene_cols = [var_index[g] for g in found_genes]
    X = adata.X  # cells x genes
    if sp.issparse(X):
        X_sub = X[:, gene_cols]  # sparse cells x found_genes
    else:
        X_sub = np.asarray(X[:, gene_cols])

    obs = adata.obs[["celltype_harmonized", "disease"]].copy()
    obs["celltype_harmonized"] = obs["celltype_harmonized"].astype(str)
    obs["disease"] = obs["disease"].astype(str)

    rows = []
    for ct in obs["celltype_harmonized"].unique():
        for dis in obs["disease"].unique():
            mask = (obs["celltype_harmonized"] == ct) & (obs["disease"] == dis)
            idx = np.where(mask.values)[0]
            if len(idx) == 0:
                continue
            if sp.issparse(X_sub):
                sub = X_sub[idx, :]  # sparse subset
                mean_arr = np.asarray(sub.mean(axis=0)).ravel()
                pct_arr = np.asarray((sub > 0).mean(axis=0)).ravel()
            else:
                sub = X_sub[idx, :]
                mean_arr = sub.mean(axis=0)
                pct_arr = (sub > 0).mean(axis=0)

            for j, gene in enumerate(found_genes):
                pct_expr = float(pct_arr[j])
                mean_expr = float(mean_arr[j])
                # Detectability: absent if gene not in var; low if pct_expr < 1%
                if gene in missing_genes:
                    detectability = "absent"
                elif pct_expr < 0.01:
                    detectability = "low"
                else:
                    detectability = "detected"
                rows.append({
                    "dataset": dataset,
                    "gene": gene,
                    "celltype_harmonized": ct,
                    "disease": dis,
                    "n_cells": int(len(idx)),
                    "pct_expr": pct_expr,
                    "mean_expr": mean_expr,
                    "detectability": detectability,
                })

    # Add absent rows for missing genes
    for gene in missing_genes:
        for ct in obs["celltype_harmonized"].unique():
            for dis in obs["disease"].unique():
                mask = (obs["celltype_harmonized"] == ct) & (obs["disease"] == dis)
                n = int(mask.sum())
                if n == 0:
                    continue
                rows.append({
                    "dataset": dataset,
                    "gene": gene,
                    "celltype_harmonized": ct,
                    "disease": dis,
                    "n_cells": n,
                    "pct_expr": 0.0,
                    "mean_expr": 0.0,
                    "detectability": "absent",
                })

    df = pd.DataFrame(rows)
    return df


def verify_controls(summary: pd.DataFrame) -> bool:
    """
    Neutral verification:
      1. MS4A1: in datasets with B cells (cngb10884425, cxg_gzmk),
         mean pct_expr in B > mean pct_expr in Acinar.
      2. ACTB: coefficient of variation of pct_expr across celltypes is low (<0.5),
         meaning no strong cell-type specificity.
      3. No NaN in pct_expr.
    Returns True if all pass.
    """
    passed = True

    # Check no NaN in pct_expr
    nan_count = summary["pct_expr"].isna().sum()
    if nan_count > 0:
        print(f"FAIL: pct_expr has {nan_count} NaN values", flush=True)
        passed = False
    else:
        print("PASS: No NaN in pct_expr", flush=True)

    # MS4A1 positive control
    ms4a1 = summary[summary["gene"] == "MS4A1"]
    if ms4a1.empty:
        print("SKIP: MS4A1 not in summary table", flush=True)
    else:
        # Only check in datasets that have B cells
        for dataset in ["cngb10884425", "cxg_gzmk"]:
            ds_data = ms4a1[ms4a1["dataset"] == dataset]
            b_pct = ds_data[ds_data["celltype_harmonized"] == "B"]["pct_expr"].mean()
            acinar_pct = ds_data[ds_data["celltype_harmonized"] == "Acinar"]["pct_expr"].mean()
            if np.isnan(b_pct) or np.isnan(acinar_pct):
                print(f"SKIP [MS4A1 pos ctrl {dataset}]: B={b_pct:.3f}, Acinar={acinar_pct:.3f} — celltype missing", flush=True)
                continue
            ok = b_pct > acinar_pct
            status = "PASS" if ok else "FAIL"
            print(f"{status} [MS4A1 pos ctrl {dataset}]: B pct={b_pct:.3f} vs Acinar pct={acinar_pct:.3f}", flush=True)
            if not ok:
                passed = False

    # ACTB negative control — should NOT show strong cell-type specificity
    actb = summary[summary["gene"] == "ACTB"]
    if actb.empty:
        print("SKIP: ACTB not in summary table", flush=True)
    else:
        # Compute CV of pct_expr across celltypes per dataset
        for dataset in actb["dataset"].unique():
            ds_data = actb[actb["dataset"] == dataset]
            ct_mean_pct = ds_data.groupby("celltype_harmonized")["pct_expr"].mean()
            cv = ct_mean_pct.std() / ct_mean_pct.mean() if ct_mean_pct.mean() > 0 else np.nan
            ok = np.isnan(cv) or cv < 0.5
            status = "PASS" if ok else "WARN"
            print(f"{status} [ACTB neg ctrl {dataset}]: CV of pct_expr across celltypes = {cv:.3f} (threshold < 0.5)", flush=True)
            if not ok:
                # This is a warning, not a hard fail
                print(f"  ACTB min={ct_mean_pct.min():.3f}, max={ct_mean_pct.max():.3f}", flush=True)

    return passed


def plot_heatmap(summary: pd.DataFrame, out_path: Path):
    """
    Heatmap of pct_expr for target genes x celltypes, faceted by dataset.
    Use SS disease group only (or all if SS not present).
    """
    # Select SS disease if available, else all
    ss_data = summary[summary["disease"] == "SS"]
    if ss_data.empty:
        ss_data = summary.copy()

    # Average pct_expr across disease groups per (dataset, gene, celltype)
    pivot_data = (ss_data.groupby(["dataset", "gene", "celltype_harmonized"], observed=True)["pct_expr"]
                  .mean().reset_index())

    datasets = list(pivot_data["dataset"].unique())
    n_datasets = len(datasets)

    # Gene order: follow config order
    gene_order = list(pivot_data["gene"].unique())

    fig, axes = plt.subplots(n_datasets, 1, figsize=(14, 4 * n_datasets), squeeze=False)

    for i, dataset in enumerate(datasets):
        ax = axes[i, 0]
        ds_data = pivot_data[pivot_data["dataset"] == dataset]
        pivot = ds_data.pivot(index="gene", columns="celltype_harmonized", values="pct_expr")
        # Reorder genes to match config order
        gene_order_ds = [g for g in gene_order if g in pivot.index]
        pivot = pivot.reindex(gene_order_ds)

        sns.heatmap(
            pivot,
            ax=ax,
            cmap="viridis",
            vmin=0,
            vmax=pivot.max().max() if pivot.max().max() > 0 else 1,
            linewidths=0.5,
            linecolor="gray",
            annot=False,
            cbar_kws={"label": "pct_expr (SS)"},
        )
        ax.set_title(f"{dataset} — pct_expr (SS disease, or all if SS absent)", fontsize=10)
        ax.set_xlabel("")
        ax.set_ylabel("Gene", fontsize=9)
        ax.tick_params(axis="x", rotation=45, labelsize=8)
        ax.tick_params(axis="y", labelsize=8)

    fig.suptitle("L3-1: Target gene localization — pct expressing cells by celltype", y=1.01, fontsize=12)
    plt.tight_layout()
    fig.savefig(out_path.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out_path.with_suffix(".png"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_path.with_suffix('.pdf')} and .png", flush=True)


def main():
    OUT_TABLES.mkdir(parents=True, exist_ok=True)
    OUT_FIGURES.mkdir(parents=True, exist_ok=True)

    # Load target genes from config
    target_genes = load_target_genes(CONFIG_PATH)
    # Add control genes for verification (will be removed from main output after verification)
    all_genes = target_genes + [g for g in CTRL_GENES if g not in target_genes]
    print(f"Target genes ({len(target_genes)}): {target_genes}", flush=True)
    print(f"Control genes for verification: {CTRL_GENES}", flush=True)

    all_dfs = []
    for dataset_name, h5ad_path in DATASET_PATHS.items():
        print(f"\n--- Loading {dataset_name} from {h5ad_path} ---", flush=True)
        adata = ad.read_h5ad(h5ad_path)
        print(f"  Shape: {adata.shape}, obs cols: {list(adata.obs.columns)}", flush=True)
        print(f"  disease values: {adata.obs['disease'].unique().tolist()}", flush=True)
        print(f"  celltype_harmonized: {sorted(adata.obs['celltype_harmonized'].unique().tolist())}", flush=True)

        df = compute_localization(adata, all_genes, dataset_name)
        all_dfs.append(df)
        print(f"  Computed {len(df)} rows for {dataset_name}", flush=True)

    summary_all = pd.concat(all_dfs, ignore_index=True)
    print(f"\nTotal rows (including control genes): {len(summary_all)}", flush=True)

    # Verify controls
    print("\n--- VERIFICATION ---", flush=True)
    verify_ok = verify_controls(summary_all)
    print(f"Verification result: {'ALL PASS' if verify_ok else 'ISSUES FOUND'}", flush=True)

    # Main output table: target genes only (controls were for verification only)
    summary = summary_all[summary_all["gene"].isin(target_genes)].copy()
    print(f"\nFinal table (target genes only): {len(summary)} rows", flush=True)

    # Emit required columns
    out_cols = ["dataset", "gene", "celltype_harmonized", "disease", "n_cells", "pct_expr", "mean_expr", "detectability"]
    summary = summary[out_cols].sort_values(["dataset", "gene", "celltype_harmonized", "disease"]).reset_index(drop=True)

    out_table = OUT_TABLES / "01_target_localization.tsv"
    summary.to_csv(out_table, sep="\t", index=False)
    print(f"Wrote {out_table}", flush=True)

    # Heatmap
    out_fig = OUT_FIGURES / "01_localization_heatmap"
    plot_heatmap(summary_all, out_fig)

    # Print key results for provenance
    print("\n--- KEY RESULTS (for provenance) ---", flush=True)
    for gene in ["CD40", "STAT4"]:
        gene_data = summary[summary["gene"] == gene].copy()
        if gene_data.empty:
            print(f"  {gene}: not found in target table", flush=True)
            continue
        # Top celltype by pct_expr across all datasets (SS disease preferred)
        ss_gene = gene_data[gene_data["disease"] == "SS"]
        if ss_gene.empty:
            ss_gene = gene_data
        top_row = ss_gene.sort_values("pct_expr", ascending=False).iloc[0]
        print(f"  {gene} top: dataset={top_row['dataset']}, celltype={top_row['celltype_harmonized']}, disease={top_row['disease']}, pct_expr={top_row['pct_expr']:.4f}, mean_expr={top_row['mean_expr']:.4f}", flush=True)

    print("\nDone.", flush=True)
    return 0 if verify_ok else 1


if __name__ == "__main__":
    sys.exit(main())
