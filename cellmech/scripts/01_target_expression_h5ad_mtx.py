#!/usr/bin/env python3
"""
Target-gene cell-type localization for SS cell-mechanism datasets.

This is adapted from the reusable scRNA localization pattern in
periodontistMR/POSTNatlas: load a public single-cell object, find a small
target-gene panel, and summarize mean expression plus percent-expressing by
cell type and disease group.

Edit only `cellmech/config/target_genes.json` to change genes or datasets.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Iterable

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.io import mmread
from scipy import sparse


ROOT = Path("/mnt/data3t/ss综合征")
DEFAULT_CONFIG = ROOT / "cellmech/config/target_genes.json"
OUT_TABLES = ROOT / "cellmech/results/tables"
OUT_FIGURES = ROOT / "cellmech/results/figures"


def read_config(path: Path) -> dict:
    with path.open() as f:
        cfg = json.load(f)
    return cfg


def unique_genes(cfg: dict) -> list[str]:
    genes: list[str] = []
    for key in ("primary_targets", "ifn_hubs", "interaction_context"):
        genes.extend(cfg.get(key, []))
    seen = set()
    out = []
    for g in genes:
        gu = str(g).strip().upper()
        if gu and gu not in seen:
            seen.add(gu)
            out.append(gu)
    return out


def gene_category(gene: str, cfg: dict) -> str:
    g = gene.upper()
    for key, label in [
        ("primary_targets", "primary_target"),
        ("ifn_hubs", "ifn_hub"),
        ("interaction_context", "interaction_context"),
    ]:
        if g in {x.upper() for x in cfg.get(key, [])}:
            return label
    return "other"


def clean_series(x: pd.Series, fallback: str) -> pd.Series:
    y = x.astype("string").fillna(fallback).replace({"nan": fallback, "NA": fallback, "": fallback})
    return y.astype(str)


def sparse_to_dense_small(x):
    if sparse.issparse(x):
        return x.toarray()
    return np.asarray(x)


def summarize_matrix(
    expr_gene_by_cell,
    genes: list[str],
    meta: pd.DataFrame,
    dataset: str,
    cell_type_col: str,
    disease_col: str | None,
    sample_col: str | None,
    category_by_gene: dict[str, str],
    assay_note: str,
) -> pd.DataFrame:
    if sparse.issparse(expr_gene_by_cell):
        expr = expr_gene_by_cell.tocsr()
    else:
        expr = np.asarray(expr_gene_by_cell)

    meta = meta.copy()
    meta["cell_type"] = clean_series(meta[cell_type_col], "unknown") if cell_type_col in meta else "unknown"
    meta["disease"] = clean_series(meta[disease_col], "all") if disease_col and disease_col in meta else "all"
    meta["sample"] = clean_series(meta[sample_col], "unknown") if sample_col and sample_col in meta else "unknown"

    groups = meta[["cell_type", "disease"]].drop_duplicates().itertuples(index=False, name=None)
    rows = []
    for cell_type, disease in groups:
        idx = np.where((meta["cell_type"].values == cell_type) & (meta["disease"].values == disease))[0]
        if len(idx) == 0:
            continue
        sub = expr[:, idx]
        if sparse.issparse(sub):
            mean = np.asarray(sub.mean(axis=1)).ravel()
            pct = np.asarray((sub > 0).mean(axis=1)).ravel()
            med = np.median(sub.toarray(), axis=1)
        else:
            mean = sub.mean(axis=1)
            pct = (sub > 0).mean(axis=1)
            med = np.median(sub, axis=1)
        n_samples = meta.iloc[idx]["sample"].nunique()
        for i, gene in enumerate(genes):
            rows.append({
                "dataset": dataset,
                "gene": gene,
                "category": category_by_gene.get(gene, "other"),
                "cell_type": cell_type,
                "disease": disease,
                "n_cells": int(len(idx)),
                "n_samples": int(n_samples),
                "pct_expr": float(pct[i]),
                "mean_expr": float(mean[i]),
                "median_expr": float(med[i]),
                "assay_note": assay_note,
            })
    return pd.DataFrame(rows)


def load_mtx_dataset(ds: dict, targets: list[str], cfg: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    matrix_path = ROOT / ds["matrix"]
    barcodes_path = ROOT / ds["barcodes"]
    features_path = ROOT / ds["features"]
    meta_path = ROOT / ds["metadata"]

    print(f"[mtx] loading {ds['name']}: {matrix_path}", flush=True)
    features = pd.read_csv(features_path, sep="\t", header=None, compression="infer").iloc[:, 0].astype(str)
    barcodes = pd.read_csv(barcodes_path, sep="\t", header=None, compression="infer").iloc[:, 0].astype(str)
    meta = pd.read_csv(meta_path)
    if ds.get("barcode_col") in meta.columns:
        meta = meta.set_index(ds["barcode_col"]).loc[barcodes].reset_index()

    feature_upper = features.str.upper()
    gene_to_idx = {g: int(np.where(feature_upper.values == g)[0][0]) for g in targets if (feature_upper.values == g).any()}
    missing = [g for g in targets if g not in gene_to_idx]
    print(f"  genes found {len(gene_to_idx)}/{len(targets)}; missing={missing}", flush=True)
    if not gene_to_idx:
        return pd.DataFrame(), pd.DataFrame({"dataset": ds["name"], "gene": targets, "present": False})

    mat = mmread(str(matrix_path)).tocsc()  # features x cells
    lib_size = np.asarray(mat.sum(axis=0)).ravel()
    lib_size[lib_size <= 0] = 1.0
    found_genes = list(gene_to_idx.keys())
    target_counts = mat[[gene_to_idx[g] for g in found_genes], :].astype(np.float32)
    target_norm = target_counts.multiply(10000.0 / lib_size)
    target_norm.data = np.log1p(target_norm.data)

    cat = {g: gene_category(g, cfg) for g in found_genes}
    summary = summarize_matrix(
        target_norm,
        found_genes,
        meta,
        ds["name"],
        ds.get("cell_type_col", "cell_type"),
        ds.get("disease_col"),
        ds.get("sample_col"),
        cat,
        ds.get("assay_note", "mtx"),
    )
    gene_status = pd.DataFrame({
        "dataset": ds["name"],
        "gene": targets,
        "present": [g in gene_to_idx for g in targets],
        "gene_name_source": "features.tsv",
    })
    return summary, gene_status


def choose_gene_symbols(adata: ad.AnnData, ds: dict) -> pd.Series:
    if ds.get("gene_symbol_col") and ds["gene_symbol_col"] in adata.var.columns:
        return adata.var[ds["gene_symbol_col"]].astype(str)
    for c in ("feature_name", "features", "gene_symbols", "gene_name", "symbol"):
        if c in adata.var.columns:
            vals = adata.var[c].astype(str)
            # Avoid Seurat numeric indices masquerading as var names.
            if vals.str.match(r"^\d+$").mean() < 0.5:
                return vals
    vals = pd.Series(adata.var_names.astype(str), index=adata.var_names)
    if vals.str.match(r"^\d+$").mean() > 0.5 and "features" in adata.var.columns:
        return adata.var["features"].astype(str)
    return vals


def load_h5ad_dataset(ds: dict, targets: list[str], cfg: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    path = ROOT / ds["path"]
    print(f"[h5ad] loading subset {ds['name']}: {path}", flush=True)
    backed = ad.read_h5ad(path, backed="r")
    symbols = choose_gene_symbols(backed, ds)
    symbols_upper = symbols.astype(str).str.upper()
    gene_to_idx = {g: int(np.where(symbols_upper.values == g)[0][0]) for g in targets if (symbols_upper.values == g).any()}
    missing = [g for g in targets if g not in gene_to_idx]
    print(f"  genes found {len(gene_to_idx)}/{len(targets)}; missing={missing}", flush=True)
    if not gene_to_idx:
        backed.file.close()
        return pd.DataFrame(), pd.DataFrame({"dataset": ds["name"], "gene": targets, "present": False})

    found_genes = list(gene_to_idx.keys())
    idx = [gene_to_idx[g] for g in found_genes]
    sub = backed[:, idx].to_memory()
    # to_memory() preserves cells x genes; summarize expects genes x cells.
    expr = sub.X.T
    meta = backed.obs.copy()
    backed.file.close()

    cat = {g: gene_category(g, cfg) for g in found_genes}
    summary = summarize_matrix(
        expr,
        found_genes,
        meta,
        ds["name"],
        ds.get("cell_type_col", "cell_type"),
        ds.get("disease_col"),
        ds.get("sample_col"),
        cat,
        ds.get("assay_note", "h5ad"),
    )
    gene_status = pd.DataFrame({
        "dataset": ds["name"],
        "gene": targets,
        "present": [g in gene_to_idx for g in targets],
        "gene_name_source": ds.get("gene_symbol_col", "auto"),
    })
    return summary, gene_status


def disease_delta(summary: pd.DataFrame) -> pd.DataFrame:
    if summary.empty:
        return summary
    rows = []
    for (dataset, gene, cell_type), d in summary.groupby(["dataset", "gene", "cell_type"], observed=True):
        dd = d.copy()
        labels = dd["disease"].astype(str)
        case_mask = labels.str.contains("pSS|Sjogren|SS\\(|MONDO:0010030", case=False, regex=True)
        ref_mask = labels.str.contains("normal|control|sicca|PATO:0000461", case=False, regex=True)
        if not case_mask.any() or not ref_mask.any():
            continue
        case = dd.loc[case_mask, "mean_expr"].mean()
        ref = dd.loc[ref_mask, "mean_expr"].mean()
        rows.append({
            "dataset": dataset,
            "gene": gene,
            "cell_type": cell_type,
            "case_mean_expr": float(case),
            "reference_mean_expr": float(ref),
            "delta_case_minus_reference": float(case - ref),
        })
    return pd.DataFrame(rows)


def plot_dotplot(summary: pd.DataFrame, cfg: dict, out: Path, top_n_celltypes: int = 18):
    if summary.empty:
        return
    primary_order = unique_genes(cfg)
    # Keep most informative cell types by total target expression and cell count.
    cell_score = (summary.groupby("cell_type", observed=True)
                  .agg(score=("mean_expr", "sum"), cells=("n_cells", "sum"))
                  .sort_values(["score", "cells"], ascending=False))
    keep_ct = set(cell_score.head(top_n_celltypes).index)
    d = summary[summary["cell_type"].isin(keep_ct)].copy()
    d["gene"] = pd.Categorical(d["gene"], categories=[g for g in primary_order if g in set(d["gene"])], ordered=True)
    d["cell_type"] = pd.Categorical(d["cell_type"], categories=list(cell_score.loc[list(keep_ct)].sort_values("score", ascending=False).index), ordered=True)

    n_datasets = d["dataset"].nunique()
    height = max(5.0, 0.35 * d["gene"].nunique() + 1.5)
    width = max(9.0, 0.38 * d["cell_type"].nunique() * min(n_datasets, 3))
    g = sns.relplot(
        data=d,
        x="cell_type",
        y="gene",
        hue="mean_expr",
        size="pct_expr",
        col="dataset",
        col_wrap=1 if n_datasets == 1 else 2,
        palette="viridis",
        sizes=(10, 160),
        height=height,
        aspect=width / height / (1 if n_datasets == 1 else 2),
        facet_kws={"sharex": False, "sharey": True},
    )
    g.set_axis_labels("", "")
    g.set_titles("{col_name}")
    for ax in g.axes.flat:
        ax.tick_params(axis="x", rotation=60, labelsize=7)
        ax.tick_params(axis="y", labelsize=8)
        ax.grid(False)
    g.fig.suptitle("SS Layer-2/3 target genes across salivary-gland cell types", y=1.02, fontsize=11)
    g.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight")
    g.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(g.fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--datasets", nargs="*", help="Optional dataset names to run")
    args = parser.parse_args()

    OUT_TABLES.mkdir(parents=True, exist_ok=True)
    OUT_FIGURES.mkdir(parents=True, exist_ok=True)

    cfg = read_config(args.config)
    targets = unique_genes(cfg)
    print("Targets:", ", ".join(targets), flush=True)

    all_summary = []
    all_status = []
    selected = set(args.datasets or [])
    for ds in cfg.get("datasets", []):
        if selected and ds["name"] not in selected:
            continue
        if ds["kind"] == "mtx":
            summary, status = load_mtx_dataset(ds, targets, cfg)
        elif ds["kind"] == "h5ad":
            summary, status = load_h5ad_dataset(ds, targets, cfg)
        else:
            raise ValueError(f"Unsupported dataset kind: {ds['kind']}")
        if not summary.empty:
            all_summary.append(summary)
        all_status.append(status)

    summary = pd.concat(all_summary, ignore_index=True) if all_summary else pd.DataFrame()
    status = pd.concat(all_status, ignore_index=True) if all_status else pd.DataFrame()
    delta = disease_delta(summary)

    summary_path = OUT_TABLES / "target_gene_celltype_expression.tsv"
    status_path = OUT_TABLES / "target_gene_presence.tsv"
    delta_path = OUT_TABLES / "target_gene_case_reference_delta.tsv"
    summary.to_csv(summary_path, sep="\t", index=False)
    status.to_csv(status_path, sep="\t", index=False)
    delta.to_csv(delta_path, sep="\t", index=False)
    print(f"Wrote {summary_path} ({len(summary)} rows)")
    print(f"Wrote {status_path} ({len(status)} rows)")
    print(f"Wrote {delta_path} ({len(delta)} rows)")

    if not summary.empty:
        plot_dotplot(summary, cfg, OUT_FIGURES / "target_gene_celltype_dotplot")
        print(f"Wrote {OUT_FIGURES / 'target_gene_celltype_dotplot.png'}")
        print(f"Wrote {OUT_FIGURES / 'target_gene_celltype_dotplot.pdf'}")


if __name__ == "__main__":
    main()
