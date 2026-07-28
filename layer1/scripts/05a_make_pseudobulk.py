#!/usr/bin/env python3
import os
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse

ROOT = "/mnt/data3t/ss综合征"
OUTDIR = os.path.join(ROOT, "layer1", "data", "processed")
os.makedirs(OUTDIR, exist_ok=True)

DATASETS = {
    "cngb": os.path.join(ROOT, "cellmech", "results", "layer3", "objects", "cngb10884425_harmonized.h5ad"),
    "cxg": os.path.join(ROOT, "cellmech", "results", "layer3", "objects", "cxg_gzmk_harmonized.h5ad"),
}

def gene_symbols(a):
    if "gene_symbol" in a.var.columns:
        s = a.var["gene_symbol"].astype(str).to_numpy()
    elif "features" in a.var.columns:
        s = a.var["features"].astype(str).to_numpy()
    else:
        s = a.var_names.astype(str).to_numpy()
    s = np.where((s == "") | pd.isna(s), a.var_names.astype(str).to_numpy(), s)
    return s

def lineage(celltype):
    x = str(celltype)
    if "B" in x and "Plasma" not in x:
        return "B"
    if "Plasma" in x:
        return "Plasma"
    if "CD4_T" in x or "CD8_T" in x or x.endswith("_T"):
        return "T"
    if "Macrophage" in x or "Mono" in x or "Dendritic" in x or "Myeloid" in x:
        return "Myeloid"
    if "Endothelial" in x:
        return "Endo"
    if "Fibroblast" in x:
        return "Fib"
    if "Acinar" in x or "Ductal" in x or "Epithelial" in x:
        return "Epi"
    return "Other"

all_pb = []
all_traits = []
for name, path in DATASETS.items():
    a = ad.read_h5ad(path)
    X = a.layers["counts"] if "counts" in a.layers else a.X
    if not sparse.issparse(X):
        X = sparse.csr_matrix(X)
    obs = a.obs.copy()
    sample_col = "sample_id" if "sample_id" in obs.columns else "donor_id"
    if name == "cxg" and "donor_id" in obs.columns:
        sample_col = "donor_id"
    disease = obs["disease"].astype(str).replace({"SS": "pSS", "Control": "control"})
    obs["_sample"] = obs[sample_col].astype(str)
    obs["_disease"] = disease
    obs["_lineage"] = obs["celltype_harmonized"].map(lineage)
    symbols = gene_symbols(a)
    for sample, idx in obs.groupby("_sample", observed=False).indices.items():
        idx = np.asarray(idx)
        counts = np.asarray(X[idx, :].sum(axis=0)).ravel()
        df = pd.DataFrame({"gene": symbols, "count": counts})
        df = df.groupby("gene", observed=False)["count"].sum()
        sample_id = f"{name}__{sample}"
        df.name = sample_id
        all_pb.append(df)
        sub = obs.iloc[idx]
        lin = sub["_lineage"].value_counts(normalize=True)
        row = {
            "sample_id": sample_id,
            "donor_id": sample_id,
            "dataset": name,
            "disease": sub["_disease"].mode().iloc[0],
            "is_pSS": int(sub["_disease"].mode().iloc[0] == "pSS"),
            "n_cells": len(sub),
        }
        for ct in ["B", "T", "Myeloid", "Plasma", "Endo", "Fib", "Epi"]:
            row[f"frac_{ct}"] = float(lin.get(ct, 0.0))
        row["infiltration_score"] = row["frac_B"] + row["frac_T"] + row["frac_Myeloid"] + row["frac_Plasma"]
        all_traits.append(row)

counts = pd.concat(all_pb, axis=1).fillna(0)
lib = counts.sum(axis=0)
logcpm = np.log1p(counts.divide(lib, axis=1) * 1e6)
logcpm.insert(0, "gene", logcpm.index)
logcpm.to_csv(os.path.join(OUTDIR, "pseudobulk_cngb_cxg.tsv"), sep="\t", index=False)
traits = pd.DataFrame(all_traits).sort_values("sample_id")
traits.to_csv(os.path.join(OUTDIR, "pseudobulk_cngb_cxg_traits.tsv"), sep="\t", index=False)
assert traits.shape[0] == 41, traits.shape
print("wrote pseudobulk", logcpm.shape, traits.shape)
