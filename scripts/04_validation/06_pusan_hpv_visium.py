#!/usr/bin/env python3
"""Pusan HPV-stratified Visium analysis (GSE281978) — HLA-E + Tier-1 validation.

Inputs:
  data/spatial/GSE281978/GSM8633891..GSM8633896_*_filtered_feature_bc_matrix.h5
    6 samples: HPV- PT1/PT2/LNMT1/LNMT2 ; HPV+ PT3/LNMT3  (per sample_map below)
Outputs:
  results/tables/pusan_hpv_tier1_expression.tsv   (gene × sample × HPV × tissue site)
  results/tables/pusan_hpv_tier1_summary.tsv      (pooled HPV+/- mean % expressing)
  figure: results/figures/SFig7_pusan_hpv_visium.{pdf,png,meta.json}
"""
from __future__ import annotations
import os, sys, glob, json
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import matplotlib as mpl

os.chdir(os.environ.get("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
sc.settings.verbosity = 1

GSM_DIR = "data/spatial/GSE281978"
OUT_TABLE   = "results/tables/pusan_hpv_tier1_expression.tsv"
OUT_SUMMARY = "results/tables/pusan_hpv_tier1_summary.tsv"
OUT_FIG_BASE = "results/figures/SFig7_pusan_hpv_visium"

# Per-title mapping from GSE281978 sample metadata (NCBI GEO)
SAMPLE_MAP = {
    "GSM8633891": {"title": "HPV- PT2",   "hpv": "HPV-", "site": "PT"},
    "GSM8633892": {"title": "HPV- LNMT2", "hpv": "HPV-", "site": "LNMT"},
    "GSM8633893": {"title": "HPV+ PT3",   "hpv": "HPV+", "site": "PT"},
    "GSM8633894": {"title": "HPV+ LNMT3", "hpv": "HPV+", "site": "LNMT"},
    "GSM8633895": {"title": "HPV- PT1",   "hpv": "HPV-", "site": "PT"},
    "GSM8633896": {"title": "HPV- LNMT1", "hpv": "HPV-", "site": "LNMT"},
}
TIER1  = ["AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7"]
TIER2  = ["HLA-DRB5","ALDH2"]
CTRL   = ["HLA-DRA","TXNRD1","EGFR"]
GENES  = TIER1 + TIER2 + CTRL

rows = []
for h5 in sorted(glob.glob(os.path.join(GSM_DIR, "*_filtered_feature_bc_matrix.h5"))):
    gsm = os.path.basename(h5).split("_")[0]
    meta = SAMPLE_MAP.get(gsm, {"title": gsm, "hpv": "?", "site": "?"})
    print(f"\n=== {gsm}  {meta['title']}  ({meta['hpv']}/{meta['site']}) ===")
    try:
        adata = sc.read_10x_h5(h5)
    except Exception as e:
        print(f"  read err: {e}"); continue
    adata.var_names_make_unique()
    n_spots = adata.n_obs
    print(f"  spots={n_spots}  genes={adata.n_vars}")

    # log-normalize per spot (CP10K + log1p)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    g_hit = [g for g in GENES if g in adata.var_names]
    if not g_hit:
        print("  no target genes in var_names; skipping"); continue
    X = adata[:, g_hit].X
    if hasattr(X, "toarray"):
        mean_expr = np.asarray(X.mean(axis=0)).flatten()
        pct_expr = np.asarray((X > 0).sum(axis=0)).flatten() / n_spots
    else:
        mean_expr = X.mean(axis=0)
        pct_expr = (X > 0).mean(axis=0)
    for gi, g in enumerate(g_hit):
        rows.append({
            "gene": g, "gsm": gsm, "sample_title": meta["title"],
            "hpv_status": meta["hpv"], "tissue_site": meta["site"],
            "n_spots": n_spots,
            "mean_expr": float(mean_expr[gi]),
            "pct_expr": float(pct_expr[gi])})

df = pd.DataFrame(rows)
os.makedirs("results/tables", exist_ok=True)
df.to_csv(OUT_TABLE, sep="\t", index=False)
print(f"\nWrote {OUT_TABLE} ({len(df)} rows)")

# Pool HPV+ vs HPV- across samples (weighted by n_spots)
def wmean(grp, col):
    w = grp["n_spots"].values
    return float(np.sum(grp[col].values * w) / np.sum(w))
summary = df.groupby(["gene","hpv_status"]).apply(
    lambda grp: pd.Series({
        "n_samples": grp.shape[0],
        "n_spots_total": int(grp["n_spots"].sum()),
        "mean_expr_pooled": wmean(grp, "mean_expr"),
        "pct_expr_pooled": wmean(grp, "pct_expr")})).reset_index()
summary.to_csv(OUT_SUMMARY, sep="\t", index=False)
print(f"Wrote {OUT_SUMMARY} ({len(summary)} rows)")

# ============ SFig7 ============
# a: heatmap per-sample % expr of Tier-1 + HLA-E
# b: pooled HPV+/- % expr bars for Tier-1 + Tier-2
# c: HLA-E per-sample mean expr (bar)

fig = plt.figure(figsize=(18/2.54, 14/2.54), dpi=300)
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1])

# --- Panel a: gene × sample pct heatmap ---
ax1 = fig.add_subplot(gs[0, :])
mat_g = [g for g in GENES if g in df["gene"].values]
samples_ord = df[["sample_title","hpv_status","site"]].drop_duplicates().sort_values(
    ["hpv_status","site","sample_title"])["sample_title"].tolist() if "site" in df else \
    df["sample_title"].drop_duplicates().tolist()
samples_ord = df[["sample_title","hpv_status","tissue_site"]].drop_duplicates().sort_values(
    ["hpv_status","tissue_site","sample_title"])["sample_title"].tolist()
piv = df.pivot_table(index="gene", columns="sample_title", values="pct_expr")
piv = piv.reindex(index=mat_g, columns=samples_ord)
im = ax1.imshow(piv.values, aspect="auto", cmap="magma", vmin=0, vmax=piv.values.max())
ax1.set_xticks(range(len(samples_ord)))
ax1.set_xticklabels(samples_ord, rotation=30, ha="right", fontsize=6)
ax1.set_yticks(range(len(mat_g)))
ax1.set_yticklabels(mat_g, fontsize=6, fontweight="bold")
for side in ["top","right","bottom","left"]: ax1.spines[side].set_linewidth(0.3)
cb = fig.colorbar(im, ax=ax1, shrink=0.6, pad=0.02)
cb.ax.tick_params(labelsize=5); cb.set_label("% spots expressing", fontsize=6)
ax1.set_title("a   Per-sample % Visium spots expressing each Tier-1+2 gene",
              fontsize=8, fontweight="bold", loc="left", pad=6)

# --- Panel b: pooled HPV+ vs HPV- % for Tier-1+2 ---
ax2 = fig.add_subplot(gs[1, 0])
sub = summary[summary["gene"].isin(TIER1 + TIER2)].copy()
sub["hpv_status"] = pd.Categorical(sub["hpv_status"], ["HPV-","HPV+"])
sub["gene"] = pd.Categorical(sub["gene"], TIER1 + TIER2)
sub = sub.sort_values(["gene","hpv_status"])
x = np.arange(len(TIER1 + TIER2))
w = 0.38
neg = sub[sub["hpv_status"] == "HPV-"].set_index("gene").reindex(TIER1 + TIER2)
pos = sub[sub["hpv_status"] == "HPV+"].set_index("gene").reindex(TIER1 + TIER2)
ax2.bar(x - w/2, neg["pct_expr_pooled"]*100, w, label="HPV-",
        color="#0072B5", edgecolor="#333", linewidth=0.3)
ax2.bar(x + w/2, pos["pct_expr_pooled"]*100, w, label="HPV+",
        color="#BC3C29", edgecolor="#333", linewidth=0.3)
ax2.set_xticks(x); ax2.set_xticklabels(TIER1 + TIER2, rotation=35, ha="right",
                                       fontsize=6, fontweight="bold")
ax2.set_ylabel("% Visium spots expressing (pooled)", fontsize=6)
ax2.legend(fontsize=5, frameon=False, loc="upper right")
ax2.tick_params(axis="y", labelsize=5)
for side in ["top","right"]: ax2.spines[side].set_visible(False)
for side in ["left","bottom"]: ax2.spines[side].set_linewidth(0.3)
ax2.set_title("b   HPV− vs HPV+ pooled % spots (Tier-1+2)",
              fontsize=8, fontweight="bold", loc="left", pad=6)

# --- Panel c: HLA-E per-sample mean expr ---
ax3 = fig.add_subplot(gs[1, 1])
hle = df[df["gene"] == "HLA-E"].set_index("sample_title").reindex(samples_ord)
colors = ["#0072B5" if h == "HPV-" else "#BC3C29" for h in hle["hpv_status"]]
ax3.bar(range(len(hle)), hle["mean_expr"], color=colors,
        edgecolor="#333", linewidth=0.3)
ax3.set_xticks(range(len(hle)))
ax3.set_xticklabels(hle.index, rotation=30, ha="right", fontsize=6)
ax3.set_ylabel("HLA-E mean log1p(CP10K)", fontsize=6)
ax3.tick_params(axis="y", labelsize=5)
for side in ["top","right"]: ax3.spines[side].set_visible(False)
for side in ["left","bottom"]: ax3.spines[side].set_linewidth(0.3)
ax3.set_title("c   HLA-E mean expression per sample",
              fontsize=8, fontweight="bold", loc="left", pad=6)

plt.tight_layout(pad=0.3)
os.makedirs("results/figures", exist_ok=True)
fig.savefig(OUT_FIG_BASE + ".pdf", dpi=300, bbox_inches="tight")
fig.savefig(OUT_FIG_BASE + ".png", dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"Saved {OUT_FIG_BASE}.pdf/.png")

# Meta
import datetime as dt
meta = {
    "saved_at": dt.datetime.now().isoformat(),
    "title": "Supplementary Figure 7. Independent Visium validation of Tier-1 localization in HPV-stratified HNSCC (GSE281978).",
    "panels": {
        "a": "Per-sample % Visium spots expressing each Tier-1+2 gene (6 samples: 3 HPV- + 3 HPV+; PT + LNMT)",
        "b": "Pooled HPV- vs HPV+ % spots expressing — cross-dataset concordance check with GSE234933 / Fig. 3b",
        "c": "HLA-E per-sample mean expression (log1p CP10K); red bars = HPV+, blue = HPV-"},
    "dataset": "GSE281978 (Pusan National University, HPV-stratified HNSCC Visium, 2024)",
    "n_samples": 6, "n_HPV_neg": 4, "n_HPV_pos": 2,
    "tissue_sites": ["PT (primary tumor)", "LNMT (lymph-node metastasis)"],
    "source_script": "scripts/04_validation/06_pusan_hpv_visium.py",
    "source_data": [OUT_TABLE, OUT_SUMMARY],
}
with open(OUT_FIG_BASE + ".meta.json", "w") as f:
    json.dump(meta, f, indent=2)

print("\n=== DONE ===")
print(summary.to_string(index=False))
