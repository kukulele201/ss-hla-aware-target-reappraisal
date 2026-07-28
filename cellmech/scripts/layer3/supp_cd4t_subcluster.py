#!/usr/bin/env python
"""
Supplementary L3 analysis (controller-run, not a plan task):
Verify that CD40LG+ and CXCL13+ CD4_T cells are DISTINCT sub-populations
(division-of-labor within the expanded T-helper compartment), supporting the
L3-4 paradox (donor-level rho=0.825 but single-cell co-expression ~0).

Method: subset CD4_T per dataset -> re-normalize from raw counts (CP10K log1p)
-> HVG/PCA/neighbors/Leiden -> per-cluster CD40LG/CXCL13/marker profile
-> single-cell co-occurrence Fisher OR -> across-cluster anti-correlation.
Read-only on harmonized objects. Datasets with a real CD4_T label: cngb, cxg.
(zen has only coarse 'T', excluded from CD4_T subclustering.)
"""
import os, sys, warnings, numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc
from scipy.stats import fisher_exact, spearmanr
warnings.simplefilter("ignore")
sc.settings.verbosity = 0

OBJS = {
    "cngb": "cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad",
    "cxg":  "cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad",
}
OUTT = "cellmech/results/layer3/tables"
OUTF = "cellmech/results/layer3/figures"
os.makedirs(OUTT, exist_ok=True); os.makedirs(OUTF, exist_ok=True)

# CD4 T-helper subset markers (Tfh / Tph / Treg / naive-CM / cytotoxic / Th1)
MARKERS = ["CD40LG", "CXCL13",                       # the two of interest
           "CXCR5", "PDCD1", "ICOS", "BCL6", "TOX2", "TOX", "IL21", "MAF",  # Tfh/Tph
           "CCL5", "GZMA", "GZMK", "NKG7",           # cytotoxic/effector
           "FOXP3", "IL2RA", "CTLA4",                # Treg
           "CCR7", "SELL", "TCF7", "IL7R",           # naive / central memory
           "IFNG", "TBX21"]                          # Th1

def cluster_label(row):
    """Heuristic identity from marker pct (row = pct dict)."""
    g = lambda k: row.get(k, 0.0)
    if g("FOXP3") > 15 or (g("FOXP3") > 8 and g("IL2RA") > 15): return "Treg"
    tfh = g("CXCR5") > 10 and (g("PDCD1") > 15 or g("ICOS") > 20)
    tph = g("PDCD1") > 20 and g("CXCR5") < 8
    if g("CXCL13") > 8 and (tfh or tph): return "CXCL13hi Tfh/Tph"
    if tfh: return "Tfh-like (CXCR5+)"
    if tph: return "Tph-like (PD1+CXCR5-)"
    if g("GZMK") > 20 or g("GZMA") > 20 or g("NKG7") > 20: return "cytotoxic CD4"
    if g("CCR7") > 30 or g("TCF7") > 30 or g("SELL") > 30: return "naive/CM"
    if g("IFNG") > 10 or g("TBX21") > 10: return "Th1-like"
    return "other/effector-memory"

prof_rows, stat_rows = [], []

for tag, f in OBJS.items():
    a = sc.read_h5ad(f)
    a = a[a.obs["celltype_harmonized"].astype(str) == "CD4_T"].copy()
    if a.n_obs < 100:
        print(f"[{tag}] CD4_T n={a.n_obs} too small, skip"); continue
    # fresh normalization from raw counts
    a.X = a.layers["counts"].copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    a.layers["lognorm"] = a.X.copy()
    present = [g for g in MARKERS if g in a.var_names]
    # clustering pipeline
    sc.pp.highly_variable_genes(a, n_top_genes=2000)
    a.raw = a
    ah = a[:, a.var.highly_variable].copy()
    sc.pp.scale(ah, max_value=10)
    sc.tl.pca(ah, n_comps=min(30, ah.n_obs - 1, ah.n_vars - 1), random_state=0)
    sc.pp.neighbors(ah, n_neighbors=15, random_state=0)
    try:
        sc.tl.leiden(ah, resolution=0.6, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    except Exception:
        sc.tl.leiden(ah, resolution=0.6, random_state=0)
    sc.tl.umap(ah, random_state=0)
    a.obs["subcluster"] = ah.obs["leiden"].values
    a.obsm["X_umap"] = ah.obsm["X_umap"]

    # per-cell positivity (lognorm > 0) on markers
    def vec(g):
        i = a.var_names.get_loc(g); x = a.layers["lognorm"][:, i]
        return np.asarray(x.todense()).ravel() if sp.issparse(x) else np.asarray(x).ravel()
    pos = {g: (vec(g) > 0) for g in present}
    disease = a.obs["disease"].astype(str).values
    ss = np.isin(disease, ["SS"])

    # ---- single-cell co-occurrence Fisher OR (CD40LG x CXCL13) ----
    for scope, mask in [("all_CD4T", np.ones(a.n_obs, bool)), ("SS_only", ss)]:
        if mask.sum() < 50: continue
        L, C = pos["CD40LG"][mask], pos["CXCL13"][mask]
        n11 = int((L & C).sum()); n10 = int((L & ~C).sum())
        n01 = int((~L & C).sum()); n00 = int((~L & ~C).sum())
        tbl = [[n11, n10], [n01, n00]]
        try: orr, pf = fisher_exact(tbl)
        except Exception: orr, pf = np.nan, np.nan
        rho, prho = spearmanr(L.astype(int), C.astype(int))
        pL = L.mean(); pC = C.mean()
        exp_double = pL * pC * mask.sum()   # expected double+ if independent
        stat_rows.append(dict(dataset=tag, scope=scope, n_cells=int(mask.sum()),
            pct_CD40LG=round(100*pL,2), pct_CXCL13=round(100*pC,2),
            n_double_pos=n11, exp_double_pos_if_indep=round(exp_double,1),
            fisher_OR=round(orr,3), fisher_p=f"{pf:.2e}",
            spearman_rho=round(rho,3), spearman_p=f"{prho:.2e}",
            interpretation=("mutually_exclusive" if (orr<1 and pf<0.05)
                            else "independent" if pf>=0.05 else "co-enriched")))

    # ---- per-cluster marker profile ----
    clusters = sorted(a.obs["subcluster"].unique(), key=lambda x:int(x))
    clu_pct = {}
    for cl in clusters:
        m = (a.obs["subcluster"].values == cl)
        row = {g: round(100*pos[g][m].mean(),1) for g in present}
        clu_pct[cl] = row
        lab = cluster_label(row)
        prof_rows.append(dict(dataset=tag, subcluster=cl, n_cells=int(m.sum()),
            pct_SS=round(100*ss[m].mean(),1), identity=lab, **{f"pct_{g}":row[g] for g in present}))

    # across-cluster anti-correlation of CD40LG vs CXCL13
    xs = np.array([clu_pct[cl]["CD40LG"] for cl in clusters])
    ys = np.array([clu_pct[cl]["CXCL13"] for cl in clusters])
    if len(clusters) >= 3:
        crho, cp = spearmanr(xs, ys)
        stat_rows.append(dict(dataset=tag, scope="across_clusters", n_cells=len(clusters),
            pct_CD40LG=round(xs.mean(),2), pct_CXCL13=round(ys.mean(),2),
            n_double_pos=-1, exp_double_pos_if_indep=-1,
            fisher_OR=np.nan, fisher_p="",
            spearman_rho=round(crho,3), spearman_p=f"{cp:.2e}",
            interpretation=f"cluster-level CD40LG-vs-CXCL13 pct corr (n_clusters={len(clusters)})"))

    # ---- figure ----
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        sc.settings.figdir = OUTF
        for col, fn in [("subcluster", None), ("CD40LG", None), ("CXCL13", None)]:
            pass
        fig = sc.pl.umap(a, color=["subcluster","CD40LG","CXCL13"], ncols=3,
                         show=False, return_fig=True, cmap="viridis")
        fig.savefig(f"{OUTF}/supp_cd4t_umap_{tag}.pdf", bbox_inches="tight"); plt.close(fig)
        dp = [g for g in ["CD40LG","CXCL13","CXCR5","PDCD1","ICOS","BCL6","IL21",
                          "TOX2","FOXP3","GZMK","CCR7","TCF7","IFNG"] if g in present]
        fig2 = sc.pl.dotplot(a, dp, groupby="subcluster", show=False, return_fig=True)
        fig2.savefig(f"{OUTF}/supp_cd4t_dotplot_{tag}.pdf", bbox_inches="tight")
    except Exception as e:
        print(f"[{tag}] figure warn: {e}")
    print(f"[{tag}] CD4_T n={a.n_obs}, {len(clusters)} subclusters done")

pd.DataFrame(stat_rows).to_csv(f"{OUTT}/supp_cd4t_coexpr_stats.tsv", sep="\t", index=False)
pd.DataFrame(prof_rows).to_csv(f"{OUTT}/supp_cd4t_cluster_profile.tsv", sep="\t", index=False)
print("\n=== CO-OCCURRENCE STATS ===")
print(pd.DataFrame(stat_rows).to_string(index=False))
print(f"\nWrote {OUTT}/supp_cd4t_coexpr_stats.tsv and supp_cd4t_cluster_profile.tsv")
