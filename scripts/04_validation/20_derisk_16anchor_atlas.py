#!/usr/bin/env python3
"""
De-risking analysis for the repositioned manuscript (v4 plan, codex-passed).
Question: do Alayash's 16 high-coloc anchors show CELL-TYPE-SPECIFIC localization
in the Byrd gingival atlas ABOVE a matched-expression null? (codex R2/R3 negative control)

Outputs (results/tables/ + 20260629/):
  derisk_16anchor_celltype_meanexpr.tsv   16 x celltype mean expr + pct
  derisk_16anchor_tau.tsv                  per-anchor tau specificity + top cell type
  derisk_permutation_summary.tsv           observed vs 10k matched-null mean tau, empirical p
  derisk_perio_direction.tsv               perio vs normal direction in each anchor's top cell type
"""
import scanpy as sc, numpy as np, pandas as pd
from scipy import sparse

np.random.seed(42)
H5 = "data/scrna/byrd2024_perio_atlas/byrd2024_perio_atlas.h5ad"
CT = "cell_type"            # 27 ontology cell types
ANCHORS = ["FGF2","AZGP1","BTC","PTK2B","RAB3D","NCR3","SERPIND1","CTRB2",
           "PCYOX1","PILRA","MAPRE1","ECHS1","RBKS","NUDCD3","PTPRJ","PRPSAP1"]

a = sc.read_h5ad(H5)
# use gene SYMBOLS as var_names
a.var["ensg"] = a.var_names
a.var_names = a.var["feature_name"].astype(str)
a.var_names_make_unique()
print(f"loaded {a.shape}, X is lognorm (max {a.X.max():.2f})", flush=True)

X = a.X.tocsr() if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
genes = np.array(a.var_names)
gidx = {g:i for i,g in enumerate(genes)}
cts = a.obs[CT].astype(str).values
uct = sorted(pd.unique(cts))
print(f"{len(uct)} cell types", flush=True)

# ---- per-cell-type mean expression (lognorm) + detection rate, ALL genes ----
n_cells, n_genes = X.shape
ct_mean = np.zeros((n_genes, len(uct)), dtype=np.float64)
for j,ct in enumerate(uct):
    m = cts==ct
    sub = X[m]
    ct_mean[:,j] = np.asarray(sub.mean(axis=0)).ravel()
glob_mean = np.asarray(X.mean(axis=0)).ravel()
det_rate  = np.asarray((X>0).mean(axis=0)).ravel()

# ---- tau specificity for all genes (only meaningful for expressed genes) ----
def tau_row(v):
    vmax = v.max()
    if vmax<=0: return np.nan
    return np.sum(1 - v/vmax)/(len(v)-1)
tau = np.array([tau_row(ct_mean[i]) for i in range(n_genes)])

# expressed pool: detected in >=10 cells (codex: match on atlas availability)
expressed = det_rate*n_cells >= 10
print(f"expressed genes (>=10 cells): {expressed.sum()}", flush=True)

# ---- anchor tables ----
ai = [gidx[g] for g in ANCHORS]
df_mean = pd.DataFrame(ct_mean[ai], index=ANCHORS, columns=uct)
df_mean.to_csv("results/tables/derisk_16anchor_celltype_meanexpr.tsv", sep="\t")

top_ct = [uct[int(np.argmax(ct_mean[i]))] for i in ai]
df_tau = pd.DataFrame({"gene":ANCHORS, "tau":tau[ai], "top_cell_type":top_ct,
                       "global_mean":glob_mean[ai], "det_rate":det_rate[ai]})
df_tau.to_csv("results/tables/derisk_16anchor_tau.tsv", sep="\t", index=False)
print("\n=== per-anchor tau / top cell type ===", flush=True)
print(df_tau.to_string(index=False), flush=True)

# ---- permutation: matched-expression null on mean tau ----
# match each anchor to genes in same decile of (global_mean, det_rate) among expressed
exp_idx = np.where(expressed)[0]
gm_e, dr_e, tau_e = glob_mean[exp_idx], det_rate[exp_idx], tau[exp_idx]
gm_bin = pd.qcut(gm_e, 10, labels=False, duplicates="drop")
dr_bin = pd.qcut(dr_e, 10, labels=False, duplicates="drop")
bin2pool = {}
for k,(b1,b2) in enumerate(zip(gm_bin,dr_bin)):
    bin2pool.setdefault((b1,b2),[]).append(exp_idx[k])

def bin_of(gi):
    # decile membership for an anchor relative to expressed distribution
    b1 = int(np.searchsorted(np.quantile(gm_e,np.linspace(0,1,11)[1:-1]), glob_mean[gi]))
    b2 = int(np.searchsorted(np.quantile(dr_e,np.linspace(0,1,11)[1:-1]), det_rate[gi]))
    return (b1,b2)
anchor_bins = [bin_of(i) for i in ai]

obs_mean_tau = np.nanmean(tau[ai])
N=10000
null = np.empty(N)
for n in range(N):
    picks=[]
    for b in anchor_bins:
        pool = bin2pool.get(b)
        if not pool:  # fallback: any expressed gene
            pool = exp_idx
        picks.append(np.random.choice(pool))
    null[n] = np.nanmean(tau[picks])
emp_p = (np.sum(null >= obs_mean_tau)+1)/(N+1)
summ = pd.DataFrame([{
    "metric":"mean_tau_specificity", "observed":obs_mean_tau,
    "null_mean":null.mean(), "null_sd":null.std(),
    "empirical_p_greater":emp_p, "n_perm":N,
    "n_anchors":len(ANCHORS), "background":"matched global_mean x det_rate decile, expressed genes"
}])
summ.to_csv("results/tables/derisk_permutation_summary.tsv", sep="\t", index=False)
print("\n=== PERMUTATION (matched-expression null) ===", flush=True)
print(f"observed mean tau = {obs_mean_tau:.4f}", flush=True)
print(f"null mean tau     = {null.mean():.4f} +/- {null.std():.4f}", flush=True)
print(f"empirical p (anchors MORE cell-type-specific than matched) = {emp_p:.4g}", flush=True)

# ---- perio vs normal direction in each anchor's top cell type ----
dis = a.obs["disease"].astype(str).values
rows=[]
for g,ct in zip(ANCHORS, top_ct):
    gi=gidx[g]; col=X[:,gi].toarray().ravel()
    mp = col[(cts==ct)&(dis=="periodontitis")]
    mn = col[(cts==ct)&(dis=="normal")]
    if len(mp)>=10 and len(mn)>=10:
        rows.append({"gene":g,"top_cell_type":ct,"mean_perio":mp.mean(),
                     "mean_normal":mn.mean(),"log_dir":np.sign(mp.mean()-mn.mean()),
                     "n_perio":len(mp),"n_normal":len(mn)})
    else:
        rows.append({"gene":g,"top_cell_type":ct,"mean_perio":np.nan,
                     "mean_normal":np.nan,"log_dir":np.nan,"n_perio":len(mp),"n_normal":len(mn)})
pd.DataFrame(rows).to_csv("results/tables/derisk_perio_direction.tsv", sep="\t", index=False)
print("\n=== perio vs normal in top cell type ===", flush=True)
print(pd.DataFrame(rows).to_string(index=False), flush=True)
print("\nDONE", flush=True)
