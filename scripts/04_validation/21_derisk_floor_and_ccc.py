#!/usr/bin/env python3
"""
De-risk follow-up:
 (A) FLOOR negative control — restrict anchors AND matched null pool to genes
     detected in >=1% of cells, to test whether tau enrichment is real or an
     artefact of near-zero-expression anchors inflating tau.
 (B) CCC de-risk — from existing LIANA+ ensemble (perio vs normal), pull
     anchor-containing ligand-receptor interactions, quantify disease shift,
     and benchmark anchor L-R prevalence against all L-R-eligible genes.
"""
import scanpy as sc, numpy as np, pandas as pd
from scipy import sparse
np.random.seed(42)

ANCHORS = ["FGF2","AZGP1","BTC","PTK2B","RAB3D","NCR3","SERPIND1","CTRB2",
           "PCYOX1","PILRA","MAPRE1","ECHS1","RBKS","NUDCD3","PTPRJ","PRPSAP1"]
FLOOR = 0.01  # detected in >=1% of cells

# ========== (A) FLOOR negative control ==========
a = sc.read_h5ad("data/scrna/byrd2024_perio_atlas/byrd2024_perio_atlas.h5ad")
a.var_names = a.var["feature_name"].astype(str); a.var_names_make_unique()
X = a.X.tocsr() if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
genes = np.array(a.var_names); gidx={g:i for i,g in enumerate(genes)}
cts = a.obs["cell_type"].astype(str).values; uct=sorted(pd.unique(cts))
n_cells=X.shape[0]
ct_mean=np.zeros((X.shape[1],len(uct)))
for j,ct in enumerate(uct): ct_mean[:,j]=np.asarray(X[cts==ct].mean(axis=0)).ravel()
glob_mean=np.asarray(X.mean(axis=0)).ravel()
det_rate=np.asarray((X>0).mean(axis=0)).ravel()
def tau_row(v):
    vmax=v.max()
    return np.nan if vmax<=0 else np.sum(1-v/vmax)/(len(v)-1)
tau=np.array([tau_row(ct_mean[i]) for i in range(X.shape[1])])

anchor_det = {g:det_rate[gidx[g]] for g in ANCHORS}
keep=[g for g in ANCHORS if anchor_det[g]>=FLOOR]
drop=[g for g in ANCHORS if anchor_det[g]<FLOOR]
print(f"(A) FLOOR={FLOOR}: kept {len(keep)} anchors, dropped {len(drop)} near-zero: {drop}", flush=True)

# null pool restricted to expressed >= floor
pool = np.where(det_rate>=FLOOR)[0]
gm_p,dr_p=glob_mean[pool],det_rate[pool]
qg=np.quantile(gm_p,np.linspace(0,1,11)[1:-1]); qd=np.quantile(dr_p,np.linspace(0,1,11)[1:-1])
binmap={}
for k in pool:
    b=(int(np.searchsorted(qg,glob_mean[k])),int(np.searchsorted(qd,det_rate[k])))
    binmap.setdefault(b,[]).append(k)
ai=[gidx[g] for g in keep]
abins=[(int(np.searchsorted(qg,glob_mean[i])),int(np.searchsorted(qd,det_rate[i]))) for i in ai]
obs=np.nanmean(tau[ai]); N=10000; null=np.empty(N)
for n in range(N):
    null[n]=np.nanmean([tau[np.random.choice(binmap.get(b,pool))] for b in abins])
emp_p=(np.sum(null>=obs)+1)/(N+1)
pd.DataFrame([{"test":"floor_tau_enrichment","floor_det":FLOOR,"n_anchors_kept":len(keep),
  "dropped":";".join(drop),"observed_mean_tau":obs,"null_mean":null.mean(),
  "null_sd":null.std(),"empirical_p":emp_p}]).to_csv(
  "results/tables/derisk_floor_permutation.tsv",sep="\t",index=False)
print(f"    observed mean tau (kept) = {obs:.4f}", flush=True)
print(f"    null mean = {null.mean():.4f} +/- {null.std():.4f}", flush=True)
print(f"    empirical p = {emp_p:.4g}  -> {'REAL specificity' if emp_p<0.05 else 'NOT robust (was inflated)'}", flush=True)

# ========== (B) CCC de-risk from existing LIANA ensembles ==========
print("\n(B) CCC de-risk from LIANA+ ensembles", flush=True)
lp=pd.read_csv("results/tables/liana_byrd_periodontitis_ensemble.tsv",sep="\t")
ln=pd.read_csv("results/tables/liana_byrd_normal_ensemble.tsv",sep="\t")
def lr_genes(df):
    s=set()
    for c in ["ligand_complex","receptor_complex"]:
        for v in df[c].dropna().astype(str):
            for part in v.replace("_","+").split("+"): s.add(part)
    return s
lr_pool = lr_genes(lp)|lr_genes(ln)
anchor_lr=[g for g in ANCHORS if g in lr_pool]
print(f"    L-R-database-eligible anchors: {anchor_lr}", flush=True)
print(f"    NOT L-R-eligible (cannot enter CCC): {[g for g in ANCHORS if g not in lr_pool]}", flush=True)

def anchor_rows(df,g):
    m=(df["ligand_complex"].astype(str).str.contains(rf'\b{g}\b',regex=True,na=False)|
       df["receptor_complex"].astype(str).str.contains(rf'\b{g}\b',regex=True,na=False))
    return df[m]
rows=[]
for g in anchor_lr:
    rp=anchor_rows(lp,g); rn=anchor_rows(ln,g)
    rows.append({"anchor":g,"role":"ligand" if g in lr_genes(lp[lp['ligand_complex'].astype(str).str.contains(rf'\b{g}\b',na=False)]) else "receptor/other",
                 "n_interactions_perio":len(rp),"n_interactions_normal":len(rn),
                 "perio_minus_normal":len(rp)-len(rn),
                 "perio_mean_lr_means":rp["lr_means"].mean() if len(rp) else np.nan,
                 "normal_mean_lr_means":rn["lr_means"].mean() if len(rn) else np.nan})
ccc=pd.DataFrame(rows)
ccc.to_csv("results/tables/derisk_anchor_ccc_shift.tsv",sep="\t",index=False)
print(ccc.to_string(index=False), flush=True)

# background: distribution of per-gene interaction counts among all L-R genes (perio)
allcounts=[]
for g in sorted(lr_pool):
    allcounts.append(len(anchor_rows(lp,g)))
allcounts=np.array(allcounts)
for _,r in ccc.iterrows():
    pct=(allcounts<r["n_interactions_perio"]).mean()*100
    print(f"    {r['anchor']}: {int(r['n_interactions_perio'])} perio interactions = {pct:.0f}th pct among all {len(lr_pool)} L-R genes", flush=True)
print("\nDONE", flush=True)
