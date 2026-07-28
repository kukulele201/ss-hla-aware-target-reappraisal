#!/usr/bin/env python3
"""
User hypothesis test: restrict to IMMUNE cell subset, ask whether the Alayash 16
anchors show cell-type-SPECIFIC localization WITHIN immune cells (above matched null).
Pre-specified single test (immune compartment), not iterative slicing.
Byrd gingival atlas (has disease state). Outputs -> results/tables/.
"""
import scanpy as sc, numpy as np, pandas as pd
from scipy import sparse
np.random.seed(42)
ANCH=["FGF2","AZGP1","BTC","PTK2B","RAB3D","NCR3","SERPIND1","CTRB2","PCYOX1",
      "PILRA","MAPRE1","ECHS1","RBKS","NUDCD3","PTPRJ","PRPSAP1"]
IMMUNE={"helper T cell","T cell","mast cell","B cell","conventional dendritic cell",
        "macrophage","neutrophil","mucosal invariant T cell","gamma-delta T cell",
        "natural killer cell","mature NK T cell","regulatory T cell","T-helper 17 cell",
        "plasmacytoid dendritic cell","Langerhans cell","plasma cell"}
FLOOR=0.01
a=sc.read_h5ad("data/scrna/byrd2024_perio_atlas/byrd2024_perio_atlas.h5ad")
a.var_names=a.var["feature_name"].astype(str); a.var_names_make_unique()
ct=a.obs["cell_type"].astype(str).values
mask=np.isin(ct,list(IMMUNE))
a=a[mask].copy(); ct=ct[mask]
print(f"immune cells: {a.n_obs}  subtypes: {len(set(ct))}", flush=True)
X=a.X.tocsr() if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
genes=np.array(a.var_names); gidx={g:i for i,g in enumerate(genes)}
uct=sorted(set(ct))
ct_mean=np.zeros((X.shape[1],len(uct)))
for j,c in enumerate(uct): ct_mean[:,j]=np.asarray(X[ct==c].mean(axis=0)).ravel()
glob=np.asarray(X.mean(axis=0)).ravel(); det=np.asarray((X>0).mean(axis=0)).ravel()
def tau(v):
    m=v.max(); return np.nan if m<=0 else np.sum(1-v/m)/(len(v)-1)
T=np.array([tau(ct_mean[i]) for i in range(X.shape[1])])
present=[g for g in ANCH if g in gidx]
ai=[gidx[g] for g in present]
top=[uct[int(np.argmax(ct_mean[i]))] for i in ai]
df=pd.DataFrame({"gene":present,"tau_immune":T[ai],"top_immune_subtype":top,
                 "global_mean_immune":glob[ai],"det_rate_immune":det[ai]})
df.to_csv("results/tables/derisk_immune_subset_tau.tsv",sep="\t",index=False)
print("\n=== per-anchor tau WITHIN immune compartment ===",flush=True)
print(df.to_string(index=False),flush=True)

def perm(idx_keep,floor):
    pool=np.where(det>=floor)[0]
    qg=np.quantile(glob[pool],np.linspace(0,1,11)[1:-1]); qd=np.quantile(det[pool],np.linspace(0,1,11)[1:-1])
    binof=lambda i:(int(np.searchsorted(qg,glob[i])),int(np.searchsorted(qd,det[i])))
    b2i={}
    for k in pool: b2i.setdefault(binof(k),[]).append(k)
    keep=[i for i in idx_keep if det[i]>=floor]
    abins=[binof(i) for i in keep]; obs=np.nanmean(T[keep]); N=10000; nul=np.empty(N)
    for n in range(N): nul[n]=np.nanmean([T[np.random.choice(b2i.get(b,pool))] for b in abins])
    return keep,obs,nul.mean(),nul.std(),(np.sum(nul>=obs)+1)/(N+1)

print("\n=== (1) all present anchors, no floor (within immune) ===",flush=True)
k,o,nm,ns,p=perm(ai,0); print(f"n={len(k)} obs={o:.4f} null={nm:.4f}+/-{ns:.4f} p={p:.4g}",flush=True)
print("\n=== (2) FLOOR det>=1% (within immune) ===",flush=True)
keep,o2,nm2,ns2,p2=perm(ai,FLOOR)
drop=[present[j] for j,i in enumerate(ai) if det[i]<FLOOR]
print(f"kept {len(keep)} dropped near-zero(in immune): {drop}",flush=True)
print(f"obs={o2:.4f} null={nm2:.4f}+/-{ns2:.4f} p={p2:.4g} -> {'REAL immune-subtype specificity' if p2<0.05 else 'NOT robust'}",flush=True)
pd.DataFrame([{"test":"immune_all","n":len(k),"obs_tau":o,"null":nm,"null_sd":ns,"p":p},
             {"test":"immune_floor1pct","n":len(keep),"dropped":";".join(drop),"obs_tau":o2,"null":nm2,"null_sd":ns2,"p":p2}]
            ).to_csv("results/tables/derisk_immune_subset_permutation.tsv",sep="\t",index=False)
print("\nDONE",flush=True)
