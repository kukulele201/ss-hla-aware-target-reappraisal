#!/usr/bin/env python
"""
Supplementary L3 (controller-run, read-only): test the LYMPHOTOXIN arm of the
two-arm TLS model — does LTβ(LTα1β2)→LTBR signaling from lymphocytes to stroma
increase in SS, and does it feed the stromal CCL19/CCL21 chemokine arm?
Mirrors L3-4's audited 'lr_product_fallback' method: donor-level LR product
(ligand mean in source celltype × receptor mean in target celltype), Wilcoxon
SS vs Control, donor is the unit, ≥3 donors/group gate. Uses lognorm .X.
Complex ligand LTα1β2 = geometric mean of LTA & LTB subunits (CellChat convention).
Datasets with donor+disease+stroma: cngb (sample), cxg (donor_id).
"""
import os, warnings, numpy as np, pandas as pd, scipy.sparse as sp
import anndata as ad
from scipy.stats import mannwhitneyu, spearmanr
warnings.simplefilter("ignore")

CFG = {"cngb": ("cellmech/results/layer3/objects/cngb10884425_harmonized.h5ad", "sample"),
       "cxg":  ("cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad", "donor_id")}
OUTT = "cellmech/results/layer3/tables"; os.makedirs(OUTT, exist_ok=True)

LYMPHO = ["CD4_T", "CD8_T", "B", "T"]                         # LTβ producers
STROMA = ["Endothelial", "Fibroblast", "Ductal", "Acinar", "Mural", "Myoepithelial"]
LIG_SUBUNITS = ["LTA", "LTB"]        # LTα1β2 complex
REC = "LTBR"
LIGHT = "TNFSF14"                    # secondary LTBR ligand (LIGHT)
DOWNSTREAM = ["CCL19", "CCL21"]      # stromal chemokine arm

def col(a, g):
    if g not in a.var_names: return None
    i = a.var_names.get_loc(g); x = a.X[:, i]
    return np.asarray(x.todense()).ravel() if sp.issparse(x) else np.asarray(x).ravel()

pair_rows, ds_rows = [], []
for tag, (f, dcol) in CFG.items():
    a = ad.read_h5ad(f)
    ct = a.obs["celltype_harmonized"].astype(str).values
    don = a.obs[dcol].astype(str).values
    dis = a.obs["disease"].astype(str).values
    lta, ltb = col(a, "LTA"), col(a, "LTB")
    ltbr = col(a, REC); light = col(a, LIGHT)
    down = {g: col(a, g) for g in DOWNSTREAM}
    if lta is None or ltb is None or ltbr is None:
        print(f"[{tag}] missing LT genes, skip"); continue
    donors = sorted(set(don))
    dmeta = {d: dis[don == d][0] for d in donors}

    def donor_mean(vec, mask_ct, d):
        m = (don == d) & np.isin(ct, mask_ct)
        return float(vec[m].mean()) if m.sum() >= 10 else np.nan   # ≥10 cells/donor/celltype

    srcs = [c for c in LYMPHO if (np.isin(ct, [c]).sum() > 0)]
    tgts = [c for c in STROMA if (np.isin(ct, [c]).sum() > 0)]

    # per-donor aggregated lymphocyte->stroma LTβ-LTBR signal (for downstream corr)
    donor_ltsig, donor_downstream = {}, {}
    for d in donors:
        Lc = np.sqrt(max(donor_mean(lta, srcs, d), 0) * max(donor_mean(ltb, srcs, d), 0))  # geomean complex
        Rc = donor_mean(ltbr, tgts, d)
        donor_ltsig[d] = Lc * Rc if np.isfinite(Lc) and np.isfinite(Rc) else np.nan
        dv = [donor_mean(down[g], tgts, d) for g in DOWNSTREAM if down[g] is not None]
        donor_downstream[d] = np.nanmean(dv) if len(dv) else np.nan

    # ---- per source->target LR-product Wilcoxon SS vs Ctrl ----
    for s in srcs:
        for t in tgts:
            recs = {}
            for d in donors:
                Lc = np.sqrt(max(donor_mean(lta, [s], d), 0) * max(donor_mean(ltb, [s], d), 0))
                Rc = donor_mean(ltbr, [t], d)
                recs[d] = Lc * Rc if np.isfinite(Lc) and np.isfinite(Rc) else np.nan
            ss = np.array([recs[d] for d in donors if dmeta[d] == "SS" and np.isfinite(recs[d])])
            ct_ = np.array([recs[d] for d in donors if dmeta[d] == "Control" and np.isfinite(recs[d])])
            if len(ss) < 3 or len(ct_) < 3:
                powered = False; p = np.nan; l2 = np.nan
            else:
                powered = True
                try: _, p = mannwhitneyu(ss, ct_, alternative="two-sided")
                except Exception: p = np.nan
                eps = 1e-9; l2 = np.log2((ss.mean()+eps)/(ct_.mean()+eps))
            pair_rows.append(dict(dataset=tag, ligand="LTA_LTB(LTα1β2)", receptor=REC, pathway="LT",
                source_celltype=s, target_celltype=t, n_ss=len(ss), n_ctrl=len(ct_),
                mean_lr_ss=round(float(ss.mean()),8) if len(ss) else np.nan,
                mean_lr_ctrl=round(float(ct_.mean()),8) if len(ct_) else np.nan,
                log2fc_ss_ctrl=round(l2,3) if np.isfinite(l2) else np.nan,
                wilcox_p=round(p,4) if np.isfinite(p) else np.nan, powered=powered,
                evidence_class="descriptive"))

    # ---- dataset-level summary + downstream correlation ----
    pw = [r for r in pair_rows if r["dataset"] == tag and r["powered"]]
    up_sig = [r for r in pw if np.isfinite(r["wilcox_p"]) and r["wilcox_p"] < 0.05 and r["log2fc_ss_ctrl"] > 0]
    up_dir = [r for r in pw if np.isfinite(r["log2fc_ss_ctrl"]) and r["log2fc_ss_ctrl"] > 0]
    # downstream corr: donor LTβ-LTBR signal vs stromal CCL19/21, all donors + SS-only
    dd = [d for d in donors if np.isfinite(donor_ltsig[d]) and np.isfinite(donor_downstream[d])]
    x = np.array([donor_ltsig[d] for d in dd]); y = np.array([donor_downstream[d] for d in dd])
    rho_all = spearmanr(x, y) if len(dd) >= 4 else (np.nan, np.nan)
    ssd = [d for d in dd if dmeta[d] == "SS"]
    xs = np.array([donor_ltsig[d] for d in ssd]); ys = np.array([donor_downstream[d] for d in ssd])
    rho_ss = spearmanr(xs, ys) if len(ssd) >= 4 else (np.nan, np.nan)
    ds_rows.append(dict(dataset=tag, n_powered_pairs=len(pw),
        n_pairs_up_dir=len(up_dir), n_pairs_up_sig_p05=len(up_sig),
        pct_pairs_up_dir=round(100*len(up_dir)/max(len(pw),1),1),
        downstream_corr_all_rho=round(rho_all[0],3) if np.isfinite(rho_all[0]) else np.nan,
        downstream_corr_all_p=f"{rho_all[1]:.3g}" if np.isfinite(rho_all[1]) else "",
        downstream_corr_all_n=len(dd),
        downstream_corr_SS_rho=round(rho_ss[0],3) if np.isfinite(rho_ss[0]) else np.nan,
        downstream_corr_SS_p=f"{rho_ss[1]:.3g}" if np.isfinite(rho_ss[1]) else "",
        downstream_corr_SS_n=len(ssd),
        note="LTβ-LTBR lymphocyte->stroma; downstream=mean stromal CCL19/CCL21"))
    print(f"[{tag}] {len(pw)} powered LTβ-LTBR pairs; {len(up_sig)} sig-up (p<.05); downstream corr all rho={rho_all[0]:.2f}")

pd.DataFrame(pair_rows).to_csv(f"{OUTT}/supp_lt_axis_lr_pairs.tsv", sep="\t", index=False)
pd.DataFrame(ds_rows).to_csv(f"{OUTT}/supp_lt_axis_lr_summary.tsv", sep="\t", index=False)
print("\n=== SUMMARY ==="); print(pd.DataFrame(ds_rows).to_string(index=False))
print(f"\nWrote {OUTT}/supp_lt_axis_lr_{{pairs,summary}}.tsv")
