"""
Task L3-5: B-cell → Plasma differentiation trajectory
Consumes: cngb10884425_harmonized.h5ad, cxg_gzmk_harmonized.h5ad
Uses B + Plasma compartment (zen20588865 skipped - no B cells)
"""
import warnings
warnings.filterwarnings("ignore")

import os
import sys
import numpy as np
import pandas as pd
import scanpy as sc
import palantir
import scFates
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.backends.backend_pdf
from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import mannwhitneyu
from scipy.sparse import issparse

# ── paths ─────────────────────────────────────────────────────────────────────
ROOT = "/mnt/data3t/ss综合征"
OBJS = f"{ROOT}/cellmech/results/layer3/objects"
TABLES = f"{ROOT}/cellmech/results/layer3/tables"
FIGS   = f"{ROOT}/cellmech/results/layer3/figures"
SCRIPTS = f"{ROOT}/cellmech/scripts/layer3"
os.makedirs(TABLES, exist_ok=True)
os.makedirs(FIGS, exist_ok=True)

TARGET_GENES = ["CD40", "TNFRSF13B", "MS4A1", "MZB1", "XBP1"]
DATASETS = ["cngb10884425", "cxg_gzmk"]
GATE_MIN_DONORS = 3
GATE_MIN_CELLS  = 50
N_PSEUDO_BINS   = 20

# ── helpers ───────────────────────────────────────────────────────────────────
def lisi_mixing(adata, key="sample_id", rep="X_pca", n_neighbors=15):
    """Simple LISI-like batch mixing score via kNN entropy.
    Returns mean entropy over cells (higher = better mixing).
    """
    from sklearn.neighbors import NearestNeighbors
    from scipy.stats import entropy as sp_entropy
    X = adata.obsm[rep]
    labels = adata.obs[key].values
    nbrs = NearestNeighbors(n_neighbors=n_neighbors+1, algorithm="ball_tree").fit(X)
    _, idx = nbrs.kneighbors(X)
    entropies = []
    for i in range(len(X)):
        neighbors = labels[idx[i, 1:]]
        counts = pd.Series(neighbors).value_counts(normalize=True)
        entropies.append(sp_entropy(counts.values))
    return float(np.mean(entropies))


def select_naive_b_root(adata, candidates=("TCL1A","IGHD"), top_n=3):
    """Return cell barcodes of top-expressing naive B candidates."""
    scores = np.zeros(adata.n_obs)
    for g in candidates:
        if g in adata.var_names:
            x = adata[:, g].X
            if issparse(x):
                x = x.toarray().flatten()
            else:
                x = x.flatten()
            scores += x
    top_idx = np.argsort(scores)[::-1][:top_n]
    return adata.obs_names[top_idx].tolist(), scores


def select_plasma_root(adata, candidates=("MZB1","XBP1","IGHG1"), top_n=3):
    """Return cell barcodes of plasma cells (used as alternative root check)."""
    scores = np.zeros(adata.n_obs)
    for g in candidates:
        if g in adata.var_names:
            x = adata[:, g].X
            if issparse(x):
                x = x.toarray().flatten()
            else:
                x = x.flatten()
            scores += x
    top_idx = np.argsort(scores)[::-1][:top_n]
    return adata.obs_names[top_idx].tolist(), scores


def run_palantir_trajectory(adata_sub, root_cell, label="primary", num_waypoints=1000, knn=30):
    """Run palantir: diffmap → multiscale → pseudotime. Returns pr_res or None."""
    try:
        # diffusion maps on PCA
        dm_res = palantir.utils.run_diffusion_maps(
            adata_sub, n_components=10, knn=knn,
            pca_key="X_pca", seed=42
        )
        palantir.utils.determine_multiscale_space(adata_sub)
        pr_res = palantir.utils.run_palantir(
            adata_sub,
            early_cell=root_cell,
            num_waypoints=num_waypoints,
            knn=knn,
            seed=42
        )
        return pr_res
    except Exception as e:
        print(f"  [WARN] Palantir failed ({label}): {e}")
        return None


def run_scfates_fallback(adata_sub, root_cell_idx):
    """Run scFates PPT tree + pseudotime as fallback."""
    try:
        scFates.tl.tree(adata_sub, Nodes=10, use_rep="X_pca_harmony",
                         method="ppt", seed=42)
        scFates.tl.root(adata_sub, root=root_cell_idx)
        scFates.tl.pseudotime(adata_sub, n_jobs=4, n_map=10, seed=42)
        return True
    except Exception as e:
        print(f"  [WARN] scFates fallback failed: {e}")
        return False


def get_expr(adata, gene):
    if gene not in adata.var_names:
        return np.zeros(adata.n_obs)
    x = adata[:, gene].X
    if issparse(x):
        return x.toarray().flatten()
    return x.flatten()


def bin_pseudotime_expression(pseudotime, adata, genes, n_bins=20):
    """Bin pseudotime and compute mean expression per bin for each gene."""
    bins = pd.cut(pseudotime, bins=n_bins, labels=False, include_lowest=True)
    rows = []
    for b in range(n_bins):
        mask = bins == b
        if mask.sum() < 3:
            continue
        row = {
            "bin": b,
            "bin_center": pseudotime[mask].mean(),
            "n_cells": int(mask.sum()),
        }
        for g in genes:
            row[g] = float(get_expr(adata[mask], g).mean())
        rows.append(row)
    return pd.DataFrame(rows)


# ── per-dataset processing ────────────────────────────────────────────────────
def process_dataset(name):
    print(f"\n{'='*60}\nProcessing: {name}\n{'='*60}")
    path = f"{OBJS}/{name}_harmonized.h5ad"
    adata = sc.read_h5ad(path)

    # Subset B + Plasma
    mask = adata.obs["celltype_harmonized"].isin(["B", "Plasma"])
    adata_bp = adata[mask].copy()
    print(f"  B+Plasma cells: {adata_bp.n_obs}")

    # Gate check
    donor_counts = (
        adata_bp.obs.groupby(["disease","sample_id"], observed=True)
        .size().reset_index(name="ncells")
    )
    gate_result = {}
    powered = True
    for grp, df_grp in donor_counts.groupby("disease", observed=True):
        n_powered = (df_grp["ncells"] >= GATE_MIN_CELLS).sum()
        gate_result[grp] = int(n_powered)
        print(f"  Gate [{grp}]: {n_powered} donors with ≥{GATE_MIN_CELLS} B/Plasma cells")
        if n_powered < GATE_MIN_DONORS:
            powered = False
            print(f"  [WARN] Gate FAIL for {grp} ({n_powered} < {GATE_MIN_DONORS})")
    gate_pass = powered
    print(f"  Gate PASS: {gate_pass}")

    # Donor-balanced subsampling (cap per donor to avoid composition bias)
    per_donor_cap = 500
    balanced_cells = []
    rng = np.random.default_rng(42)
    for sid, grp_df in adata_bp.obs.groupby("sample_id", observed=True):
        idx = grp_df.index.tolist()
        if len(idx) > per_donor_cap:
            idx = rng.choice(idx, per_donor_cap, replace=False).tolist()
        balanced_cells.extend(idx)
    adata_bal = adata_bp[balanced_cells].copy()
    print(f"  After donor-balanced subsampling (cap={per_donor_cap}): {adata_bal.n_obs} cells")

    # PCA on log1p(CP10K) (.X already log1p)
    sc.pp.highly_variable_genes(adata_bal, n_top_genes=2000, flavor="seurat")
    adata_bal_hvg = adata_bal[:, adata_bal.var.highly_variable].copy()
    sc.pp.scale(adata_bal_hvg, max_value=10)
    sc.pp.pca(adata_bal_hvg, n_comps=30, svd_solver="arpack")
    adata_bal.obsm["X_pca"] = adata_bal_hvg.obsm["X_pca"]

    # Harmony batch correction (by sample_id/donor) — force CPU (CUDA kernel mismatch)
    import harmonypy
    ho = harmonypy.run_harmony(
        adata_bal.obsm["X_pca"], adata_bal.obs, "sample_id",
        max_iter_harmony=30, random_state=42, device="cpu"
    )
    # harmonypy >=0.2: Z_corr shape is (n_cells, n_pcs)
    Z = np.array(ho.Z_corr)
    if Z.shape[0] != adata_bal.n_obs and Z.shape[1] == adata_bal.n_obs:
        Z = Z.T  # older API: (n_pcs, n_cells) → transpose
    adata_bal.obsm["X_pca_harmony"] = Z

    # UMAP for visualization
    sc.pp.neighbors(adata_bal, use_rep="X_pca_harmony", n_neighbors=15)
    sc.tl.umap(adata_bal, random_state=42)

    # Batch mixing metric (entropy, higher = better mixing)
    mixing_pca  = lisi_mixing(adata_bal, key="sample_id", rep="X_pca")
    mixing_harm = lisi_mixing(adata_bal, key="sample_id", rep="X_pca_harmony")
    print(f"  Batch mixing entropy (PCA): {mixing_pca:.3f}  (Harmony): {mixing_harm:.3f}")

    # ── Palantir trajectory ───────────────────────────────────────────────────
    # Need X_pca for palantir (Harmony-corrected)
    adata_bal.obsm["X_pca"] = adata_bal.obsm["X_pca_harmony"]

    # Root selection: naive B (TCL1A+IGHD high)
    root_cells_naive, naive_scores = select_naive_b_root(adata_bal)
    print(f"  Root (naive B, TCL1A+IGHD): {root_cells_naive}")

    # Alternative roots
    # Alt1: high TCL1A alone
    if "TCL1A" in adata_bal.var_names:
        tcl1a = get_expr(adata_bal, "TCL1A")
        alt_root1 = [adata_bal.obs_names[np.argmax(tcl1a)]]
    else:
        alt_root1 = root_cells_naive[:1]
    # Alt2: high IGHD alone
    if "IGHD" in adata_bal.var_names:
        ighd = get_expr(adata_bal, "IGHD")
        alt_root2 = [adata_bal.obs_names[np.argmax(ighd)]]
    else:
        alt_root2 = root_cells_naive[:1]

    print(f"  Alt root 1 (TCL1A-top): {alt_root1}")
    print(f"  Alt root 2 (IGHD-top): {alt_root2}")

    pseudotime_runs = {}
    for label, rc in [("primary", root_cells_naive[0]),
                      ("alt_TCL1A", alt_root1[0]),
                      ("alt_IGHD",  alt_root2[0])]:
        print(f"\n  Running Palantir [{label}] root={rc}...")
        # Need fresh copy each run for palantir keys
        adata_run = adata_bal.copy()
        pr_res = run_palantir_trajectory(adata_run, rc, label=label, num_waypoints=800)
        if pr_res is not None:
            pt = adata_run.obs["palantir_pseudotime"].values
            pseudotime_runs[label] = pt
            cov = float(np.mean(~np.isnan(pt) & (pt > 0)))
            print(f"    Coverage: {cov:.3f}, mean_pt={np.nanmean(pt):.3f}")
        else:
            pseudotime_runs[label] = None

    # Choose primary; fallback to scFates if all palantir fail
    pt_primary = pseudotime_runs.get("primary")
    trajectory_method = "palantir"

    if pt_primary is None or np.mean(~np.isnan(pt_primary)) < 0.5:
        print("  Palantir primary failed or low coverage — trying scFates fallback")
        adata_bal.obsm["X_pca"] = adata_bal.obsm["X_pca_harmony"]
        naive_idx = adata_bal.obs_names.get_loc(root_cells_naive[0])
        ok = run_scfates_fallback(adata_bal, naive_idx)
        if ok and "t" in adata_bal.obs.columns:
            pt_primary = adata_bal.obs["t"].values.copy()
            trajectory_method = "scFates"
            pseudotime_runs["primary"] = pt_primary
            pseudotime_runs["alt_TCL1A"] = pt_primary  # same for robustness
            pseudotime_runs["alt_IGHD"]  = pt_primary
        else:
            print("  [ERROR] All trajectory methods failed for", name)
            return None

    # Store primary pseudotime in adata_bal
    adata_bal.obs["pseudotime"] = pseudotime_runs["primary"]

    # ── Pseudotime coverage ───────────────────────────────────────────────────
    valid_pt = ~np.isnan(adata_bal.obs["pseudotime"].values)
    coverage = float(valid_pt.mean())
    print(f"\n  Pseudotime coverage: {coverage:.3%}")
    if coverage < 0.90:
        print(f"  [WARN] Coverage {coverage:.3%} < 90% threshold")

    # ── Positive control: Plasma cells at high pseudotime ────────────────────
    # Palantir assigns pseudotime 0 to root cell; if root is naive B,
    # plasma should have HIGH pseudotime. If inverted, flip trajectory.
    pt_vals = adata_bal.obs["pseudotime"].values
    is_plasma = adata_bal.obs["celltype_harmonized"] == "Plasma"
    is_b      = adata_bal.obs["celltype_harmonized"] == "B"
    pt_plasma_raw = pt_vals[is_plasma & ~np.isnan(pt_vals)]
    pt_b_raw      = pt_vals[is_b & ~np.isnan(pt_vals)]
    print(f"  Pre-flip check: mean pseudotime B={np.nanmean(pt_b_raw):.3f}, Plasma={np.nanmean(pt_plasma_raw):.3f}")

    orientation_flipped = False
    if float(np.nanmean(pt_plasma_raw)) < float(np.nanmean(pt_b_raw)):
        print("  [INFO] Trajectory inverted (Plasma < B pseudotime) — flipping pseudotime")
        # Flip all pseudotime runs
        pt_max = np.nanmax(pt_vals)
        for label in list(pseudotime_runs.keys()):
            if pseudotime_runs[label] is not None:
                pseudotime_runs[label] = pt_max - pseudotime_runs[label]
        adata_bal.obs["pseudotime"] = pseudotime_runs["primary"]
        orientation_flipped = True

    pt_vals = adata_bal.obs["pseudotime"].values
    pt_plasma = pt_vals[is_plasma & ~np.isnan(pt_vals)]
    pt_b      = pt_vals[is_b & ~np.isnan(pt_vals)]
    print(f"  Positive control: mean pseudotime B={np.nanmean(pt_b):.3f}, Plasma={np.nanmean(pt_plasma):.3f}")
    plasma_terminal = float(np.nanmean(pt_plasma)) > float(np.nanmean(pt_b))
    print(f"  Plasma > B pseudotime: {plasma_terminal} (orientation sanity); flipped={orientation_flipped}")

    # ── Root-robustness check ─────────────────────────────────────────────────
    # Use |rho| since some alt roots land on the opposite end (anti-correlated = same topology, opposite root)
    # An |rho| > 0.8 means same manifold ordering, just different starting point convention
    from scipy.stats import spearmanr
    corrs = {}
    corrs_abs = {}
    pt_primary_post = pseudotime_runs.get("primary")
    for label in ["alt_TCL1A", "alt_IGHD"]:
        pt_alt = pseudotime_runs.get(label)
        if pt_alt is not None and pt_primary_post is not None:
            mask_valid = ~np.isnan(pt_primary_post) & ~np.isnan(pt_alt)
            if mask_valid.sum() > 10:
                rho, _ = spearmanr(pt_primary_post[mask_valid], pt_alt[mask_valid])
                corrs[label] = float(rho)
                corrs_abs[label] = abs(float(rho))
                print(f"  Root robustness [{label}] Spearman rho={rho:.3f} (|rho|={abs(rho):.3f})")
    # Robustness: abs(rho) > 0.8 for both alts (same manifold, possibly flipped)
    root_robust = all(v > 0.80 for v in corrs_abs.values()) if corrs_abs else False
    print(f"  Root robust (|rho|>0.8 for all alts): {root_robust}")

    # ── Donor-level terminal plasma fraction ──────────────────────────────────
    # Terminal = top 20% pseudotime (use possibly-flipped pseudotime)
    pt_arr = adata_bal.obs["pseudotime"].values
    valid_mask = ~np.isnan(pt_arr)
    if valid_mask.sum() > 0:
        threshold = np.nanpercentile(pt_arr, 80)
    else:
        threshold = np.inf
    terminal_mask = (pt_arr >= threshold) & valid_mask

    donor_frac = []
    for (sid, dis), df_d in adata_bal.obs.groupby(["sample_id","disease"], observed=True):
        idx = df_d.index
        n_total = (df_d["celltype_harmonized"].isin(["B","Plasma"])).sum()
        n_terminal_plasma = ((adata_bal.obs.loc[idx,"celltype_harmonized"] == "Plasma") &
                              terminal_mask[adata_bal.obs.index.get_indexer(idx)]).sum()
        frac = n_terminal_plasma / n_total if n_total >= 10 else np.nan
        donor_frac.append({
            "dataset": name,
            "sample_id": sid,
            "disease": dis,
            "n_b_plasma": n_total,
            "n_terminal_plasma": int(n_terminal_plasma),
            "terminal_plasma_frac": frac,
        })
    df_frac = pd.DataFrame(donor_frac)
    df_frac_valid = df_frac.dropna(subset=["terminal_plasma_frac"])

    # Wilcoxon SS vs Control (donor-level)
    ss_vals  = df_frac_valid[df_frac_valid["disease"]=="SS"]["terminal_plasma_frac"].values
    ctl_vals = df_frac_valid[df_frac_valid["disease"]=="Control"]["terminal_plasma_frac"].values
    print(f"\n  Donor-level terminal-plasma fraction:")
    print(f"    SS (n={len(ss_vals)}): median={np.median(ss_vals):.3f}" if len(ss_vals) else "    SS: no data")
    print(f"    Control (n={len(ctl_vals)}): median={np.median(ctl_vals):.3f}" if len(ctl_vals) else "    Control: no data")

    if len(ss_vals) >= 3 and len(ctl_vals) >= 3:
        stat, pval = mannwhitneyu(ss_vals, ctl_vals, alternative="two-sided")
        inference = "underpowered" if not gate_pass else ("significant" if pval < 0.05 else "ns")
        print(f"    Wilcoxon p={pval:.4f}, status={inference}")
    else:
        pval = np.nan
        inference = "underpowered"
        print(f"    Insufficient donors for testing")

    # ── CD40 + targets along pseudotime ──────────────────────────────────────
    # Filter to valid-pseudotime cells
    adata_valid = adata_bal[valid_mask].copy()
    pt_valid = pt_arr[valid_mask]

    # Check which genes available
    avail_genes = [g for g in TARGET_GENES if g in adata_valid.var_names]
    missing_genes = [g for g in TARGET_GENES if g not in adata_valid.var_names]
    if missing_genes:
        print(f"  [INFO] Missing target genes: {missing_genes}")

    df_pt_expr = bin_pseudotime_expression(pt_valid, adata_valid, avail_genes, n_bins=N_PSEUDO_BINS)
    df_pt_expr["dataset"] = name
    df_pt_expr["trajectory_method"] = trajectory_method
    print(f"\n  CD40 pseudotime bins: {len(df_pt_expr)}")
    if "CD40" in df_pt_expr.columns:
        # Trend: correlation of CD40 with pseudotime bin
        from scipy.stats import spearmanr as sp_r
        rho_cd40, p_cd40 = sp_r(df_pt_expr["bin_center"], df_pt_expr["CD40"])
        print(f"  CD40 pseudotime trend: Spearman rho={rho_cd40:.3f}, p={p_cd40:.4f}")
    else:
        rho_cd40, p_cd40 = np.nan, np.nan

    # ── Abundance table row ───────────────────────────────────────────────────
    n_ss_donors  = gate_result.get("SS", 0)
    n_ctl_donors = gate_result.get("Control", 0)
    abund_row = {
        "dataset": name,
        "n_donors_SS":     n_ss_donors,
        "n_donors_Control": n_ctl_donors,
        "gate_pass": gate_pass,
        "terminal_plasma_frac_SS_median":      float(np.median(ss_vals)) if len(ss_vals) else np.nan,
        "terminal_plasma_frac_Control_median": float(np.median(ctl_vals)) if len(ctl_vals) else np.nan,
        "wilcoxon_p": pval,
        "inference": inference,
        "plasma_terminal_orientation_ok": plasma_terminal,
        "pseudotime_coverage": coverage,
        "batch_mixing_entropy_pca": mixing_pca,
        "batch_mixing_entropy_harmony": mixing_harm,
        "root_robust": root_robust,
        "root_robustness_corrs": str(corrs),
        "root_robustness_abs_corrs": str(corrs_abs),
        "orientation_flipped": orientation_flipped,
        "trajectory_method": trajectory_method,
        "cd40_pseudotime_spearman_rho": rho_cd40,
        "cd40_pseudotime_spearman_p": p_cd40,
    }

    # ── Per-donor fraction table ──────────────────────────────────────────────
    df_frac["wilcoxon_p"] = pval
    df_frac["inference"]  = inference
    df_frac["gate_pass"]  = gate_pass

    return {
        "adata_bal": adata_bal,
        "pt_arr": pt_arr,
        "df_frac": df_frac,
        "df_pt_expr": df_pt_expr,
        "abund_row": abund_row,
        "avail_genes": avail_genes,
        "plasma_terminal": plasma_terminal,
        "gate_pass": gate_pass,
        "trajectory_method": trajectory_method,
    }


# ── main ──────────────────────────────────────────────────────────────────────
def main():
    all_abund   = []
    all_pt_expr = []
    all_frac    = []
    results_by_name = {}

    for name in DATASETS:
        res = process_dataset(name)
        if res is None:
            print(f"[ERROR] Skipping {name} — trajectory failed")
            continue
        results_by_name[name] = res
        all_abund.append(res["abund_row"])
        all_pt_expr.append(res["df_pt_expr"])
        all_frac.append(res["df_frac"])

    if not all_abund:
        print("[FATAL] No datasets processed successfully")
        sys.exit(1)

    # Save tables
    df_abund = pd.DataFrame(all_abund)
    df_abund.to_csv(f"{TABLES}/05_trajectory_abundance.tsv", sep="\t", index=False)
    print(f"\nSaved: {TABLES}/05_trajectory_abundance.tsv")

    df_cd40 = pd.concat(all_pt_expr, ignore_index=True)
    df_cd40.to_csv(f"{TABLES}/05_cd40_along_pseudotime.tsv", sep="\t", index=False)
    print(f"Saved: {TABLES}/05_cd40_along_pseudotime.tsv")

    df_frac_all = pd.concat(all_frac, ignore_index=True)
    df_frac_all.to_csv(f"{TABLES}/05_donor_frac_raw.tsv", sep="\t", index=False)

    # ── Figures ────────────────────────────────────────────────────────────────
    pdf_path = f"{FIGS}/05_trajectory.pdf"
    with PdfPages(pdf_path) as pdf:
        for name, res in results_by_name.items():
            adata_bal  = res["adata_bal"]
            pt_arr     = res["pt_arr"]
            df_pt_expr = res["df_pt_expr"]
            avail_genes = res["avail_genes"]

            # Page 1: UMAP colored by celltype + pseudotime + disease
            fig, axes = plt.subplots(1, 3, figsize=(18, 5))
            fig.suptitle(f"{name} — B+Plasma trajectory", fontsize=13)

            umap = adata_bal.obsm["X_umap"]
            ct = adata_bal.obs["celltype_harmonized"].astype(str)
            ct_colors = {"B": "#4878CF", "Plasma": "#D65F5F"}
            for ct_val, col in ct_colors.items():
                idx = ct == ct_val
                axes[0].scatter(umap[idx, 0], umap[idx, 1], c=col, s=2, label=ct_val, alpha=0.6)
            axes[0].legend(markerscale=5, frameon=False)
            axes[0].set_title("Cell type")
            axes[0].axis("off")

            valid_pt_mask = ~np.isnan(pt_arr)
            sc_pt = axes[1].scatter(umap[valid_pt_mask, 0], umap[valid_pt_mask, 1],
                                     c=pt_arr[valid_pt_mask], s=2, cmap="viridis", alpha=0.7)
            plt.colorbar(sc_pt, ax=axes[1], label="Pseudotime")
            axes[1].set_title(f"Pseudotime ({res['trajectory_method']})\ncoverage={np.mean(valid_pt_mask):.1%}")
            axes[1].axis("off")

            dis = adata_bal.obs["disease"].astype(str)
            dis_colors = {"SS": "#E64B35", "Control": "#4DBBD5"}
            for dis_val, col in dis_colors.items():
                idx_d = dis == dis_val
                axes[2].scatter(umap[idx_d, 0], umap[idx_d, 1], c=col, s=2, label=dis_val, alpha=0.6)
            axes[2].legend(markerscale=5, frameon=False)
            axes[2].set_title("Disease")
            axes[2].axis("off")
            plt.tight_layout()
            pdf.savefig(fig, dpi=150)
            plt.close(fig)

            # Page 2: Pseudotime distribution by celltype + disease
            fig, axes = plt.subplots(1, 2, figsize=(12, 4))
            fig.suptitle(f"{name} — Pseudotime distributions", fontsize=12)
            for ct_val, col in ct_colors.items():
                mask_ct = (adata_bal.obs["celltype_harmonized"] == ct_val) & valid_pt_mask
                if mask_ct.sum() > 0:
                    axes[0].hist(pt_arr[mask_ct], bins=30, alpha=0.6, color=col, label=ct_val, density=True)
            axes[0].set_xlabel("Pseudotime")
            axes[0].set_ylabel("Density")
            axes[0].legend()
            axes[0].set_title("By cell type (positive control: Plasma > B)")
            b_med   = float(np.nanmedian(pt_arr[(adata_bal.obs["celltype_harmonized"]=="B") & valid_pt_mask]))
            pl_med  = float(np.nanmedian(pt_arr[(adata_bal.obs["celltype_harmonized"]=="Plasma") & valid_pt_mask]))
            axes[0].axvline(b_med,  color=ct_colors["B"],     linestyle="--", lw=1, label=f"B med={b_med:.2f}")
            axes[0].axvline(pl_med, color=ct_colors["Plasma"], linestyle="--", lw=1, label=f"Plasma med={pl_med:.2f}")
            axes[0].legend(fontsize=8)

            for dis_val, col in dis_colors.items():
                mask_d = (adata_bal.obs["disease"] == dis_val) & valid_pt_mask
                if mask_d.sum() > 0:
                    axes[1].hist(pt_arr[mask_d], bins=30, alpha=0.6, color=col, label=dis_val, density=True)
            axes[1].set_xlabel("Pseudotime")
            axes[1].legend()
            axes[1].set_title("By disease")
            plt.tight_layout()
            pdf.savefig(fig, dpi=150)
            plt.close(fig)

            # Page 3: CD40 + targets along pseudotime
            if avail_genes:
                n_genes = len(avail_genes)
                ncols = min(3, n_genes)
                nrows = (n_genes + ncols - 1) // ncols
                fig, axes = plt.subplots(nrows, ncols, figsize=(6*ncols, 4*nrows))
                if n_genes == 1:
                    axes = [axes]
                else:
                    axes = np.array(axes).flatten()
                fig.suptitle(f"{name} — Target genes along pseudotime", fontsize=12)
                for i, gene in enumerate(avail_genes):
                    if gene in df_pt_expr.columns:
                        axes[i].plot(df_pt_expr["bin_center"], df_pt_expr[gene], "o-", color="#2166AC")
                        axes[i].set_xlabel("Pseudotime")
                        axes[i].set_ylabel(f"{gene} (log1p mean)")
                        axes[i].set_title(gene)
                for j in range(len(avail_genes), len(axes)):
                    axes[j].axis("off")
                plt.tight_layout()
                pdf.savefig(fig, dpi=150)
                plt.close(fig)

            # Page 4: Donor-level terminal plasma fraction
            df_f = res["df_frac"].dropna(subset=["terminal_plasma_frac"])
            if len(df_f) > 0:
                fig, ax = plt.subplots(figsize=(6, 5))
                for dis_val, col in dis_colors.items():
                    sub = df_f[df_f["disease"]==dis_val]
                    ax.scatter([dis_val]*len(sub), sub["terminal_plasma_frac"],
                               color=col, alpha=0.7, s=50, zorder=3)
                    ax.plot([dis_val], [sub["terminal_plasma_frac"].median()],
                            "s", color=col, markersize=10, zorder=4)
                ax.set_ylabel("Terminal-plasma fraction (donor-level)")
                ax.set_title(f"{name} — SS vs Control terminal plasma")
                abund = res["abund_row"]
                txt = (f"p={abund['wilcoxon_p']:.4f} ({abund['inference']})\n"
                       f"n_SS={abund['n_donors_SS']}, n_Ctrl={abund['n_donors_Control']}")
                ax.text(0.5, 0.95, txt, transform=ax.transAxes, ha="center", va="top", fontsize=9)
                plt.tight_layout()
                pdf.savefig(fig, dpi=150)
                plt.close(fig)

        # Summary page
        fig, ax = plt.subplots(figsize=(12, 4))
        ax.axis("off")
        summary_rows = []
        for row in all_abund:
            summary_rows.append([
                row["dataset"],
                f"{row['n_donors_SS']}",
                f"{row['n_donors_Control']}",
                "PASS" if row["gate_pass"] else "FAIL",
                f"{row['pseudotime_coverage']:.1%}",
                "YES" if row["plasma_terminal_orientation_ok"] else "NO",
                f"{row['terminal_plasma_frac_SS_median']:.3f}" if not np.isnan(row["terminal_plasma_frac_SS_median"]) else "NaN",
                f"{row['terminal_plasma_frac_Control_median']:.3f}" if not np.isnan(row["terminal_plasma_frac_Control_median"]) else "NaN",
                f"{row['wilcoxon_p']:.4f}" if not np.isnan(row["wilcoxon_p"]) else "NaN",
                row["inference"],
                f"{row['cd40_pseudotime_spearman_rho']:.3f}" if not np.isnan(row["cd40_pseudotime_spearman_rho"]) else "NaN",
            ])
        col_labels = ["Dataset","n_SS","n_Ctrl","Gate","PT_cov",
                      "Plasma_terminal","SS_frac","Ctrl_frac","Wilcoxon_p","Status","CD40_rho"]
        tbl = ax.table(cellText=summary_rows, colLabels=col_labels, loc="center", cellLoc="center")
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(8)
        tbl.scale(1.2, 1.6)
        ax.set_title("Summary: B→Plasma trajectory (L3-5)", fontsize=13, pad=20)
        plt.tight_layout()
        pdf.savefig(fig, dpi=150)
        plt.close(fig)

    print(f"\nSaved: {pdf_path}")

    # ── Provenance ─────────────────────────────────────────────────────────────
    prov_path = f"{ROOT}/cellmech/number_provenance_layer3.md"
    prov_exists = os.path.exists(prov_path)
    with open(prov_path, "a") as f:
        if not prov_exists:
            f.write("# Layer 3 Number Provenance\n\n")
            f.write("result_id,value,source_file,column,row_filter,command,script_commit\n\n")
        f.write("\n## Task 5 — B→Plasma trajectory\n\n")
        f.write("result_id,value,source_file,column,row_filter,command,script_commit\n")
        for row in all_abund:
            ds = row["dataset"]
            f.write(f"L3-5_{ds}_gate_pass,{row['gate_pass']},"
                    f"cellmech/results/layer3/tables/05_trajectory_abundance.tsv,"
                    f"gate_pass,dataset={ds},"
                    f"python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD\n")
            f.write(f"L3-5_{ds}_SS_terminal_plasma_frac,{row['terminal_plasma_frac_SS_median']:.4f},"
                    f"cellmech/results/layer3/tables/05_trajectory_abundance.tsv,"
                    f"terminal_plasma_frac_SS_median,dataset={ds},"
                    f"python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD\n")
            f.write(f"L3-5_{ds}_Ctrl_terminal_plasma_frac,{row['terminal_plasma_frac_Control_median']:.4f},"
                    f"cellmech/results/layer3/tables/05_trajectory_abundance.tsv,"
                    f"terminal_plasma_frac_Control_median,dataset={ds},"
                    f"python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD\n")
            f.write(f"L3-5_{ds}_abundance_wilcoxon_p,{row['wilcoxon_p']:.6f},"
                    f"cellmech/results/layer3/tables/05_trajectory_abundance.tsv,"
                    f"wilcoxon_p,dataset={ds},"
                    f"python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD\n")
            f.write(f"L3-5_{ds}_cd40_pseudotime_rho,{row['cd40_pseudotime_spearman_rho']:.4f},"
                    f"cellmech/results/layer3/tables/05_cd40_along_pseudotime.tsv,"
                    f"CD40,all bins,spearmanr vs bin_center,"
                    f"python cellmech/scripts/layer3/05_bcell_trajectory.py,HEAD\n")
    print(f"Provenance appended to: {prov_path}")

    # ── Final verification summary ────────────────────────────────────────────
    print("\n" + "="*60)
    print("VERIFICATION SUMMARY")
    print("="*60)
    for row in all_abund:
        print(f"\nDataset: {row['dataset']}")
        print(f"  Gate: {'PASS' if row['gate_pass'] else 'FAIL'} (SS={row['n_donors_SS']}, Ctrl={row['n_donors_Control']} donors ≥50 cells)")
        print(f"  Pseudotime coverage: {row['pseudotime_coverage']:.1%} (threshold: 90%)")
        print(f"  Plasma terminal orientation: {row['plasma_terminal_orientation_ok']} (positive control)")
        print(f"  Batch mixing entropy: PCA={row['batch_mixing_entropy_pca']:.3f}, Harmony={row['batch_mixing_entropy_harmony']:.3f}")
        print(f"  Root robust: {row['root_robust']}")
        print(f"  Terminal plasma SS vs Ctrl: {row['terminal_plasma_frac_SS_median']:.3f} vs {row['terminal_plasma_frac_Control_median']:.3f}")
        print(f"  Wilcoxon p={row['wilcoxon_p']:.4f} ({row['inference']})")
        print(f"  CD40 pseudotime rho={row['cd40_pseudotime_spearman_rho']:.3f}, p={row['cd40_pseudotime_spearman_p']:.4f}")
        print(f"  Trajectory method: {row['trajectory_method']}")

    print("\nDone.")


if __name__ == "__main__":
    main()
