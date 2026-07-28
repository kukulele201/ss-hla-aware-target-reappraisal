# scripts/02_mr/_verify_mr.py — assert the known structure reproduces
import pandas as pd
m = pd.read_csv("results/mr/ss_pqtl_mr.tsv", sep="\t")
bonf = m[m.sig=="BONF"]
assert bonf.mhc_flag.all(), "expected ALL Bonferroni hits to be MHC-flagged"
for g in ["CD40","IL12B","SH2B3"]:
    assert (m.Gene==g).any() and (m.loc[m.Gene==g,"pval"]<0.05).any(), f"{g} not nominal"
assert len(bonf) > 0 and bonf.F_min.min() >= 10, "Bonferroni set empty or has weak (F<10) instruments"
print(f"PASS: {len(bonf)} Bonferroni hits (all MHC-flagged, all F_min>=10) + CD40/IL12B/SH2B3 nominal reproduced")
