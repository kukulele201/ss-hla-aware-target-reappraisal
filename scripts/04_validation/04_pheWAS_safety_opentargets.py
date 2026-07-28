#!/usr/bin/env python3
"""Open Targets Platform safety/off-target scan for Tier-1+2 MR hits.
For each gene, pull the top disease associations across all therapeutic areas
and compile a "pheWAS-like" table. High-score non-cancer associations are flags
for repurposing safety.

API: https://api.platform.opentargets.org/api/v4/graphql (no auth)
"""
from __future__ import annotations
import os, sys, json, time
import pandas as pd
import requests

os.chdir(os.environ.get("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
OUT_TABLE  = "results/tables/tier1_opentargets_pheWAS.tsv"
OUT_FLAGS  = "results/tables/tier1_pheWAS_safety_flags.tsv"

TIER1   = ["AGER", "HLA-E", "FKBPL", "CHMP1A", "MESD", "RBP7"]
TIER2   = ["HLA-DRB5", "ALDH2"]
CONTROL = ["HLA-DRA", "TXNRD1", "EGFR"]
TARGETS = TIER1 + TIER2 + CONTROL

API = "https://api.platform.opentargets.org/api/v4/graphql"

SEARCH_Q = """
query TargetSearch($q: String!) {
  search(queryString: $q, entityNames: ["target"]) {
    hits { id name entity }
  }
}"""

ASSOC_Q = """
query AssocByTarget($ensg: String!) {
  target(ensemblId: $ensg) {
    id
    approvedSymbol
    associatedDiseases(page: {index: 0, size: 50}, orderByScore: "desc") {
      count
      rows {
        score
        datatypeScores { id score }
        disease {
          id
          name
          therapeuticAreas { id name }
        }
      }
    }
  }
}"""

def gql(query: str, variables: dict) -> dict:
    r = requests.post(API, json={"query": query, "variables": variables}, timeout=30)
    r.raise_for_status()
    j = r.json()
    if "errors" in j:
        print(f"  [GQL err] {j['errors']}")
    return j.get("data", {})

def symbol_to_ensg(sym: str) -> str | None:
    d = gql(SEARCH_Q, {"q": sym})
    hits = (d.get("search") or {}).get("hits") or []
    # Prefer exact name match
    for h in hits:
        if h.get("name", "").upper() == sym.upper() and h.get("entity") == "target":
            return h.get("id")
    # Fallback: first target hit
    for h in hits:
        if h.get("entity") == "target":
            return h.get("id")
    return None

def cancer_flag(ta_names: list[str]) -> bool:
    k = " / ".join(ta_names).lower()
    return any(s in k for s in ["cancer", "oncology", "neoplasm", "tumor", "leukemia", "lymphoma",
                                 "carcinoma", "sarcoma", "melanoma"])

rows = []
for sym in TARGETS:
    print(f"\n=== {sym} ===")
    ensg = symbol_to_ensg(sym)
    if ensg is None:
        print(f"  [WARN] no ENSG for {sym}"); continue
    print(f"  ENSG {ensg}")
    time.sleep(0.2)
    d = gql(ASSOC_Q, {"ensg": ensg})
    tgt = d.get("target") or {}
    assoc = (tgt.get("associatedDiseases") or {}).get("rows") or []
    print(f"  {len(assoc)} top diseases")
    for r in assoc:
        d_obj = r.get("disease") or {}
        tas   = [ta.get("name", "") for ta in (d_obj.get("therapeuticAreas") or [])]
        rows.append({
            "gene": sym, "ensembl_id": ensg,
            "disease_id": d_obj.get("id"),
            "disease_name": d_obj.get("name"),
            "therapeutic_areas": "|".join(tas),
            "is_cancer": cancer_flag(tas),
            "overall_score": r.get("score"),
        })

df = pd.DataFrame(rows)
os.makedirs("results/tables", exist_ok=True)
df.to_csv(OUT_TABLE, sep="\t", index=False)
print(f"\nWrote {OUT_TABLE} ({len(df)} rows)")

# Safety flags: non-cancer associations with score > 0.3
flags = df[(~df["is_cancer"]) & (df["overall_score"] > 0.3)].copy()
flags = flags.sort_values(["gene", "overall_score"], ascending=[True, False])
flags.to_csv(OUT_FLAGS, sep="\t", index=False)
print(f"Wrote {OUT_FLAGS} ({len(flags)} safety flags)")

print("\n=== Top-5 non-cancer disease associations per gene ===")
for g in TARGETS:
    sub = df[(df["gene"] == g) & (~df["is_cancer"])].nlargest(5, "overall_score")
    if len(sub):
        print(f"\n-- {g} --")
        for _, r in sub.iterrows():
            print(f"  {r['overall_score']:.3f}  {r['disease_name']}  ({r['therapeutic_areas']})")

print("\n=== DONE ===")
