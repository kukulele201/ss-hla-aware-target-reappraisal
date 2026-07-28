#!/usr/bin/env python3
"""
04_pheWAS_safety_ss.py
Open Targets Platform pheWAS-like safety scan for SS Layer-2 targets.
Adapted from 04_pheWAS_safety_opentargets.py for the SS project.

Targets: non-MHC candidates (Tier 1+2 potential hits).
API: https://api.platform.opentargets.org/api/v4/graphql (no auth needed)

NON-BLOCKING: if the API is unreachable, writes a table with status="api_unavailable"
per target and exits 0. Safety annotation strengthens; it does not gate tiering.

Output:
  results/drug/ss_phewas_safety.tsv       (per-disease rows)
  results/drug/ss_phewas_safety_flags.tsv (high-score non-cancer flags)
"""
from __future__ import annotations
import os, sys, time
import pandas as pd
import requests

SS_ROOT = os.environ.get("SS_ROOT", "/mnt/data3t/ss综合征")
os.makedirs(os.path.join(SS_ROOT, "results/drug"), exist_ok=True)
OUT_TABLE = os.path.join(SS_ROOT, "results/drug/ss_phewas_safety.tsv")
OUT_FLAGS = os.path.join(SS_ROOT, "results/drug/ss_phewas_safety_flags.tsv")

# SS Layer-2 targets: Tier 2 / suggestive + MHC excluded. Annotate all non-MHC.
TARGETS = ["CD40", "IL12B", "SH2B3", "STAT4", "TYK2", "IRF5", "STAT1", "SPI1"]

API = "https://api.platform.opentargets.org/api/v4/graphql"
TIMEOUT = 15   # seconds per request
MAX_RETRY = 1  # one retry on failure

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
        disease {
          id
          name
          therapeuticAreas { id name }
        }
      }
    }
  }
}"""


def gql(query: str, variables: dict, retries: int = MAX_RETRY) -> dict | None:
    """Send GraphQL request; return data dict or None on failure."""
    for attempt in range(retries + 1):
        try:
            r = requests.post(
                API,
                json={"query": query, "variables": variables},
                timeout=TIMEOUT,
            )
            r.raise_for_status()
            j = r.json()
            if "errors" in j:
                print(f"  [GQL err] {j['errors']}", flush=True)
            return j.get("data", {})
        except Exception as exc:
            if attempt < retries:
                print(f"  [WARN] attempt {attempt+1} failed ({exc}), retrying…", flush=True)
                time.sleep(2)
            else:
                print(f"  [FAIL] {exc}", flush=True)
                return None


def symbol_to_ensg(sym: str) -> str | None:
    d = gql(SEARCH_Q, {"q": sym})
    if d is None:
        return None
    hits = (d.get("search") or {}).get("hits") or []
    for h in hits:
        if h.get("name", "").upper() == sym.upper() and h.get("entity") == "target":
            return h.get("id")
    for h in hits:
        if h.get("entity") == "target":
            return h.get("id")
    return None


def cancer_flag(ta_names: list[str]) -> bool:
    k = " / ".join(ta_names).lower()
    return any(s in k for s in [
        "cancer", "oncology", "neoplasm", "tumor", "leukemia",
        "lymphoma", "carcinoma", "sarcoma", "melanoma",
    ])


rows: list[dict] = []
api_ok = True

for sym in TARGETS:
    print(f"\n=== {sym} ===", flush=True)
    ensg = symbol_to_ensg(sym)
    if ensg is None:
        # Either no hit or API is down
        print(f"  [WARN] no ENSG for {sym} (API may be unavailable)", flush=True)
        rows.append({
            "gene": sym, "ensembl_id": None,
            "disease_id": None, "disease_name": None,
            "therapeutic_areas": None, "is_cancer": None,
            "overall_score": None, "status": "api_unavailable",
        })
        api_ok = False
        continue

    print(f"  ENSG {ensg}", flush=True)
    time.sleep(0.2)
    d = gql(ASSOC_Q, {"ensg": ensg})
    if d is None:
        print(f"  [WARN] association query failed for {sym}", flush=True)
        rows.append({
            "gene": sym, "ensembl_id": ensg,
            "disease_id": None, "disease_name": None,
            "therapeutic_areas": None, "is_cancer": None,
            "overall_score": None, "status": "api_unavailable",
        })
        api_ok = False
        continue

    tgt = d.get("target") or {}
    assoc = (tgt.get("associatedDiseases") or {}).get("rows") or []
    print(f"  {len(assoc)} top diseases", flush=True)

    if not assoc:
        rows.append({
            "gene": sym, "ensembl_id": ensg,
            "disease_id": None, "disease_name": "no_associations",
            "therapeutic_areas": None, "is_cancer": False,
            "overall_score": 0.0, "status": "ok",
        })
    for row in assoc:
        d_obj = row.get("disease") or {}
        tas = [ta.get("name", "") for ta in (d_obj.get("therapeuticAreas") or [])]
        rows.append({
            "gene": sym,
            "ensembl_id": ensg,
            "disease_id": d_obj.get("id"),
            "disease_name": d_obj.get("name"),
            "therapeutic_areas": "|".join(tas),
            "is_cancer": cancer_flag(tas),
            "overall_score": row.get("score"),
            "status": "ok",
        })

df = pd.DataFrame(rows)
df.to_csv(OUT_TABLE, sep="\t", index=False)
print(f"\n[OK] Wrote {OUT_TABLE} ({len(df)} rows)", flush=True)

if api_ok:
    flags = df[(df["status"] == "ok") & (~df["is_cancer"].fillna(True)) & (df["overall_score"].fillna(0) > 0.3)].copy()
    flags = flags.sort_values(["gene", "overall_score"], ascending=[True, False])
    flags.to_csv(OUT_FLAGS, sep="\t", index=False)
    print(f"[OK] Wrote {OUT_FLAGS} ({len(flags)} safety flag rows)", flush=True)

    print("\n=== Top-5 non-cancer disease associations per gene ===")
    for g in TARGETS:
        sub = df[(df["gene"] == g) & (~df["is_cancer"].fillna(True))].nlargest(5, "overall_score")
        if len(sub):
            print(f"\n-- {g} --")
            for _, r in sub.iterrows():
                print(f"  {r['overall_score']:.3f}  {r['disease_name']}  ({r['therapeutic_areas']})")
else:
    # Write empty flags file so downstream join doesn't fail
    flags_empty = pd.DataFrame(columns=df.columns)
    flags_empty.to_csv(OUT_FLAGS, sep="\t", index=False)
    print(f"[WARN] API unavailable — wrote placeholder flags file. Safety annotation is non-blocking.", flush=True)

print("\n[DONE] pheWAS safety scan complete", flush=True)
