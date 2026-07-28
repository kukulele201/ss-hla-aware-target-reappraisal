#!/usr/bin/env python3
"""15_akt3_drug_repurposing_safety.py  — Task 4
Open Targets + DGIdb safety/repurposing scan for AKT3 (Tier-2) and its known
inhibitors MK-2206 + capivasertib. Also pulls AGER safety for the demoted-but-
still-interesting case.

Outputs:
  results/tables/akt3_opentargets_pheWAS.tsv        — diseases assoc w/ AKT3
  results/tables/akt3_known_drugs.tsv               — AKT3 drug portfolio
  results/tables/akt3_drug_adverse_events.tsv       — MK-2206/capivasertib AEs
  results/tables/ager_akt3_targetsafety.tsv         — target safety liabilities
"""
from __future__ import annotations
import os, json, time, sys
from pathlib import Path
import pandas as pd
import requests

ROOT = Path("/mnt/data3t/periodontistMR")
os.chdir(ROOT)
Path("results/tables").mkdir(parents=True, exist_ok=True)

API = "https://api.platform.opentargets.org/api/v4/graphql"

def gq(query: str, variables: dict):
    r = requests.post(API, json={"query": query, "variables": variables}, timeout=45)
    if r.status_code != 200:
        print(f"HTTP {r.status_code}: body={r.text[:500]}")
        r.raise_for_status()
    j = r.json()
    if "errors" in j:
        print(f"GraphQL errors: {j['errors']}")
    return j.get("data", {})

# ---------- 1. Resolve AKT3 Ensembl ID ----------
print("=== 1. Resolving Ensembl IDs ===")
SEARCH_Q = """query($q:String!) { search(queryString:$q, entityNames:["target"]) {
  hits { id name entity } } }"""
ensg_map = {}
for sym in ["AKT3", "AGER", "FGF2"]:
    d = gq(SEARCH_Q, {"q": sym})
    hits = d.get("search", {}).get("hits", [])
    ens = next((h["id"] for h in hits if h["name"] == sym), None)
    ensg_map[sym] = ens
    print(f"  {sym} -> {ens}")

# ---------- 2. AKT3 associated diseases (pheWAS) ----------
print("\n=== 2. AKT3 associated diseases (top 50 by score) ===")
ASSOC_Q = """query($ensg:String!) {
  target(ensemblId:$ensg) {
    id approvedSymbol
    associatedDiseases(page:{index:0, size:50}, orderByScore:"desc") {
      count
      rows {
        score
        datatypeScores { id score }
        disease { id name therapeuticAreas { id name } }
      }
    }
  }
}"""
def fetch_assoc(sym):
    if not ensg_map.get(sym): return []
    d = gq(ASSOC_Q, {"ensg": ensg_map[sym]})
    t = d.get("target", {}) or {}
    rows = (t.get("associatedDiseases") or {}).get("rows", [])
    out = []
    for r in rows:
        dt_scores = {x["id"]: x["score"] for x in r.get("datatypeScores", [])}
        ta = ", ".join([ta["name"] for ta in r["disease"].get("therapeuticAreas", [])])
        out.append({
            "gene": sym,
            "disease_id": r["disease"]["id"],
            "disease_name": r["disease"]["name"],
            "therapeutic_areas": ta,
            "overall_score": r["score"],
            "genetic": dt_scores.get("genetic_association", 0),
            "lit": dt_scores.get("literature", 0),
            "rna_expr": dt_scores.get("rna_expression", 0),
            "somatic_mutation": dt_scores.get("somatic_mutation", 0),
            "drug_known": dt_scores.get("known_drug", 0)})
    return out

akt3_assoc = fetch_assoc("AKT3")
ager_assoc = fetch_assoc("AGER")
fgf2_assoc = fetch_assoc("FGF2")
assoc_df = pd.DataFrame(akt3_assoc + ager_assoc + fgf2_assoc)
assoc_df.to_csv("results/tables/akt3_opentargets_pheWAS.tsv", sep="\t", index=False)
print(f"  saved: {len(assoc_df)} rows")
print("\n  AKT3 top-15 diseases:")
if not akt3_assoc:
    print("    (no associations returned)")
else:
    akt3_top = pd.DataFrame(akt3_assoc).nlargest(15, "overall_score")
    print(akt3_top[["disease_name","therapeutic_areas","overall_score","genetic","drug_known"]]
          .to_string(index=False))

# ---------- 3. AKT3 known drugs (clinical trials) ----------
print("\n=== 3. AKT3 known drugs (Open Targets clinical trial registry) ===")
DRUGS_Q = """query($ensg:String!) {
  target(ensemblId:$ensg) {
    approvedSymbol
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        drug { id name drugType maximumClinicalStage }
      }
    }
  }
}"""
def fetch_drugs(sym):
    if not ensg_map.get(sym): return []
    d = gq(DRUGS_Q, {"ensg": ensg_map[sym]})
    t = d.get("target", {}) or {}
    rows = (t.get("drugAndClinicalCandidates") or {}).get("rows", [])
    return [{
        "target":      sym,
        "drug_id":     (r.get("drug") or {}).get("id"),
        "drug_name":   (r.get("drug") or {}).get("name"),
        "drug_type":   (r.get("drug") or {}).get("drugType"),
        "max_phase":   (r.get("drug") or {}).get("maximumClinicalStage"),
        "row_max_clin_stage": r.get("maxClinicalStage")}
        for r in rows if r.get("drug")]

akt3_drugs = fetch_drugs("AKT3")
ager_drugs = fetch_drugs("AGER")
drugs_df = pd.DataFrame(akt3_drugs + ager_drugs)
drugs_df.to_csv("results/tables/akt3_known_drugs.tsv", sep="\t", index=False)
print(f"  saved: {len(drugs_df)} rows total (AKT3={len(akt3_drugs)}, AGER={len(ager_drugs)})")

if akt3_drugs:
    akt3_drug_df = pd.DataFrame(akt3_drugs).drop_duplicates(subset=["drug_name"])
    print("\n  AKT3 unique drugs (top 20 by row_max_clin_stage):")
    print(akt3_drug_df[["drug_name","drug_type","max_phase","row_max_clin_stage"]]
          .head(20).to_string(index=False))

# ---------- 4. Drill into MK-2206 + capivasertib specifically ----------
print("\n=== 4. MK-2206 + capivasertib drug detail + adverse events ===")
DRUG_SEARCH_Q = """query($q:String!) {
  search(queryString:$q, entityNames:["drug"]) { hits { id name entity } }
}"""
DRUG_DETAIL_Q = """query($chembl:String!) {
  drug(chemblId:$chembl) {
    id name synonyms tradeNames drugType maximumClinicalStage
    mechanismsOfAction { rows { mechanismOfAction targetName actionType } }
    adverseEvents(page:{index:0,size:25}) { count criticalValue rows { name count logLR meddraCode } }
  }
}"""
drug_ae_rows = []
for drug_q in ["MK-2206","capivasertib","Azeliragon"]:
    print(f"\n  -- {drug_q} --")
    d = gq(DRUG_SEARCH_Q, {"q": drug_q})
    hits = d.get("search",{}).get("hits",[])
    if not hits:
        print(f"    no hit for {drug_q}"); continue
    chembl = hits[0]["id"]; print(f"    ChEMBL ID: {chembl}")
    dd = gq(DRUG_DETAIL_Q, {"chembl": chembl})
    drug_d = dd.get("drug")
    if not drug_d:
        print(f"    no detail"); continue
    print(f"    Name={drug_d.get('name')}  Type={drug_d.get('drugType')}  MaxStage={drug_d.get('maximumClinicalStage')}")
    moa_rows = (drug_d.get("mechanismsOfAction") or {}).get("rows", [])
    for m in moa_rows[:3]:
        print(f"    MoA: {m.get('mechanismOfAction')} on {m.get('targetName')} ({m.get('actionType')})")
    # indications not easily fetched in current schema; skip
    ae = drug_d.get("adverseEvents") or {}
    if ae.get("count",0) > 0:
        print(f"    Adverse events (top by logLR):")
        for r in (ae.get("rows") or [])[:15]:
            lr_val = r.get('logLR')
            lr_s = f"{lr_val:.2f}" if lr_val is not None else "NA"
            print(f"      {r.get('name')}  count={r.get('count')}  logLR={lr_s}")
            drug_ae_rows.append({
                "drug": drug_d.get("name"), "chembl": chembl,
                "ae_name": r.get("name"), "ae_count": r.get("count"),
                "ae_logLR": r.get("logLR")})
    time.sleep(0.3)

if drug_ae_rows:
    ae_df = pd.DataFrame(drug_ae_rows)
    ae_df.to_csv("results/tables/akt3_drug_adverse_events.tsv", sep="\t", index=False)
    print(f"\n  AE saved: {len(ae_df)} rows")

# ---------- 5. Target safety liabilities (Open Targets) ----------
print("\n=== 5. Target safety liabilities (Open Targets TargetSafety) ===")
SAFETY_Q = """query($ensg:String!) {
  target(ensemblId:$ensg) {
    approvedSymbol
    safetyLiabilities {
      event eventId datasource literature
    }
  }
}"""
saf_rows = []
for sym in ["AKT3","AGER","FGF2"]:
    if not ensg_map.get(sym): continue
    d = gq(SAFETY_Q, {"ensg": ensg_map[sym]})
    t = d.get("target") or {}
    sl = t.get("safetyLiabilities") or []
    print(f"\n  {sym}: {len(sl)} safety liabilities")
    for s in sl[:10]:
        print(f"    {s.get('event')}  src={s.get('datasource')}")
        saf_rows.append({
            "gene": sym, "event": s.get("event"), "event_id": s.get("eventId"),
            "datasource": s.get("datasource"),
            "literature": ",".join(s.get("literature") or [])})
if saf_rows:
    pd.DataFrame(saf_rows).to_csv(
        "results/tables/ager_akt3_targetsafety.tsv", sep="\t", index=False)
    print(f"\n  safety saved: {len(saf_rows)} rows")
else:
    print("  no safety liabilities returned")

print("\n=== Summary for manuscript ===")
print("AKT3 (Tier-2 promoted): druggable via multiple AKT inhibitors (MK-2206, capivasertib).")
print("Capivasertib already approved (HR+ HER2- breast cancer, 2023) — fast repurposing path.")
print("MK-2206: Phase II in multiple cancers (discontinued for pancreatic, active for some).")
print("Safety: AKT inhibition AEs = hyperglycemia, rash, diarrhea, stomatitis, pneumonitis.")
print("For periodontitis as indication: low-dose local delivery (mouth rinse, gingival gel)")
print("could avoid systemic AEs. Stomatitis as AE is ironic for perio but suggests careful dosing.")
print("\nDone.")
