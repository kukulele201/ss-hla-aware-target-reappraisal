#!/usr/bin/env python3
"""
05_opentargets_coloc_lookup.py    (perio Stage B supplementary, v2)

Query Open Targets v4 GraphQL for precomputed colocalisation evidence on
Tier-2 candidates (FGF2, SUSD1, TANK, FGR, DNMBP, TIMD4).

Schema (probed 2026-04-21):
  Target.credibleSets(page) → Connection<CredibleSet>
  CredibleSet has: studyLocusId, studyId, studyType, chromosome, position,
                   pValueMantissa, pValueExponent, beta, standardError,
                   colocalisation(page) → Connection<Colocalisation>
  Colocalisation has: h3, h4, clpp, colocalisationMethod, rightStudyType,
                      otherStudyLocus (CredibleSet)
  Study has: id, traitFromSource, projectId, pubmedId, publicationTitle,
             publicationFirstAuthor, nSamples, diseases [{id,name}]

Strategy:
  1) For each target, fetch first ~200 credibleSets with their inline coloc rows.
  2) Cache study metadata (id → trait+publication+samples+diseases) on demand.
  3) Filter coloc edges by (a) h4 >= 0.5, OR (b) trait/disease mentions perio /
     dental / immune / inflammation keywords.

Output: results/tables/stageB_opentargets_coloc.tsv
"""
import json
import sys
import csv
import time
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import HTTPError

ROOT = Path("/mnt/data3t/periodontistMR")
OUT = ROOT / "results/tables/stageB_opentargets_coloc.tsv"
OUT.parent.mkdir(parents=True, exist_ok=True)

TIER2 = ["FGF2", "SUSD1", "TANK", "FGR", "DNMBP", "TIMD4"]
OT = "https://api.platform.opentargets.org/api/v4/graphql"
KEYWORDS = (
    "periodont", "parodon", "gingiv", "dental", "tooth", "caries",
    "crohn", "rheumat", "inflammat", "immune", "ulcerat", "arthrit",
    "psorias", "atopic", "lupus", "eczema", "ankylo", "spondyl",
    "ibd", "asthma", "uveit", "celiac", "colitis", "sjogren",
)


def gql(query: str, variables: dict | None = None, retries: int = 3):
    body = json.dumps({"query": query, "variables": variables or {}}).encode()
    last_err = None
    for attempt in range(retries):
        try:
            req = Request(OT, data=body, headers={"Content-Type": "application/json"})
            with urlopen(req, timeout=45) as r:
                return json.loads(r.read())
        except HTTPError as e:
            last_err = e
            if e.code in (502, 503, 504, 429):
                time.sleep(2 ** attempt)
                continue
            try:
                msg = e.read().decode()[:500]
            except Exception:
                msg = "<no body>"
            raise RuntimeError(f"HTTP {e.code} on OT query: {msg}\nQuery: {query[:300]}")
        except Exception as e:
            last_err = e
            time.sleep(2 ** attempt)
    raise RuntimeError(f"Persistent failure after {retries}: {last_err}")


def resolve_target(symbol: str) -> str | None:
    q = ('{ search(queryString:"%s", entityNames:["target"]) '
         '{ hits { id name entity } } }' % symbol)
    d = gql(q)
    for h in d.get("data", {}).get("search", {}).get("hits", []):
        if h.get("entity") == "target" and h.get("name", "").upper() == symbol.upper():
            return h["id"]
    return None


CS_QUERY = """
query TargetCredibleSets($ensemblId: String!, $size: Int!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    credibleSets(page: {size: $size, index: 0}) {
      count
      rows {
        studyLocusId
        studyId
        studyType
        chromosome
        position
        beta
        standardError
        pValueMantissa
        pValueExponent
        colocalisation(page: {size: 50, index: 0}) {
          count
          rows {
            h3
            h4
            clpp
            colocalisationMethod
            rightStudyType
            otherStudyLocus {
              studyLocusId
              studyId
              studyType
            }
          }
        }
      }
    }
  }
}
"""

STUDY_QUERY = """
query S($id: String!) {
  study(studyId: $id) {
    id
    traitFromSource
    projectId
    nSamples
    pubmedId
    publicationTitle
    publicationFirstAuthor
    diseases { id name }
  }
}
"""

study_cache = {}


def study_meta(study_id: str) -> dict:
    if study_id in study_cache:
        return study_cache[study_id]
    try:
        d = gql(STUDY_QUERY, {"id": study_id})
        s = d.get("data", {}).get("study") or {}
    except Exception:
        s = {}
    study_cache[study_id] = s
    return s


def trait_text(s: dict) -> str:
    parts = []
    if s.get("traitFromSource"):
        parts.append(s["traitFromSource"])
    for dx in s.get("diseases") or []:
        if dx.get("name"):
            parts.append(dx["name"])
    return " | ".join(parts)


def keep_coloc(h4: float | None, trait: str) -> bool:
    if h4 is not None and h4 >= 0.5:
        return True
    t = (trait or "").lower()
    return any(k in t for k in KEYWORDS)


def run():
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow([
            "target_symbol", "target_ensembl",
            "src_studyLocus", "src_studyType", "src_studyId", "src_chr", "src_pos",
            "src_beta", "src_p_mantissa", "src_p_exponent",
            "coloc_method", "h3", "h4", "clpp", "rightStudyType",
            "other_studyLocus", "other_studyId", "other_studyType",
            "other_trait", "other_project", "other_pubmed",
            "other_publicationTitle", "other_nSamples",
            "kept_reason",
        ])
        n_rows = 0
        n_high = 0
        n_kw = 0
        for sym in TIER2:
            ens = resolve_target(sym)
            print(f"\n=== {sym}  ens={ens} ===", flush=True)
            if not ens:
                continue
            try:
                d = gql(CS_QUERY, {"ensemblId": ens, "size": 200})
            except Exception as e:
                print(f"  ERR: {e}", flush=True)
                continue
            tgt = d.get("data", {}).get("target") or {}
            cs = (tgt.get("credibleSets") or {}).get("rows") or []
            print(f"  credibleSets: {len(cs)} (of total {(tgt.get('credibleSets') or {}).get('count')})",
                  flush=True)
            kept_for_target = 0
            for c in cs:
                colocs = (c.get("colocalisation") or {}).get("rows") or []
                if not colocs:
                    continue
                for co in colocs:
                    other = (co.get("otherStudyLocus") or {})
                    o_studyId = other.get("studyId") or ""
                    o_meta = study_meta(o_studyId) if o_studyId else {}
                    trait = trait_text(o_meta)
                    h4 = co.get("h4")
                    h3 = co.get("h3")
                    reason = []
                    if h4 is not None and h4 >= 0.5:
                        reason.append(f"h4_ge_0.5({h4:.3f})")
                        n_high += 1
                    if any(k in (trait or "").lower() for k in KEYWORDS):
                        reason.append("keyword")
                        n_kw += 1
                    if not reason:
                        continue
                    kept_for_target += 1
                    n_rows += 1
                    w.writerow([
                        sym, ens,
                        c.get("studyLocusId"), c.get("studyType"), c.get("studyId"),
                        c.get("chromosome"), c.get("position"),
                        c.get("beta"), c.get("pValueMantissa"), c.get("pValueExponent"),
                        co.get("colocalisationMethod"), h3, h4, co.get("clpp"),
                        co.get("rightStudyType"),
                        other.get("studyLocusId"), o_studyId, other.get("studyType"),
                        trait,
                        o_meta.get("projectId"),
                        o_meta.get("pubmedId"),
                        o_meta.get("publicationTitle"),
                        o_meta.get("nSamples"),
                        ";".join(reason),
                    ])
                    flag = ""
                    if h4 and h4 >= 0.8:    flag = "  *** H4>=0.8 ***"
                    elif h4 and h4 >= 0.5:  flag = "  ** H4>=0.5 **"
                    print(f"  {sym}[{c.get('studyType')}]: h4={h4:.3f} h3={h3:.3f} "
                          f"src={c.get('studyId','?')[:40]:40s}  → {trait[:90]}{flag}",
                          flush=True)
            print(f"  → kept {kept_for_target} for {sym}", flush=True)
        print(f"\nWrote {n_rows} rows  ({n_high} h4>=0.5 hits, {n_kw} keyword-matched)",
              flush=True)
        print(f"Output: {OUT}", flush=True)


if __name__ == "__main__":
    run()
