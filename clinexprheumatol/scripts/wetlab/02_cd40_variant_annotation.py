#!/usr/bin/env python3
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path("/mnt/data3t/ss综合征")
OUT = ROOT / "results" / "wetlab"
OUT.mkdir(parents=True, exist_ok=True)

top = pd.read_csv(OUT / "cd40_coloc_top100_variants.tsv", sep="\t")
top = top.sort_values("SNP.PP.H4", ascending=False).head(20).copy()


def fetch_json(url, timeout=12):
    req = urllib.request.Request(url, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode())


def vep_by_id(rsid):
    url = f"https://rest.ensembl.org/vep/human/id/{urllib.parse.quote(str(rsid))}?content-type=application/json"
    last_error = None
    for _attempt in range(3):
        try:
            return fetch_json(url, timeout=20)
        except Exception as e:
            last_error = str(e)
            time.sleep(1)
    return {"error": last_error}


rows = []
for _, r in top.iterrows():
    rsid = str(r.get("SNP", ""))
    print(f"VEP {rsid}", flush=True)
    data = vep_by_id(rsid) if rsid.startswith("rs") else {"error": "no_rsid"}
    time.sleep(0.25)
    if isinstance(data, dict) and "error" in data:
        rows.append({
            "rank": len(rows) + 1,
            "rsid": rsid,
            "pos_coloc": int(r["pos_e"]),
            "alleles_pqtl": f"{r.get('other_allele_e', '')}/{r.get('effect_allele_e', '')}",
            "SNP_PP_H4": r["SNP.PP.H4"],
            "coloc_pqtl_id": r.get("pqtl_id", ""),
            "finngen_p": r.get("pval_o", ""),
            "pqtl_log10p": r.get("LOG10P", ""),
            "vep_start": "",
            "vep_allele_string": "",
            "most_severe_consequence": "query_failed",
            "cd40_consequences": data["error"],
            "impact": "",
            "amino_acids": "",
            "transcripts": "",
        })
        continue
    rec = data[0]
    cd40 = []
    impacts = []
    aas = []
    transcripts = []
    for tc in rec.get("transcript_consequences", []):
        if tc.get("gene_symbol") == "CD40":
            terms = ",".join(tc.get("consequence_terms", []))
            cd40.append(terms)
            impacts.append(tc.get("impact", ""))
            if tc.get("amino_acids"):
                aas.append(tc.get("amino_acids"))
            transcripts.append(tc.get("transcript_id", ""))
    rows.append({
        "rank": len(rows) + 1,
        "rsid": rsid,
        "pos_coloc": int(r["pos_e"]),
        "alleles_pqtl": f"{r['other_allele_e']}/{r['effect_allele_e']}",
        "SNP_PP_H4": r["SNP.PP.H4"],
        "coloc_pqtl_id": r.get("pqtl_id", ""),
        "finngen_p": r.get("pval_o", ""),
        "pqtl_log10p": r.get("LOG10P", ""),
        "vep_start": rec.get("start", ""),
        "vep_allele_string": rec.get("allele_string", ""),
        "most_severe_consequence": rec.get("most_severe_consequence", ""),
        "cd40_consequences": ";".join(sorted(set(cd40))),
        "impact": ";".join(sorted(set(impacts))),
        "amino_acids": ";".join(sorted(set(aas))),
        "transcripts": ";".join(sorted(set(transcripts[:8]))),
    })

vep = pd.DataFrame(rows)
vep["cum_SNP_PP_H4"] = vep["SNP_PP_H4"].cumsum()
vep.to_csv(OUT / "cd40_top20_vep_annotation.tsv", sep="\t", index=False)


def gtex(endpoint, params):
    url = "https://gtexportal.org/api/v2/association/" + endpoint + "?" + urllib.parse.urlencode(params)
    try:
        print(f"GTEx {endpoint} {params.get('variantId', 'GENE_QUERY')}", flush=True)
        return fetch_json(url, timeout=8)
    except Exception as e:
        return {"error": str(e), "url": url}


gtex_rows = []
variant_formats = []
for _, r in vep.head(5).iterrows():
    if not str(r["rsid"]).startswith("rs"):
        continue
    # GTEx significant endpoints accept rsids for some variants but return no rows for this locus.
    variant_formats.append(str(r["rsid"]))
    if r["vep_start"]:
        vep_start = int(float(r["vep_start"]))
        alleles = str(r["vep_allele_string"]).split("/")
        if len(alleles) >= 2:
            variant_formats.append(f"chr20_{vep_start}_{alleles[0]}_{alleles[1]}_b38")

for variant_id in sorted(set(variant_formats)):
    for endpoint in ["singleTissueSqtl", "singleTissueEqtl"]:
        data = gtex(endpoint, {
            "gencodeId": "ENSG00000101017",
            "variantId": variant_id,
            "datasetId": "gtex_v8",
            "itemsPerPage": 250,
        })
        n = 0
        if isinstance(data, dict) and "data" in data:
            n = len(data["data"])
            if n:
                for d in data["data"]:
                    gtex_rows.append({"endpoint": endpoint, "variant_id": variant_id, **d})
            else:
                gtex_rows.append({"endpoint": endpoint, "variant_id": variant_id, "n_records": 0})
        else:
            gtex_rows.append({"endpoint": endpoint, "variant_id": variant_id, "n_records": 0, "error": data.get("error", "unknown") if isinstance(data, dict) else "unknown"})

for endpoint in ["singleTissueSqtl", "singleTissueEqtl"]:
    data = gtex(endpoint, {
        "gencodeId": "ENSG00000101017",
        "datasetId": "gtex_v8",
        "itemsPerPage": 250,
    })
    if isinstance(data, dict) and "data" in data and len(data["data"]):
        for d in data["data"]:
            gtex_rows.append({"endpoint": endpoint, "variant_id": "GENE_QUERY", **d})
    else:
        gtex_rows.append({"endpoint": endpoint, "variant_id": "GENE_QUERY", "n_records": 0})

pd.DataFrame(gtex_rows).to_csv(OUT / "cd40_gtex_eqtl_sqtl_query.tsv", sep="\t", index=False)
print("wrote", OUT / "cd40_top20_vep_annotation.tsv")
print("wrote", OUT / "cd40_gtex_eqtl_sqtl_query.tsv")
