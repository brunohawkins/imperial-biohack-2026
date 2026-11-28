"""Fetch Open Targets tractability buckets for every non-excluded gene in results/gene_evidence.csv.

Output: data/priors/opentargets_tractability.csv
  gene_id, symbol, sm_clinical, sm_discovery, ab_clinical, ab_accessible, other_clinical, s_tract
s_tract: 1.0 clinical-stage modality (SM/AB/PR/OC), 0.7 SM ligand/pocket evidence or AB-accessible
(surface/secreted), 0.4 PROTAC/other evidence, 0 none.
Usage: python -I src/fetch_tractability.py
"""
import json, time, urllib.request
import pandas as pd

URL = "https://api.platform.opentargets.org/api/v4/graphql"
Q = "query($ids:[String!]!){ targets(ensemblIds:$ids){ id approvedSymbol tractability{label modality value} } }"
CLIN = {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}
SM_DISC = {"Structure with Ligand", "High-Quality Ligand", "High-Quality Pocket", "Med-Quality Pocket", "Druggable Family"}
AB_ACC = {"UniProt loc high conf", "GO CC high conf", "UniProt SigP or TMHMM"}


def post(ids, tries=4):
    body = json.dumps({"query": Q, "variables": {"ids": ids}}).encode()
    for k in range(tries):
        try:
            req = urllib.request.Request(URL, body, {"Content-Type": "application/json"})
            return json.load(urllib.request.urlopen(req, timeout=60))["data"]["targets"]
        except Exception as e:  # noqa: BLE001
            print("retry", k, e, flush=True); time.sleep(3 * (k + 1))
    raise RuntimeError("Open Targets request failed")


ev = pd.read_csv("results/gene_evidence.csv", usecols=["gene_id", "excluded"])
ids = ev.loc[~ev.excluded.astype(bool), "gene_id"].dropna().unique().tolist()
rows = []
for i in range(0, len(ids), 400):
    for t in post(ids[i:i + 400]):
        on = [(x["modality"], x["label"]) for x in (t["tractability"] or []) if x["value"]]
        r = dict(gene_id=t["id"], symbol=t["approvedSymbol"],
                 sm_clinical=any(m == "SM" and l in CLIN for m, l in on),
                 sm_discovery=any(m == "SM" and l in SM_DISC for m, l in on),
                 ab_clinical=any(m == "AB" and l in CLIN for m, l in on),
                 ab_accessible=any(m == "AB" and l in AB_ACC for m, l in on),
                 other_clinical=any(m in ("PR", "OC") and l in CLIN for m, l in on),
                 other_any=any(m in ("PR", "OC") for m, l in on))
        rows.append(r)
    print(f"{min(i + 400, len(ids))}/{len(ids)}", flush=True)
d = pd.DataFrame(rows)
d["s_tract"] = 0.0
d.loc[d.other_any, "s_tract"] = 0.4
d.loc[d.sm_discovery | d.ab_accessible, "s_tract"] = 0.7
d.loc[d.sm_clinical | d.ab_clinical | d.other_clinical, "s_tract"] = 1.0
d.drop(columns="other_any").to_csv("data/priors/opentargets_tractability.csv", index=False)
print(d.s_tract.value_counts().sort_index())
