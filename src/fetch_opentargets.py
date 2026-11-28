"""Fetch Open Targets Platform associations for Crohn disease and IBD (overall + per-datatype scores).
Usage: python -I src/fetch_opentargets.py data/priors
Writes data/priors/opentargets_<disease>.csv
"""
import sys, json, time, urllib.request
import pandas as pd

OUT = sys.argv[1]
API = "https://api.platform.opentargets.org/api/v4/graphql"
DISEASES = {"MONDO_0005011": "crohn", "MONDO_0005265": "ibd", "MONDO_0005101": "uc"}
Q = """query($id:String!,$i:Int!,$s:Int!){ disease(efoId:$id){ id name
  associatedTargets(page:{index:$i,size:$s}){ count rows{ score
    target{ id approvedSymbol biotype }
    datatypeScores{ id score } } } } }"""


def post(q, v):
    req = urllib.request.Request(API, data=json.dumps({"query": q, "variables": v}).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)


for did, name in DISEASES.items():
    rows, i, size = [], 0, 500
    while True:
        d = post(Q, {"id": did, "i": i, "s": size})["data"]["disease"]["associatedTargets"]
        for r in d["rows"]:
            rec = {"gene_id": r["target"]["id"], "symbol": r["target"]["approvedSymbol"],
                   "biotype": r["target"]["biotype"], "ot_overall": r["score"]}
            rec.update({f"ot_{x['id']}": x["score"] for x in r["datatypeScores"]})
            rows.append(rec)
        i += 1
        if i * size >= d["count"] or not d["rows"]:
            break
        time.sleep(0.2)
    df = pd.DataFrame(rows).fillna(0)
    df.to_csv(f"{OUT}/opentargets_{name}.csv", index=False)
    print(name, did, d["count"], df.shape, df.columns.tolist(), flush=True)
    print(df.head(25)[["symbol", "ot_overall"] + [c for c in df.columns if c in
          ("ot_genetic_association", "ot_known_drug", "ot_literature", "ot_animal_model")]].to_string(), flush=True)
