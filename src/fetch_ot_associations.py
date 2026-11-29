#!/usr/bin/env python3
"""Open Targets overall IBD/CD/UC associations - our best proxy for the hidden list,
which the brief says draws on 'genetic, clinical and experimental evidence'."""
import json, pathlib, urllib.request
import pandas as pd
API = "https://api.platform.opentargets.org/api/v4/graphql"
R = pathlib.Path(__file__).resolve().parent.parent
Q = """query A($id:String!,$i:Int!){ disease(efoId:$id){ id name
  associatedTargets(page:{index:$i,size:500}){ count rows{ score
    target{ id approvedSymbol } datatypeScores{ id score } } } } }"""
def post(v):
    req = urllib.request.Request(API, json.dumps({"query":Q,"variables":v}).encode(),
          {"Content-Type":"application/json","User-Agent":"research-client"})
    return json.loads(urllib.request.urlopen(req, timeout=120).read())["data"]["disease"]
rows=[]
for did in ["MONDO_0005265","MONDO_0005011","MONDO_0005101"]:
    d = post({"id":did,"i":0}); assert d, f"{did} returned null"
    for r in d["associatedTargets"]["rows"]:
        row={"disease":d["name"],"ensembl_id":r["target"]["id"],
             "gene_symbol":r["target"]["approvedSymbol"],"overall":r["score"]}
        row.update({f"dt_{x['id']}":x["score"] for x in r["datatypeScores"]})
        rows.append(row)
    print(f"{d['name']}: {d['associatedTargets']['count']:,} associated, took top 500")
df=pd.DataFrame(rows); out=R/"data/reference/opentargets_ibd_associations.csv"
df.to_csv(out,index=False); print("wrote",out,len(df))
