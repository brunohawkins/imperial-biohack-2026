#!/usr/bin/env python3
"""Control for lit_check.py: the same Amass check on random universe genes outside every list.

    python src/target_clf/lit_control.py [--n 50]   # -> results/target_clf/lit_check_control.csv

Without this, "41 of 135 have strong biology" has no reference point: the universe was itself
built from IBD-related evidence, so a random member may score just as well.
"""
import argparse
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent.parent))
import common as C  # noqa: E402
import lit_check as L  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, default=50)
a = ap.parse_args()
f = pd.read_parquet(C.OUT / "features.parquet")[["gene_id", "symbol", "y"]].dropna(subset=["symbol"])
taken = set().union(*[set(v) for v in C.lists().values()])
for v in ("a", "b"):
    taken |= set(pd.read_csv(C.OUT / f"top100_{v}.csv").gene_id)
pool = f[~f.gene_id.isin(taken)]
pick = pool.sample(a.n, random_state=0)
names = L.gene_names()
rows = []
for r in pick.itertuples():
    ev = L.check(r.symbol, r.gene_id, names.get(r.gene_id))
    cls, basis = L.classify(ev)
    rows.append({"symbol": r.symbol, "gene_id": r.gene_id, "pinnacle_label": r.y, "class": cls, "basis": basis,
                 "n_ibd_papers": len(ev["papers"])})
    print(f"  {r.symbol:10s} {cls:15s} papers {len(ev['papers']):2d}", flush=True)
out = pd.DataFrame(rows)
out.to_csv(C.OUT / "lit_check_control.csv", index=False)
print(out["class"].value_counts().to_dict())
