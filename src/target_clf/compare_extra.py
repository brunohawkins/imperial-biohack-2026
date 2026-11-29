#!/usr/bin/env python3
"""Extra comparisons: druggability-anchored ablations and the add-only blend on v5_final.

    python src/target_clf/compare_extra.py   # -> results/target_clf/cv_ablation_extra.csv, blend_v5_final.csv
"""
import json
import sys
import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import common as C  # noqa: E402
import train as T  # noqa: E402

df = pd.read_parquet(C.OUT / "features.parquet")
fs = json.loads((C.OUT / "feature_sets.json").read_text())
S = fs["sets"]
y = df.y.to_numpy(float)
groups = T.build_groups(df.gene_id.tolist(), ~np.isnan(y))
sim = T.Similarity(df.gene_id.tolist())
D, E, K, G = S["druggability"], S["expression"], S["knockout_pca"] + S["knockout_gf"], S["gf_context"]
var = {"druggability": (D, False), "druggability+expression": (D + E, False),
       "druggability+expression+knockout": (D + E + K, False),
       "druggability+expression+geneformer": (D + E + G, True),
       "druggability+expression+de+specificity": (D + E + S["de"] + S["specificity"], False)}
rows = []
for name, (cols, us) in var.items():
    X = df[cols].to_numpy(float)
    r = Parallel(n_jobs=-1)(delayed(T.cv_scores)(X, y, groups, sim, us, s) for s in range(5))
    a = [T.auc(y, x) for x in r]
    rows.append({"variant": name, "auroc_mean": np.mean([v[0] for v in a]), "auroc_sd": np.std([v[0] for v in a]),
                 "ap_mean": np.mean([v[1] for v in a])})
    print(f"{name:42s} AUROC {rows[-1]['auroc_mean']:.3f} ± {rows[-1]['auroc_sd']:.3f}  AP {rows[-1]['ap_mean']:.3f}", flush=True)
pd.DataFrame(rows).to_csv(C.OUT / "cv_ablation_extra.csv", index=False, float_format="%.4f")

L = C.lists()
hidden = set(L["OT_crohn_top100"])
pin = set(df.loc[df.y == 1, "gene_id"])
out = []
for v in ("a", "b"):
    s = pd.read_csv(C.OUT / f"scores_{v}.csv").set_index("gene_id").score
    for base in ("v3", "v5_final"):
        h0 = T.proxy(L[base], hidden)
        for w in (0.1, 0.25, 0.5, 1.0):
            bl = T.blend(L[base], s, w)
            h, ov, rq = T.proxy(bl, hidden)
            out.append({"variant": v, "base": base, "w": w, "base_hits": h0[0], "proxy_hits": h, "hit_recovery": ov + rq,
                        "base_hit_recovery": h0[1] + h0[2], "pinnacle_hits": len(set(bl) & pin),
                        "base_pinnacle": len(set(L[base]) & pin), "n_changed": len(set(bl) - set(L[base]))})
o = pd.DataFrame(out)
o.to_csv(C.OUT / "blend_all.csv", index=False, float_format="%.2f")
print(o.to_string(index=False))
