#!/usr/bin/env python3
"""Extra nulls for the target classifier: per-ablation label permutation and a two-way expression null.

    python src/target_clf/null_extra.py [--n-null 200]   # -> results/target_clf/null_tests_extra.csv

train.py's expression-matched null stratifies on focus-cell expression only. The strongest (a)
feature turned out to be epithelial/plasma expression, so here the labels are also shuffled within
5 x 5 strata of (focus expression, epithelial/plasma expression). Ablation variants get the label
permutation null so each feature family can be judged on its own.
"""
import argparse
import json
import sys
import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import common as C  # noqa: E402
import train as T  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--n-null", type=int, default=200)
a = ap.parse_args()
df = pd.read_parquet(C.OUT / "features.parquet")
fs = json.loads((C.OUT / "feature_sets.json").read_text())
S = fs["sets"]
honest = [c for k in fs["honest"] for c in S.get(k, [])]
y = df.y.to_numpy(float)
lab = np.flatnonzero(~np.isnan(y))
groups = T.build_groups(df.gene_id.tolist(), ~np.isnan(y))
sim = T.Similarity(df.gene_id.tolist())

def strata2d():
    s = np.full(len(y), -1)
    e1, e2 = df.expr_log_focus_max_cpm.to_numpy(float), df.expr_log_epi_plasma_cpm.to_numpy(float)
    ok = lab[~np.isnan(e1[lab]) & ~np.isnan(e2[lab])]
    q1 = pd.qcut(e1[ok], 5, labels=False, duplicates="drop")
    q2 = pd.qcut(e2[ok], 5, labels=False, duplicates="drop")
    s[ok] = q1 * 10 + q2
    return s

st = strata2d()

def perm(kind, k):
    r = np.random.default_rng(5000 + k)
    yp = y.copy()
    if kind == "label":
        yp[lab] = r.permutation(y[lab])
    else:
        for s in np.unique(st[lab]):
            ix = lab[st[lab] == s]
            yp[ix] = r.permutation(y[ix])
    return yp

variants = {
    "a": (honest, True, ["expression_matched_2d"]),
    "knockout_only": (S["knockout_pca"] + S["knockout_gf"], False, ["label"]),
    "knockout_pca_only": (S["knockout_pca"], False, ["label"]),
    "knockout_gf_only": (S["knockout_gf"], False, ["label"]),
    "geneformer_only": (S["knockout_gf"] + S["gf_context"], True, ["label"]),
    "gf_similarity_context_only": (S["gf_context"], True, ["label"]),
    "expr_only": (S["expression"], False, ["label"]),
    "druggability_only": (S["druggability"], False, ["label"]),
    "a_no_druggability": ([c for c in honest if c not in S["druggability"]], True, ["label", "expression_matched_2d"]),
}
rows = []
for name, (cols, use_sim, kinds) in variants.items():
    X = df[cols].to_numpy(float)
    obs = T.auc(y, T.cv_scores(X, y, groups, sim, use_sim, 0))[0]
    obs5 = np.mean([T.auc(y, T.cv_scores(X, y, groups, sim, use_sim, s))[0] for s in range(5)])
    for kind in kinds:
        vals = np.asarray(Parallel(n_jobs=-1)(delayed(lambda k: T.auc(yp := perm(kind, k), T.cv_scores(X, yp, groups, sim, use_sim, 0))[0])(k)
                                             for k in range(a.n_null)))
        p = (1 + (vals >= obs).sum()) / (1 + len(vals))
        rows.append({"variant": name, "null": kind, "observed_auroc_seed0": obs, "observed_auroc_5seeds": obs5,
                     "null_mean": vals.mean(), "null_sd": vals.std(), "null_q95": np.quantile(vals, .95), "p": p, "n": len(vals)})
        print(f"{name:28s} {kind:22s} obs {obs:.3f} (5-seed {obs5:.3f}) null {vals.mean():.3f}±{vals.std():.3f} q95 {np.quantile(vals,.95):.3f} p={p:.4f}", flush=True)
pd.DataFrame(rows).to_csv(C.OUT / "null_tests_extra.csv", index=False, float_format="%.4f")
