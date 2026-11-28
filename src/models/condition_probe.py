#!/usr/bin/env python3
"""Does an embedding separate CD_inflamed from Healthy on donors it never saw?

    python src/models/condition_probe.py                       # HVG+PCA baseline only
    python src/models/condition_probe.py --emb NAME=train.npy,val.npy ...

A logistic regression is fit on Discovery-donor cells and scored on Replication
donors (the split in data/helical/). Reported per cell type, because the
monocyte and CCL3/4+ macrophage subsets are almost all inflamed: pooled accuracy
would reward an embedding for knowing cell type, not disease. The donor-level
AUROC (mean probability per donor x cell type) is the number to trust; cells
from one donor are not independent.
"""
from __future__ import annotations
import argparse
import pathlib
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score, roc_auc_score
from sklearn.preprocessing import StandardScaler

R = pathlib.Path(__file__).resolve().parent.parent.parent
D = R / "data/helical"
MIN_DONORS = 5  # per class, per cell type, to report a donor-level AUROC


def hvg_pca(tr: ad.AnnData, va: ad.AnnData, n_hvg: int = 2000, n_pc: int = 50) -> tuple[np.ndarray, np.ndarray]:
    """log1p(CP10k) -> top-variance genes and SVD fitted on train only."""
    def norm(a: ad.AnnData) -> sp.csr_matrix:
        X = sp.csr_matrix(a.X, dtype=np.float32)
        X = sp.diags(1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1)) @ X
        X.data = np.log1p(X.data)
        return X
    Xt, Xv = norm(tr), norm(va)
    mu = np.asarray(Xt.mean(0)).ravel()
    var = np.asarray(Xt.multiply(Xt).mean(0)).ravel() - mu ** 2
    g = np.argsort(-var)[:n_hvg]
    svd = TruncatedSVD(n_pc, random_state=0).fit(Xt[:, g])
    return svd.transform(Xt[:, g]), svd.transform(Xv[:, g])


def probe(name: str, Et: np.ndarray, Ev: np.ndarray, ot: pd.DataFrame, ov: pd.DataFrame) -> pd.DataFrame:
    sc = StandardScaler().fit(Et)
    yt, yv = (ot["condition"] == "CD_inflamed").to_numpy(), (ov["condition"] == "CD_inflamed").to_numpy()
    rows = []
    for lab in ["ALL", *sorted(ov["label"].unique())]:
        mt = np.ones(len(ot), bool) if lab == "ALL" else (ot["label"] == lab).to_numpy()
        mv = np.ones(len(ov), bool) if lab == "ALL" else (ov["label"] == lab).to_numpy()
        if len(set(yt[mt])) < 2 or len(set(yv[mv])) < 2:
            continue
        clf = LogisticRegression(max_iter=2000, C=0.1, class_weight="balanced").fit(sc.transform(Et[mt]), yt[mt])
        p = clf.predict_proba(sc.transform(Ev[mv]))[:, 1]
        don = pd.DataFrame({"d": ov["individual_id"].to_numpy()[mv], "y": yv[mv], "p": p}).groupby("d").mean()
        ok = don["y"].value_counts().min() >= MIN_DONORS and don["y"].nunique() == 2
        rows.append({"embedding": name, "label": lab, "val_cells": int(mv.sum()),
                     "val_donors": len(don), "cell_auroc": roc_auc_score(yv[mv], p),
                     "cell_macro_f1": f1_score(yv[mv], p > 0.5, average="macro"),
                     "donor_auroc": roc_auc_score(don["y"], don["p"]) if ok else np.nan})
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--emb", action="append", default=[], help="NAME=train.npy,val.npy (rows in dataset order)")
    args = ap.parse_args()
    tr, va = ad.read_h5ad(D / "ibdverse_focus_train.h5ad"), ad.read_h5ad(D / "ibdverse_focus_val.h5ad")
    embs = {"hvg_pca": hvg_pca(tr, va)}
    rng = np.random.default_rng(0)
    embs["random_proj"] = tuple(np.asarray(a.X @ rng.standard_normal((a.n_vars, 50)).astype(np.float32))
                                for a in (tr, va))
    for spec in args.emb:
        name, paths = spec.split("=")
        Et, Ev = (np.load(p) for p in paths.split(","))
        assert len(Et) == tr.n_obs and len(Ev) == va.n_obs, f"{name}: row count does not match the datasets"
        embs[name] = (Et, Ev)
    res = pd.concat([probe(k, *v, tr.obs, va.obs) for k, v in embs.items()], ignore_index=True)
    out = R / "outputs/condition_probe.tsv"
    res.to_csv(out, sep="\t", index=False, float_format="%.3f")
    print(res.pivot(index="label", columns="embedding", values="donor_auroc").round(3).to_string())
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
