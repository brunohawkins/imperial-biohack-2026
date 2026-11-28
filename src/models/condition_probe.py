#!/usr/bin/env python3
"""Does an embedding separate CD_inflamed from Healthy on donors it never saw?

    python src/models/condition_probe.py                       # HVG+PCA baseline only
    python src/models/condition_probe.py --emb NAME=train.npy,val.npy ...
    python src/models/condition_probe.py --modal outputs/modal/geneformer_condition.npz --modal outputs/modal/scgpt_condition.npz

Zero-shot embeddings (no training on this data) are read out two ways: the
centroid score uses no fitted weights at all; the logistic regression is a probe.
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
        rows.append({"embedding": name, "method": "logreg", "label": lab, "val_cells": int(mv.sum()),
                     "val_donors": len(don), "cell_auroc": roc_auc_score(yv[mv], p),
                     "cell_macro_f1": f1_score(yv[mv], p > 0.5, average="macro"),
                     "donor_auroc": roc_auc_score(don["y"], don["p"]) if ok else np.nan})
        rows.append(centroid(name, lab, Et[mt], yt[mt], Ev[mv], yv[mv], ov["individual_id"].to_numpy()[mv]))
    return pd.DataFrame(rows)


def centroid(name: str, lab: str, Et: np.ndarray, yt: np.ndarray, Ev: np.ndarray, yv: np.ndarray,
             donors: np.ndarray) -> dict:
    """No fitted weights: score = cos(cell, inflamed centroid) - cos(cell, healthy centroid).

    The strictest zero-shot read-out, and the same geometry the perturbation shift uses.
    """
    unit = lambda X: X / np.linalg.norm(X, axis=-1, keepdims=True).clip(1e-12)
    c1, c0 = unit(Et[yt].mean(0)), unit(Et[~yt].mean(0))
    s = unit(Ev) @ c1 - unit(Ev) @ c0
    don = pd.DataFrame({"d": donors, "y": yv, "p": s}).groupby("d").mean()
    ok = don["y"].value_counts().min() >= MIN_DONORS and don["y"].nunique() == 2
    return {"embedding": name, "method": "centroid", "label": lab, "val_cells": len(yv), "val_donors": len(don),
            "cell_auroc": roc_auc_score(yv, s), "cell_macro_f1": np.nan,
            "donor_auroc": roc_auc_score(don["y"], don["p"]) if ok else np.nan}


def head_scores(name: str, logits: np.ndarray, ov: pd.DataFrame) -> pd.DataFrame:
    """The fine-tuned model's own classifier: no probe, just softmax(logits)[CD_inflamed]."""
    z = logits - logits.max(1, keepdims=True)
    p = (np.exp(z) / np.exp(z).sum(1, keepdims=True))[:, 1]
    y = (ov["condition"] == "CD_inflamed").to_numpy()
    rows = []
    for lab in ["ALL", *sorted(ov["label"].unique())]:
        m = np.ones(len(ov), bool) if lab == "ALL" else (ov["label"] == lab).to_numpy()
        if len(set(y[m])) < 2:
            continue
        don = pd.DataFrame({"d": ov["individual_id"].to_numpy()[m], "y": y[m], "p": p[m]}).groupby("d").mean()
        ok = don["y"].value_counts().min() >= MIN_DONORS and don["y"].nunique() == 2
        rows.append({"embedding": name, "method": "own_head", "label": lab, "val_cells": int(m.sum()), "val_donors": len(don),
                     "cell_auroc": roc_auc_score(y[m], p[m]), "cell_macro_f1": f1_score(y[m], p[m] > 0.5, average="macro"),
                     "donor_auroc": roc_auc_score(don["y"], don["p"]) if ok else np.nan})
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--emb", action="append", default=[], help="NAME=train.npy,val.npy (rows in dataset order)")
    ap.add_argument("--modal", type=pathlib.Path, action="append", default=[],
                    help="npz from src/models/modal_{geneformer,scgpt}_condition.py (repeatable)")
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
    extra = []
    for path in args.modal:
        z = np.load(path, allow_pickle=True)  # obs names are saved as object arrays
        assert (z["val_obs_names"] == va.obs_names).all() and (z["train_obs_names"] == tr.obs_names).all()
        m = str(z["model"]) if "model" in z else "geneformer"
        for key in sorted(k[4:-6] for k in z.files if k.startswith("emb_") and k.endswith("_train")):
            tag = "ft" if key == "ft" else f"{key}_zeroshot"  # everything but the fine-tuned model saw no training
            embs[f"{m}_{tag}"] = (z[f"emb_{key}_train"], z[f"emb_{key}_val"])
        extra.append(head_scores(f"{m}_ft_head", z["val_logits"], va.obs))
    res = pd.concat([probe(k, *v, tr.obs, va.obs) for k, v in embs.items()] + extra, ignore_index=True)
    out = R / "outputs/condition_probe.tsv"
    res.to_csv(out, sep="\t", index=False, float_format="%.3f")
    print(res.pivot_table(index=["embedding", "method"], columns="label", values="donor_auroc").round(3).to_string())
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
