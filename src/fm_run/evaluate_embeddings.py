#!/usr/bin/env python3
"""Evaluate cell embeddings: does the model see disease, or just donors?

Two questions, reported side by side:
  1. Disease separation - can a classifier recover `condition` from the
     embedding, WITHIN each cell type, with folds split BY DONOR (never by
     cell)? Macro F1, since classes are imbalanced.
  2. Donor leakage - what fraction of each cell's nearest neighbours come from
     the same donor, versus what chance would give? High leakage means the
     embedding encodes the person, not the biology.

Usage:
    python src/fm_run/evaluate_embeddings.py --baseline pca
    python src/fm_run/evaluate_embeddings.py --emb outputs/embeddings/emb_geneformer.npy \
        --obs outputs/embeddings/emb_geneformer_obs.csv --name geneformer
"""
from __future__ import annotations
import argparse
import json
import pathlib
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import GroupKFold
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

R = pathlib.Path(__file__).resolve().parents[2]
INPUT = R / "data/atlas/fm_input_focus.h5ad"
OUT = R / "outputs/embeddings"


def pca_baseline(n_hvg: int = 2000, n_pcs: int = 50, seed: int = 0):
    import scanpy as sc
    import anndata as ad
    a = ad.read_h5ad(INPUT)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=n_hvg, flavor="seurat")
    a = a[:, a.var.highly_variable].copy()
    sc.pp.scale(a, max_value=10)
    sc.tl.pca(a, n_comps=n_pcs, random_state=seed)
    return a.obsm["X_pca"].astype(np.float32), a.obs.copy()


def random_baseline(obs: pd.DataFrame, dim: int = 50, seed: int = 0):
    """Control: structureless noise. Anything near this has learned nothing."""
    return np.random.default_rng(seed).normal(size=(len(obs), dim)).astype(np.float32)


def disease_separation(emb, obs, contrast=("Healthy", "CD_inflamed"), n_splits=5):
    rows = []
    for lab, g in obs.groupby("label"):
        m = g["condition"].isin(contrast)
        sub = g[m]
        if sub["condition"].astype(str).nunique() < 2:
            continue
        donors = sub["individual_id"].to_numpy(dtype=str)
        n_don = len(set(donors))
        k = min(n_splits, n_don)
        if k < 2 or sub["condition"].astype(str).value_counts().min() < 10:
            rows.append({"label": lab, "macro_f1": np.nan, "n_cells": len(sub),
                         "n_donors": n_don, "note": "too few"})
            continue
        X = emb[obs.index.get_indexer(sub.index)]
        y = (sub["condition"] == contrast[1]).astype(int).values
        preds = np.full(len(y), -1)
        for tr, te in GroupKFold(n_splits=k).split(X, y, donors):
            if len(set(y[tr])) < 2:
                continue
            sc = StandardScaler().fit(X[tr])
            clf = LogisticRegression(max_iter=2000, class_weight="balanced", C=0.5)
            clf.fit(sc.transform(X[tr]), y[tr])
            preds[te] = clf.predict(sc.transform(X[te]))
        ok = preds >= 0
        f1 = f1_score(y[ok], preds[ok], average="macro") if ok.sum() else np.nan
        rows.append({"label": lab, "macro_f1": round(float(f1), 3),
                     "n_cells": len(sub), "n_donors": n_don, "note": ""})
    return pd.DataFrame(rows)


def donor_leakage(emb, obs, k: int = 15, max_cells: int = 6000, seed: int = 0):
    """Same-donor fraction among kNN, against the within-cell-type chance rate."""
    rng = np.random.default_rng(seed)
    idx = np.arange(len(obs))
    if len(idx) > max_cells:
        idx = np.sort(rng.choice(idx, max_cells, replace=False))
    X = StandardScaler().fit_transform(emb[idx])
    donors = obs["individual_id"].to_numpy(dtype=str)[idx]
    labels = obs["label"].to_numpy(dtype=str)[idx]
    nn = NearestNeighbors(n_neighbors=k + 1).fit(X)
    _, nbr = nn.kneighbors(X)
    same = (donors[nbr[:, 1:]] == donors[:, None]).mean()
    # chance: probability two random cells of the same type share a donor
    chance = np.mean([
        ((pd.Series(donors[labels == l]).value_counts() / (labels == l).sum()) ** 2).sum()
        for l in np.unique(labels)])
    return float(same), float(chance)


def evaluate(name: str, emb: np.ndarray, obs: pd.DataFrame) -> dict:
    obs = obs.reset_index(drop=True)
    sep = disease_separation(emb, obs)
    same, chance = donor_leakage(emb, obs)
    summary = {
        "model": name, "dim": int(emb.shape[1]),
        "median_macro_f1_inflamed_vs_healthy": round(float(sep.macro_f1.median()), 3),
        "same_donor_knn_rate": round(same, 3),
        "chance_same_donor_rate": round(chance, 3),
        "donor_leakage_ratio": round(same / chance, 1) if chance else None,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    sep.assign(model=name).to_csv(OUT / f"eval_{name}_per_celltype.csv", index=False)
    (OUT / f"eval_{name}_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\n=== {name} ===")
    print(sep.to_string(index=False))
    print(json.dumps(summary, indent=2))
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--baseline", choices=["pca", "random"])
    ap.add_argument("--emb")
    ap.add_argument("--obs")
    ap.add_argument("--name")
    a = ap.parse_args()

    if a.baseline == "pca":
        emb, obs = pca_baseline()
        evaluate("hvg_pca", emb, obs)
        np.save(OUT / "emb_hvg_pca.npy", emb)
        obs.to_csv(OUT / "emb_hvg_pca_obs.csv")
        _, obs2 = emb, obs
        evaluate("random_control", random_baseline(obs2), obs2)
    elif a.emb:
        emb = np.load(a.emb)
        obs = pd.read_csv(a.obs, index_col=0)
        assert len(obs) == emb.shape[0], "embedding rows != obs rows"
        evaluate(a.name or pathlib.Path(a.emb).stem, emb, obs)
    else:
        ap.error("give --baseline or --emb/--obs")


if __name__ == "__main__":
    main()
