#!/usr/bin/env python3
"""loop_checks.py rerun with the valid focus-depth covariate only.

Copy of src/review/loop_checks.py (Claude's) with the invalid subsampling-fraction covariates
(non-myeloid immune fraction, epithelial fraction: non-focus labels are subsampled to ~1,915
cells/condition, so these fractions are artefacts) replaced by log10 total FOCUS cells per donor
- a depth/size covariate that does not touch the exposure (inflammatory myeloid fraction of focus
cells). Reports: unadjusted rho + the 1,000-random-set null (identical computation to the original),
and the partial rho given log10 focus cells -> outputs/review/loop_checks_focusadj.csv.

    PYTHONPATH=src uv run --no-project --with pandas --with numpy --with scipy --with anndata \
        python src/review/loop_checks_noadj.py
"""
from __future__ import annotations
import pathlib
import sys
import numpy as np
import pandas as pd
import anndata as ad
from scipy import stats

R = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(R / "src" / "fable"))
import lane_e_atlas as E  # noqa: E402

OUT = R / "outputs" / "review"
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(0)

a = ad.read_h5ad(R / "data/processed/pseudobulk_focus.h5ad")
fib = a[(a.obs["label"] == "Fibroblasts") & (a.obs["n_cells"] >= 10)]
donors = pd.read_csv(R / "data/processed/obs_summary/donor_table.csv", index_col=0)
cells = pd.read_csv(R / "data/processed/obs_summary/donor_x_label_cells.csv", index_col=0)
ids = fib.obs["individual_id"].values
infl = (donors.loc[ids, "condition"] == "CD_inflamed").values
fib = fib[infl]
ids = ids[infl]

frac = (cells[E.INFL_MYE].sum(1) / cells[E.FOCUS].sum(1)).loc[ids].values
focus_depth = np.log10(cells[E.FOCUS].sum(1)).loc[ids].values

sig = E.load_sig()
X = fib.X.toarray() if hasattr(fib.X, "toarray") else np.asarray(fib.X)
X = X.astype(float)
cpm = X / X.sum(1, keepdims=True) * 1e6
mean_log = np.log2(cpm + 1).mean(0)
var = pd.Index(fib.var_names)
expressed = np.where((mean_log > 0) & (np.log2(cpm + 1).std(0) > 0))[0]
bins = pd.qcut(mean_log[expressed], 10, labels=False, duplicates="drop")
bin_of = dict(zip(expressed, bins))
sig_idx = [var.get_loc(g) for g in sig if g in var]
sig_bins = [bin_of.get(i) for i in sig_idx]


def zscore_mean(idx):
    sub = np.log2(cpm[:, idx] + 1)
    sd = sub.std(0)
    keep = sd > 0
    return ((sub[:, keep] - sub[:, keep].mean(0)) / sd[keep]).mean(1)


obs_score = zscore_mean(sig_idx)
rho_obs = stats.spearmanr(obs_score, frac).statistic
null = []
pool = {b: expressed[bins == b] for b in set(bins)}
for _ in range(1000):
    idx = [rng.choice(pool[b]) for b in sig_bins if b is not None]
    null.append(stats.spearmanr(zscore_mean(idx), frac).statistic)
null = np.array(null)


def partial_spearman(x, y, z):
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    return stats.pearsonr(ex, ey)


pr = partial_spearman(obs_score, frac, focus_depth)
res = {
    "n_inflamed": int(len(ids)),
    "rho_signature_vs_inflmyeloid": round(float(rho_obs), 3),
    "null_median_rho": round(float(np.median(null)), 3),
    "null_95pct_rho": round(float(np.quantile(null, 0.95)), 3),
    "empirical_p": round(float((null >= rho_obs).mean()), 4),
    "rho_focusdepth_vs_inflmyeloid": round(float(stats.spearmanr(focus_depth, frac).statistic), 3),
    "rho_focusdepth_vs_signature": round(float(stats.spearmanr(focus_depth, obs_score).statistic), 3),
    "partial_rho_given_log10_focus_cells": round(float(pr.statistic), 3),
    "partial_p": float(pr.pvalue),
}
pd.Series(res).to_csv(OUT / "loop_checks_focusadj.csv", header=["value"])
for k, v in res.items():
    print(f"{k:36s} {v}")
