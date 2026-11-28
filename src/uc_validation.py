#!/usr/bin/env python3
"""Do our Crohn's-derived targets also move in ulcerative colitis?

Our atlas is Crohn's terminal ileum. The hidden target list is IBD-wide, so a
target that moves in BOTH diseases is a stronger claim than one tested in one.
Smillie 2019 gives us UC colon: 18 UC patients + 12 healthy controls, with
paired inflamed / non-inflamed biopsies from the same patients.

Method, deliberately the same discipline as the main pipeline:
  * pseudobulk by DONOR x compartment (30 donors are the unit, not 365k cells)
  * compare Inflamed vs Healthy within the myeloid and stromal compartments,
    which is where our focus cell types live
  * Welch t-test on log-CPM, Benjamini-Hochberg across the tested genes
  * genes absent from Smillie's 21,784-gene space are reported as NOT TESTABLE,
    never as "did not replicate"

    python src/uc_validation.py [--submission outputs/submission_v3.csv]
"""
from __future__ import annotations
import argparse
import pathlib
import numpy as np
import pandas as pd
import anndata as ad
from scipy import stats

R = pathlib.Path(__file__).resolve().parent.parent
UC = R / "data/atlas/smillie_2019_colon_UC_atlas_365k.h5ad"
OUT = R / "outputs"

# Smillie lineages matching our focus cells (myeloid + stroma)
LINEAGES = ["Myeloid", "Fibroblasts"]


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, float)
    ok = ~np.isnan(p)
    q = np.full_like(p, np.nan)
    pv = p[ok]
    order = np.argsort(pv)
    n = len(pv)
    adj = np.empty(n)
    adj[order] = np.minimum.accumulate((pv[order] * n / (np.arange(n) + 1))[::-1])[::-1]
    q[ok] = np.clip(adj, 0, 1)
    return q


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--submission", default=str(OUT / "submission_v3.csv"))
    ap.add_argument("--min-cells", type=int, default=10)
    a = ap.parse_args()

    sub = pd.read_csv(a.submission).sort_values("rank")
    want = list(sub.gene_symbol.astype(str))

    print(f"reading {UC.name} ...")
    uc = ad.read_h5ad(UC, backed="r")
    obs = uc.obs
    keep = obs["lineage"].astype(str).isin(LINEAGES).to_numpy()
    print(f"  {uc.n_obs:,} cells -> {keep.sum():,} in {LINEAGES}")

    genes = pd.Index(uc.var_names.astype(str))
    present = [g for g in want if g in genes]
    missing = [g for g in want if g not in genes]
    print(f"  {len(present)}/{len(want)} of our genes exist in Smillie's "
          f"{uc.n_vars:,}-gene space ({len(missing)} not testable)")

    sub_idx = np.where(keep)[0]
    gi = genes.get_indexer(present)
    X = uc[sub_idx, :].to_memory().X[:, gi]
    o = obs.iloc[sub_idx]
    donor = o["Subject"].to_numpy(dtype=str)
    health = o["Health"].to_numpy(dtype=str)
    tot = np.asarray(uc[sub_idx].to_memory().X.sum(axis=1)).ravel()

    # pseudobulk: sum counts per donor, CPM over the donor's full library
    rows, meta = [], []
    for d in np.unique(donor):
        for h in ("Healthy", "Inflamed", "Non-inflamed"):
            m = (donor == d) & (health == h)
            if m.sum() < a.min_cells:
                continue
            s = np.asarray(X[m].sum(axis=0)).ravel()
            rows.append(s / max(tot[m].sum(), 1) * 1e6)
            meta.append({"donor": d, "health": h, "n_cells": int(m.sum())})
    P = pd.DataFrame(np.log1p(rows), columns=present)
    M = pd.DataFrame(meta)
    print(f"  pseudobulk: {len(P)} donor x state samples, "
          f"{M.groupby('health').donor.nunique().to_dict()}")

    inf = P[(M.health == "Inflamed").to_numpy()]
    hea = P[(M.health == "Healthy").to_numpy()]
    t, p = stats.ttest_ind(inf, hea, equal_var=False, nan_policy="omit")
    res = pd.DataFrame({
        "gene_symbol": present,
        "uc_log2fc": (inf.mean() - hea.mean()).to_numpy() / np.log(2),
        "uc_p": p, "uc_q": bh(p),
        "uc_mean_inflamed": inf.mean().to_numpy(),
        "uc_mean_healthy": hea.mean().to_numpy(),
    })
    out = sub.merge(res, on="gene_symbol", how="left")
    out["uc_status"] = np.where(
        ~out.gene_symbol.isin(present), "not_testable",
        np.where((out.uc_q < 0.05) & (out.uc_log2fc > 0), "replicates_up",
                 np.where((out.uc_q < 0.05) & (out.uc_log2fc < 0), "opposite_direction",
                          "not_significant")))
    out.to_csv(OUT / "uc_validation.csv", index=False)

    n = out.uc_status.value_counts()
    print("\n=== our top 100 in UC colon (Smillie, inflamed vs healthy) ===")
    print(n.to_string())
    testable = int((out.uc_status != "not_testable").sum())
    up = int((out.uc_status == "replicates_up").sum())
    print(f"\nof {testable} testable genes, {up} are significantly UP in UC too "
          f"({up/max(testable,1):.0%})")
    print("\ntop 20 by our rank, with their UC result:")
    print(out.head(20)[["rank", "gene_symbol", "uc_log2fc", "uc_q", "uc_status"]]
          .to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    print(f"\nwrote {OUT/'uc_validation.csv'}")


if __name__ == "__main__":
    main()
