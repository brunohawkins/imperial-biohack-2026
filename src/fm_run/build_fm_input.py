#!/usr/bin/env python3
"""Build a model-ready subsample of the IBDverse atlas for foundation models.

Focus cell types only, capped per (label x condition) and spread across donors,
so embedding runs are fast and cheap and no single donor dominates.

Output satisfies Geneformer's input contract:
  - .X        raw integer UMI counts (never normalised)
  - .var      'ensembl_id' (from gene_ids) + 'gene_symbol'
  - .obs      'n_counts' plus condition / label / donor / cohort / batch columns

    python src/fm_run/build_fm_input.py --per-group 1000
"""
from __future__ import annotations
import argparse
import pathlib
import numpy as np
import anndata as ad

R = pathlib.Path(__file__).resolve().parents[2]
SRC = R / "data/atlas/IBDverse_TI_atlas_300k_cells.h5ad"

FOCUS = [
    "Fibroblasts",
    "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+", "Monocytes SOD2+",
]
KEEP_OBS = ["individual_id", "condition", "label", "category", "cohort", "sex",
            "age_binned_10", "bead_lot", "chip_lot", "gem_lot", "enzyme_lot_BLP"]


def donor_balanced_sample(idx: np.ndarray, donors: np.ndarray, n: int,
                          rng: np.random.Generator) -> np.ndarray:
    """Take up to n cells, round-robin across donors so none dominates."""
    if len(idx) <= n:
        return idx
    by_donor: dict[str, list[int]] = {}
    for i, d in zip(idx, donors):
        by_donor.setdefault(d, []).append(i)
    for v in by_donor.values():
        rng.shuffle(v)
    out: list[int] = []
    queues = list(by_donor.values())
    while len(out) < n:
        progressed = False
        for q in queues:
            if q:
                out.append(q.pop())
                progressed = True
                if len(out) == n:
                    break
        if not progressed:
            break
    return np.array(sorted(out))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-group", type=int, default=1000,
                    help="max cells per (label, condition)")
    ap.add_argument("--out", default=str(R / "data/atlas/fm_input_focus.h5ad"))
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    rng = np.random.default_rng(a.seed)
    src = ad.read_h5ad(SRC, backed="r")
    obs = src.obs
    picked: list[np.ndarray] = []
    print(f"{'label':32s} {'condition':14s} {'avail':>6} {'taken':>6} {'donors':>6}")
    for lab in FOCUS:
        for cond in ["Healthy", "CD_uninflamed", "CD_inflamed"]:
            m = (obs["label"] == lab).values & (obs["condition"] == cond).values
            idx = np.where(m)[0]
            if len(idx) == 0:
                continue
            donors = obs["individual_id"].values[idx].astype(str)
            take = donor_balanced_sample(idx, donors, a.per_group, rng)
            picked.append(take)
            nd = len(set(obs["individual_id"].values[take]))
            print(f"{lab:32s} {cond:14s} {len(idx):>6} {len(take):>6} {nd:>6}")

    rows = np.sort(np.concatenate(picked))
    sub = src[rows].to_memory()

    # --- enforce the input contract --------------------------------------------
    X = sub.X
    vals = X.data if hasattr(X, "data") else np.asarray(X).ravel()
    nz = vals[vals != 0]
    assert np.allclose(nz, np.round(nz)), "X must be raw integer counts"

    sub.var["gene_symbol"] = sub.var_names.astype(str)
    sub.var["ensembl_id"] = sub.var["gene_ids"].astype(str)
    assert sub.var["ensembl_id"].str.startswith("ENSG").all(), "non-Ensembl ids in gene_ids"
    sub.obs = sub.obs[[c for c in KEEP_OBS if c in sub.obs.columns]].copy()
    sub.obs["n_counts"] = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
    for c in sub.obs.columns:
        if sub.obs[c].dtype.name == "category":
            sub.obs[c] = sub.obs[c].astype(str)

    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    sub.write_h5ad(out, compression="gzip")
    print(f"\nwrote {out}")
    print(f"  {sub.n_obs:,} cells x {sub.n_vars:,} genes, "
          f"{sub.obs.individual_id.nunique()} donors, "
          f"{out.stat().st_size/1e6:.0f} MB")
    print(sub.obs.groupby("condition").size().to_string())


if __name__ == "__main__":
    main()
