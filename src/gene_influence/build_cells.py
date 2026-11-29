#!/usr/bin/env python3
"""Cells for the Geneformer gene-influence screen.

    python src/gene_influence/build_cells.py   # -> data/helical/influence/ibdverse_influence_cells.h5ad

CD_inflamed cells of the four well-powered resident focus types (docs/reading_pack.md: CD163-lo,
CD163-hi and ITGA4+ macrophages, fibroblasts) from Replication donors only, <= 150 cells per
donor x cell type (seed 0). Replication donors were held out of the Geneformer fine-tune, so the
fine-tuned model has not seen these cells. Raw UMI counts, same layout as src/data_build/helical_finetune_subset.py.
"""
from __future__ import annotations
import pathlib
import numpy as np
import anndata as ad

R = pathlib.Path(__file__).resolve().parent.parent.parent
SRC = R / "data/atlas/IBDverse_TI_atlas_300k_cells.h5ad"
OUT = R / "data/helical/influence/ibdverse_influence_cells.h5ad"
TYPES = ["Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+"]
CAP = 150
OBS = ["individual_id", "condition", "label", "cohort", "sex", "age_binned_10"]


def main() -> None:
    a = ad.read_h5ad(SRC, backed="r")
    o = a.obs[a.obs["label"].isin(TYPES) & (a.obs["condition"] == "CD_inflamed") & (a.obs["cohort"] == "Replication")]
    rng = np.random.default_rng(0)
    keep = np.concatenate([rng.choice(ix, min(len(ix), CAP), replace=False)
                           for ix in o.groupby(["individual_id", "label"], observed=True).indices.values()])
    sub = a[a.obs_names.isin(o.index[keep])].to_memory()
    sub.obs = sub.obs[OBS].copy()
    for c in OBS:
        sub.obs[c] = sub.obs[c].astype(str).astype("category")
    sub.obs["n_counts"] = np.asarray(sub.X.sum(1)).ravel()
    sub.var = sub.var.rename(columns={"gene_ids": "ensembl_id"})
    sub.var["gene_symbol"] = sub.var_names
    assert np.array_equal(sub.X.data, np.round(sub.X.data)), "expected raw integer counts"
    sub.uns["note"] = f"IBDverse CD_inflamed, Replication donors, {', '.join(TYPES)}; <= {CAP} cells per donor x label, seed 0."
    OUT.parent.mkdir(parents=True, exist_ok=True)
    sub.write_h5ad(OUT, compression="gzip")
    print(f"{OUT.relative_to(R)}: {sub.n_obs} cells, {sub.obs['individual_id'].nunique()} donors, "
          f"{sub.obs['label'].value_counts().to_dict()}")


if __name__ == "__main__":
    main()
