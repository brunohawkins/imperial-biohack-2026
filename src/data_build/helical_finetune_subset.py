#!/usr/bin/env python3
"""Build the Helical fine-tuning inputs: focus cells, Healthy vs CD_inflamed, split by cohort.

    python src/data_build/helical_finetune_subset.py

Train = Discovery donors, validation = Replication donors (the atlas authors' own split,
so no donor appears in both). Cells are capped per donor x label so a handful of
donors with thousands of cells cannot dominate the condition signal.
"""
from __future__ import annotations
import pathlib
import numpy as np
import anndata as ad

R = pathlib.Path(__file__).resolve().parent.parent.parent
SRC = R / "data/atlas/IBDverse_TI_atlas_300k_cells.h5ad"
OUT = R / "data/helical"
FOCUS = ["Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
         "Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+"]
CONDITIONS = ["Healthy", "CD_inflamed"]
CAP = 100  # cells per donor x label
OBS = ["individual_id", "condition", "label", "category", "cohort", "sex", "age_binned_10",
       "bead_lot", "chip_lot", "gem_lot", "enzyme_lot_BLP"]


def main() -> None:
    a = ad.read_h5ad(SRC, backed="r")
    o = a.obs[a.obs["label"].isin(FOCUS) & a.obs["condition"].isin(CONDITIONS)]
    rng = np.random.default_rng(0)
    keep = np.concatenate([rng.choice(ix, min(len(ix), CAP), replace=False)
                           for ix in o.groupby(["individual_id", "label"], observed=True).indices.values()])
    names = o.index[np.sort(keep)]
    sub = a[a.obs_names.isin(names)].to_memory()
    sub.obs = sub.obs[OBS].copy()
    for c in OBS:
        sub.obs[c] = sub.obs[c].astype(str).astype("category")
    sub.obs["n_counts"] = np.asarray(sub.X.sum(1)).ravel()
    sub.var = sub.var.rename(columns={"gene_ids": "ensembl_id"})
    sub.var["gene_symbol"] = sub.var_names
    assert np.array_equal(sub.X.data, np.round(sub.X.data)), "expected raw integer counts"
    OUT.mkdir(parents=True, exist_ok=True)
    for cohort, split in [("Discovery", "train"), ("Replication", "val")]:
        s = sub[sub.obs["cohort"] == cohort].copy()
        s.uns["note"] = (f"IBDverse focus cells, {' vs '.join(CONDITIONS)}, {cohort} donors, "
                         f"<= {CAP} cells per donor x label, seed 0. Raw UMI counts.")
        path = OUT / f"ibdverse_focus_{split}.h5ad"
        s.write_h5ad(path, compression="gzip")
        print(f"{path.name}: {s.n_obs} cells, {s.obs['individual_id'].nunique()} donors, "
              f"{s.obs['condition'].value_counts().to_dict()}, {path.stat().st_size/1e6:.0f} MB")


if __name__ == "__main__":
    main()
