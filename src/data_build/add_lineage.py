"""Add an obs/lineage categorical to an h5ad in place, via h5py (matrix untouched).
Usage: add_lineage.py <h5ad> <cell_subsets.txt>
"""
import sys, numpy as np, pandas as pd, h5py

p, subsets = sys.argv[1], sys.argv[2]
m = pd.read_csv(subsets, sep="\t", header=None, index_col=0)[1]
with h5py.File(p, "r+") as f:
    obs = f["obs"]
    cl = obs["Cluster"]
    cats = np.array([s.decode() if isinstance(s, bytes) else s for s in cl["categories"][:]])
    codes = cl["codes"][:]
    lin_for_cat = m.reindex(cats)
    missing = cats[lin_for_cat.isna().to_numpy()]
    assert len(missing) == 0, f"clusters with no lineage: {missing}"
    lin_cats = sorted(set(lin_for_cat.to_numpy()))
    lut = {c: i for i, c in enumerate(lin_cats)}
    newcodes = np.array([lut[lin_for_cat.iloc[c]] if c >= 0 else -1 for c in range(len(cats))], dtype=np.int8)
    out = np.where(codes >= 0, newcodes[np.clip(codes, 0, None)], -1).astype(np.int8)
    if "lineage" in obs: del obs["lineage"]
    g = obs.create_group("lineage")
    g.attrs["encoding-type"] = "categorical"
    g.attrs["encoding-version"] = "0.2.0"
    g.attrs["ordered"] = np.bool_(False)
    g.create_dataset("categories", data=np.array(lin_cats, dtype=object),
                     dtype=h5py.string_dtype(encoding="utf-8"))
    g.create_dataset("codes", data=out)
    order = [s.decode() if isinstance(s, bytes) else s for s in obs.attrs["column-order"]]
    if "lineage" not in order:
        order.append("lineage")
        obs.attrs["column-order"] = np.array(order, dtype=object)
    print(f"{p}: added lineage with categories {lin_cats}")
