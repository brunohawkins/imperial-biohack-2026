#!/usr/bin/env python3
"""Review prototype: use the atlas to RANK genes, not only validate them.

For inflamed CD donors, correlate each candidate ligand's expression in a sender cell type with the
inflammatory-fibroblast score of the same donor, controlling for epithelial fraction (severity proxy; see
loop_checks.py). Receptor genes are removed from the fibroblast signature so a ligand is not scored against
its own receptor. Done separately in Discovery and Replication; a ligand counts as replicated when both
cohorts have partial rho > 0 and the combined p < 0.05.

Candidate ligands: OmniPath pairs in results/v1/lr_pairs.csv.gz with receiver Fibroblasts and a myeloid
sender. No Open Targets input.

    PYTHONPATH=src uv run --no-project --with pandas --with numpy --with scipy --with anndata --with matplotlib \
        python src/review/ligand_coupling.py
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

a = ad.read_h5ad(R / "data/processed/pseudobulk_focus.h5ad")
donors = pd.read_csv(R / "data/processed/obs_summary/donor_table.csv", index_col=0)
cells = pd.read_csv(R / "data/processed/obs_summary/donor_x_label_cells.csv", index_col=0)
epi_cols = [c for c in cells.columns if c.startswith(("Enterocytes", "Stem", "Goblet", "Tuft", "Entero"))]
epi = cells[epi_cols].sum(1) / cells.sum(1)

lr = pd.read_csv(R / "results/v1/lr_pairs.csv.gz")
lr = lr[(lr.receiver == "Fibroblasts") & lr.sender.str.startswith(("Monocytes", "Macrophages"))]
receptors = set(lr.receptor)
sig = [g for g in E.load_sig() if g not in receptors]


def logcpm(sub):
    X = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    X = X.astype(float)
    return pd.DataFrame(np.log2(X / X.sum(1, keepdims=True) * 1e6 + 1), index=sub.obs.individual_id.values,
                        columns=sub.var_names)


infl = set(donors.index[donors.condition == "CD_inflamed"])
fib = a[(a.obs.label == "Fibroblasts") & (a.obs.n_cells >= 10) & a.obs.individual_id.isin(infl)]
F = logcpm(fib)[sig]
fscore = ((F - F.mean()) / F.std(ddof=0)).mean(1)


def partial(x, y, z):
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    return stats.pearsonr(ex, ey)


rows = []
for sender, ligs in lr.groupby("sender").ligand:
    s = a[(a.obs.label == sender) & (a.obs.n_cells >= 10) & a.obs.individual_id.isin(infl)]
    L = logcpm(s)
    common = L.index.intersection(fscore.index)
    if len(common) < 15:
        continue
    coh = donors.loc[common, "cohort"]
    for lig in sorted(set(ligs) & set(L.columns)):
        x = L.loc[common, lig].values
        if (x > 0).mean() < 0.5:
            continue
        rec = {"sender": sender, "ligand": lig, "n": len(common)}
        for c in ["Discovery", "Replication"]:
            m = (coh == c).values
            if m.sum() >= 6 and np.std(x[m]) > 0:
                r, p = partial(x[m], fscore.loc[common].values[m], epi.loc[common].values[m])
                rec |= {f"rho_{c[:4]}": round(r, 3), f"p_{c[:4]}": p, f"n_{c[:4]}": int(m.sum())}
        r, p = partial(x, fscore.loc[common].values, epi.loc[common].values)
        rec |= {"rho_all": round(r, 3), "p_all": p}
        rows.append(rec)

t = pd.DataFrame(rows)
t["replicated"] = (t.rho_Disc > 0) & (t.rho_Repl > 0) & (t.p_all < 0.05)
t = t.sort_values(["replicated", "rho_all"], ascending=False)
t.to_csv(OUT / "ligand_coupling.csv", index=False)
print("fibroblast signature used:", sig)
print("tested ligand x sender:", len(t), " replicated:", int(t.replicated.sum()))
print(t[t.replicated].head(25)[["sender", "ligand", "n", "rho_Disc", "rho_Repl", "rho_all", "p_all"]]
      .to_string(index=False))

# null: same test for EVERY expressed gene in ITGA4+ macrophages (the largest sender, n = 46)
s = a[(a.obs.label == "Macrophages ITGA4+") & (a.obs.n_cells >= 10) & a.obs.individual_id.isin(infl)]
L = logcpm(s)
common = L.index.intersection(fscore.index)
L = L.loc[common]
L = L.loc[:, (L > 0).mean() >= 0.5]
coh = donors.loc[common, "cohort"].values
y, z = fscore.loc[common].values, epi.loc[common].values
allr = []
for g in L.columns:
    x = L[g].values
    if np.std(x) == 0:
        continue
    r, p = partial(x, y, z)
    rd = partial(x[coh == "Discovery"], y[coh == "Discovery"], z[coh == "Discovery"])[0]
    rr = partial(x[coh == "Replication"], y[coh == "Replication"], z[coh == "Replication"])[0]
    allr.append((g, r, p, rd > 0 and rr > 0 and p < 0.05))
allr = pd.DataFrame(allr, columns=["gene", "rho_all", "p_all", "replicated"])
allr.to_csv(OUT / "ligand_coupling_null_ITGA4mac.csv", index=False)
lig_itga4 = t[t.sender == "Macrophages ITGA4+"]
print(f"\nNULL (all {len(allr)} expressed genes, ITGA4+ macrophages): replicated rate "
      f"{allr.replicated.mean():.3f}; ligands only: {lig_itga4.replicated.mean():.3f} (n = {len(lig_itga4)})")
print("median rho all genes", round(allr.rho_all.median(), 3), "| ligands", round(lig_itga4.rho_all.median(), 3))
