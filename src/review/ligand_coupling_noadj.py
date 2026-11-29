#!/usr/bin/env python3
"""ligand_coupling.py without the invalid epithelial-fraction covariate.

Copy of src/review/ligand_coupling.py (Claude's) with ONLY the covariate step changed.
Non-focus labels in the atlas were subsampled to ~1,915 cells/condition (docs/DATASET_REPORT.md
section 3), so per-donor fractions of non-focus cells - epithelial fraction included - are
artefacts of subsampling, not biology, and cannot be covariates. Two runs:

    (a) NO covariate: plain Spearman within inflamed donors, per cohort  -> ligand_coupling_noadj.csv
    (b) focus-depth covariate: log10 total FOCUS cells per donor. The inflammatory-myeloid
        fraction of focus cells is the exposure itself, so it is NOT used. -> ligand_coupling_focusadj.csv

Everything else identical: ligand list, fibroblast score with receptors removed, per-cohort
replication rule, all-gene null in ITGA4+ macrophages.

    PYTHONPATH=src uv run --no-project --with pandas --with numpy --with scipy --with anndata \
        python src/review/ligand_coupling_noadj.py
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
# focus-depth covariate (valid: focus labels are not subsampled); log10 total focus cells per donor
focus_depth = np.log10(cells[E.FOCUS].sum(1))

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


def corr(x, y, z):
    """Spearman when z is None, partial Spearman given z otherwise."""
    if z is None:
        return stats.spearmanr(x, y)
    return partial(x, y, z)


def run(cov: pd.Series | None, out_csv: str, tag: str) -> pd.DataFrame:
    z_of = (lambda idx: cov.loc[idx].values) if cov is not None else (lambda idx: None)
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
                z = z_of(common)
                if m.sum() >= 6 and np.std(x[m]) > 0:
                    r, p = corr(x[m], fscore.loc[common].values[m], None if z is None else z[m])
                    rec |= {f"rho_{c[:4]}": round(r, 3), f"p_{c[:4]}": p, f"n_{c[:4]}": int(m.sum())}
            r, p = corr(x, fscore.loc[common].values, z_of(common))
            rec |= {"rho_all": round(r, 3), "p_all": p}
            rows.append(rec)

    t = pd.DataFrame(rows)
    t["replicated"] = (t.rho_Disc > 0) & (t.rho_Repl > 0) & (t.p_all < 0.05)
    t = t.sort_values(["replicated", "rho_all"], ascending=False)
    t.to_csv(OUT / out_csv, index=False)
    print(f"\n=== {tag} -> {out_csv}")
    print("tested ligand x sender:", len(t), " replicated:", int(t.replicated.sum()))
    print(t[t.replicated].head(15)[["sender", "ligand", "n", "rho_Disc", "rho_Repl", "rho_all", "p_all"]]
          .to_string(index=False))

    # null: same test for EVERY expressed gene in ITGA4+ macrophages (the largest sender)
    s = a[(a.obs.label == "Macrophages ITGA4+") & (a.obs.n_cells >= 10) & a.obs.individual_id.isin(infl)]
    L = logcpm(s)
    common = L.index.intersection(fscore.index)
    L = L.loc[common]
    L = L.loc[:, (L > 0).mean() >= 0.5]
    coh = donors.loc[common, "cohort"].values
    y, z = fscore.loc[common].values, z_of(common)
    allr = []
    for g in L.columns:
        x = L[g].values
        if np.std(x) == 0:
            continue
        r, p = corr(x, y, z)
        rd = corr(x[coh == "Discovery"], y[coh == "Discovery"], None if z is None else z[coh == "Discovery"])[0]
        rr = corr(x[coh == "Replication"], y[coh == "Replication"], None if z is None else z[coh == "Replication"])[0]
        allr.append((g, r, p, rd > 0 and rr > 0 and p < 0.05))
    allr = pd.DataFrame(allr, columns=["gene", "rho_all", "p_all", "replicated"])
    allr.to_csv(OUT / out_csv.replace(".csv", "_null_ITGA4mac.csv"), index=False)
    lig_itga4 = t[t.sender == "Macrophages ITGA4+"]
    print(f"NULL (all {len(allr)} expressed genes): replicated {allr.replicated.mean():.3f}; "
          f"ITGA4+ ligands: {lig_itga4.replicated.mean():.3f} (n = {len(lig_itga4)})")
    print("median rho all genes", round(allr.rho_all.median(), 3), "| ligands", round(lig_itga4.rho_all.median(), 3))
    # per-sender replication rates for the report
    rates = t.groupby("sender").replicated.agg(["mean", "count"])
    print(rates.round(3).to_string())
    return t


print("fibroblast signature used:", sig)
run(None, "ligand_coupling_noadj.csv", "(a) no covariate")
run(focus_depth, "ligand_coupling_focusadj.csv", "(b) log10 focus cells")
