"""CD-vs-control contrast from IBD TaMMA bulk biopsies (complements Louis's UC channel in data_build/tamma_uc.py).

Needs data/atlas/tamma_2021/tamma_gut_bulk.h5ad built with `python src/data_build/tamma_uc.py --include-cd`.
Same rules as the UC contrast (see docs/DATA_HANDOVER.md on feat/model_trials): values are ComBat-adjusted, so
only rank-based tests WITHIN a study x tissue stratum, de-duplicated biopsies, integer-valued samples excluded,
strata need >= 3 per arm; Mann-Whitney z per stratum, Stouffer-combined (weights sqrt(n1 n2 / n)).

Outputs: results/tamma/tamma_cd_vs_control_meta.tsv (ileum and colon separately + strata used)
         results/tamma/tamma_ibd_bulk.csv  per gene_id: z_cd_ileum, z_cd_colon, z_uc (from Louis's table), n_strata
Usage:   python -I src/tamma_cd.py
"""
import os
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import rankdata

OUT = "results/tamma"; os.makedirs(OUT, exist_ok=True)
a = ad.read_h5ad("data/atlas/tamma_2021/tamma_gut_bulk.h5ad")
obs = a.obs.copy()
X = np.asarray(a.X, dtype=np.float64)
L = np.log2(X / obs["size_factor"].to_numpy()[:, None])
floor = X <= X.min(1, keepdims=True) * 1.001
L[floor] = L[~floor].min() - 1
ok = obs.keep_dedup.astype(bool) & ~obs.integer_valued.astype(bool)


def meta(case, tissues):
    o = obs[ok & obs.tissue.isin(tissues) & obs.group.isin([case, "Control"])]
    zs, ws, names, lfcs = [], [], [], []
    for (study, tissue), s in o.groupby(["study", "tissue"], observed=True):
        c = (s.group == case).to_numpy(); n1, n2 = c.sum(), (~c).sum()
        if n1 < 3 or n2 < 3:
            continue
        M = L[obs.index.get_indexer(s.index)]
        rk = rankdata(M, axis=0); n = n1 + n2
        u = rk[c].sum(0) - n1 * (n1 + 1) / 2
        ties = np.apply_along_axis(lambda col: (np.unique(col, return_counts=True)[1] ** 3).sum() - n, 0, rk)
        sd = np.sqrt(n1 * n2 / 12 * ((n + 1) - ties / (n * (n - 1))))
        zs.append(np.divide(u - n1 * n2 / 2, sd, out=np.zeros_like(u), where=sd > 0))
        ws.append(np.sqrt(n1 * n2 / n)); lfcs.append(np.median(M[c], 0) - np.median(M[~c], 0))
        names.append(f"{study}_{tissue}({case}={n1},ctrl={n2})")
    if not zs:
        return None, names
    Z, w = np.array(zs), np.array(ws)[:, None]
    z = (w * Z).sum(0) / np.sqrt((w ** 2).sum())
    return pd.DataFrame({"z": z, "log2fc_median": np.mean(lfcs, 0), "n_strata": len(Z),
                         "n_same_sign": (np.sign(Z) == np.sign(z)).sum(0)}, index=a.var_names), names


res = pd.DataFrame({"ensembl_id": a.var.ensembl_id.values}, index=a.var_names)
for tag, tis in [("cd_ileum", ["Ileum"]), ("cd_colon", ["Colon", "Rectum"])]:
    r, names = meta("CD", tis)
    print(f"{tag}: {len(names)} strata -> {'; '.join(names)}", flush=True)
    if r is not None:
        res = res.join(r.add_prefix(f"{tag}_"))
uc = pd.read_csv("data/atlas/tamma_2021/tamma_uc_vs_control_meta.tsv", sep="\t")
uc = uc.drop_duplicates("gene_symbol").set_index("gene_symbol")
res["uc_z"] = uc.z.reindex(res.index).values
res["uc_n_strata"] = uc.n_strata.reindex(res.index).values
res["uc_expressed"] = uc.expressed.reindex(res.index).values
res.rename_axis("gene_symbol").to_csv(f"{OUT}/tamma_cd_vs_control_meta.tsv", sep="\t", float_format="%.5g")

g = res[res.ensembl_id.notna()].rename_axis("symbol").reset_index().rename(columns={"ensembl_id": "gene_id"})
g = g.drop_duplicates("gene_id").set_index("gene_id")
cols = [c for c in ["cd_ileum_z", "cd_colon_z", "uc_z"] if c in g]
out = g[["symbol"] + cols].copy()
# bulk support: up in disease at |z| >= 3 (Stouffer) in a given contrast
for c in cols:
    out[c.replace("_z", "_up")] = out[c] >= 3
out["bulk_up_n"] = out[[c.replace("_z", "_up") for c in cols]].sum(1)
out.to_csv(f"{OUT}/tamma_ibd_bulk.csv")
print(out.bulk_up_n.value_counts().sort_index().to_string())
chk = ["OSM", "OSMR", "IL1B", "TREM1", "TNF", "S100A8", "CXCL9", "STAT1", "ITGA4", "IL23R", "NOD2", "TNFSF15"]
print(out[out.symbol.isin(chk)].round(2).to_string())
