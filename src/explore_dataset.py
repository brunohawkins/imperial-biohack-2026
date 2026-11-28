"""Memory-safe exploration of the IBDverse 300k h5ad (X is ~7 GB dense-in-RAM as CSR; we stream it).

Outputs (data/processed/, gitignored):
  obs.parquet-free CSVs: obs_summary/*.csv
  cell_qc.csv.gz            per-cell total_counts, n_genes, pct_mt, pct_ribo
  gene_stats.csv.gz         per-gene total counts, n_cells, by-condition mean CP10k in focus cells
  pseudobulk_focus.h5ad     raw-count pseudobulk, one row per (donor, focus label)
  pseudobulk_category.h5ad  raw-count pseudobulk, one row per (donor, major category)
"""
import sys, os, json, time
import numpy as np, pandas as pd, h5py, scipy.sparse as sp, anndata as ad

PATH = sys.argv[1]
OUT = sys.argv[2]
os.makedirs(f"{OUT}/obs_summary", exist_ok=True)
FOCUS = ["Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
         "Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+"]

a = ad.read_h5ad(PATH, backed="r")
obs, var = a.obs.copy(), a.var.copy()
print("shape", a.shape, flush=True)
print("uns.source", {k: str(v) for k, v in a.uns.get("source", {}).items()}, flush=True)
print("obs dtypes\n", obs.dtypes.to_string(), flush=True)
print("var head\n", var.head().to_string(), flush=True)
a.file.close()

# ---------- metadata summaries ----------
for c in obs.columns:
    if c in ("cell_id",):
        continue
    vc = obs[c].value_counts(dropna=False)
    vc.to_csv(f"{OUT}/obs_summary/{c}_counts.csv")
donor = obs.drop_duplicates("individual_id").set_index("individual_id")
donor_cols = [c for c in obs.columns if c not in ("cell_id", "category", "label")]
# check donor-level columns are constant within donor
nonconst = [c for c in donor_cols if obs.groupby("individual_id", observed=True)[c].nunique().max() > 1]
print("donor-level columns that vary within donor:", nonconst, flush=True)
donor[[c for c in donor_cols if c != "individual_id"]].to_csv(f"{OUT}/obs_summary/donor_table.csv")
pd.crosstab(obs.label, obs.condition).to_csv(f"{OUT}/obs_summary/label_x_condition_cells.csv")
(obs.groupby(["label", "condition"], observed=True)["individual_id"].nunique()
    .unstack().to_csv(f"{OUT}/obs_summary/label_x_condition_donors.csv"))
pd.crosstab(obs.category, obs.condition).to_csv(f"{OUT}/obs_summary/category_x_condition_cells.csv")
pd.crosstab(obs.individual_id, obs.label).to_csv(f"{OUT}/obs_summary/donor_x_label_cells.csv")
pd.crosstab(obs.label, obs.category).to_csv(f"{OUT}/obs_summary/label_x_category.csv")

# ---------- stream X ----------
mt = np.asarray(var.index.str.startswith("MT-"))
ribo = np.asarray(var.index.str.match(r"^RP[SL]\d"))
f = h5py.File(PATH, "r")
D, I, P = f["X/data"], f["X/indices"], f["X/indptr"][:]
n, g = obs.shape[0], var.shape[0]

focus_mask = obs.label.isin(FOCUS).values
# pseudobulk group indices
pb_f_key = (obs.individual_id.astype(str) + "||" + obs.label.astype(str)).where(focus_mask)
pb_f_cats = pd.Index(sorted(pb_f_key.dropna().unique()))
pb_f_idx = pb_f_cats.get_indexer(pb_f_key.fillna("__none__"))
pb_c_key = obs.individual_id.astype(str) + "||" + obs.category.astype(str)
pb_c_cats = pd.Index(sorted(pb_c_key.unique()))
pb_c_idx = pb_c_cats.get_indexer(pb_c_key)

pb_f = np.zeros((len(pb_f_cats), g), dtype=np.float64)
pb_c = np.zeros((len(pb_c_cats), g), dtype=np.float64)
tot = np.zeros(n); ngen = np.zeros(n, dtype=np.int32); mtc = np.zeros(n); riboc = np.zeros(n)
gene_sum = np.zeros(g); gene_ncell = np.zeros(g, dtype=np.int64)
nonint = 0; maxval = 0.0
CH = 20000
t0 = time.time()
for s in range(0, n, CH):
    e = min(s + CH, n)
    lo, hi = P[s], P[e]
    m = sp.csr_matrix((D[lo:hi], I[lo:hi], P[s:e + 1] - lo), shape=(e - s, g))
    nonint += int(np.count_nonzero(m.data != np.round(m.data)))
    maxval = max(maxval, float(m.data.max()))
    tot[s:e] = np.asarray(m.sum(1)).ravel()
    ngen[s:e] = np.diff(m.indptr)
    mtc[s:e] = np.asarray(m[:, mt].sum(1)).ravel()
    riboc[s:e] = np.asarray(m[:, ribo].sum(1)).ravel()
    gene_sum += np.asarray(m.sum(0)).ravel()
    gene_ncell += np.bincount(m.indices, minlength=g)
    # pseudobulk via indicator matmul
    ci = pb_c_idx[s:e]
    G = sp.csr_matrix((np.ones(e - s), (ci, np.arange(e - s))), shape=(len(pb_c_cats), e - s))
    pb_c += (G @ m).toarray()
    fi = pb_f_idx[s:e]; ok = fi >= 0
    if ok.any():
        G = sp.csr_matrix((np.ones(ok.sum()), (fi[ok], np.where(ok)[0])), shape=(len(pb_f_cats), e - s))
        pb_f += (G @ m).toarray()
    print(f"{e}/{n} cells  {time.time()-t0:.0f}s", flush=True)
f.close()

qc = pd.DataFrame({"total_counts": tot, "n_genes": ngen, "pct_mt": 100 * mtc / np.maximum(tot, 1),
                   "pct_ribo": 100 * riboc / np.maximum(tot, 1)}, index=obs.index)
qc = qc.join(obs[["individual_id", "condition", "category", "label", "cohort"]])
qc.to_csv(f"{OUT}/cell_qc.csv.gz")
gs = pd.DataFrame({"gene_id": var.gene_ids.values, "total_counts": gene_sum, "n_cells": gene_ncell}, index=var.index)
gs.to_csv(f"{OUT}/gene_stats.csv.gz")


def save_pb(mat, cats, path, extra_cols):
    parts = [c.split("||", 1) for c in cats]
    meta = pd.DataFrame({"individual_id": [p[0] for p in parts], extra_cols: [p[1] for p in parts]}, index=list(cats))
    meta = meta.join(donor[[c for c in donor_cols if c != "individual_id"]], on="individual_id")
    keycol = obs.individual_id.astype(str) + "||" + obs[extra_cols].astype(str)
    meta["n_cells"] = keycol.value_counts().reindex(list(cats)).values
    pb = ad.AnnData(X=sp.csr_matrix(mat.astype(np.float32)), obs=meta, var=var[["gene_ids"]].copy())
    pb.write_h5ad(path, compression="gzip")


save_pb(pb_f, pb_f_cats, f"{OUT}/pseudobulk_focus.h5ad", "label")
save_pb(pb_c, pb_c_cats, f"{OUT}/pseudobulk_category.h5ad", "category")
summary = {"n_cells": n, "n_genes": g, "nnz": int(P[-1]), "non_integer_values": nonint, "max_value": maxval,
           "genes_detected_in_any_cell": int((gene_ncell > 0).sum()),
           "genes_in_>=1pct_cells": int((gene_ncell >= 0.01 * n).sum()),
           "n_mt_genes": int(mt.sum()), "n_ribo_genes": int(ribo.sum())}
json.dump(summary, open(f"{OUT}/x_summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
