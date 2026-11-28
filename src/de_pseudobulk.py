"""Donor-level pseudobulk DE (PyDESeq2) for the 7 focus cell types, with discovery/replication.

Design: ~ age + sex + chip_b + condition   (one biopsy per donor = unit of replication)
Contrasts: CD_inflamed vs Healthy (full, Discovery, Replication); CD_uninflamed vs Healthy (full).
Output: results/de/<label>__<contrast>__<cohort>.csv  and  results/de/de_long.csv.gz
Usage: python -I src/de_pseudobulk.py data/processed/pseudobulk_focus.h5ad results/de [min_cells]
"""
import sys, os, re, time, warnings
import numpy as np, pandas as pd, anndata as ad
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference

warnings.filterwarnings("ignore")
PB, OUT = sys.argv[1], sys.argv[2]
MIN_CELLS = int(sys.argv[3]) if len(sys.argv) > 3 else 10
os.makedirs(OUT, exist_ok=True)
pb = ad.read_h5ad(PB)
X = pb.X.toarray().astype(np.int64)
meta = pb.obs.copy()
meta["chip_b"] = (meta.chip_version.astype(str) == "chip-b").map({True: "yes", False: "no"})
meta["age"] = meta.age_binned_10.astype(float)
meta["age"] = (meta.age - meta.age.mean()) / meta.age.std()
meta["sex"] = meta.sex.astype(str)
meta["condition"] = meta.condition.astype(str)
genes = pd.Index(pb.var.gene_ids.values)  # key on Ensembl IDs
sym = pd.Series(pb.var_names.values, index=genes)
inference = DefaultInference(n_cpus=4)


def run(label, contrast, cohort):
    lev = contrast.split("_vs_")[0]
    m = (meta.label == label) & (meta.n_cells >= MIN_CELLS) & meta.condition.isin([lev, "Healthy"])
    if cohort != "full":
        m &= meta.cohort.astype(str) == cohort
    md = meta.loc[m, ["condition", "age", "sex", "chip_b"]].copy()
    n_case, n_ctrl = (md.condition == lev).sum(), (md.condition == "Healthy").sum()
    if n_case < 3 or n_ctrl < 3:
        return None, n_case, n_ctrl
    cnt = pd.DataFrame(X[m.values], index=md.index, columns=genes)
    keep = ((cnt >= 5).sum(0) >= max(3, int(0.1 * len(md))))
    cnt = cnt.loc[:, keep]
    factors = ["age", "sex", "condition"] + (["chip_b"] if md.chip_b.nunique() > 1 else [])
    md.index = md.index.astype(str); cnt.index = md.index
    dds = DeseqDataSet(counts=cnt, metadata=md, design="~" + "+".join(factors),
                       refit_cooks=True, inference=inference, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", lev, "Healthy"], inference=inference, quiet=True)
    st.summary()
    r = st.results_df.copy()
    r.insert(0, "symbol", sym.reindex(r.index).values)
    r["label"], r["contrast"], r["cohort"], r["n_case"], r["n_ctrl"] = label, contrast, cohort, n_case, n_ctrl
    return r, n_case, n_ctrl


jobs = [(c, coh) for c, coh in [("CD_inflamed_vs_Healthy", "full"), ("CD_inflamed_vs_Healthy", "Discovery"),
                                ("CD_inflamed_vs_Healthy", "Replication"), ("CD_uninflamed_vs_Healthy", "full")]]
allres = []
t0 = time.time()
for label in meta.label.unique():
    for contrast, cohort in jobs:
        r, a, b = run(label, contrast, cohort)
        tag = f"{label} | {contrast} | {cohort} | case={a} ctrl={b}"
        if r is None:
            print("SKIP", tag, flush=True); continue
        fn = re.sub(r"[^A-Za-z0-9]+", "_", f"{label}__{contrast}__{cohort}") + ".csv"
        r.to_csv(f"{OUT}/{fn}")
        allres.append(r)
        print(f"done {tag} | sig(padj<.05)={(r.padj < .05).sum()} | {time.time()-t0:.0f}s", flush=True)
long = pd.concat(allres)
long.index.name = "gene_id"
long.to_csv(f"{OUT}/de_long.csv.gz")
print("ALL DONE", long.shape)
