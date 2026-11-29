#!/usr/bin/env python3
"""In-silico gene deletion against the HVG+PCA logistic-regression baseline, then a top-100 list.

    python src/models/pca_deletion.py                  # 1000 candidates + 300 null genes
    python src/models/pca_deletion.py --all            # screen every gene expressed in >= MIN_CELLS cells
    python src/models/pca_deletion.py --genes FILE --tag _x   # any Ensembl list, separate output files

The CPU twin of modal_geneformer_deletion.py, with the classifier swapped for the baseline in
condition_probe.py that beat the foundation models on held-out donors: log1p(CP10k) -> 2000
top-variance genes -> 50-component SVD -> standardise -> logistic regression (C=0.1, balanced),
all fitted on Discovery donors. Same protocol otherwise: Replication-donor CD_inflamed cells the
model calls inflamed (p >= 0.5), each gene deleted in every such cell that expresses it (counts set
to 0, cell renormalised, re-scored), and the same candidate list and detection-binned null genes.

The model is linear in log-normalised HVG expression, so only the 2000 HVGs move the score
directly; any other gene acts only through the cell's library size. That is what the null
(mostly non-HVG genes) captures, and rank_deletion.py ranks each candidate by its margin over
expression-matched null genes.

Writes outputs/pca/pca_deletion[_genes].parquet (same schema as the Geneformer screen),
results/pca/deletion_ranking[_by_label].csv, outputs/submission_pca.csv (rank, gene) and
outputs/submission_pca_annotated.csv.
"""
from __future__ import annotations
import argparse
import pathlib
import sys
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from rank_deletion import cell_metrics, rank, KNOWN  # noqa: E402

R = pathlib.Path(__file__).resolve().parent.parent.parent
D = R / "data/helical"
N_HVG, N_PC = 2000, 50
MIN_CELLS = 20
NULL_BINS = 10
N_TOP = 100


def lognorm(X: sp.csr_matrix, lib: np.ndarray) -> sp.csr_matrix:
    X = sp.diags(1e4 / np.maximum(lib, 1)) @ X
    X.data = np.log1p(X.data)
    return X


def fit(tr: ad.AnnData) -> tuple[np.ndarray, np.ndarray, float]:
    """Returns (HVG column indices, per-gene weights a, intercept c) with logodds = c + lognorm(x)[:, hvg] @ a."""
    X = sp.csr_matrix(tr.X, dtype=np.float32)
    Xt = lognorm(X, np.asarray(X.sum(1)).ravel())
    mu = np.asarray(Xt.mean(0)).ravel()
    g = np.argsort(-(np.asarray(Xt.multiply(Xt).mean(0)).ravel() - mu ** 2))[:N_HVG]
    svd = TruncatedSVD(N_PC, random_state=0).fit(Xt[:, g])
    Z = svd.transform(Xt[:, g])
    sc = StandardScaler().fit(Z)
    y = (tr.obs["condition"] == "CD_inflamed").to_numpy()
    clf = LogisticRegression(max_iter=2000, C=0.1, class_weight="balanced").fit(sc.transform(Z), y)
    w = clf.coef_[0] / sc.scale_
    return g, svd.components_.T @ w, float(clf.intercept_[0] - sc.mean_ @ w)


def candidates() -> list[str]:
    """v1 top 100, then the composite_v0 ranking, as Ensembl IDs (as modal_geneformer_deletion.py)."""
    ev = pd.read_csv(R / "results/gene_evidence.csv", usecols=["gene_id", "excluded", "composite_v0"])
    v1 = pd.read_csv(R / "results/v1/ranking_v1_top100.csv", usecols=["gene_id"])["gene_id"].tolist()
    v0 = ev[~ev["excluded"].fillna(False).astype(bool)].sort_values("composite_v0", ascending=False)["gene_id"].tolist()
    return list(dict.fromkeys(v1 + v0))[:1000]


def benchmark(top: list[str]) -> pd.Series:
    ref, pri = R / "data/reference", R / "data/priors"
    cp = pd.read_csv(ref / "opentargets_ibd_clinical_precedence.csv")
    G = {"PINNACLE136": set(pd.read_csv(ref / "pinnacle_ibd_positives_136_raw.tsv", sep="\t").gene_symbol),
         "OT_tier12": set(cp.loc[cp.tier <= 2, "gene_symbol"]),
         "curated34": set(pd.read_csv(pri / "ibd_clinical_targets_curated.csv").symbol),
         "krzak45": set(pd.read_csv(ref / "krzak_45_ibd_effector_genes.csv").gene_symbol)}
    neg = set(pd.read_csv(ref / "pinnacle_ibd_negatives_1377.tsv", sep="\t").iloc[:, 0])
    r = {f"{k}@{n}": len(set(top[:n]) & v) for k, v in G.items() for n in (25, 100)}
    return pd.Series({**r, "PINNACLE_neg@100": len(set(top[:100]) & neg)})


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true", help="screen every expressed gene, not the 1000 candidates")
    ap.add_argument("--genes", help="file of Ensembl IDs to screen instead of the 1000 candidates")
    ap.add_argument("--tag", default="", help="suffix for the output files; with a tag no submission is written")
    ap.add_argument("--n-null", type=int, default=300)
    ap.add_argument("--min-p", type=float, default=0.5)
    ap.add_argument("--metric", default="rel")
    ap.add_argument("--k", type=int, default=25)
    ap.add_argument("--min-donors", type=int, default=5)
    args = ap.parse_args()

    tr, va = ad.read_h5ad(D / "ibdverse_focus_train.h5ad"), ad.read_h5ad(D / "ibdverse_focus_val.h5ad")
    hvg, a, c = fit(tr)
    v = va[(va.obs["condition"] == "CD_inflamed").to_numpy()]
    X = sp.csr_matrix(v.X, dtype=np.float32)
    lib = np.asarray(X.sum(1)).ravel()
    lo = c + lognorm(X, lib)[:, hvg] @ a
    keep = np.flatnonzero(1 / (1 + np.exp(-lo)) >= args.min_p)
    print(f"{len(keep)}/{v.n_obs} CD_inflamed validation cells called inflamed at p >= {args.min_p}")
    X, lib, lo, obs = X[keep], lib[keep], lo[keep], v.obs.iloc[keep]
    Xh, Xc = X[:, hvg].tocsr(), X.tocsc()

    det = np.diff(Xc.indptr)
    # mean normalised rank position (0 = highest count in the cell), the covariate the null is matched on
    pos_sum = np.zeros(X.shape[1])
    for i in range(X.shape[0]):
        s, e = X.indptr[i], X.indptr[i + 1]
        order = np.argsort(-X.data[s:e], kind="stable")
        pos_sum[X.indices[s:e][order]] += np.arange(e - s) / max(e - s, 1)
    mean_pos = pos_sum / np.maximum(det, 1)

    gid, sym = v.var["ensembl_id"].astype(str).to_numpy(), v.var_names.to_numpy()
    col = {g: j for j, g in enumerate(gid)}
    expressed = det >= MIN_CELLS
    pool_in = gid[expressed] if args.all else (pathlib.Path(args.genes).read_text().split() if args.genes else candidates())
    cand = [g for g in dict.fromkeys(pool_in) if g in col and expressed[col[g]]]
    pool = np.array(sorted(set(np.flatnonzero(expressed)) - {col[g] for g in cand}))
    frac = det[pool] / X.shape[0]
    bins = np.digitize(frac, np.quantile(frac, np.linspace(0, 1, NULL_BINS + 1)[1:-1]))
    rng = np.random.default_rng(0)
    null = [gid[j] for b in np.unique(bins)
            for j in rng.choice(pool[bins == b], min((bins == b).sum(), -(-args.n_null // NULL_BINS)), replace=False)]
    if args.all:
        null = []
        print("--all: no held-out null genes; rank_deletion's null adjustment is skipped")
    print(f"deleting {len(cand)} candidates and {len(null)} null genes")

    hpos = {j: k for k, j in enumerate(hvg)}
    rows = []
    for g in cand + null:
        j = col[g]
        s, e = Xc.indptr[j], Xc.indptr[j + 1]
        cells, xg = Xc.indices[s:e], Xc.data[s:e]
        lo_del = c + lognorm(Xh[cells], lib[cells] - xg) @ a
        if j in hpos:  # the deleted gene's own term
            lo_del -= a[hpos[j]] * np.log1p(xg * 1e4 / np.maximum(lib[cells] - xg, 1))
        rows.append(pd.DataFrame({"gene_id": g, "cell": obs.index[cells], "individual_id": obs["individual_id"].to_numpy()[cells],
                                  "label": obs["label"].to_numpy()[cells], "pos": np.nan,
                                  "logodds_orig": lo[cells], "logodds_del": lo_del}))
    df = pd.concat(rows, ignore_index=True)
    genes = pd.DataFrame({"gene_id": cand + null, "kind": ["candidate"] * len(cand) + ["null"] * len(null)})
    genes["symbol"] = genes["gene_id"].map(dict(zip(gid, sym)))
    genes["n_cells_expr"] = genes["gene_id"].map(lambda g: det[col[g]])
    genes["detection"] = genes["n_cells_expr"] / X.shape[0]
    genes["mean_pos"] = genes["gene_id"].map(lambda g: mean_pos[col[g]])
    genes["in_hvg"] = genes["gene_id"].map(lambda g: col[g] in hpos)
    genes["weight"] = genes["gene_id"].map(lambda g: a[hpos[col[g]]] if col[g] in hpos else 0.0)

    out = R / "outputs/pca"
    out.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out / f"pca_deletion{args.tag}.parquet")
    genes.to_parquet(out / f"pca_deletion_genes{args.tag}.parquet")

    df = cell_metrics(df)
    ok = df.groupby("gene_id")["individual_id"].nunique() >= args.min_donors
    df = df[df["gene_id"].isin(ok[ok].index)]
    pooled = rank(df, genes, [], args.metric, args.k)
    by_label = rank(df, genes, ["label"], args.metric, args.k)
    pooled = pooled.merge(genes[["gene_id", "in_hvg", "weight"]], on="gene_id")
    res = R / "results/pca"
    res.mkdir(parents=True, exist_ok=True)
    pooled.to_csv(res / f"deletion_ranking{args.tag}.csv", index=False, float_format="%.5g")
    by_label.to_csv(res / f"deletion_ranking_by_label{args.tag}.csv", index=False, float_format="%.5g")
    if args.tag:
        print(f"{len(pooled)} genes ranked -> {res.relative_to(R)}/deletion_ranking{args.tag}.csv")
        return

    best = by_label.sort_values("margin", ascending=False).drop_duplicates("gene_id")[["gene_id", "label"]]
    top = pooled.head(N_TOP).merge(best.rename(columns={"label": "best_label"}), on="gene_id", how="left")
    top = top.rename(columns={"symbol": "gene"})
    top[["rank", "gene"]].to_csv(R / "outputs/submission_pca.csv", index=False)
    cols = ["rank", "gene", "gene_id", "margin", "z", "p_null", f"mean_{args.metric}", "null_mean", "mean_dlogodds",
            "mean_flip", "frac_donors_toward_healthy", "n_donors", "n_cells", "detection", "in_hvg", "weight", "best_label"]
    top[cols].to_csv(R / "outputs/submission_pca_annotated.csv", index=False, float_format="%.5g")
    assert len(top) == N_TOP and top["gene"].is_unique

    show = ["rank", "gene", "margin", "z", "p_null", "mean_flip", "n_donors", "in_hvg", "best_label"]
    print(top[show].head(30).to_string(index=False, float_format="%.4f"))
    kn = pooled[pooled["symbol"].isin(KNOWN)]
    print("\nknown positives:\n" + kn[["rank", "symbol", "margin", "z", "p_null", "in_hvg"]].to_string(index=False, float_format="%.4f"))
    print(f"\n{int(top['in_hvg'].sum())}/{N_TOP} of the top list are model HVGs; "
          f"{int((top['p_null'] <= 0.05).sum())} beat their matched nulls at p <= 0.05")
    b = pd.DataFrame({"pca_deletion": benchmark(top["gene"].tolist()),
                      "v1": benchmark(pd.read_csv(R / "outputs/submission_v1.csv")["gene"].tolist())}).T
    b.to_csv(res / "benchmark_pca.csv")
    print("\n" + b.to_string())
    print(f"\nwrote outputs/submission_pca.csv, outputs/submission_pca_annotated.csv, {res.relative_to(R)}/")


if __name__ == "__main__":
    main()
