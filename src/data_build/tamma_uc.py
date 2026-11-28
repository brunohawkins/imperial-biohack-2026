#!/usr/bin/env python3
"""Build the cleaned IBD TaMMA bulk RNA-seq UC dataset and a UC-vs-control score channel.

Source: Massimino et al., Nat Comput Sci 2021, doi:10.1038/s43588-021-00114-y
        github.com/Humanitas-Danese-s-omics/ibd-meta-analysis-data (CC0)

    python src/data_build/tamma_uc.py            # UC + controls, gut biopsies
    python src/data_build/tamma_uc.py --include-cd

Writes (all gitignored):
    data/atlas/tamma_2021/tamma_gut_bulk.h5ad          samples x genes
    data/atlas/tamma_2021/tamma_gut_samples.tsv        cleaned sample table
    data/atlas/tamma_2021/tamma_uc_vs_control_meta.tsv per-gene meta-analysis
    outputs/scores/uc_bulk_de.parquet                  ensembl_id, gene_symbol, score

What the values are (established from the data and the paper's Methods, not
from the repo's file names): STAR gene counts on GRCh38 / GENCODE v35, merged
across studies, ComBat-adjusted (batch = source study, covariate = tissue),
then scaled per sample and offset so the minimum is ~1. They are NOT raw
integer counts and there are no zeros; a value at a sample's minimum means
"undetected or clipped". 7% of samples are integer-valued, sit on a different
scale and differ gene-by-gene from their batch-mates, so they look like they
skipped the adjustment: they are flagged and left out of the contrast.
"""
from __future__ import annotations
import argparse
import io
import pathlib
import subprocess
import numpy as np
import pandas as pd
import anndata as ad
from scipy.stats import rankdata

R = pathlib.Path(__file__).resolve().parent.parent.parent
URL = "https://github.com/Humanitas-Danese-s-omics/ibd-meta-analysis-data"
GUT = ["Colon", "Rectum", "Ileum"]
UC_TISSUES = ["Colon", "Rectum"]  # tissue UC actually involves; ileum is reported separately
DGE = [f"data/human/dge/{t}_UC-vs-{t}_Control.diffexp.tsv" for t in GUT]
MIN_N = 3          # samples per arm for a study x tissue stratum to enter the meta-analysis
DUP_CORR = 0.9     # cross-study residual correlation above which two samples are the same biopsy
RENAME = {"sample": "sample_id", "source": "study", "Library prep strategy": "library_prep",
          "Technology": "technology", "gender": "sex", "Treatment": "treatment",
          "Cell type": "sample_site", "Disease stage": "disease_stage",
          "Mayo score": "mayo_score", "CDAI": "cdai", "PUCAI": "pucai"}


def git(repo: pathlib.Path, *args: str, **kw) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True, **kw)


def fetch(repo: pathlib.Path) -> None:
    """Blobless clone, then fetch only the human count files, metadata and three DGE tables (~1.6 GB)."""
    if not repo.exists():
        subprocess.run(["git", "clone", "--filter=blob:none", "--no-checkout", "--depth", "1",
                        URL, str(repo)], check=True)
    tree = git(repo, "ls-tree", "-r", "HEAD", "--", "data/human/counts", "metadata.tsv", *DGE,
               text=True).stdout
    oids = [line.split()[2] for line in tree.splitlines()]
    # one fetch of all ~55k blobs exits 128 on git 2.39 (Apple); batches of 2,000 work (~23 s each)
    for i in range(0, len(oids), 2000):
        git(repo, "-c", "fetch.negotiationAlgorithm=noop", "fetch", "origin", "--no-tags",
            "--no-write-fetch-head", "--filter=blob:none", "--stdin",
            input="\n".join(oids[i:i + 2000]), text=True)
        print(f"fetched {min(i + 2000, len(oids))}/{len(oids)} blobs", flush=True)


def show(repo: pathlib.Path, path: str) -> pd.DataFrame:
    return pd.read_csv(io.BytesIO(git(repo, "show", f"HEAD:{path}").stdout), sep="\t",
                       keep_default_na=False, na_values=[""])


def load_matrix(repo: pathlib.Path, samples: np.ndarray) -> tuple[np.ndarray, list[str]]:
    """One TSV per gene (Gene, sample, counts) -> samples x genes float32, read straight from git objects."""
    tree = git(repo, "ls-tree", "-r", "HEAD", "--", "data/human/counts", text=True).stdout.splitlines()
    ent = [(line.split("\t")[1], line.split()[2]) for line in tree]
    ent = [(p, o) for p, o in ent if not p.endswith(("/genes_list.tsv", "/.tsv"))]
    X = np.empty((len(samples), len(ent)), dtype=np.float32)
    genes = []
    p = subprocess.Popen(["git", "-C", str(repo), "cat-file", "--batch"],
                         stdin=subprocess.PIPE, stdout=subprocess.PIPE)
    for j, (path, oid) in enumerate(ent):
        p.stdin.write(f"{oid}\n".encode())
        p.stdin.flush()
        size = int(p.stdout.readline().split()[2])
        buf = p.stdout.read(size)
        p.stdout.read(1)
        d = pd.read_csv(io.BytesIO(buf), sep="\t", keep_default_na=False,
                        dtype={"Gene": str, "sample": str, "counts": np.float64})
        if not np.array_equal(d["sample"].to_numpy(), samples) or d["Gene"].nunique() != 1:
            raise ValueError(f"{path}: sample order or gene column does not match metadata.tsv")
        genes.append(d["Gene"].iat[0])
        X[:, j] = d["counts"].to_numpy()
        if j % 10000 == 0:
            print(f"  read {j:>6}/{len(ent)} genes", flush=True)
    p.stdin.close()
    return X, genes


def size_factors(X: np.ndarray) -> np.ndarray:
    """DESeq2 median-of-ratios, on genes well above the pseudo-count floor in every sample."""
    L = np.log(X[:, X.min(0) > 10].astype(np.float64))
    return np.exp(np.median(L - L.mean(0), axis=1))


def flag_duplicates(L: np.ndarray, obs: pd.DataFrame) -> pd.DataFrame:
    """Several GEO series re-deposit the same biopsies (the RISK cohort appears in four).

    Centre each gene within study x tissue so batch and tissue drop out, then
    correlate residuals between samples of different studies. Unrelated samples
    sit at 0.2-0.7; the same biopsy sits above 0.95.
    """
    Rm = L[:, np.argsort(-L.var(0))[:4000]].copy()
    for ix in obs.groupby(["study", "tissue"], observed=True).indices.values():
        Rm[ix] -= Rm[ix].mean(0)
    Rm /= np.clip(np.linalg.norm(Rm, axis=1, keepdims=True), 1e-12, None)  # lone samples have zero residual
    C = Rm @ Rm.T
    study = obs["study"].to_numpy()
    C[study[:, None] == study[None, :]] = -1
    parent = np.arange(len(obs))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in zip(*np.where(np.triu(C > DUP_CORR))):
        parent[find(i)] = find(j)
    out = pd.DataFrame({"max_cross_study_corr": C.max(1).round(3),
                        "duplicate_group": [find(i) for i in range(len(obs))]}, index=obs.index)
    # keep the copy from the study with the most samples, so strata stay as large as possible
    rank = obs["study"].map(obs["study"].value_counts()).to_numpy()
    order = pd.DataFrame({"g": out["duplicate_group"].to_numpy(), "r": -rank}).sort_values(["g", "r"], kind="stable")
    out["keep_dedup"] = False
    out.iloc[order.drop_duplicates("g").index, out.columns.get_loc("keep_dedup")] = True
    out["duplicate_group"] = obs["sample_id"].to_numpy()[out["duplicate_group"].to_numpy()]
    return out


def meta_de(L: np.ndarray, obs: pd.DataFrame, tissues: list[str]) -> tuple[pd.DataFrame, list[str]]:
    """UC vs control inside each study x tissue (Mann-Whitney), then Stouffer across strata.

    Only within-study contrasts are used, so the result does not lean on ComBat
    having removed study effects (it was run without disease as a covariate, and
    several studies contain UC but no controls). The test is rank-based because
    ComBat on raw counts pushed many control values below zero, where they were
    clipped to the floor: order within a study survives that, magnitudes do not.
    """
    zs, aucs, lfcs, ws, names = [], [], [], [], []
    o = obs[obs["in_within_study_contrast"] & obs["tissue"].isin(tissues)]
    for (study, tissue), s in o.groupby(["study", "tissue"], observed=True):
        uc = (s["group"] == "UC").to_numpy()
        n1, n2 = uc.sum(), (~uc).sum()
        M = L[obs.index.get_indexer(s.index)]
        rk = rankdata(M, axis=0)
        u = rk[uc].sum(0) - n1 * (n1 + 1) / 2
        n = n1 + n2
        ties = np.apply_along_axis(lambda c: (np.unique(c, return_counts=True)[1] ** 3).sum() - n, 0, rk)
        sd = np.sqrt(n1 * n2 / 12 * ((n + 1) - ties / (n * (n - 1))))
        zs.append(np.divide(u - n1 * n2 / 2, sd, out=np.zeros_like(u), where=sd > 0))
        aucs.append(u / (n1 * n2))
        lfcs.append(np.median(M[uc], 0) - np.median(M[~uc], 0))
        ws.append(np.sqrt(n1 * n2 / n))
        names.append(f"{study}_{tissue}(UC={n1},ctrl={n2})")
    Z, w = np.array(zs), np.array(ws)[:, None]
    z = (w * Z).sum(0) / np.sqrt((w ** 2).sum())
    res = pd.DataFrame({"z": z, "auc": np.mean(aucs, 0), "log2fc_median": np.mean(lfcs, 0),
                        "n_strata": len(Z), "n_same_sign": (np.sign(Z) == np.sign(z)).sum(0)})
    return res, names


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--repo", type=pathlib.Path, default=R / "data/external/tamma_repo")
    ap.add_argument("--out", type=pathlib.Path, default=R / "data/atlas/tamma_2021")
    ap.add_argument("--include-cd", action="store_true", help="also keep CD gut biopsies in the h5ad")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    fetch(args.repo)
    meta = show(args.repo, "metadata.tsv")
    X, genes = load_matrix(args.repo, meta["sample"].to_numpy())
    print(f"loaded {X.shape[0]} samples x {X.shape[1]} genes")
    assert np.isfinite(X).all() and (X > 0).all(), "expected strictly positive, finite values"

    # ---- samples -----------------------------------------------------------
    obs = meta.drop(columns=["raw_counts", "kraken2", "control"]).rename(columns=RENAME)
    obs.columns = [c.lower() for c in obs.columns]
    obs["integer_valued"] = (X == np.round(X)).mean(1) > 0.99
    groups = ["UC", "Control"] + (["CD"] if args.include_cd else [])
    keep = (obs["tissue"].isin(GUT) & obs["group"].isin(groups)).to_numpy()
    print(f"kept {keep.sum()} gut biopsies ({', '.join(groups)}); dropped {(~keep).sum()} "
          f"(blood, stool metatranscriptome, sorted cells, organoids, fat"
          f"{'' if args.include_cd else ', CD'}, paediatric-IBD-unclassified)")
    obs, X = obs[keep].reset_index(drop=True), X[keep]
    obs["size_factor"] = size_factors(X)
    L = np.log2(X / obs["size_factor"].to_numpy()[:, None]).astype(np.float32)
    floor = X <= X.min(1, keepdims=True) * 1.001
    L[floor] = L[~floor].min() - 1  # one shared value, so undetected stays tied across samples
    obs = obs.join(flag_duplicates(L, obs))
    ok = obs["keep_dedup"] & ~obs["integer_valued"]
    stratum = obs[ok].groupby(["study", "tissue"])["group"].agg(
        lambda s: (s == "UC").sum() >= MIN_N and (s == "Control").sum() >= MIN_N)
    obs["in_within_study_contrast"] = (ok & obs["group"].isin(["UC", "Control"]) & pd.MultiIndex
                                       .from_frame(obs[["study", "tissue"]]).isin(stratum[stratum].index))
    obs.index = obs["sample_id"].to_numpy()

    # ---- genes -------------------------------------------------------------
    # counts are keyed by symbol; the Ensembl IDs live only in the authors' DGE tables
    ids = show(args.repo, DGE[0])[["Gene", "Geneid"]].dropna()
    n_ids = ids.groupby("Gene")["Geneid"].nunique()
    one = ids[ids["Gene"].map(n_ids) == 1].set_index("Gene")["Geneid"]
    var = pd.DataFrame({"ensembl_id": pd.Series(genes).map(one).to_numpy(),
                        "n_ensembl_ids": pd.Series(genes).map(n_ids).fillna(0).astype(int).to_numpy(),
                        "detected_frac": (~floor).mean(0)}, index=pd.Index(genes, name="gene_symbol"))
    print(f"genes: {var['ensembl_id'].notna().sum()} map to exactly one Ensembl ID, "
          f"{(var['n_ensembl_ids'] > 1).sum()} symbols are shared by several IDs, "
          f"{(var['n_ensembl_ids'] == 0).sum()} have none")

    # ---- UC vs control -----------------------------------------------------
    res, strata = meta_de(L, obs, UC_TISSUES)
    ile, strata_ile = meta_de(L, obs, ["Ileum"])
    res = pd.concat([var[["ensembl_id"]].reset_index(), res,
                     ile[["z", "auc", "log2fc_median"]].add_prefix("ileum_")], axis=1)
    # expressed = detected in at least half of either arm of the colon/rectum contrast
    used = obs["in_within_study_contrast"] & obs["tissue"].isin(UC_TISSUES)
    res["expressed"] = np.maximum(*[(~floor[(used & (obs["group"] == g)).to_numpy()]).mean(0)
                                    for g in ("UC", "Control")]) >= 0.5
    for t, path in zip(GUT, DGE):  # the authors' pooled DESeq2 result, kept for comparison only
        d = show(args.repo, path).drop_duplicates("Geneid").set_index("Geneid")
        res[f"tamma_deseq2_log2fc_{t.lower()}"] = res["ensembl_id"].map(d["log2FoldChange"])
        res[f"tamma_deseq2_padj_{t.lower()}"] = res["ensembl_id"].map(d["padj"])
    print("colon/rectum strata:", "; ".join(strata))
    print("ileum strata       :", "; ".join(strata_ile))

    # ---- write -------------------------------------------------------------
    a = ad.AnnData(X=X, obs=obs.drop(columns="sample_id"), var=var)
    for c in a.obs.columns[a.obs.dtypes == object]:
        a.obs[c] = a.obs[c].astype("category")
    a.uns["title"] = "IBD TaMMA bulk RNA-seq, gut biopsies"
    a.uns["citation"] = "Massimino L, et al. Nat Comput Sci 2021;1:511-515. doi:10.1038/s43588-021-00114-y"
    a.uns["source"] = f"{URL} @ {git(args.repo, 'rev-parse', 'HEAD', text=True).stdout.strip()}"
    a.uns["X_is"] = ("bulk RNA-seq, NOT raw counts: STAR gene counts (GRCh38, GENCODE v35), ComBat-adjusted "
                     "(batch=study, covariate=tissue), per-sample scaled, floor ~1, no zeros. "
                     "A value at the sample minimum means undetected or clipped. Compare within study only.")
    a.write_h5ad(args.out / "tamma_gut_bulk.h5ad", compression="gzip")
    obs.to_csv(args.out / "tamma_gut_samples.tsv", sep="\t", index=False)
    res.to_csv(args.out / "tamma_uc_vs_control_meta.tsv", sep="\t", index=False, float_format="%.5g")

    ch = res[res["expressed"] & res["ensembl_id"].notna()]
    ch = ch[["ensembl_id", "gene_symbol", "z"]].rename(columns={"z": "score"}).astype({"score": "float64"})
    (R / "outputs/scores").mkdir(parents=True, exist_ok=True)
    ch.sort_values("score", ascending=False).to_parquet(R / "outputs/scores/uc_bulk_de.parquet", index=False)
    print(f"wrote {a.n_obs} samples x {a.n_vars} genes; score channel has {len(ch)} genes")


if __name__ == "__main__":
    main()
