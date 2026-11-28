#!/usr/bin/env python3
"""Rank genes by how far deleting them moves CD_inflamed cells toward Healthy.

    python src/models/rank_deletion.py                    # reads outputs/modal/geneformer_deletion.parquet
    python src/models/rank_deletion.py --smoke
    python src/models/rank_deletion.py --metric dlogodds  # rank on another response metric

Input comes from src/models/modal_geneformer_deletion.py: per (gene, cell), the classifier's
log-odds of CD_inflamed before and after deleting the gene. Per-cell response metrics:

    rel       relative certainty drop, (p_orig - p_del) / p_orig   (default)
    dp        absolute drop in P(CD_inflamed), p_orig - p_del
    dlogodds  drop in log-odds of CD_inflamed
    flip      1 if the deletion moves the call to Healthy (p_del < 0.5)

Positive always means "toward Healthy". Cells from one donor are not independent, so each
metric is averaged per donor first and then across donors.

The ranking score is the margin over an expression-matched null: each candidate is compared
with its K nearest null genes (random genes deleted in the same cells) on detection rate
and mean rank position, which is what drives the size of a deletion effect. Reported:
null_mean, z = margin / null_sd, and an empirical p against those K nulls.

Writes results/fm/deletion_ranking[_smoke].csv (all labels pooled) and
results/fm/deletion_ranking_by_label[_smoke].csv (per cell type).
"""
from __future__ import annotations
import argparse
import pathlib
import numpy as np
import pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent.parent
METRICS = ["rel", "dp", "dlogodds", "flip"]
KNOWN = ["JAK2", "STAT1", "OSM", "ITGA4", "IL1B", "TNF"]  # docs/DEVIN_TASKS.md acceptance check


def cell_metrics(df: pd.DataFrame) -> pd.DataFrame:
    p0, p1 = 1 / (1 + np.exp(-df["logodds_orig"])), 1 / (1 + np.exp(-df["logodds_del"]))
    return df.assign(dp=p0 - p1, rel=(p0 - p1) / p0, dlogodds=df["logodds_orig"] - df["logodds_del"],
                     flip=(p1 < 0.5).astype(float))


def gene_scores(df: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    """Donor mean, then mean over donors; plus counts and the share of donors that move toward Healthy."""
    don = df.groupby([*by, "gene_id", "individual_id"])[METRICS].mean()
    g = don.groupby(level=[*by, "gene_id"])
    out = g.mean().add_prefix("mean_")
    out["n_donors"] = g.size()
    out["frac_donors_toward_healthy"] = g["dp"].apply(lambda s: (s > 0).mean())
    out["n_cells"] = df.groupby([*by, "gene_id"]).size()
    return out.reset_index()


def null_adjust(sc: pd.DataFrame, genes: pd.DataFrame, metric: str, k: int) -> pd.DataFrame:
    """Margin of each candidate over its k nearest null genes in (logit detection, mean rank position)."""
    feat = genes.set_index("gene_id")
    feat = pd.DataFrame({"x": np.log(feat["detection"].clip(1e-4, 1 - 1e-4) / (1 - feat["detection"].clip(1e-4, 1 - 1e-4))),
                         "y": feat["mean_pos"], "kind": feat["kind"]})
    feat[["x", "y"]] = (feat[["x", "y"]] - feat[["x", "y"]].mean()) / feat[["x", "y"]].std()
    col = f"mean_{metric}"
    s = sc.set_index("gene_id")[col]
    null = feat[(feat["kind"] == "null") & feat.index.isin(s.index)]
    F, v = null[["x", "y"]].to_numpy(), s.loc[null.index].to_numpy()
    kk = min(k, len(null))
    rows = []
    for g, val in s.items():
        if feat.at[g, "kind"] != "candidate":
            continue
        d = np.hypot(*(F - feat.loc[g, ["x", "y"]].to_numpy(float)).T)
        nv = v[np.argsort(d)[:kk]]
        sd = nv.std(ddof=1) if kk > 1 else np.nan
        rows.append({"gene_id": g, "null_mean": nv.mean(), "null_sd": sd, "margin": val - nv.mean(),
                     "z": (val - nv.mean()) / sd if sd > 0 else np.nan, "p_null": (1 + (nv >= val).sum()) / (1 + kk)})
    return sc.merge(pd.DataFrame(rows), on="gene_id")


def rank(df: pd.DataFrame, genes: pd.DataFrame, by: list[str], metric: str, k: int) -> pd.DataFrame:
    sc = gene_scores(df, by)
    parts = [null_adjust(s, genes, metric, k) for _, s in (sc.groupby(by) if by else [(None, sc)])]
    out = pd.concat(parts, ignore_index=True).merge(genes[["gene_id", "symbol", "detection", "mean_pos"]], on="gene_id")
    out = out.sort_values([*by, "margin"], ascending=[True] * len(by) + [False])
    out.insert(0, "rank", out.groupby(by).cumcount() + 1 if by else np.arange(1, len(out) + 1))
    lead = ["rank", *by, "symbol", "gene_id", "margin", "z", "p_null", f"mean_{metric}", "null_mean"]
    return out[lead + [c for c in out.columns if c not in lead]]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--metric", choices=METRICS, default="rel")
    ap.add_argument("--k", type=int, default=25, help="matched null genes per candidate")
    ap.add_argument("--min-donors", type=int, default=5, help="drop genes perturbed in fewer donors")
    args = ap.parse_args()
    sfx = "_smoke" if args.smoke else ""
    src = R / "outputs/modal" / f"geneformer_deletion{sfx}.parquet"
    df = cell_metrics(pd.read_parquet(src))
    genes = pd.read_parquet(src.with_name(f"geneformer_deletion_genes{sfx}.parquet"))
    ok = df.groupby("gene_id")["individual_id"].nunique() >= args.min_donors
    df = df[df["gene_id"].isin(ok[ok].index)]

    out_dir = R / "results/fm"
    out_dir.mkdir(parents=True, exist_ok=True)
    pooled = rank(df, genes, [], args.metric, args.k)
    by_label = rank(df, genes, ["label"], args.metric, args.k)
    pooled.to_csv(out_dir / f"deletion_ranking{sfx}.csv", index=False, float_format="%.5g")
    by_label.to_csv(out_dir / f"deletion_ranking_by_label{sfx}.csv", index=False, float_format="%.5g")

    show = ["rank", "symbol", "margin", "z", "p_null", f"mean_{args.metric}", "mean_flip", "n_donors", "n_cells"]
    print(f"metric: {args.metric} (positive = toward Healthy); {len(pooled)} candidates, "
          f"{(genes['kind'] == 'null').sum()} null genes\n")
    print(pooled[show].head(25).to_string(index=False, float_format="%.4f"))
    kn = pooled[pooled["symbol"].isin(KNOWN)]
    if len(kn):
        print(f"\nknown positives (of {len(pooled)}):\n" + kn[show].to_string(index=False, float_format="%.4f"))
    print(f"\nwrote {out_dir / f'deletion_ranking{sfx}.csv'} and deletion_ranking_by_label{sfx}.csv")


if __name__ == "__main__":
    main()
