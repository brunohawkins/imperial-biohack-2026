#!/usr/bin/env python3
"""Gene-level IBD drug-target classifier: grouped CV, nulls, scores, list comparisons, v3 blend.

    python src/target_clf/train.py [--n-null 200] [--repeats 5]

Labels: PINNACLE IBD positives (+ TNFSF15) vs the PINNACLE negatives (common.labels()).

Variants (feature sets from features.py):
  a              honest: knockout (PCA, Geneformer), Geneformer context + in-fold similarity, DE,
                 specificity, expression, druggability without clinical history
  b              everything: a + clinical-stage tractability + Open Targets / clinical /
                 genetics / literature priors
  ablations      expression only; knockout only; Geneformer only; a without druggability;
                 a with clinical-stage tractability; a without knockout

Grouped CV: genes that share a small HGNC gene family (<= 40 members) or one of the 24 curated
IBD mechanisms are joined (union-find) and kept in the same fold, so the model cannot score a
gene by having seen its family members. StratifiedGroupKFold(5), repeated with 5 seeds.

In-fold Geneformer similarity: cosine between a gene's contextual embedding and the training
fold's positives (max and mean of the top 5, the gene itself excluded), recomputed per fold and
per permutation.

Nulls (one CV run each, seed 0, compared with the observed seed-0 AUROC):
  label permutation       labels shuffled across all labelled genes
  expression-matched      labels shuffled within deciles of focus expression (missing = own
                          stratum), so the null keeps whatever expression level alone predicts

Model: HistGradientBoostingClassifier (handles missing values; class-weighted). A
logistic-regression check (median imputation, scaling) is reported for a and b.

Outputs in results/target_clf/: cv_metrics.csv, null_tests.csv, scores_<variant>.csv,
top100_<variant>.csv, list_comparison.csv, blend_v3.csv, feature_importance_<variant>.csv,
groups.csv, summary.json.
"""
from __future__ import annotations
import argparse
import json
import sys
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import common as C  # noqa: E402
import features as F  # noqa: E402

OUT = C.OUT
MAX_FAMILY = 40
N_FOLDS = 5
BLEND_W = 0.5          # pre-registered blend weight; the grid is reported alongside
BONUS_TOP = 0.10       # add-only: a gene earns a bonus only if it is in the classifier's top 10%


# ---------------------------------------------------------------- groups
def build_groups(genes: list[str], labelled: np.ndarray) -> np.ndarray:
    """Union-find over labelled genes only (unlabelled genes would chain families together)."""
    idx = {g: i for i, g in enumerate(genes) if labelled[i]}
    par = list(range(len(genes)))

    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i

    def link(members):
        ix = [idx[g] for g in members if g in idx]
        for a in ix[1:]:
            par[find(a)] = find(ix[0])

    h = pd.read_csv(C.EXT / "hgnc_complete_set.txt", sep="\t", low_memory=False).dropna(subset=["ensembl_gene_id"])
    fam: dict[str, list[str]] = {}
    for e, gg in zip(h.ensembl_gene_id, h.gene_group_id.fillna("")):
        for x in filter(None, str(gg).split("|")):
            fam.setdefault(x, []).append(e)
    for members in fam.values():
        if len(members) <= MAX_FAMILY:
            link(members)
    m = pd.read_csv(C.EXT / "ibd_mechanisms.tsv", sep="\t")
    m["gid"] = C.to_ens(m.gene_symbol)
    for _, d in m.groupby("mechanism"):
        link(d.gid.dropna().tolist())
    return np.array([find(i) for i in range(len(genes))])


# ---------------------------------------------------------------- similarity feature
class Similarity:
    def __init__(self, genes: list[str]):
        try:
            ids, E = F.gene_embeddings()
        except FileNotFoundError:
            self.E = None
            return
        pos = {g: i for i, g in enumerate(ids)}
        self.row = np.array([pos.get(g, -1) for g in genes])
        self.E = E

    def __call__(self, pos_idx: np.ndarray, rows: np.ndarray) -> np.ndarray:
        """(len(rows), 2): max and top-5 mean cosine to the positives pos_idx (gene itself excluded)."""
        out = np.full((len(rows), 2), np.nan)
        if self.E is None:
            return out
        pr = self.row[pos_idx]
        pr, pg = pr[pr >= 0], pos_idx[pr >= 0]
        if len(pr) < 5:
            return out
        ok = self.row[rows] >= 0
        S = self.E[self.row[rows][ok]] @ self.E[pr].T
        S[rows[ok][:, None] == pg[None, :]] = -np.inf
        S.sort(axis=1)
        out[ok, 0] = S[:, -1]
        out[ok, 1] = S[:, -5:].mean(1)
        return out


# ---------------------------------------------------------------- models
def model(kind: str):
    if kind == "hgb":
        return HistGradientBoostingClassifier(max_iter=250, learning_rate=0.05, max_leaf_nodes=15, min_samples_leaf=20,
                                              l2_regularization=1.0, class_weight="balanced", random_state=0)
    return make_pipeline(SimpleImputer(strategy="median", keep_empty_features=True), StandardScaler(),
                         LogisticRegression(C=0.1, class_weight="balanced", max_iter=5000))


def design(X: np.ndarray, sim: Similarity | None, use_sim: bool, pos_idx, rows) -> np.ndarray:
    return np.hstack([X[rows], sim(pos_idx, rows)]) if use_sim else X[rows]


def cv_scores(X, y, groups, sim, use_sim, seed, kind="hgb") -> np.ndarray:
    oof = np.full(len(y), np.nan)
    lab = np.flatnonzero(~np.isnan(y))
    for tr, te in StratifiedGroupKFold(N_FOLDS, shuffle=True, random_state=seed).split(lab, y[lab], groups[lab]):
        tr, te = lab[tr], lab[te]
        pos = tr[y[tr] == 1]
        m = model(kind).fit(design(X, sim, use_sim, pos, tr), y[tr])
        oof[te] = m.predict_proba(design(X, sim, use_sim, pos, te))[:, 1]
    return oof


def auc(y, s):
    ok = ~np.isnan(y) & ~np.isnan(s)
    return roc_auc_score(y[ok], s[ok]), average_precision_score(y[ok], s[ok])


# ---------------------------------------------------------------- list metrics
def proxy(lst: list[str], hidden: set[str]) -> tuple[int, float, float]:
    """hits, overlap (35 x hits / 100), ranking quality (15 x sum(101 - rank) / 5050)."""
    r = [i + 1 for i, g in enumerate(lst[:100]) if g in hidden]
    return len(r), 35 * len(r) / 100, 15 * sum(101 - x for x in r) / 5050


def blend(v3: list[str], score: pd.Series, w: float) -> list[str]:
    """v3 order score plus an add-only classifier bonus (top BONUS_TOP of the universe only)."""
    base = pd.Series({g: (101 - i - 1) / 100 for i, g in enumerate(v3)})
    pct = score.rank(pct=True)
    bonus = ((pct - (1 - BONUS_TOP)) / BONUS_TOP).clip(lower=0)
    cand = base.index.union(bonus[bonus > 0].index)
    s = base.reindex(cand).fillna(0) + w * bonus.reindex(cand).fillna(0)
    return s.sort_values(ascending=False, kind="stable").index[:100].tolist()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-null", type=int, default=200)
    ap.add_argument("--repeats", type=int, default=5)
    args = ap.parse_args()

    df = pd.read_parquet(OUT / "features.parquet")
    fs = json.loads((OUT / "feature_sets.json").read_text())
    S = fs["sets"]
    honest = [c for k in fs["honest"] for c in S.get(k, [])]
    variants = {
        "a": (honest, True),
        "b": (honest + S["tract_clinical"] + S["prior"], True),
        "expr_only": (S["expression"], False),
        "knockout_only": (S["knockout_pca"] + S["knockout_gf"], False),
        "geneformer_only": (S["knockout_gf"] + S["gf_context"], True),
        "a_no_druggability": ([c for c in honest if c not in S["druggability"]], True),
        "a_plus_tract_clinical": (honest + S["tract_clinical"], True),
        "a_no_knockout": ([c for c in honest if c not in S["knockout_pca"] + S["knockout_gf"]], True),
    }
    genes = df.gene_id.tolist()
    y = df.y.to_numpy(float)
    groups = build_groups(genes, ~np.isnan(y))
    sim = Similarity(genes)
    has_sim = sim.E is not None
    lab = ~np.isnan(y)
    g_lab = pd.Series(groups[lab])
    pd.DataFrame({"gene_id": genes, "symbol": df.symbol, "y": y, "group": groups}).to_csv(OUT / "groups.csv", index=False)
    print(f"{lab.sum()} labelled genes in {g_lab.nunique()} groups (largest {g_lab.value_counts().max()}); "
          f"Geneformer similarity {'on' if has_sim else 'OFF (no embeddings)'}")

    # ---- grouped CV
    rows, oofs = [], {}
    for name, (cols, use_sim) in variants.items():
        if not cols:
            print(f"{name}: no features available, skipped")
            continue
        X = df[cols].to_numpy(float)
        runs = Parallel(n_jobs=-1)(delayed(cv_scores)(X, y, groups, sim, use_sim and has_sim, s) for s in range(args.repeats))
        per = [auc(y, r) for r in runs]
        with np.errstate(all="ignore"):
            oofs[name] = np.nanmean(np.vstack(runs), axis=0)
        a_mean, ap_mean = np.mean([p[0] for p in per]), np.mean([p[1] for p in per])
        row = {"variant": name, "model": "hgb", "n_features": len(cols) + 2 * (use_sim and has_sim),
               "auroc_mean": a_mean, "auroc_sd": np.std([p[0] for p in per]), "ap_mean": ap_mean,
               "auroc_seed0": per[0][0], "ap_seed0": per[0][1], "prevalence": float(np.nanmean(y))}
        rows.append(row)
        print(f"  {name:22s} AUROC {a_mean:.3f} ± {row['auroc_sd']:.3f}  AP {ap_mean:.3f}  ({row['n_features']} features)")
        if name in ("a", "b"):
            lr = [auc(y, cv_scores(X, y, groups, sim, use_sim and has_sim, s, "lr")) for s in range(args.repeats)]
            rows.append({"variant": name, "model": "logreg", "n_features": row["n_features"],
                         "auroc_mean": np.mean([p[0] for p in lr]), "auroc_sd": np.std([p[0] for p in lr]),
                         "ap_mean": np.mean([p[1] for p in lr]), "auroc_seed0": lr[0][0], "ap_seed0": lr[0][1],
                         "prevalence": float(np.nanmean(y))})
            print(f"  {name + ' (logreg)':22s} AUROC {rows[-1]['auroc_mean']:.3f} ± {rows[-1]['auroc_sd']:.3f}")
    cvm = pd.DataFrame(rows)
    cvm.to_csv(OUT / "cv_metrics.csv", index=False, float_format="%.4f")

    # ---- nulls
    expr = df["expr_log_focus_max_cpm"].to_numpy(float)
    strata = np.full(len(y), -1)
    ok = lab & ~np.isnan(expr)
    strata[ok] = pd.qcut(expr[ok], 10, labels=False, duplicates="drop")
    rng = np.random.default_rng(0)
    lab_idx = np.flatnonzero(lab)

    def permuted(kind: str, k: int) -> np.ndarray:
        r = np.random.default_rng(1000 + k)
        yp = y.copy()
        if kind == "label":
            yp[lab_idx] = r.permutation(y[lab_idx])
        else:
            for s in np.unique(strata[lab_idx]):
                ix = lab_idx[strata[lab_idx] == s]
                yp[ix] = r.permutation(y[ix])
        return yp

    nulls = []
    for name in ("a", "b"):
        cols, use_sim = variants[name]
        X = df[cols].to_numpy(float)
        obs = cvm.query("variant == @name and model == 'hgb'").auroc_seed0.iloc[0]
        for kind in ("label", "expression_matched"):
            vals = Parallel(n_jobs=-1)(delayed(lambda k: auc(yp := permuted(kind, k), cv_scores(X, yp, groups, sim, use_sim and has_sim, 0))[0])(k)
                                       for k in range(args.n_null))
            vals = np.asarray(vals)
            p = (1 + (vals >= obs).sum()) / (1 + len(vals))
            nulls.append({"variant": name, "null": kind, "observed_auroc": obs, "null_mean": vals.mean(), "null_sd": vals.std(),
                          "null_q95": np.quantile(vals, 0.95), "p": p, "n": len(vals)})
            print(f"  null {name}/{kind}: observed {obs:.3f} vs null {vals.mean():.3f} ± {vals.std():.3f} (q95 {np.quantile(vals, .95):.3f}), p = {p:.4f}")
    pd.DataFrame(nulls).to_csv(OUT / "null_tests.csv", index=False, float_format="%.4f")

    # ---- final scores: OOF for labelled genes, full fit for the rest
    lists = C.lists()
    hidden = set(lists["OT_crohn_top100"])
    pin = set(df.loc[df.y == 1, "gene_id"])
    sym = dict(zip(df.gene_id, df.symbol))
    comp, blends, summary = [], [], {"n_labelled": int(lab.sum()), "n_positive": int(np.nansum(y)),
                                    "n_groups": int(g_lab.nunique()), "universe": len(genes)}
    for name in ("a", "b"):
        cols, use_sim = variants[name]
        X = df[cols].to_numpy(float)
        pos = np.flatnonzero(y == 1)
        unl = np.flatnonzero(~lab)
        m = model("hgb").fit(design(X, sim, use_sim and has_sim, pos, lab_idx), y[lab_idx])
        score = oofs[name].copy()
        score[unl] = m.predict_proba(design(X, sim, use_sim and has_sim, pos, unl))[:, 1]
        sc = pd.DataFrame({"gene_id": genes, "symbol": df.symbol, "y": y, "score": score,
                           "score_source": np.where(lab, "out-of-fold", "full-fit")}).sort_values("score", ascending=False)
        sc["rank"] = np.arange(1, len(sc) + 1)
        sc.to_csv(OUT / f"scores_{name}.csv", index=False, float_format="%.5g")
        top = sc.head(100).copy()
        for k, v in lists.items():
            top[f"in_{k}"] = top.gene_id.isin(set(v))
        top.to_csv(OUT / f"top100_{name}.csv", index=False, float_format="%.5g")

        # permutation importance by feature on the full fit (labelled genes)
        from sklearn.inspection import permutation_importance
        Xd = design(X, sim, use_sim and has_sim, pos, lab_idx)
        names = cols + (["gfsim_max", "gfsim_top5"] if use_sim and has_sim else [])
        pi = permutation_importance(m, Xd, y[lab_idx], scoring="roc_auc", n_repeats=10, random_state=0, n_jobs=-1)
        fset = {c: k for k, v in S.items() for c in v} | {"gfsim_max": "gf_similarity", "gfsim_top5": "gf_similarity"}
        pd.DataFrame({"feature": names, "set": [fset.get(n, "?") for n in names], "importance": pi.importances_mean,
                      "sd": pi.importances_std}).sort_values("importance", ascending=False).to_csv(
            OUT / f"feature_importance_{name}.csv", index=False, float_format="%.5f")

        lists[f"classifier_{name}"] = sc.gene_id.head(100).tolist()
        s = sc.set_index("gene_id").score
        for w in (0.1, 0.25, 0.5, 1.0, 2.0):
            bl = blend(lists["v3"], s, w)
            h, ov, rq = proxy(bl, hidden)
            blends.append({"variant": name, "w": w, "pre_registered": w == BLEND_W, "proxy_hits": h, "overlap": ov,
                           "rank_quality": rq, "hit_recovery": ov + rq, "pinnacle_hits": len(set(bl) & pin),
                           "n_changed_vs_v3": len(set(bl) - set(lists["v3"])),
                           "added": ";".join(sym.get(g, g) for g in bl if g not in set(lists["v3"])),
                           "dropped": ";".join(sym.get(g, g) for g in lists["v3"] if g not in set(bl))})

    for k, v in lists.items():
        h, ov, rq = proxy(v, hidden)
        r = {"list": k, "proxy_hits_OTcrohn100": h, "overlap": ov, "rank_quality": rq, "hit_recovery": ov + rq,
             "pinnacle_positives": len(set(v[:100]) & pin)}
        for k2, v2 in lists.items():
            r[f"shared_with_{k2}"] = len(set(v[:100]) & set(v2[:100]))
        comp.append(r)
    comp = pd.DataFrame(comp)
    comp.to_csv(OUT / "list_comparison.csv", index=False, float_format="%.2f")
    bl = pd.DataFrame(blends)
    bl.to_csv(OUT / "blend_v3.csv", index=False, float_format="%.2f")
    v3h = comp.set_index("list").loc["v3", "proxy_hits_OTcrohn100"]
    na = pd.DataFrame(nulls).set_index(["variant", "null"])
    pre = bl[bl.pre_registered].set_index("variant")
    summary.update({
        "cv": cvm.to_dict("records"), "nulls": pd.DataFrame(nulls).to_dict("records"),
        "success_a_beats_null": bool((na.loc["a"].p < 0.05).all()),
        "success_blend_a_keeps_hits": bool(pre.loc["a", "proxy_hits"] >= v3h),
        "v3_proxy_hits": int(v3h), "blend_a_proxy_hits": int(pre.loc["a", "proxy_hits"]),
        "blend_b_proxy_hits": int(pre.loc["b", "proxy_hits"]),
    })
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
    print("\n" + comp[["list", "proxy_hits_OTcrohn100", "overlap", "rank_quality", "hit_recovery", "pinnacle_positives"]].to_string(index=False))
    print("\n" + bl[["variant", "w", "proxy_hits", "hit_recovery", "pinnacle_hits", "n_changed_vs_v3"]].to_string(index=False))
    print(f"\nsuccess: (a) beats both nulls p<0.05: {summary['success_a_beats_null']}; "
          f"blend(a, w={BLEND_W}) keeps proxy hits vs v3 ({v3h}): {summary['success_blend_a_keeps_hits']}")


if __name__ == "__main__":
    main()
