#!/usr/bin/env python3
"""Score the Geneformer gene-influence screen: upstream scores, TF validation, benchmark, heatmap.

    python src/gene_influence/score.py [--primary ft_final]

Inputs (from modal_influence.py, fetched with `modal volume get`):
  outputs/gene_influence/{influence.npz, genes.parquet, baseline.npz}
  results/gene_influence/{gene_sets.json, collectri_high_confidence.csv}

Per deleted gene g, cell type c and layer (influence I_c[X, Y], donor-averaged, pairs seen in
>= MIN_ND donors only), with programme P_c = replicated up-regulated DE genes of type c:
  outgoing_c(g) = mean_{Y in P_c} I_c[g, Y]          incoming_c(g) = mean_{X in P_c} I_c[X, g]
Both are z-scored against the K_CTRL nearest control genes on (log detection in type c, mean rank
position), because raw influence is mostly a function of where a token sits in the ranking.
Controls are the screen's stratified random genes plus the earlier screen's 300 nulls. z-scores
are averaged over the types where g is expressed; upstream = z_out - z_in.

Pair-level, control-adjusted influence: Z(a, b) = (I[a, b] - mean_c I[c, b]) / sd_c I[c, b]
over a's matched controls c (pooled over types). Used for the regulator checks and the heatmap.

Writes outputs/scores/gene_influence.parquet, results/gene_influence/*.csv,
outputs/eval/gene_influence_heatmap.png and results/gene_influence/summary.json (read by report.py).
"""
from __future__ import annotations
import argparse
import json
import pathlib
import sys
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

R = pathlib.Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(R / "src/target_clf"))
import common as C  # noqa: E402
import train as T  # noqa: E402

IN, RES = R / "outputs/gene_influence", R / "results/gene_influence"
EVAL, SCORES = R / "outputs/eval", R / "outputs/scores"
MIN_ND, MIN_TERMS, K_CTRL, N_PERM, N_RAND = 3, 10, 50, 1000, 20
REGULATORS = {"TNF": "ligand/TNF", "IL1B": "ligand/IL1B", "OSM": "ligand/OSM", "STAT1": "tf/STAT1", "RELA": "tf/RELA",
              "STAT1 (IFN-g hallmark)": "ligand/STAT1_IFNG"}
rng = np.random.default_rng(0)


def nanmean_masked(M: np.ndarray, ok: np.ndarray, axis: int, min_n: int) -> np.ndarray:
    n = ok.sum(axis)
    s = np.where(ok, M, 0).sum(axis)
    return np.where(n >= min_n, s / np.maximum(n, 1), np.nan)


def knn_controls(F: np.ndarray, ctrl_idx: np.ndarray, k: int) -> np.ndarray:
    """(n_genes, k) indices of the nearest controls in standardised feature space, excluding self."""
    mu, sd = np.nanmean(F[ctrl_idx], 0), np.nanstd(F[ctrl_idx], 0) + 1e-9
    Z = (F - mu) / sd
    d = ((Z[:, None, :] - Z[ctrl_idx][None]) ** 2).sum(-1)
    d[ctrl_idx, np.arange(len(ctrl_idx))] = np.inf
    return ctrl_idx[np.argsort(d, 1)[:, :k]]


def ctrl_z(v: np.ndarray, nn: np.ndarray) -> np.ndarray:
    c = v[nn]
    mu, sd = np.nanmean(c, 1), np.nanstd(c, 1)
    return (v - mu) / np.where(sd > 0, sd, np.nan)


def auroc(pos: np.ndarray, neg: np.ndarray) -> float:
    pos, neg = pos[np.isfinite(pos)], neg[np.isfinite(neg)]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    return roc_auc_score(np.r_[np.ones(len(pos)), np.zeros(len(neg))], np.r_[pos, neg])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--primary", default="ft_final")
    ap.add_argument("--indir", default=str(IN))
    ap.add_argument("--min-terms", type=int, default=MIN_TERMS)
    args = ap.parse_args()
    IN_ = pathlib.Path(args.indir)
    for d in (RES, EVAL, SCORES):
        d.mkdir(parents=True, exist_ok=True)
    z = np.load(IN_ / "influence.npz")
    genes = pd.read_parquet(IN_ / "genes.parquet")
    base = np.load(IN_ / "baseline.npz")
    assert (z["gene_id"] == genes.gene_id.to_numpy()).all() and (base["gene_id"] == genes.gene_id.to_numpy()).all()
    layers, types = list(z["layers"]), list(z["types"])
    S = json.loads((RES / "gene_sets.json").read_text())["sets"]
    sym = C.ens_to_symbol()
    genes["symbol"] = genes.gene_id.map(sym).fillna(genes.gene_id)
    gid = genes.gene_id.to_numpy()
    idx = {g: i for i, g in enumerate(gid)}
    nG = len(genes)
    is_ctrl = (genes.is_control | genes["in_screen_nulls"]).to_numpy()
    ctrl_idx = np.flatnonzero(is_ctrl)
    det_ct = base["gene_n"].T  # (nG, types): cells of each type expressing the gene
    prog = {c: np.array([idx[g] for g in S[f"program/{t}"] if g in idx]) for c, t in enumerate(types)}
    print(f"{nG} genes ({is_ctrl.sum()} controls); programme genes tracked per type: "
          f"{ {t: len(prog[c]) for c, t in enumerate(types)} }")

    nd_ct, nd_pool = z["nd_ct"], z["nd_pool"]
    feat_pool = np.c_[np.log10(genes.det.to_numpy() + 1), genes.mean_pos.to_numpy()]
    nn_pool = knn_controls(feat_pool, ctrl_idx, K_CTRL)
    nn_ct = [knn_controls(np.c_[np.log10(det_ct[:, c] + 1), genes.mean_pos.to_numpy()], ctrl_idx, K_CTRL) for c in range(len(types))]
    expressed = det_ct >= 20

    out = genes[["gene_id", "symbol", "is_control", "is_tf", "in_program", "in_candidates", "in_v3", "in_screen_nulls",
                 "det", "n_donors_expr", "mean_pos"]].copy()
    out["is_control"] = is_ctrl
    amb = pd.read_csv(R / "results/v1/evidence_v1.csv", usecols=["gene_id", "ambient"]).set_index("gene_id").ambient
    out["ambient_flag"] = out.gene_id.map(amb).fillna(False).astype(bool)
    out["mito"] = out.symbol.str.startswith("MT-")
    for c, t in enumerate(types):
        out[f"det_{t}"] = det_ct[:, c]
    Zpair = {}
    for L in layers:
        li = layers.index(L)
        zo, zi, ro, ri = (np.full((nG, len(types)), np.nan) for _ in range(4))
        for c in range(len(types)):
            Ic = z["I_ct"][:, c, :, li].astype(np.float32)
            ok = (nd_ct[:, c, :] >= MIN_ND) & np.isfinite(Ic)
            P = prog[c]
            o = nanmean_masked(Ic[:, P], ok[:, P], 1, args.min_terms)
            i = nanmean_masked(Ic[P, :], ok[P, :], 0, args.min_terms)
            o[~expressed[:, c]] = np.nan
            i[~expressed[:, c]] = np.nan
            ro[:, c], ri[:, c] = o, i
            zo[:, c], zi[:, c] = ctrl_z(o, nn_ct[c]), ctrl_z(i, nn_ct[c])
        out[f"out_raw_{L}"], out[f"in_raw_{L}"] = np.nanmean(ro, 1), np.nanmean(ri, 1)
        out[f"out_z_{L}"], out[f"in_z_{L}"] = np.nanmean(zo, 1), np.nanmean(zi, 1)
        out[f"upstream_{L}"] = out[f"out_z_{L}"] - out[f"in_z_{L}"]
        if L == args.primary:
            for c, t in enumerate(types):
                out[f"out_z_{t}"], out[f"in_z_{t}"] = zo[:, c], zi[:, c]
        # pair-level control-adjusted influence (pooled over types)
        Ip = z["I_pool"][:, :, li].astype(np.float32)
        Ip[nd_pool < MIN_ND] = np.nan
        cm = np.stack([np.nanmean(Ip[nn_pool[a]], 0) for a in range(nG)])
        cs = np.stack([np.nanstd(Ip[nn_pool[a]], 0) for a in range(nG)])
        Zpair[L] = (Ip - cm) / np.where(cs > 0, cs, np.nan)
        Zpair[L + "_raw"] = Ip
    P_ = f"upstream_{args.primary}"
    out["upstream_filtered"] = out[P_].where(~out.ambient_flag & ~out.mito)  # post-hoc sensitivity
    out["rank_upstream"] = out[P_].where(~out.is_control).rank(ascending=False, method="first")
    out["upstream_pct"] = out[P_].where(~out.is_control).rank(pct=True)
    out.sort_values(P_, ascending=False).to_parquet(SCORES / "gene_influence.parquet", index=False)
    print(f"wrote {SCORES.relative_to(R)}/gene_influence.parquet")

    summary = {"primary": args.primary, "n_genes": int(nG), "n_controls": int(is_ctrl.sum()),
               "n_scored": int((np.isfinite(out[P_]) & ~out.is_control).sum()),
               "program_sizes": {t: int(len(prog[c])) for c, t in enumerate(types)},
               "corr_raw_out_vs_pos": float(out[[f"out_raw_{args.primary}", "mean_pos"]].corr(method="spearman").iloc[0, 1]),
               "corr_z_out_vs_pos": float(out[[f"out_z_{args.primary}", "mean_pos"]].corr(method="spearman").iloc[0, 1]),
               "corr_upstream_vs_pos": float(out[[P_, "mean_pos"]].corr(method="spearman").iloc[0, 1]),
               "corr_upstream_vs_logdet": float(np.corrcoef(np.log10(out.det)[np.isfinite(out[P_])], out[P_].dropna())[0, 1]),
               "layer_corr": out[[f"upstream_{L}" for L in layers]].corr(method="spearman").round(3).to_dict()}

    # ------------------------------------------------------------- TF -> target validation
    hc = pd.read_csv(RES / "collectri_high_confidence.csv")
    hc = hc[hc.tf.isin(idx) & hc.target.isin(idx)]
    a_ix, b_ix = hc.tf.map(idx).to_numpy(), hc.target.map(idx).to_numpy()
    scored = np.flatnonzero(~is_ctrl)
    val_rows = []
    for L in layers:
        U = out[f"upstream_{L}"].to_numpy()
        Ip, Zp = Zpair[L + "_raw"], Zpair[L]
        true_u = U[a_ix] - U[b_ix]
        ra, rb = rng.choice(scored, len(hc) * N_RAND), rng.choice(scored, len(hc) * N_RAND)
        keep = ra != rb
        rand_u = U[ra[keep]] - U[rb[keep]]
        # same TF, random non-target partner
        tgt = set(zip(a_ix, b_ix))
        rb2 = rng.choice(scored, len(hc) * N_RAND)
        ra2 = np.repeat(a_ix, N_RAND)
        k2 = np.array([(x, y) not in tgt and x != y for x, y in zip(ra2, rb2)])
        tfm_u = U[ra2[k2]] - U[rb2[k2]]
        # antisymmetric pair influence, random pairs matched on rank-order (share of cells with b below a)
        D = Ip - Ip.T
        below = z["below"].astype(np.float32)
        d_true, bl_true = D[a_ix, b_ix], below[a_ix, b_ix]
        allp = (ra[keep], rb[keep])
        d_rand, bl_rand = D[allp], below[allp]
        bins = np.nanquantile(bl_true, np.linspace(0, 1, 11))
        bt, br = np.digitize(bl_true, bins[1:-1]), np.digitize(bl_rand, bins[1:-1])
        au_d = np.nanmean([auroc(d_true[bt == q], d_rand[br == q]) for q in range(10)])
        # target vs non-target of the same TF, control-adjusted outgoing influence
        z_true = Zp[a_ix, b_ix]
        z_tfm = Zp[ra2[k2], rb2[k2]]
        per_tf = []
        for tf, g in hc.groupby("tf"):
            ai = idx[tf]
            tset = g.target.map(idx).to_numpy()
            non = np.setdiff1d(scored, np.r_[tset, ai])
            if len(tset) >= 5:
                per_tf.append(auroc(Zp[ai, tset], Zp[ai, non]))
        per_tf = np.array(per_tf)
        boot_u, boot_z = [], []
        tf_list = np.unique(a_ix)
        rows_of = {t: np.flatnonzero(a_ix == t) for t in tf_list}
        rows_of2 = {t: np.flatnonzero(ra2[k2] == t) for t in tf_list}
        for _ in range(200 if L == args.primary else 0):
            pick = rng.choice(tf_list, len(tf_list))
            r1 = np.concatenate([rows_of[t] for t in pick])
            r2 = np.concatenate([rows_of2[t] for t in pick])
            boot_u.append(auroc(true_u[r1], rand_u))
            boot_z.append(auroc(z_true[r1], z_tfm[r2]))
        ci = lambda b: f"{np.nanpercentile(b, 2.5):.3f}-{np.nanpercentile(b, 97.5):.3f}" if b else ""
        val_rows.append({"ci95_upstream_diff_tf_bootstrap": ci(boot_u), "ci95_pairZ_tf_bootstrap": ci(boot_z),
                         "layer": L, "n_pairs": len(hc), "n_tfs": hc.tf.nunique(),
                         "auroc_upstream_diff_vs_random_pairs": auroc(true_u, rand_u),
                         "auroc_upstream_diff_vs_same_tf_random_partner": auroc(true_u, tfm_u),
                         "auroc_antisym_influence_rankmatched": au_d,
                         "auroc_pairZ_target_vs_same_tf_nontarget": auroc(z_true, z_tfm),
                         "per_tf_auroc_median": float(np.nanmedian(per_tf)) if len(per_tf) else np.nan,
                         "per_tf_frac_above_0.5": float(np.nanmean(per_tf > 0.5)) if len(per_tf) else np.nan,
                         "n_tfs_per_tf_auroc": int(np.isfinite(per_tf).sum()),
                         "tf_upstream_mean": float(np.nanmean(U[np.unique(a_ix)])),
                         "target_upstream_mean": float(np.nanmean(U[np.unique(b_ix)]))})
    val = pd.DataFrame(val_rows)
    val.to_csv(RES / "tf_validation.csv", index=False, float_format="%.4f")
    print(val.to_string(index=False))

    # ------------------------------------------------------------- named regulators
    reg_rows = []
    s2i = {s: i for i, s in enumerate(genes.symbol)}
    for name, key in REGULATORS.items():
        g = name.split()[0]
        if g not in s2i:
            reg_rows.append({"regulator": name, "target_set": key, "status": "not tokenised in enough cells"})
            continue
        ai = s2i[g]
        key = f"tf/{gid[ai]}" if key.startswith("tf/") else key
        tset = np.array([idx[t] for t in S[key] if t in idx and idx[t] != ai], dtype=int)
        if len(tset) == 0:
            continue
        non = np.setdiff1d(scored, np.r_[tset, ai])
        for L in layers:
            Zp, U = Zpair[L], out[f"upstream_{L}"].to_numpy()
            zt, zn = Zp[ai, tset], Zp[ai, non]
            # permutation: random target sets of the same size
            obs = np.nanmean(zt)
            perm = np.array([np.nanmean(Zp[ai, rng.choice(np.r_[tset, non], len(tset), replace=False)]) for _ in range(N_PERM)])
            reg_rows.append({"regulator": name, "target_set": key, "layer": L, "n_targets": len(tset),
                             "det": int(genes.det[ai]), "upstream": U[ai], "upstream_pct": float(pd.Series(U[scored]).rank(pct=True)[np.searchsorted(scored, ai)]) if ai in scored else np.nan,
                             "out_z_program": out.loc[ai, f"out_z_{L}"], "in_z_program": out.loc[ai, f"in_z_{L}"],
                             "mean_pairZ_targets": obs, "mean_pairZ_nontargets": float(np.nanmean(zn)),
                             "auroc_targets_vs_nontargets": auroc(zt, zn),
                             "p_perm_targets": float((1 + (perm >= obs).sum()) / (1 + N_PERM))})
    reg = pd.DataFrame(reg_rows)
    reg.to_csv(RES / "regulator_checks.csv", index=False, float_format="%.4g")
    print(reg[reg.layer == args.primary].drop(columns=["layer"]).to_string(index=False))

    # ------------------------------------------------------------- benchmark
    lab = C.labels()
    y_map = dict(zip(lab.gene_id, lab.y))
    sc = out[~out.is_control & np.isfinite(out[P_])].copy()
    sc["y"] = sc.gene_id.map(y_map)
    gfd = pd.read_csv(R / "results/target_clf/gf_deletion_ranking.csv").set_index("gene_id")["margin"]
    clf_a = pd.read_csv(R / "results/target_clf/scores_a.csv").set_index("gene_id")["score"]
    sc["gf_deletion_margin"], sc["classifier_a"] = sc.gene_id.map(gfd), sc.gene_id.map(clf_a)
    sc["neg_in_z"] = -sc[f"in_z_{args.primary}"]
    dec = pd.qcut(np.log10(sc.det), 10, labels=False).to_numpy()

    def metrics(col: str, perm: bool) -> dict:
        d = sc[np.isfinite(sc[col])]
        top = set(d.sort_values(col, ascending=False).gene_id.head(100))
        lb = d[d.y.notna()]
        yv, sv = lb.y.to_numpy(), lb[col].to_numpy()
        r = {"score": col, "n_scored": len(d), "n_pos": int(yv.sum()), "n_neg": int((yv == 0).sum()),
             "auroc": roc_auc_score(yv, sv), "auprc": average_precision_score(yv, sv), "prevalence": yv.mean(),
             "recall_at_100": len(top & set(lb.gene_id[lb.y == 1])) / max(yv.sum(), 1),
             "pos_in_top100": len(top & set(lb.gene_id[lb.y == 1])), "neg_in_top100": len(top & set(lb.gene_id[lb.y == 0]))}
        if perm:
            dd = dec[np.isfinite(sc[col]).to_numpy()]
            s_all, isl = d[col].to_numpy(), d.y.notna().to_numpy()
            ypos = (d.y == 1).to_numpy()
            ap_n, rc_n = [], []
            for _ in range(N_PERM):
                s2 = s_all.copy()
                for q in np.unique(dd):
                    m = dd == q
                    s2[m] = rng.permutation(s2[m])
                ap_n.append(average_precision_score(ypos[isl], s2[isl]))
                rc_n.append(ypos[np.argsort(-s2)[:100]].sum() / max(ypos.sum(), 1))
            r.update({"null_auprc_mean": np.mean(ap_n), "p_auprc": (1 + np.sum(np.array(ap_n) >= r["auprc"])) / (1 + N_PERM),
                      "null_recall100_mean": np.mean(rc_n), "p_recall100": (1 + np.sum(np.array(rc_n) >= r["recall_at_100"])) / (1 + N_PERM)})
        return r

    bench = [metrics(f"upstream_{L}", True) for L in layers]
    bench += [metrics(c, True) for c in (f"out_z_{args.primary}", "neg_in_z", "upstream_filtered")]
    common = sc[np.isfinite(sc.gf_deletion_margin) & np.isfinite(sc.classifier_a)]
    bench += [metrics(c, True) for c in ("gf_deletion_margin", "classifier_a")]
    sc_full = sc
    sc = common.copy()
    dec = pd.qcut(np.log10(sc.det), 10, labels=False).to_numpy()
    bench += [{**metrics(c, True), "subset": "genes with all three scores"} for c in (P_, "gf_deletion_margin", "classifier_a")]
    sc = sc_full
    bench = pd.DataFrame(bench)
    bench["subset"] = bench.get("subset", pd.Series(dtype=object)).fillna("all scored by that method (within influence set)")
    bench.to_csv(RES / "benchmark_pinnacle.csv", index=False, float_format="%.4f")
    print(bench[["score", "subset", "n_scored", "n_pos", "auroc", "auprc", "null_auprc_mean", "p_auprc", "recall_at_100", "p_recall100"]].to_string(index=False))

    # ------------------------------------------------------------- overlaps, IFN content, blend
    lists = C.lists()
    top_gf = pd.read_csv(R / "results/target_clf/gf_deletion_ranking.csv").gene_id.head(100).tolist()
    top_a = pd.read_csv(R / "results/target_clf/top100_a.csv").gene_id.tolist()
    ref = {**{k: v[:100] for k, v in lists.items()}, "classifier_a_top100": top_a, "gf_deletion_top100": top_gf}
    gmt = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2:] for l in (C.EXT / "msigdb_hallmark_2020.gmt").read_text().splitlines()}
    ifn = set(C.to_ens(gmt["Interferon Alpha Response"] + gmt["Interferon Gamma Response"])) - {None}
    hidden, pin = set(lists["OT_crohn_top100"]), set(lab.gene_id[lab.y == 1])
    my_lists = {f"upstream_{L}": sc.sort_values(f"upstream_{L}", ascending=False).gene_id.head(100).tolist() for L in layers}
    my_lists["upstream_filtered"] = sc.dropna(subset=["upstream_filtered"]).sort_values("upstream_filtered", ascending=False).gene_id.head(100).tolist()
    my_lists[f"out_z_{args.primary}"] = sc.sort_values(f"out_z_{args.primary}", ascending=False).gene_id.head(100).tolist()
    ov = []
    for name, lst in {**my_lists, **ref}.items():
        h, o_, rq = T.proxy(lst, hidden)
        ov.append({"list": name, "proxy_hits_OTcrohn100": h, "hit_recovery": o_ + rq, "pinnacle_positives": len(set(lst) & pin),
                   "ifn_hallmark_genes": len(set(lst) & ifn), "in_influence_set": sum(g in idx for g in lst),
                   **{f"shared_{k}": len(set(lst) & set(v)) for k, v in ref.items()}})
    ov = pd.DataFrame(ov)
    ov.to_csv(RES / "list_overlap.csv", index=False, float_format="%.2f")
    print(ov.to_string(index=False))
    s_up = sc.set_index("gene_id")[P_]
    bl = []
    v3 = lists["v3"]
    h0 = T.proxy(v3, hidden)
    s_f = sc.set_index("gene_id")["upstream_filtered"].dropna()
    for (w, variant, sv) in [(w, v, x) for v, x in (("upstream", s_up), ("upstream_filtered", s_f)) for w in (0.1, 0.25, 0.5)]:
        b = T.blend(v3, sv, w)
        h, o_, rq = T.proxy(b, hidden)
        bl.append({"score": variant, "w": w, "pre_registered": w == T.BLEND_W and variant == "upstream", "proxy_hits": h, "v3_proxy_hits": h0[0], "hit_recovery": o_ + rq,
                   "v3_hit_recovery": h0[1] + h0[2], "pinnacle_hits": len(set(b) & pin), "v3_pinnacle": len(set(v3) & pin),
                   "n_changed": len(set(b) - set(v3)),
                   "added": ";".join(sym.get(g, g) for g in b if g not in set(v3)),
                   "dropped": ";".join(sym.get(g, g) for g in v3 if g not in set(b))})
    bl = pd.DataFrame(bl)
    bl.to_csv(RES / "blend_v3.csv", index=False, float_format="%.2f")
    print(bl.drop(columns=["added", "dropped"]).to_string(index=False))
    top = sc.sort_values(P_, ascending=False).head(100)[["gene_id", "symbol", P_, f"out_z_{args.primary}", f"in_z_{args.primary}",
                                                         "det", "mean_pos", "is_tf", "in_program", "ambient_flag", "mito", "y"]].copy()
    top["is_ifn_hallmark"] = top.gene_id.isin(ifn)
    for k, v in ref.items():
        top[f"in_{k}"] = top.gene_id.isin(set(v))
    top.to_csv(RES / "top100_upstream.csv", index=False, float_format="%.4g")
    bot = sc.sort_values(P_).head(30)[["gene_id", "symbol", P_, f"out_z_{args.primary}", f"in_z_{args.primary}", "is_tf", "in_program"]]
    bot.assign(is_ifn_hallmark=bot.gene_id.isin(ifn)).to_csv(RES / "bottom30_downstream.csv", index=False, float_format="%.4g")

    # IFN genes: upstream vs downstream
    ifn_ix = sc.gene_id.isin(ifn)
    summary["ifn_genes_scored"] = int(ifn_ix.sum())
    summary["ifn_upstream_mean"] = float(sc.loc[ifn_ix, P_].mean())
    summary["non_ifn_upstream_mean"] = float(sc.loc[~ifn_ix, P_].mean())
    summary["ifn_upstream_auroc_vs_rest"] = auroc(sc.loc[ifn_ix, P_].to_numpy(), sc.loc[~ifn_ix, P_].to_numpy())
    gf_ifn = sc[np.isfinite(sc.gf_deletion_margin)]
    summary["gf_top100_ifn"] = int(len(set(top_gf) & ifn))
    summary["gf_margin_top100_in_set_upstream_mean"] = float(sc[sc.gene_id.isin(top_gf)][P_].mean())
    summary["corr_upstream_vs_gf_margin"] = float(gf_ifn[[P_, "gf_deletion_margin"]].corr(method="spearman").iloc[0, 1])
    (RES / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
    heatmap(out, Zpair[args.primary], genes, prog, types, P_, ifn, idx, S)


def heatmap(out, Zp, genes, prog, types, P_, ifn, idx, S) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sc = out[~out.is_control & np.isfinite(out[P_])]
    regs = [g for g in ["TNF", "IL1B", "OSM", "STAT1", "RELA"] if g in set(genes.symbol)]
    up = sc.sort_values(P_, ascending=False).symbol.head(25).tolist()
    down = sc.sort_values(P_).symbol.head(10).tolist()[::-1]
    rows = list(dict.fromkeys(up + regs + down))
    de = pd.read_csv(R / "results/de_focus_annotated.csv.gz")
    de = de[de.replicated & (de.log2FoldChange > 0) & de.label.isin(types) & de.gene_id.isin(idx)]
    cols = de.groupby("gene_id").stat.max().sort_values(ascending=False).index[:45].tolist()
    s2i = {s: i for i, s in enumerate(genes.symbol)}
    M = Zp[np.ix_([s2i[r] for r in rows], [idx[c] for c in cols])]
    fig, axes = plt.subplots(1, 2, figsize=(22, 11), gridspec_kw={"width_ratios": [2.2, 1]})
    ax = axes[0]
    im = ax.imshow(np.clip(M, -6, 6), cmap="RdBu_r", vmin=-6, vmax=6, aspect="auto")
    sym = dict(zip(genes.gene_id, genes.symbol))
    ax.set_xticks(range(len(cols)), [sym[c] + ("*" if c in ifn else "") for c in cols], rotation=90, fontsize=7)
    ax.set_yticks(range(len(rows)), [r + ("*" if genes.gene_id[s2i[r]] in ifn else "") for r in rows], fontsize=8)
    for y_, lab in ((len(up) - 0.5, ""), (len(up) + len([r for r in regs if r not in up]) - 0.5, "")):
        ax.axhline(y_, color="k", lw=1)
    ax.set_title("Control-adjusted influence Z(X -> Y), fine-tuned final layer, pooled over types\n"
                 "rows: top 25 upstream | TNF IL1B OSM STAT1 RELA | 10 most downstream; cols: top inflamed-programme genes; * = IFN hallmark",
                 fontsize=9)
    plt.colorbar(im, ax=ax, fraction=0.02, label="Z vs expression-matched control deletions (clipped)")
    ax = axes[1]
    xo, xi = sc[P_.replace("upstream", "out_z")], sc[P_.replace("upstream", "in_z")]
    isi = sc.gene_id.isin(ifn)
    ax.scatter(xi[~isi & ~sc.is_tf], xo[~isi & ~sc.is_tf], s=4, c="0.7", label="other")
    ax.scatter(xi[sc.is_tf], xo[sc.is_tf], s=8, c="tab:green", label="TF (CollecTRI)")
    ax.scatter(xi[isi], xo[isi], s=10, c="tab:red", label="IFN hallmark")
    for r in regs:
        i = sc.index[sc.symbol == r]
        if len(i):
            ax.annotate(r, (xi[i[0]], xo[i[0]]), fontsize=9, weight="bold")
    lim = np.nanpercentile(np.abs(np.r_[xo, xi]), 99.5)
    ax.plot([-lim, lim], [-lim, lim], "k--", lw=0.6)
    ax.set_xlim(-lim, lim), ax.set_ylim(-lim, lim)
    ax.set_xlabel("incoming influence from programme (z)")
    ax.set_ylabel("outgoing influence on programme (z)")
    ax.set_title("Upstream = above the diagonal", fontsize=9)
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(EVAL / "gene_influence_heatmap.png", dpi=130)
    print(f"wrote {EVAL.relative_to(R)}/gene_influence_heatmap.png")


if __name__ == "__main__":
    main()
