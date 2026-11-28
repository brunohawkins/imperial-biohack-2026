"""Lane E: pre-specified atlas analyses (E1-E4).

E1 monocyte-fibroblast loop (CD IBDverse + UC Smillie)
E2 CD uninflamed vs healthy DE counts + OT target hits
E3 Discovery vs Replication concordance per label
E4 direction-of-effect evidence for OT top + submission genes

Outputs -> outputs/fable/E_atlas/
"""
from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/fable/E_atlas"
OUT.mkdir(parents=True, exist_ok=True)

FOCUS = [
    "Fibroblasts",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Macrophages CD163-hi",
    "Macrophages CD163-lo",
    "Macrophages ITGA4+",
    "Monocytes S100A8/9+",
    "Monocytes SOD2+",
]
INFL_MYE = ["Monocytes S100A8/9+", "Monocytes SOD2+", "Macrophages CCL3/4+ CXCL9/10+"]
UC_FIB = [
    "Inflammatory Fibroblasts", "Myofibroblasts", "WNT2B+ Fos-hi", "WNT2B+ Fos-lo 1",
    "WNT2B+ Fos-lo 2", "WNT5B+ 1", "WNT5B+ 2", "RSPO3+",
]
UC_MYE = ["Macrophages", "Inflammatory Monocytes", "Cycling Monocytes"]

LOG: dict = {}


def load_sig() -> list[str]:
    import re
    txt = (ROOT / "data/reference/signatures.yaml").read_text()
    m = re.search(r"^inflammatory_fibroblast:\s*\[(.*?)\]", txt, re.M)
    return [g.strip() for g in m.group(1).split(",")]


def score_rows(X, var_names, genes):
    """CPM per row, log2(CPM+1), z-score each gene across rows (ddof=0), mean z."""
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    X = X.astype(float)
    lib = X.sum(1, keepdims=True)
    vn = pd.Index(var_names)
    present = [g for g in genes if g in vn]
    missing = [g for g in genes if g not in vn]
    idx = [vn.get_loc(g) for g in present]
    sub = np.log2(X[:, idx] / lib * 1e6 + 1)
    sd = sub.std(0, ddof=0)
    zero_var = [g for g, s in zip(present, sd) if s == 0]
    keep = sd > 0
    z = (sub[:, keep] - sub[:, keep].mean(0)) / sd[keep]
    return z.mean(1), present, missing, zero_var


def spear(x, y, label, rows):
    m = np.isfinite(x) & np.isfinite(y)
    r, p = stats.spearmanr(x[m], y[m])
    rows.append({"analysis": label, "rho": r, "p": p, "n": int(m.sum())})
    return r, p, int(m.sum())


def e1(sig):
    stats_rows = []
    # ---------------- CD ----------------
    a = ad.read_h5ad(ROOT / "data/processed/pseudobulk_focus.h5ad")
    fib = a[(a.obs["label"] == "Fibroblasts") & (a.obs["n_cells"] >= 10)]
    assert fib.obs["individual_id"].is_unique
    score, present, missing, zv = score_rows(fib.X, fib.var_names, sig)
    LOG["E1_CD"] = {"n_fib_rows": int(fib.n_obs), "sig_present": present,
                    "sig_missing": missing, "sig_zero_variance": zv}
    cells = pd.read_csv(ROOT / "data/processed/obs_summary/donor_x_label_cells.csv", index_col=0)
    donors = pd.read_csv(ROOT / "data/processed/obs_summary/donor_table.csv", index_col=0)
    denom = cells[FOCUS].sum(1)
    frac = cells[INFL_MYE].sum(1) / denom.replace(0, np.nan)
    cd = pd.DataFrame({
        "dataset": "CD",
        "sample": fib.obs["individual_id"].values,
        "condition": donors.loc[fib.obs["individual_id"].values, "condition"].values,
        "condition_pb": fib.obs["condition"].astype(str).values,
        "cohort": fib.obs["cohort"].astype(str).values,
        "fib_n_cells": fib.obs["n_cells"].values,
        "infl_fib_score": score,
        "infl_myeloid_cells": cells.loc[fib.obs["individual_id"].values, INFL_MYE].sum(1).values,
        "focus_cells": denom.loc[fib.obs["individual_id"].values].values,
        "infl_myeloid_frac": frac.loc[fib.obs["individual_id"].values].values,
    })
    LOG["E1_CD"]["condition_mismatch_pb_vs_donor_table"] = int((cd.condition != cd.condition_pb).sum())
    LOG["E1_CD"]["n_by_condition"] = cd.condition.value_counts().to_dict()
    s, f = cd.infl_fib_score.values, cd.infl_myeloid_frac.values
    spear(s, f, "CD (a) all donors", stats_rows)
    m = (cd.condition == "CD_inflamed").values
    spear(s[m], f[m], "CD (b) CD_inflamed only", stats_rows)
    m = cd.condition.isin(["CD_inflamed", "CD_uninflamed"]).values
    spear(s[m], f[m], "CD (c) all CD (inflamed+uninflamed)", stats_rows)

    # ---------------- UC ----------------
    b = ad.read_h5ad(ROOT / "data/processed/smillie_uc_pseudobulk.h5ad")
    obs = b.obs.copy()
    obs["Subject"] = obs["Subject"].astype(str)
    obs["Health"] = obs["Health"].astype(str)
    obs["Cluster"] = obs["Cluster"].astype(str)
    obs["sample"] = obs["Subject"] + "|" + obs["Health"]
    X = b.X.tocsr() if sp.issparse(b.X) else np.asarray(b.X)
    fmask = obs["Cluster"].isin(UC_FIB).values
    fobs = obs[fmask]
    samples = fobs.groupby("sample")["n_cells"].sum()
    samples = samples[samples >= 10]
    rows_by_sample = []
    for smp in samples.index:
        ii = np.where(fmask & (obs["sample"] == smp).values)[0]
        rows_by_sample.append(np.asarray(X[ii].sum(0)).ravel())
    PX = np.vstack(rows_by_sample)
    uscore, upresent, umissing, uzv = score_rows(PX, b.var_names, sig)
    LOG["E1_UC"] = {"n_samples": int(len(samples)), "sig_present": upresent,
                    "sig_missing": umissing, "sig_zero_variance": uzv}
    ct = obs.pivot_table(index="sample", columns="Cluster", values="n_cells",
                         aggfunc="sum", fill_value=0)
    for c in UC_MYE + UC_FIB:
        if c not in ct.columns:
            ct[c] = 0
    ct = ct.loc[samples.index]
    mye_den = ct[UC_MYE].sum(1)
    imf = ct["Inflammatory Monocytes"] / mye_den.replace(0, np.nan)
    iff = ct["Inflammatory Fibroblasts"] / ct[UC_FIB].sum(1)
    health = obs.drop_duplicates("sample").set_index("sample").loc[samples.index, "Health"]
    uc = pd.DataFrame({
        "dataset": "UC",
        "sample": samples.index,
        "condition": health.values,
        "fib_n_cells": samples.values,
        "infl_fib_score": uscore,
        "infl_myeloid_cells": ct["Inflammatory Monocytes"].values,
        "focus_cells": mye_den.values,
        "infl_myeloid_frac": imf.values,
        "infl_fib_cluster_frac": iff.values,
    })
    LOG["E1_UC"]["n_by_health"] = uc.condition.value_counts().to_dict()
    LOG["E1_UC"]["n_myeloid_denominator_zero"] = int((mye_den == 0).sum())
    s, f, q = uc.infl_fib_score.values, uc.infl_myeloid_frac.values, uc.infl_fib_cluster_frac.values
    spear(s, f, "UC score vs infl-mono frac, all samples", stats_rows)
    m = (uc.condition == "Inflamed").values
    spear(s[m], f[m], "UC score vs infl-mono frac, Inflamed only", stats_rows)
    spear(q, f, "UC InflFib cluster frac vs infl-mono frac, all samples", stats_rows)
    spear(q[m], f[m], "UC InflFib cluster frac vs infl-mono frac, Inflamed only", stats_rows)

    loop = pd.concat([cd, uc], ignore_index=True)
    loop.to_csv(OUT / "E1_loop.csv", index=False)
    st = pd.DataFrame(stats_rows)
    st.to_csv(OUT / "E1_loop_stats.csv", index=False)

    # plot
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
    cols = {"Healthy": "tab:blue", "CD_uninflamed": "tab:orange", "CD_inflamed": "tab:red",
            "Non-inflamed": "tab:orange", "Inflamed": "tab:red"}
    for k, (df, title, rr) in enumerate([
        (cd, "CD (IBDverse TI)", st.iloc[0]), (uc, "UC (Smillie colon)", st.iloc[3])]):
        for c, g in df.groupby("condition"):
            ax[k].scatter(g.infl_myeloid_frac, g.infl_fib_score, s=14, alpha=.7,
                          c=cols.get(c, "grey"), label=f"{c} (n={len(g)})")
        ax[k].set_title(f"{title}\nall: rho={rr.rho:.2f}, p={rr.p:.1e}, n={rr.n}")
        ax[k].set_xlabel("inflammatory myeloid fraction" if k == 0 else
                         "inflammatory monocyte fraction of myeloid")
        ax[k].set_ylabel("inflammatory fibroblast score (mean z)")
        ax[k].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "E1_loop.png", dpi=150)
    return st


def ot_top(path, n=150):
    d = pd.read_csv(path).sort_values("ot_overall", ascending=False)
    d = d.dropna(subset=["symbol"]).drop_duplicates("symbol")
    d["rank"] = np.arange(1, len(d) + 1)
    return d.set_index("symbol")["rank"], d.head(n)["symbol"].tolist()


def e2(de, ot_genes):
    sig = de[de.padj_unin < 0.05]
    cnt = pd.DataFrame({
        "label": FOCUS,
        "n_padj_unin_lt_0.05": [int((sig.label == l).sum()) for l in FOCUS],
        "n_up": [int(((sig.label == l) & (sig.log2FoldChange_unin > 0)).sum()) for l in FOCUS],
        "n_down": [int(((sig.label == l) & (sig.log2FoldChange_unin < 0)).sum()) for l in FOCUS],
        "n_genes_tested_nonNA_padj_unin": [int(((de.label == l) & de.padj_unin.notna()).sum()) for l in FOCUS],
    })
    cnt.to_csv(OUT / "E2_uninflamed_counts.csv", index=False)
    tg = sig[sig.symbol.isin(ot_genes)][["symbol", "gene_id", "label", "log2FoldChange_unin",
                                          "padj_unin", "log2FoldChange", "padj"]]
    tg = tg.sort_values(["symbol", "padj_unin"])
    tg.to_csv(OUT / "E2_uninflamed_targets.csv", index=False)
    return cnt, tg


def e3(de):
    rows = []
    for l in FOCUS:
        d = de[(de.label == l) & (de.pvalue_disc < 0.05)].dropna(subset=["log2FoldChange_disc", "log2FoldChange_rep"])
        r, p = stats.spearmanr(d.log2FoldChange_disc, d.log2FoldChange_rep)
        same = np.sign(d.log2FoldChange_disc) == np.sign(d.log2FoldChange_rep)
        rep = same & (d.pvalue_rep < 0.05)
        rows.append({"label": l, "n_disc_p_lt_0.05": len(d), "spearman_rho": r, "spearman_p": p,
                     "sign_agree_pct": 100 * same.mean(),
                     "rep_p_lt_0.05_same_sign_pct": 100 * rep.mean(),
                     "n_rep_p_lt_0.05_same_sign": int(rep.sum())})
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "E3_disc_rep.csv", index=False)
    return t


def e4(de, cd_rank, ibd_rank, cd_top, ibd_top):
    sub = set()
    for f in ["outputs/submission_v4.csv", "outputs/submission_v5.csv"]:
        sub |= set(pd.read_csv(ROOT / f)["gene"].dropna().astype(str))
    genes = sorted(set(cd_top) | set(ibd_top) | sub)
    uc = pd.read_csv(ROOT / "results/uc/de_uc.csv.gz")
    tam = pd.read_csv(ROOT / "results/tamma/tamma_ibd_bulk.csv")
    # symbol -> gene_id map for de_uc (de_uc has only gene_id)
    sym2id = pd.concat([de[["symbol", "gene_id"]], tam[["symbol", "gene_id"]]]).drop_duplicates()
    cdh = de[de.sig & de.replicated]
    uch = uc[uc.sig & uc.replicated]
    rows = []
    for g in genes:
        ids = set(sym2id.loc[sym2id.symbol == g, "gene_id"])
        falls, rises = [], []
        c = cdh[cdh.symbol == g]
        for _, r in c.iterrows():
            (falls if r.log2FoldChange < 0 else rises).append(f"CD:{r.label}({r.log2FoldChange:+.2f})")
        u = uch[uch.gene_id.isin(ids)]
        for _, r in u.iterrows():
            (falls if r.log2FoldChange < 0 else rises).append(f"UC:{r.group}({r.log2FoldChange:+.2f})")
        nf = int(any(x.startswith("CD:") for x in falls)) + int(any(x.startswith("UC:") for x in falls))
        nr = int(any(x.startswith("CD:") for x in rises)) + int(any(x.startswith("UC:") for x in rises))
        zf, zr = [], []
        t = tam[tam.symbol == g]
        if len(t) == 0 and ids:
            t = tam[tam.gene_id.isin(ids)]
        for col in ["cd_ileum_z", "cd_colon_z", "uc_z"]:
            v = t[col].dropna()
            if len(v) and (v <= -3).any():
                nf += 1; zf.append(f"{col}={v.min():.1f}")
            if len(v) and (v >= 3).any():
                nr += 1; zr.append(f"{col}={v.max():.1f}")
        details = "falls: " + "; ".join(falls + zf) + " | rises: " + "; ".join(rises + zr)
        rows.append({"gene": g, "cd_rank": cd_rank.get(g, np.nan), "ibd_rank": ibd_rank.get(g, np.nan),
                     "in_ot_crohn_top150": g in cd_top, "in_ot_ibd_top150": g in ibd_top,
                     "in_submission_v4_v5": g in sub, "in_tamma": len(t) > 0,
                     "n_falls": nf, "n_rises": nr,
                     "flag_falls_ge2_rises_0": (nf >= 2) and (nr == 0), "details": details})
    t = pd.DataFrame(rows).sort_values(["flag_falls_ge2_rises_0", "n_falls"], ascending=False)
    t.to_csv(OUT / "E4_direction.csv", index=False)
    LOG["E4"] = {"n_genes": len(genes), "n_sub_genes": len(sub),
                 "n_not_in_tamma": int((~t.in_tamma).sum())}
    return t


def fmt(df):
    return df.to_markdown(index=False) if hasattr(df, "to_markdown") else df.to_string(index=False)


def main():
    sig = load_sig()
    st = e1(sig)
    de = pd.read_csv(ROOT / "results/de_focus_annotated.csv.gz")
    cd_rank, cd_top = ot_top(ROOT / "data/priors/opentargets_crohn.csv")
    ibd_rank, ibd_top = ot_top(ROOT / "data/priors/opentargets_ibd.csv")
    ot_genes = set(cd_top) | set(ibd_top)
    LOG["OT_union_n"] = len(ot_genes)
    cnt, tg = e2(de, ot_genes)
    t3 = e3(de)
    t4 = e4(de, cd_rank, ibd_rank, cd_top, ibd_top)
    flagged = t4[t4.flag_falls_ge2_rises_0]
    (OUT / "log.json").write_text(json.dumps(LOG, indent=2, default=str))

    pd.set_option("display.width", 250)
    md = ["# Lane E atlas analyses (src/fable/lane_e_atlas.py)", "",
          "## E1 monocyte-fibroblast loop", "",
          f"Signature (inflammatory_fibroblast): {', '.join(sig)}", "",
          f"CD: {LOG['E1_CD']['n_fib_rows']} Fibroblast rows with n_cells>=10; by condition {LOG['E1_CD']['n_by_condition']}; "
          f"missing genes {LOG['E1_CD']['sig_missing']}; zero-variance genes {LOG['E1_CD']['sig_zero_variance']}.",
          f"UC: {LOG['E1_UC']['n_samples']} pooled-fibroblast samples with n_cells>=10; by Health {LOG['E1_UC']['n_by_health']}; "
          f"missing genes {LOG['E1_UC']['sig_missing']}; zero-variance genes {LOG['E1_UC']['sig_zero_variance']}; "
          f"samples with zero myeloid cells (frac NaN, dropped) {LOG['E1_UC']['n_myeloid_denominator_zero']}.", "",
          "```", st.to_string(index=False), "```", "",
          "## E2 CD uninflamed vs healthy (padj_unin < 0.05)", "", "```", cnt.to_string(index=False), "```", "",
          f"OT Crohn top150 ∪ OT IBD top150 = {len(ot_genes)} genes; {tg.symbol.nunique()} genes / {len(tg)} gene-label rows with padj_unin<0.05:", "",
          "```", tg.to_string(index=False), "```", "",
          "## E3 Discovery vs Replication (genes with pvalue_disc < 0.05)", "", "```", t3.to_string(index=False), "```", "",
          f"## E4 direction of effect ({LOG['E4']['n_genes']} genes; {LOG['E4']['n_not_in_tamma']} absent from Tamma bulk)", "",
          f"Flagged (n_falls>=2 & n_rises==0): {len(flagged)} genes", "", "```",
          flagged[["gene", "cd_rank", "ibd_rank", "n_falls", "n_rises", "details"]].to_string(index=False), "```", "",
          "Distribution of n_falls / n_rises across the gene set:", "", "```",
          pd.crosstab(t4.n_falls, t4.n_rises).to_string(), "```", ""]
    (OUT / "README.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
