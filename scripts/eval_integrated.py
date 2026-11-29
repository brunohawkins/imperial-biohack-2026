"""Evaluate the team's outputs with the v3 workflow checks (integrated-workflow branch).

1. QC overlay   : what share of the cells fed to the foundation models would our QC flag?
2. Submissions  : v0, v1 (Bruno), Isaac v1, v2 scored against independent reference lists.
3. Test 3       : does each perturbation channel rank known targets above other tested genes?
                  (AUROC + label-permutation p; the plan's inclusion rule for the FM channel)
4. Ambient      : are perturbation hits genes our contamination guard flags?
5. Agreement    : do Geneformer and scGPT agree with each other and with our data channel?

Writes outputs/integrated/{qc_overlay,submission_benchmark,perturb_test3,perturb_top_annotated}.tsv
Usage: python -I scripts/eval_integrated.py [--qc path/to/cell_qc.csv.gz]
"""
import argparse, pathlib
import numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu

R = pathlib.Path(__file__).resolve().parents[1]
OUT = R / "outputs/integrated"; OUT.mkdir(parents=True, exist_ok=True)
ap = argparse.ArgumentParser(); ap.add_argument("--qc", default=None); a = ap.parse_args()
rng = np.random.default_rng(0)

# ---------------- reference lists (by symbol) ----------------
ref = R / "data/reference"
pin = pd.read_csv(ref / "pinnacle_ibd_positives_136_raw.tsv", sep="\t")
L = {
    "PINNACLE_136": set(pin.gene_symbol),
    "OT_clin_tier1-2": set(pd.read_csv(ref / "opentargets_ibd_clinical_precedence.csv").query("tier<=2").gene_symbol),
    "curated_clinical": set(pd.read_csv(R / "data/priors/ibd_clinical_targets_curated.csv").symbol),
    "Krzak_45": set(pd.read_csv(ref / "krzak_45_ibd_effector_genes.csv").gene_symbol),
}
NEG = set(pd.read_csv(ref / "pinnacle_ibd_negatives_1377.tsv", sep="\t").gene_symbol) - L["PINNACLE_136"]
KNOWN = L["PINNACLE_136"] | L["OT_clin_tier1-2"] | L["curated_clinical"]

# ---------------- 1. QC overlay ----------------
rows = []
for name, p in [("FM input (17,433 focus cells)", "outputs/embeddings/emb_geneformer_obs.csv"),
                ("Perturbation file (88,480 cells)", "outputs/perturb/emb_perturb_combined_geneformer_obs.csv")]:
    o = pd.read_csv(R / p, index_col=0, low_memory=False)
    if "n_counts" not in o:
        continue
    n = o.n_counts
    rows.append(dict(file=name, cells=len(o), median_umi=n.median(), lt500_umi=(n < 500).mean(),
                     lt1000_umi=(n < 1000).mean(), donors=o.individual_id.nunique() if "individual_id" in o else np.nan))
qc = pd.DataFrame(rows)
if a.qc:
    c = pd.read_csv(a.qc, usecols=["total_counts", "n_genes", "pct_mt", "label"])
    foc = c[c.label.isin(["Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
                          "Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+"])]
    qc = pd.concat([qc, pd.DataFrame([dict(file="Atlas focus cells (all, our QC table)", cells=len(foc),
                     median_umi=foc.total_counts.median(), lt500_umi=(foc.total_counts < 500).mean(),
                     lt1000_umi=(foc.total_counts < 1000).mean(), pct_mt_gt20=(foc.pct_mt > 20).mean(),
                     n_genes_lt200=(foc.n_genes < 200).mean())])])
qc.to_csv(OUT / "qc_overlay.tsv", sep="\t", index=False)
print("== 1. QC overlay\n", qc.round(3).to_string(index=False))

# ---------------- 2. submissions ----------------
subs = {"v0": "submission_v0.csv", "v1 (Bruno)": "submission_v1.csv", "v1 (Isaac)": "submission_isaac_v1.csv",
        "v2 (current)": "submission_v2.csv"}
bm = []
for k, f in subs.items():
    s = pd.read_csv(R / "outputs" / f)
    g = (s.gene_symbol if "gene_symbol" in s else s.gene).astype(str).tolist()
    r = dict(submission=k, n=len(g))
    for ln, S in L.items():
        r[f"{ln}@100"] = len(set(g) & S); r[f"{ln}@25"] = len(set(g[:25]) & S)
    r["PINNACLE_negatives@100"] = len(set(g) & NEG)
    bm.append(r)
bm = pd.DataFrame(bm); bm.to_csv(OUT / "submission_benchmark.tsv", sep="\t", index=False)
print("\n== 2. Submissions vs reference lists\n", bm.to_string(index=False))
subsets = {k: set(pd.read_csv(R / "outputs" / f).iloc[:, 1].astype(str)) for k, f in subs.items()}
print("overlap v2 vs Isaac v1:", len(subsets["v2 (current)"] & subsets["v1 (Isaac)"]),
      "| v2 vs Bruno v1:", len(subsets["v2 (current)"] & subsets["v1 (Bruno)"]))

# ---------------- 3. Test 3 on perturbation channels ----------------
def auroc(score, y):
    pos, neg = score[y], score[~y]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    return mannwhitneyu(pos, neg).statistic / (len(pos) * len(neg))

P = {}
for m in ["geneformer", "scgpt"]:
    d = pd.read_csv(R / f"outputs/perturb/{m}_detail.tsv", sep="\t")
    d = d[(d.kind == "candidate") & (d.status == "scored")]
    P[m] = d.groupby("gene_symbol").z.max()
cons = pd.read_csv(R / "outputs/perturb/consensus_detail.tsv", sep="\t").set_index("gene_symbol")
P["consensus (2nd-best z)"] = cons.agreed_z.dropna()
P["mean z"] = pd.concat([P["geneformer"], P["scgpt"]], axis=1).mean(1)
t3 = []
for m, z in P.items():
    z = z.dropna()
    for ln, S in [("any known target", KNOWN), *L.items()]:
        y = z.index.isin(S)
        obs = auroc(z.values, y)
        perm = np.array([auroc(z.values, rng.permutation(y)) for _ in range(2000)])
        t3.append(dict(channel=m, positives=ln, n_scored=len(z), n_pos=int(y.sum()), auroc=obs,
                       perm_p=(np.sum(perm >= obs) + 1) / 2001,
                       pos_in_top50=int(z.sort_values(ascending=False).head(50).index.isin(S).sum()),
                       expected_top50=round(50 * y.mean(), 1)))
t3 = pd.DataFrame(t3); t3.to_csv(OUT / "perturb_test3.tsv", sep="\t", index=False)
print("\n== 3. Test 3: known targets ranked above other tested genes? (0.5 = chance)\n",
      t3.round(3).to_string(index=False))

# ---------------- 4 + 5. ambient flags and agreement ----------------
ev = pd.read_csv(R / "data/teammates/isaac_v1/evidence_v1.csv", low_memory=False).drop_duplicates("symbol").set_index("symbol")
both = pd.concat([P["geneformer"].rename("z_gf"), P["scgpt"].rename("z_scgpt")], axis=1).dropna()
rho = spearmanr(both.z_gf, both.z_scgpt)
print(f"\n== 5. Geneformer vs scGPT z: Spearman {rho.statistic:.3f} (p={rho.pvalue:.2g}, n={len(both)})")
for m in ["geneformer", "scgpt"]:
    j = P[m].to_frame("z").join(ev[["s_data", "s_state", "s_lr", "ambient"]], how="inner")
    r2 = spearmanr(j.z, j.s_data)
    print(f"   {m} z vs our s_data: Spearman {r2.statistic:.3f} (n={len(j)})")
top = both.assign(mean_z=both.mean(1)).sort_values("mean_z", ascending=False).head(30)
top = top.join(ev[["ambient", "s_data", "s_state", "state_best_label", "de_up_any", "tier", "final"]], how="left")
top["known_target"] = top.index.isin(KNOWN)
top["in_v2"] = top.index.isin(subsets["v2 (current)"]); top["in_isaac_v1"] = top.index.isin(subsets["v1 (Isaac)"])
top.round(3).to_csv(OUT / "perturb_top_annotated.tsv", sep="\t")
print("\n== 4. Top 30 by mean z, with our flags\n", top.round(2).to_string())
amb = ev.ambient.fillna(False).astype(bool)
for m, z in [("geneformer", P["geneformer"]), ("scgpt", P["scgpt"])]:
    t50 = z.sort_values(ascending=False).head(50).index
    print(f"   {m} top-50 ambient-flagged: {amb.reindex(t50).fillna(False).sum()} | all scored: "
          f"{amb.reindex(z.index).fillna(False).mean():.1%}")
