"""v1 data signals beyond per-cell-type DE (all from donor pseudobulk; laptop-friendly).

S3 abundance  : which focus states expand in CD_inflamed (donor-level proportions within focus cells)
S2 state      : genes specific to disease-expanded focus states (specificity x expression x expansion)
S4 lig-rec    : OmniPath ligand-receptor pairs whose interaction strength rises in CD_inflamed,
                with at least one side in a focus cell type (partners: T, B, plasma, epithelial)

Outputs: results/v1/abundance.csv, results/v1/state_markers.csv.gz, results/v1/lr_pairs.csv.gz,
         results/v1/features_v1.csv (one row per gene_id)
Usage: python -I src/features_v1.py
"""
import os
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import mannwhitneyu

OUT = "results/v1"; os.makedirs(OUT, exist_ok=True)
FOCUS = ["Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
         "Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+"]
PARTNERS = ["T cell", "B cell", "Plasma B cell", "Enterocyte", "Secretory", "Stem cell"]
CONDS = ["Healthy", "CD_inflamed"]

# ---------------- S3: differential abundance of focus states ----------------
cnt = pd.read_csv("data/processed/obs_summary/donor_x_label_cells.csv", index_col=0)[FOCUS]
donor = pd.read_csv("data/processed/obs_summary/donor_table.csv", index_col=0)
cond = donor.condition.reindex(cnt.index)
prop = cnt.div(cnt.sum(1).replace(0, np.nan), axis=0)
ab = []
for L in FOCUS:
    h, i = prop.loc[cond == "Healthy", L].dropna(), prop.loc[cond == "CD_inflamed", L].dropna()
    u = prop.loc[cond == "CD_uninflamed", L].dropna()
    ab.append(dict(label=L, mean_prop_H=h.mean(), mean_prop_U=u.mean(), mean_prop_I=i.mean(),
                   log2fc_I_vs_H=np.log2((i.mean() + 1e-3) / (h.mean() + 1e-3)),
                   p_mwu=mannwhitneyu(i, h).pvalue))
ab = pd.DataFrame(ab).set_index("label")
ab["expansion_w"] = np.where(ab.p_mwu < 0.05, np.clip(ab.log2fc_I_vs_H, 0, 3) / 3, 0.0)
ab.to_csv(f"{OUT}/abundance.csv")
print(ab.round(4).to_string(), flush=True)

# ---------------- pooled CPM per (group, condition) ----------------
def pooled_cpm(path, key, groups, min_cells):
    pb = ad.read_h5ad(path)
    o = pb.obs; X = pb.X.tocsr() if hasattr(pb.X, "tocsr") else pb.X
    res, det = {}, {}
    for g in groups:
        for c in CONDS:
            m = ((o[key] == g) & (o.condition == c) & (o.n_cells >= min_cells)).values
            if m.sum() == 0:
                continue
            sub = X[m]
            tot = np.asarray(sub.sum(0)).ravel()
            res[(g, c)] = tot / tot.sum() * 1e6
            # per-donor detection: fraction of donors with CPM >= 10
            rs = np.asarray(sub.sum(1)).ravel()
            dcpm = sub.multiply(1e6 / rs[:, None]).tocsr() if hasattr(sub, "multiply") else sub / rs[:, None] * 1e6
            det[(g, c)] = np.asarray((dcpm >= 10).sum(0)).ravel() / m.sum()
    return pb.var.gene_ids.values, pd.Series(pb.var_names.values, index=pb.var.gene_ids.values), res, det

gid, sym, cpm_f, det_f = pooled_cpm("data/processed/pseudobulk_focus.h5ad", "label", FOCUS, 3)
gid2, _, cpm_c, det_c = pooled_cpm("data/processed/pseudobulk_category.h5ad", "category", PARTNERS, 10)
assert (gid == gid2).all()
CPM = pd.DataFrame({f"{g}|{c}": v for (g, c), v in {**cpm_f, **cpm_c}.items()}, index=gid)
DET = pd.DataFrame({f"{g}|{c}": v for (g, c), v in {**det_f, **det_c}.items()}, index=gid)

# ---------------- S2: disease-state marker score ----------------
rows = []
infl = {L: CPM[f"{L}|CD_inflamed"] for L in FOCUS}
for L in FOCUS:
    w = ab.loc[L, "expansion_w"]
    if w <= 0:
        continue
    others = pd.concat([infl[o] for o in FOCUS if o != L], axis=1).mean(1)
    spec = np.log2((infl[L] + 1) / (others + 1))
    level = np.clip(np.log10(infl[L] + 1) / 3, 0, 1)
    detect = DET[f"{L}|CD_inflamed"]
    s = w * np.clip(spec, 0, 4) / 4 * level * (detect >= 0.5)
    rows.append(pd.DataFrame({"gene_id": gid, "label": L, "cpm_I": infl[L].values, "cpm_other_I": others.values,
                              "spec_log2": spec.values, "detect_I": detect.values, "s": s.values}))
st = pd.concat(rows)
st.to_csv(f"{OUT}/state_markers.csv.gz", index=False)
best = st.sort_values("s", ascending=False).drop_duplicates("gene_id").set_index("gene_id")

# ---------------- S4: ligand-receptor crosstalk ----------------
lr = pd.read_csv("data/priors/raw/omnipath_ligrec.tsv", sep="\t")
lr = lr[lr.sources.str.count(";") >= 1]  # >=2 resources
sym2id = {}
for g, s in sym.items():
    sym2id.setdefault(str(s), g)


def cx(names, col):  # complex expression = min over subunits
    ids = [sym2id.get(n) for n in names.split("_")]
    if any(i is None for i in ids):
        return None
    return CPM.loc[ids, col].min()


groups = FOCUS + PARTNERS
pairs = []
lig_sym = lr.source_genesymbol.unique()
for _, r in lr.drop_duplicates(["source_genesymbol", "target_genesymbol"]).iterrows():
    Ls, Rs = r.source_genesymbol, r.target_genesymbol
    for snd in groups:
        Li, Lh = cx(Ls, f"{snd}|CD_inflamed"), cx(Ls, f"{snd}|Healthy") if f"{snd}|Healthy" in CPM else None
        if Li is None or Li < 10:
            continue
        for rcv in groups:
            if snd not in FOCUS and rcv not in FOCUS:
                continue
            Ri = cx(Rs, f"{rcv}|CD_inflamed")
            if Ri is None or Ri < 10:
                continue
            Rh = cx(Rs, f"{rcv}|Healthy") if f"{rcv}|Healthy" in CPM else None
            Ii = np.sqrt(Li * Ri); Ih = np.sqrt((Lh or 0) * (Rh or 0))
            delta = np.log2((Ii + 10) / (Ih + 10))  # pseudocount 10 damps near-zero baselines
            pairs.append((Ls, Rs, snd, rcv, Li, Ri, Lh, Rh, Ii, Ih, delta))
P = pd.DataFrame(pairs, columns=["ligand", "receptor", "sender", "receiver", "L_I", "R_I", "L_H", "R_H",
                                 "I_I", "I_H", "delta_log2"])
P["pair_score"] = np.clip(P.delta_log2, 0, 5) / 5 * np.clip(np.log10(P.I_I + 1) / 2.5, 0, 1)
P.sort_values("pair_score", ascending=False).to_csv(f"{OUT}/lr_pairs.csv.gz", index=False)
print("L-R pairs scored:", len(P), "| top:", flush=True)
print(P.sort_values("pair_score", ascending=False).head(25)[["ligand", "receptor", "sender", "receiver",
                                                            "I_I", "I_H", "delta_log2"]].round(2).to_string())

# per gene: best pair where gene is ligand or receptor (complex subunits each get credit)
gl = []
for _, r in P[P.pair_score > 0].iterrows():
    desc = f"{r.ligand}->{r.receptor} ({r.sender}->{r.receiver})"
    for s in set(r.ligand.split("_") + r.receptor.split("_")):
        if s in sym2id:
            gl.append((sym2id[s], r.pair_score, desc))
G = pd.DataFrame(gl, columns=["gene_id", "s_lr", "lr_best_pair"]).sort_values("s_lr", ascending=False)
G = G.drop_duplicates("gene_id").set_index("gene_id")

feat = pd.DataFrame(index=pd.Index(gid, name="gene_id"))
feat["symbol"] = sym.reindex(gid).values
feat["s_state"] = best.s.reindex(gid).fillna(0).values
feat["state_best_label"] = best.label.reindex(gid).where(feat.s_state.values > 0, "").values
feat["state_spec_log2"] = best.spec_log2.reindex(gid).values
feat["s_lr"] = G.s_lr.reindex(gid).fillna(0).values
feat["lr_best_pair"] = G.lr_best_pair.reindex(gid).fillna("").values
for L in FOCUS:
    feat[f"cpm_I|{L}"] = CPM[f"{L}|CD_inflamed"].values
feat.reset_index().to_csv(f"{OUT}/features_v1.csv", index=False)
chk = ["OSM", "OSMR", "IL1B", "TREM1", "TNF", "TNFSF15", "TNFRSF25", "JAK2", "STAT1", "CXCL9", "IL23A", "ITGA4"]
print(feat[feat.symbol.isin(chk)][["symbol", "s_state", "state_best_label", "s_lr", "lr_best_pair"]].to_string())
