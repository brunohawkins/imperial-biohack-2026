"""UC data signals from the Smillie 2019 colon atlas (fibroblast + immune compartments), mirroring the CD signals.

Source: Smillie et al., Cell 2019;178:714-730 (doi:10.1016/j.cell.2019.06.029), via the UCSC Cell Browser
        mirror https://cells.ucsc.edu/human-colon/{fibroblast,immune}/{exprMatrix.tsv.gz,meta.tsv}
        (download into data/external/smillie_ucsc/<compartment>/ first; raw integer UMI counts, symbols).
Design: 30 subjects, Health = Healthy (12) / Non-inflamed + Inflamed (18 UC, paired biopsies).

Signals (UC focus = fibroblast subsets + macrophages/monocytes, same cell families as the CD brief):
  DE      donor pseudobulk PyDESeq2, Inflamed vs Healthy (~Health), in two pooled groups (Fibroblasts, Myeloid).
          'replicated' = same sign and p<0.05 in the WITHIN-PATIENT contrast Inflamed vs Non-inflamed
          (~Subject + Health), the analogue of the CD Discovery/Replication check. Score as in rank_targets.py.
  state   genes specific to disease-expanded focus subsets (Inflammatory Fibroblasts, Inflammatory Monocytes ...),
          same formula as features_v1.py: expansion_w * clip(spec,0,4)/4 * level * (detection >= 0.5).
Outputs: data/processed/smillie_uc_pseudobulk.h5ad, results/uc/{abundance_uc.csv, de_uc.csv.gz,
         state_markers_uc.csv.gz, features_uc.csv, symbol_map_losses.txt}
Usage:   python -I src/features_uc.py
"""
import gzip, os, time
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.stats import mannwhitneyu
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

SRC, OUT = "data/external/smillie_ucsc", "results/uc"
os.makedirs(OUT, exist_ok=True)
FIB = ["Inflammatory Fibroblasts", "Myofibroblasts", "WNT2B+ Fos-hi", "WNT2B+ Fos-lo 1", "WNT2B+ Fos-lo 2",
       "WNT5B+ 1", "WNT5B+ 2", "RSPO3+"]
MYE = ["Macrophages", "Inflammatory Monocytes", "Cycling Monocytes"]
FOCUS = FIB + MYE
GROUPS = {"UC Fibroblasts": FIB, "UC Myeloid": MYE}
PB = "data/processed/smillie_uc_pseudobulk.h5ad"


# ---------------- 1. stream dense UCSC matrices into (Subject, Health, Cluster) sums ----------------
def stream(comp):
    meta = pd.read_csv(f"{SRC}/{comp}/meta.tsv", sep="\t", low_memory=False).set_index("NAME")
    with gzip.open(f"{SRC}/{comp}/exprMatrix.tsv.gz", "rt") as fh:
        bc = fh.readline().rstrip("\n").split("\t")[1:]
        m = meta.reindex(bc)
        assert m.Cluster.notna().all(), f"{comp}: barcodes without metadata"
        key = m.Subject.astype(str) + "|" + m.Health.astype(str) + "|" + m.Cluster.astype(str)
        codes, uniq = pd.factorize(key)
        genes, rows = [], []
        t0 = time.time()
        for n, line in enumerate(fh):
            i = line.index("\t")
            v = np.fromstring(line[i + 1:], dtype=np.float64, sep="\t")
            assert v.shape[0] == len(bc), f"{comp}: ragged line {n}"
            genes.append(line[:i]); rows.append(np.bincount(codes, weights=v, minlength=len(uniq)))
            if n % 5000 == 0:
                print(f"[{comp}] {n} genes {time.time() - t0:.0f}s", flush=True)
    X = np.vstack(rows).T  # groups x genes
    obs = pd.DataFrame([k.split("|") for k in uniq], columns=["Subject", "Health", "Cluster"])
    obs["n_cells"] = np.bincount(codes)
    obs["compartment"] = comp
    return X, obs, genes


if not os.path.exists(PB):
    parts = [stream(c) for c in ["fibroblast", "immune"]]
    allg = sorted(set(parts[0][2]) | set(parts[1][2]))
    pos = {g: i for i, g in enumerate(allg)}
    mats, obss = [], []
    for X, obs, genes in parts:
        M = np.zeros((X.shape[0], len(allg)))
        M[:, [pos[g] for g in genes]] = X
        mats.append(M); obss.append(obs)
    obs = pd.concat(obss, ignore_index=True)
    obs.index = obs.Subject + "|" + obs.Health + "|" + obs.Cluster
    pb = ad.AnnData(sp.csr_matrix(np.vstack(mats).round().astype(np.float32)), obs=obs,
                    var=pd.DataFrame(index=pd.Index(allg, name="symbol")))
    pb.uns["source"] = "Smillie 2019 via cells.ucsc.edu/human-colon/{fibroblast,immune}; sums per Subject x Health x Cluster"
    pb.write_h5ad(PB, compression="gzip")
pb = ad.read_h5ad(PB)
for c in ["Subject", "Health", "Cluster"]:
    pb.obs[c] = pb.obs[c].astype(str)
print("pseudobulk:", pb.shape, "| subjects:", pb.obs.Subject.nunique(), flush=True)

# ---------------- 2. symbols -> Ensembl via the IBDverse gene axis ----------------
ref = ad.read_h5ad("data/processed/pseudobulk_category.h5ad", backed="r").var
sym2id = pd.Series(ref.gene_ids.values, index=ref.index.astype(str))
sym2id = sym2id[~sym2id.index.duplicated()]
ids = pd.Series(pb.var_names).map(sym2id)
lost = pb.var_names[ids.isna().values]
with open(f"{OUT}/symbol_map_losses.txt", "w") as f:
    f.write(f"{len(lost)} of {pb.n_vars} Smillie symbols have no exact match on the IBDverse axis\n")
    f.write("\n".join(lost))
print(f"symbol map: {ids.notna().sum()} mapped, {len(lost)} lost", flush=True)
pb = pb[:, ids.notna().values].copy()
pb.var["gene_id"] = ids.dropna().values
pb = pb[:, ~pb.var.gene_id.duplicated().values].copy()

# ---------------- 3. abundance of focus subsets (subject x Health proportions) ----------------
o = pb.obs
cnt = o[o.Cluster.isin(FOCUS)].pivot_table(index=["Subject", "Health"], columns="Cluster", values="n_cells",
                                            aggfunc="sum", fill_value=0)
prop = cnt.div(cnt.sum(1), axis=0)
ab = []
for L in FOCUS:
    h = prop.xs("Healthy", level="Health")[L].dropna(); i = prop.xs("Inflamed", level="Health")[L].dropna()
    n = prop.xs("Non-inflamed", level="Health")[L].dropna()
    ab.append(dict(label=L, mean_prop_H=h.mean(), mean_prop_N=n.mean(), mean_prop_I=i.mean(),
                   log2fc_I_vs_H=np.log2((i.mean() + 1e-3) / (h.mean() + 1e-3)), p_mwu=mannwhitneyu(i, h).pvalue))
ab = pd.DataFrame(ab).set_index("label")
ab["expansion_w"] = np.where(ab.p_mwu < 0.05, np.clip(ab.log2fc_I_vs_H, 0, 3) / 3, 0.0)
ab.to_csv(f"{OUT}/abundance_uc.csv")
print(ab.round(4).to_string(), flush=True)


# ---------------- 4. DE in pooled groups ----------------
def group_pb(clusters):
    m = o.Cluster.isin(clusters).values
    sub = pb[m]
    k = (sub.obs.Subject + "|" + sub.obs.Health).values
    codes, uniq = pd.factorize(k)
    agg = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes))) @ sub.X
    md = pd.DataFrame([u.split("|") for u in uniq], columns=["Subject", "Health"], index=uniq)
    md["n_cells"] = np.bincount(codes, weights=sub.obs.n_cells.values)
    return pd.DataFrame(np.asarray(agg.todense()).round().astype(int), index=uniq, columns=sub.var.gene_id.values), md


def deseq(cnt, md, design, lev, ref_lev):
    keep = cnt.columns[(cnt >= 10).sum(0) >= 3]
    dds = DeseqDataSet(counts=cnt[keep], metadata=md, design=design, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["Health", lev, ref_lev], quiet=True)
    st.summary()
    return st.results_df


de_rows = []
for gname, cl in GROUPS.items():
    cnt_g, md = group_pb(cl)
    ok = md.n_cells >= 10
    cnt_g, md = cnt_g[ok], md[ok]
    a = md.Health.isin(["Inflamed", "Healthy"])
    r1 = deseq(cnt_g[a], md[a], "~Health", "Inflamed", "Healthy")
    both = md[md.Health.isin(["Inflamed", "Non-inflamed"])].groupby("Subject").Health.nunique()
    pair = md.Subject.isin(both[both == 2].index) & md.Health.isin(["Inflamed", "Non-inflamed"])
    r2 = deseq(cnt_g[pair], md[pair], "~Subject+Health", "Inflamed", "Non-inflamed")
    d = r1[["log2FoldChange", "pvalue", "padj", "baseMean"]].join(
        r2[["log2FoldChange", "pvalue"]].add_suffix("_paired"), how="left")
    d["group"], d["n_I"], d["n_H"], d["n_pairs"] = gname, int((md[a].Health == "Inflamed").sum()), \
        int((md[a].Health == "Healthy").sum()), int(pair.sum() // 2)
    print(f"{gname}: I={d.n_I.iloc[0]} H={d.n_H.iloc[0]} pairs={d.n_pairs.iloc[0]} "
          f"| padj<.05: {(d.padj < .05).sum()}", flush=True)
    de_rows.append(d.rename_axis("gene_id").reset_index())
de = pd.concat(de_rows)
de["replicated"] = (np.sign(de.log2FoldChange) == np.sign(de.log2FoldChange_paired)) & (de.pvalue_paired < 0.05)
de["sig"] = (de.padj < 0.05) & (de.log2FoldChange.abs() > 0.5)
de["de_score"] = (de.sig & de.replicated) * (-np.log10(de.padj.clip(lower=1e-300).fillna(1))).clip(upper=50) * \
    np.minimum(de.log2FoldChange.abs(), 3) / 3
de.to_csv(f"{OUT}/de_uc.csv.gz", index=False)
print("UC DE sig & replicated:", de.groupby("group").apply(lambda x: int((x.sig & x.replicated).sum())).to_dict())

# ---------------- 5. disease-state markers ----------------
X = pb.X.tocsr()


def pooled(cluster, health):
    m = ((o.Cluster == cluster) & (o.Health == health)).values
    tot = np.asarray(X[m].sum(0)).ravel()
    return tot / tot.sum() * 1e6


def detection(cluster, health, min_cells=3):
    m = ((o.Cluster == cluster) & (o.Health == health) & (o.n_cells >= min_cells)).values
    sub = X[m]
    rs = np.asarray(sub.sum(1)).ravel()
    return np.asarray((sub.multiply(1e6 / rs[:, None]).tocsr() >= 10).sum(0)).ravel() / max(m.sum(), 1)


gid = pb.var.gene_id.values
infl = {L: pooled(L, "Inflamed") for L in FOCUS}
rows = []
for L in FOCUS:
    w = ab.loc[L, "expansion_w"]
    if w <= 0:
        continue
    others = np.mean([infl[x] for x in FOCUS if x != L], 0)
    spec = np.log2((infl[L] + 1) / (others + 1))
    level = np.clip(np.log10(infl[L] + 1) / 3, 0, 1)
    det = detection(L, "Inflamed")
    s = w * np.clip(spec, 0, 4) / 4 * level * (det >= 0.5)
    rows.append(pd.DataFrame({"gene_id": gid, "label": L, "cpm_I": infl[L], "cpm_other_I": others,
                              "spec_log2": spec, "detect_I": det, "s": s}))
st = pd.concat(rows)
st.to_csv(f"{OUT}/state_markers_uc.csv.gz", index=False)
best = st.sort_values("s", ascending=False).drop_duplicates("gene_id").set_index("gene_id")

# ---------------- 6. per-gene features ----------------
g = de.groupby("gene_id")
feat = pd.DataFrame(index=pd.Index(gid, name="gene_id"))
feat["symbol"] = pb.var_names.values
feat["uc_de_best"] = g.de_score.max().reindex(gid).fillna(0).values
feat["uc_de_best_group"] = g.apply(lambda x: x.loc[x.de_score.idxmax(), "group"] if x.de_score.max() > 0 else "") \
    .reindex(gid).fillna("").values
feat["uc_de_up"] = g.apply(lambda x: bool(((x.log2FoldChange > 0) & x.sig & x.replicated).any())) \
    .reindex(gid).fillna(False).values
feat["uc_lfc_max"] = g.log2FoldChange.max().reindex(gid).values
r = feat.uc_de_best.rank(pct=True); r[feat.uc_de_best <= 0] = 0
feat["s_de_uc"] = r.values
feat["s_state_uc"] = best.s.reindex(gid).fillna(0).values
feat["uc_state_label"] = best.label.reindex(gid).where(feat.s_state_uc.values > 0, "").values
for L in FOCUS:
    feat[f"uc_cpm_I|{L}"] = infl[L]
feat.reset_index().to_csv(f"{OUT}/features_uc.csv", index=False)
chk = ["OSM", "OSMR", "IL1B", "TREM1", "TNF", "IL11", "IL13RA2", "FAP", "CXCL9", "ITGA4", "S100A8", "STAT1", "JAK2"]
print(feat[feat.symbol.isin(chk)][["symbol", "s_de_uc", "uc_de_best_group", "uc_de_up", "s_state_uc",
                                   "uc_state_label"]].to_string())
