"""Combine pseudobulk DE with genetic/clinical priors into target rankings.

Outputs (results/):
  gene_evidence.csv         one row per gene, every evidence column
  baseline_de_top100.csv    DE-only ranking (our stand-in for the organisers' DE baseline)
  priors_only_top100.csv    Open Targets + clinical + paper genetics only (no data)
  composite_v0_top100.csv   v0 composite (data + priors), submission format: rank,gene
Usage: python -I src/rank_targets.py
"""
import re, numpy as np, pandas as pd, anndata as ad

R = "results"
FOCUS = ["Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
         "Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+"]
# rare-in-healthy types: DE unreliable (paper R<0.5); down-weight their DE
RARE = {"Macrophages CCL3/4+ CXCL9/10+", "Monocytes SOD2+", "Monocytes S100A8/9+"}

# ---------------- exclusion filter ("avoid certain genes") ----------------
AMBIENT = {"DEFA5", "DEFA6", "REG1A", "REG1B", "REG3A", "REG4", "LYZ_EPI", "PLA2G2A", "OLFM4", "FABP6",
           "APOA1", "APOA4", "APOB", "RBP2", "FABP2", "ALPI", "MALAT1", "NEAT1", "XIST", "TSIX",
           "JCHAIN", "MZB1", "HBB", "HBA1", "HBA2"}
AVOID_CLINICAL = {"IL17A", "IL17RA", "IL17F"}  # blockade worsened Crohn's


def excluded(sym):
    return bool(re.match(r"^(MT-|RP[SL]\d|RPLP|MRP[SL]|IG[HKL][VDJC]|TR[ABDG][VDJC]|HIST|H[1-4]C\d|"
                         r"LINC\d|A[CLP]\d{5,}|LOC\d|MIR\d|SNOR|ENSG)", sym)) or sym.endswith("-AS1") \
        or ("." in sym) or sym in AMBIENT or sym in AVOID_CLINICAL


# ---------------- data: DE ----------------
de = pd.read_csv(f"{R}/de/de_long.csv.gz")
de = de[de.symbol.notna()]
key = ["gene_id", "symbol", "label"]
infl = de[de.contrast == "CD_inflamed_vs_Healthy"]
full = infl[infl.cohort == "full"].set_index(key)
disc = infl[infl.cohort == "Discovery"].set_index(key)[["log2FoldChange", "pvalue"]].add_suffix("_disc")
rep = infl[infl.cohort == "Replication"].set_index(key)[["log2FoldChange", "pvalue"]].add_suffix("_rep")
unin = de[(de.contrast == "CD_uninflamed_vs_Healthy")].set_index(key)[["log2FoldChange", "padj"]].add_suffix("_unin")
d = full.join(disc).join(rep).join(unin).reset_index()
d["replicated"] = ((np.sign(d.log2FoldChange_disc) == np.sign(d.log2FoldChange_rep)) &
                   (np.sign(d.log2FoldChange_disc) == np.sign(d.log2FoldChange)) &
                   (d.pvalue_disc < 0.05) & (d.pvalue_rep < 0.05))
d["sig"] = (d.padj < 0.05) & (d.log2FoldChange.abs() > 0.5)
d["stat_signed"] = np.sign(d.log2FoldChange) * -np.log10(d.padj.clip(lower=1e-300).fillna(1))
w = d.label.map(lambda l: 0.5 if l in RARE else 1.0)
d["de_score"] = (d.sig & d.replicated) * d.stat_signed.abs().clip(upper=50) * w * \
    np.minimum(d.log2FoldChange.abs(), 3) / 3
d.to_csv(f"{R}/de_focus_annotated.csv.gz", index=False)

g = d.groupby(["gene_id", "symbol"])
ev = pd.DataFrame({
    "de_best": g.de_score.max(),
    "de_n_celltypes_repl": g.apply(lambda x: int((x.sig & x.replicated).sum())),
    "de_best_label": g.apply(lambda x: x.loc[x.de_score.idxmax(), "label"] if x.de_score.max() > 0 else ""),
    "de_best_lfc": g.apply(lambda x: x.loc[x.de_score.idxmax(), "log2FoldChange"] if x.de_score.max() > 0 else 0.0),
    "de_up_any": g.apply(lambda x: bool(((x.log2FoldChange > 0) & x.sig & x.replicated).any())),
}).reset_index()

# expression in focus cells (CPM) from pseudobulk; max over labels of mean CPM in CD_inflamed
pb = ad.read_h5ad("data/processed/pseudobulk_focus.h5ad")
X = pb.X.toarray(); cpm = X / X.sum(1, keepdims=True) * 1e6
o = pb.obs
expr = {}
for L in FOCUS:
    m = ((o.label == L) & (o.n_cells >= 10) & (o.condition == "CD_inflamed")).values
    expr[L] = cpm[m].mean(0)
expr = pd.DataFrame(expr, index=pb.var.gene_ids.values)
ev = ev.merge(pd.DataFrame({"gene_id": expr.index, "focus_max_cpm": expr.max(1).values,
                            "focus_max_cpm_label": expr.idxmax(1).values}), on="gene_id", how="outer")
sym = pd.Series(pb.var_names.values, index=pb.var.gene_ids.values)
ev["symbol"] = ev.symbol.fillna(ev.gene_id.map(sym))

# ---------------- priors ----------------
ot = {}
for n in ["crohn", "ibd", "uc"]:
    t = pd.read_csv(f"data/priors/opentargets_{n}.csv").set_index("gene_id")
    ot[n] = t
cols = ["ot_overall", "ot_genetic_association", "ot_clinical", "ot_literature", "ot_animal_model"]
otm = pd.concat([ot["crohn"].reindex(columns=cols), ot["ibd"].reindex(columns=cols)]).fillna(0)
otm = otm.groupby(level=0).max()
otm["ot_biotype"] = pd.concat([ot["crohn"].biotype, ot["ibd"].biotype]).groupby(level=0).first()
ev = ev.merge(otm, left_on="gene_id", right_index=True, how="left")
ev[cols] = ev[cols].fillna(0)
clin = pd.read_csv("data/priors/ibd_clinical_targets_curated.csv")
stage = {"approved": 1.0, "phase3": 0.8, "phase2": 0.6, "phase1": 0.4}
clin["clin_score"] = clin.max_stage_ibd.map(stage)
ev = ev.merge(clin[["symbol", "clin_score", "drugs"]], on="symbol", how="left")
ev["clin_score"] = ev.clin_score.fillna(0)
paper = [l.strip() for l in open("data/priors/ibdverse_paper_effector_genes.txt") if l.strip() and not l.startswith("#")]
ev["paper_gwas"] = ev.symbol.isin(paper).astype(float)
ev["excluded"] = ev.symbol.astype(str).map(excluded)
ev.loc[ev.ot_biotype.notna() & (ev.ot_biotype != "protein_coding"), "excluded"] = True

# ---------------- scores ----------------
def rnk(x):  # rank-normalise to [0,1], zeros stay 0
    r = x.rank(pct=True); r[x <= 0] = 0; return r

ev["s_de"] = rnk(ev.de_best.fillna(0))
ev["s_expr"] = np.clip(np.log10(ev.focus_max_cpm.fillna(0) + 1) / 3, 0, 1)  # 1000 CPM -> 1
ev["s_gen"] = np.maximum(ev.ot_genetic_association, ev.paper_gwas)
ev["s_clin"] = np.maximum(ev.ot_clinical, ev.clin_score)
ev["s_prior"] = 0.45 * ev.s_gen + 0.35 * ev.s_clin + 0.2 * ev.ot_literature

ev["baseline_de"] = ev.de_best.fillna(0) * ev.de_up_any.fillna(False)
ev["priors_only"] = ev.s_prior
ev["composite_v0"] = 0.55 * ev.s_prior + 0.25 * ev.s_de + 0.10 * ev.s_expr + 0.10 * ev.ot_overall
ev.to_csv(f"{R}/gene_evidence.csv", index=False)


def write(col, fn, n=100):
    t = ev[~ev.excluded].sort_values(col, ascending=False).head(n)
    out = pd.DataFrame({"rank": range(1, n + 1), "gene": t.symbol.values, "ensembl_id": t.gene_id.values,
                        "score": t[col].round(4).values})
    out.to_csv(f"{R}/{fn}", index=False)
    return t


for col, fn in [("baseline_de", "baseline_de_top100.csv"), ("priors_only", "priors_only_top100.csv"),
                ("composite_v0", "composite_v0_top100.csv")]:
    t = write(col, fn)
    print(f"\n== {col}: top 40")
    print(", ".join(t.symbol.head(40)))

# overlaps
tops = {c: set(ev[~ev.excluded].sort_values(c, ascending=False).head(100).symbol) for c in
        ["baseline_de", "priors_only", "composite_v0"]}
clinset = set(clin.symbol); pap = set(paper)
for c, s in tops.items():
    print(f"{c}: in curated clinical {len(s & clinset)}/{len(clinset)}, in paper GWAS {len(s & pap)}/45")
