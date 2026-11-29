#!/usr/bin/env python3
"""Review sanity check: how many stand-in hits does a list built with NO Open Targets scores get?

This is not a submission. It gives v6 an empirical anchor, because the lists the review request uses as
anchors (results/priors_only_top100.csv, Isaac's v1) are built from Open Targets channel scores
(src/rank_targets.py:101-103, src/rank_v1.py:60-85).

Weights are fixed in this file and were not tuned against any stand-in:
    G  genetics  = max(Alegbe 2026 coloc max PPH4, 1 if monogenic IBD gene, 1 if Krzak 45 effector)
    C  clinical  = best phase / 4 over rows verified against ChEMBL (lane D: final_status yes / yes_alias),
                   plus the curated list; a gene whose every IBD trial row says FAILED gets C = 0 and is
                   reported as an avoid candidate
    D  data      = results/gene_evidence.csv s_de (replicated donor-pseudobulk DE), no OT input
    score = 0.4 G + 0.4 C + 0.2 D;   excluded genes (junk / ambient / non-coding) dropped.

    PYTHONPATH=src uv run --no-project --with pandas --with numpy --with scipy python src/review/ot_free_prototype.py
"""
from __future__ import annotations
import pathlib
import sys
import pandas as pd

R = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(R / "src" / "fable"))
import proxy_score as ps  # noqa: E402

OUT = R / "outputs" / "review"
OUT.mkdir(parents=True, exist_ok=True)

# --- genetics -------------------------------------------------------------------------------------------
al = pd.read_csv(R / "data/reference/alegbe_nature2026_table2_419_effector_genes.tsv", sep="\t")
g: dict[str, float] = {}
for _, r in al.iterrows():
    syms = [s.strip() for s in str(r.symbol).split(",")]
    pph = [float(x) for x in str(r.max_PPH4).split(",")]
    for s, p in zip(syms, pph):
        if not s.startswith("ENSG"):
            g[s] = max(g.get(s, 0.0), p)
    if isinstance(r.monogenic_ibd_genes, str):
        for s in r.monogenic_ibd_genes.split(","):
            g[s.strip()] = 1.0
k45 = pd.read_csv(R / "data/reference/krzak_45_ibd_effector_genes.csv").gene_symbol
for s in k45:
    g[s] = 1.0

# --- clinical (verified rows only) ---------------------------------------------------------------------
v = pd.read_csv(R / "outputs/fable/D_verification/verification_trial_targets.csv")
v = v[v.final_status.isin(["yes", "yes_alias"])].copy()
v["failed"] = v.status_note.fillna("").str.contains("FAIL", case=False)
cur = pd.read_csv(R / "data/priors/ibd_clinical_targets_curated.csv")
stage = {"approved": 4, "phase3": 3, "phase2": 2, "phase1": 1}
c: dict[str, float] = {}
fail_only: set[str] = set()
for gene, grp in v.groupby("claimed_gene"):
    ok = grp[~grp.failed]
    if len(ok):
        c[gene] = ok.max_phase.max() / 4
    else:
        fail_only.add(gene)
for _, r in cur.iterrows():
    if r.symbol not in fail_only:
        c[r.symbol] = max(c.get(r.symbol, 0.0), stage.get(r.max_stage_ibd, 0) / 4)

# --- data ----------------------------------------------------------------------------------------------
ev = pd.read_csv(R / "results/gene_evidence.csv", low_memory=False)
ev = ev[~ev.excluded.astype(bool)].drop_duplicates("symbol").set_index("symbol")
ev["G"] = pd.Series(g).reindex(ev.index).fillna(0)
ev["C"] = pd.Series(c).reindex(ev.index).fillna(0).clip(upper=1)
ev["D"] = ev.s_de.fillna(0)
ev.loc[ev.index.isin(fail_only), "C"] = 0

lists = {
    "otfree_gen_clin_data": 0.4 * ev.G + 0.4 * ev.C + 0.2 * ev.D,
    "otfree_gen_clin": 0.5 * ev.G + 0.5 * ev.C,
    "otfree_data_only": ev.D,
}
px = ps.proxies()
rows = []
for name, s in lists.items():
    top = s.sort_values(ascending=False).head(100).index.tolist()
    pd.DataFrame({"rank": range(1, 101), "gene": top}).to_csv(OUT / f"{name}_top100.csv", index=False)
    rows.append(ps.score(name, top, px))
t = pd.DataFrame(rows)
t.to_csv(OUT / "otfree_scores.csv", index=False)
print(t[["list", "CD_hits", "CD_recovery", "IBD_hits", "IBDgen_hits", "worst_recovery",
         "fine_mechanisms_24", "axes_ge4_of_7"]].to_string(index=False))
print("genes with only failed IBD trials (avoid candidates):", sorted(fail_only))
print("non-zero G:", int((ev.G > 0).sum()), " non-zero C:", int((ev.C > 0).sum()))
