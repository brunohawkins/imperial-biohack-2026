#!/usr/bin/env python3
"""v5: v4 plus Amass-checked swaps.

Changes from v4 (evidence: outputs/fable/avoid_list_amass.csv, outputs/fable/v5_swap_candidates_amass.csv):
  * drop PTGS1 and PTGS2: non-selective NSAIDs trigger relapse in ~20% of quiescent IBD (PMID 25314574);
    COX-2-selective drugs look safe (PMID 16469681) but have no evidence of treating IBD
  * add genes from the Open Targets Crohn's top 100 that v4 lacks AND that have a drug against them (Amass
    DrugCore/GeneCore): IMPDH1, TNFSF4, CCL2, BIRC3, PPP5C, PTPRC, RSPO3, plus IL27 and IL12RB2
    (antibody-tractable, IL-12/IL-23 family)
  * to make room, remove v4's farthest-out probable non-hits (worst OT-Crohn rank first), skipping any gene
    whose removal would lose one of the 24 fine mechanisms or leave a coarse axis below 4 genes
  * the evidence head (v4 ranks 1-62) keeps its order; additions go right after it, in OT-Crohn order

    PYTHONPATH=src .venv/bin/python -I src/rank_v5.py
"""
import pathlib, sys
import pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(R / "src"))
import rank_v3 as v3mod
import rank_evidence_v1 as ev

O, REF = R / "outputs", R / "data/reference"
DROP = ["PTGS1", "PTGS2"]
ADD = ["IMPDH1", "TNFSF4", "CCL2", "BIRC3", "PPP5C", "PTPRC", "RSPO3", "IL27", "IL12RB2"]
PROTECT = set()  # nothing extra; coverage guards below decide

v4 = pd.read_csv(O / "submission_v4_annotated.csv")
cd = pd.read_csv(R / "data/priors/opentargets_crohn.csv").sort_values("ot_overall", ascending=False).drop_duplicates("symbol")
cd_rank = pd.Series(range(1, len(cd) + 1), index=cd.symbol)
s2e = dict(zip(cd.symbol, cd.gene_id)) | dict(zip(v4.gene_symbol, v4.ensembl_id))
fine = pd.read_csv(REF / "ibd_mechanisms.tsv", sep="\t")
g2m = fine.groupby("gene_symbol").mechanism.apply(set)


def coverage(genes):
    mech = set().union(*[g2m.get(g, set()) for g in genes])
    axes = pd.Series([v3mod.GENE2AXIS.get(g, "") for g in genes]).value_counts()
    return mech, {a: int(axes.get(a, 0)) for a in v3mod.AXES}


keep = [g for g in v4.gene_symbol if g not in DROP]
need = len(keep) + len(ADD) - 100
base_mech, _ = coverage(keep)
removed = []
for g in sorted(keep, key=lambda x: -cd_rank.get(x, 99999)):
    if len(removed) >= need:
        break
    if cd_rank.get(g, 99999) <= 100 or g in PROTECT:
        continue
    trial = [x for x in keep if x != g and x not in removed]
    m, ax = coverage(trial + ADD)
    if m >= base_mech and all(ax[a] >= min(4, coverage(keep + ADD)[1][a]) for a in ax):
        removed.append(g)
keep = [g for g in keep if g not in removed]

head = [g for g in keep if v4.set_index("gene_symbol").loc[g, "rank"] <= 62]
tail = [g for g in keep if g not in head]
adds = sorted(ADD, key=lambda g: cd_rank.get(g, 99999))
order = (head + adds + tail)[:100]
assert len(order) == 100 and len(set(order)) == 100

src = dict(zip(v4.gene_symbol, v4.source)) | {g: "amass_swap" for g in ADD}
top = pd.DataFrame({
    "rank": range(1, 101), "gene_symbol": order, "ensembl_id": [s2e.get(g, "") for g in order],
    "source": [src[g] for g in order], "axis": [v3mod.GENE2AXIS.get(g, "") for g in order],
    "direction": ["ACTIVATE" if g in ev.NEEDS_ACTIVATION else "inhibit" for g in order],
    "mechanism": ["; ".join(sorted(g2m.get(g, set()))) for g in order],
    "ot_crohn_rank": [cd_rank.get(g) for g in order]})
top[["rank", "gene_symbol"]].rename(columns={"gene_symbol": "gene"}).to_csv(O / "submission_v5_amass.csv", index=False)
top.to_csv(O / "submission_v5_amass_annotated.csv", index=False)


def est(genes):
    hits = [(i + 1) for i, g in enumerate(genes) if cd_rank.get(g, 99999) <= 100]
    return len(hits), 35 * len(hits) / 100 + 15 * sum(101 - r for r in hits) / 5050


for name, genes in [("v4", list(v4.gene_symbol)), ("v5", order)]:
    h, s = est(genes); m, ax = coverage(genes)
    print(f"{name}: proxy hits {h}, est hit recovery {s:.2f}, fine mechanisms {len(m)}/24, "
          f"axes>=4 {sum(v >= 4 for v in ax.values())}/7 {ax}")
print("dropped:", DROP + removed)
print("added:", [(g, int(cd_rank[g])) for g in adds])
print("missing ensembl:", [g for g in order if not s2e.get(g)])
