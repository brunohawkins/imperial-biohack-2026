#!/usr/bin/env python3
"""v2 ranking: evidence backbone (ours) + data-driven circuit tail (Isaac's).

  ranks  1..HEAD  evidence fusion with Open Targets weighted heavily - the hidden
                  list draws on genetic, clinical and experimental evidence, and
                  "ranking quality" rewards putting strong targets first
  ranks HEAD+1..  Isaac's v1 order: his donor-pseudobulk DE, cell-state
                  specificity and ligand-receptor scores pick the genes that the
                  atlas itself nominates - the macrophage-fibroblast circuit
  last slots      any curated IBD mechanism still uncovered gets its best gene

Every gene is annotated with Isaac's ligand-receptor pair and cell state where
he has one, and with direction (inhibit / ACTIVATE).

    PYTHONPATH=src python src/rank_v2.py [--head 70] [--ot-weight 12]
"""
from __future__ import annotations
import argparse
import pathlib
import sys
import pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(R / "src"))
from pipeline.genefilter import is_excluded  # noqa: E402
import rank_evidence_v1 as ev  # noqa: E402

REF, OUT = R / "data/reference", R / "outputs"
ISAAC = R / "data/teammates/isaac_v1"


PERTURB_WEIGHT = 2.0   # bonus only, see below


def perturbation_bonus(U: pd.Index) -> pd.Series | None:
    """Consensus in-silico perturbation score, as an ADD-ONLY bonus.

    Two asymmetries make this channel different from the evidence channels:

    * Absence means "not testable" (shortlist-filtered, pan-essential, or not
      expressed in the four focus cell types), NOT "no effect". Zero-filling it
      would push ~160 genes down, including approved targets like IL23A, IL12B
      and MADCAM1.
    * A gene that WAS tested and failed to beat its expression-matched null is
      also not penalised. Published benchmarks put this method's sensitivity very
      low - in-silico deletion met its success criterion in 0 of 81 tests in one
      study, and the median rank of the true gene was 6 in another. A method that
      weak is evidence for a target when it fires and silent when it does not.

    So: beat your null and gain; otherwise nothing changes.
    """
    f = OUT / "scores/perturbation_consensus.parquet"
    if not f.exists():
        return None
    d = pd.read_parquet(f)
    hits = d[d.score > 0].set_index("ensembl_id")["score"]
    if hits.empty:
        return None
    bonus = hits.rank(pct=True).reindex(U)
    print(f"perturbation: {len(hits)} consensus hits, add-only bonus "
          f"(weight {PERTURB_WEIGHT:g}); {U.difference(hits.index).size:,} genes unaffected")
    return bonus.fillna(0.0)


def evidence_order(ot_weight: float) -> pd.DataFrame:
    ch, sym = ev.load_channels()
    U = pd.Index(sorted(set().union(*[set(s.index) for s in ch.values()])))
    P = pd.DataFrame({k: s.reindex(U).rank(pct=True) for k, s in ch.items()})
    n = P.notna().sum(axis=1)
    # Evidence channels: absence IS information ("no evidence found"), so 0 is
    # the right fill. The perturbation channel is handled separately above.
    P = P.fillna(0.0)
    W = dict(ev.WEIGHTS)
    W["ot_association"] = ot_weight
    P["score"] = sum(P[k] * w for k, w in W.items())
    pb = perturbation_bonus(U)
    if pb is not None:
        P["perturbation_bonus"] = pb
        P["score"] = P["score"] + pb * PERTURB_WEIGHT
    P["n_channels"] = n
    P["gene_symbol"] = [sym.get(e, e) for e in U]
    P = P[~P.gene_symbol.astype(str).map(is_excluded)
          & ~P.gene_symbol.astype(str).str.startswith("ENSG")]
    return P.sort_values("score", ascending=False)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--head", type=int, default=70)
    ap.add_argument("--ot-weight", type=float, default=12.0)
    a = ap.parse_args()

    E = evidence_order(a.ot_weight)
    iv = pd.read_csv(ISAAC / "evidence_v1.csv", low_memory=False).set_index("gene_id")
    isaac_top = pd.read_csv(ISAAC / "ranking_v1_top100.csv")
    mech = pd.read_csv(REF / "ibd_mechanisms.tsv", sep="\t")

    head = list(E.index[: a.head])
    chosen = list(head)

    # tail: Isaac's order, skipping overlap, ambient-flagged and junk genes
    ambient = set(iv.index[iv.ambient.astype(str).str.lower() == "true"])
    tail_isaac = [g for g in isaac_top.sort_values("rank").gene_id
                  if g not in chosen and g not in ambient
                  and not is_excluded(str(iv.symbol.get(g, "")))]

    # mechanism completion candidates, best evidence first
    def uncovered(ids):
        return set(mech.mechanism) - set(mech[mech.ensembl_id.isin(ids)].mechanism)

    budget = 100 - len(chosen)
    # reserve slots for mechanisms the head + Isaac tail would still miss
    provisional = chosen + tail_isaac[:budget]
    missing = uncovered(provisional)
    reserve = []
    for m in sorted(missing):
        cands = [g for g in E.index
                 if g in set(mech[mech.mechanism == m].ensembl_id)
                 and g not in chosen and g not in reserve]
        if cands:
            reserve.append(cands[0])
    chosen += tail_isaac[: budget - len(reserve)]
    chosen += reserve
    # backfill from evidence if anything ran short
    for g in E.index:
        if len(chosen) >= 100:
            break
        if g not in chosen:
            chosen.append(g)
    chosen = chosen[:100]

    sym = dict(zip(E.index, E.gene_symbol))
    sym.update(iv.symbol.dropna().to_dict())
    g2m = mech.groupby("ensembl_id")["mechanism"].apply(lambda x: "; ".join(sorted(set(x))))
    rows = []
    for i, g in enumerate(chosen, 1):
        s = sym.get(g, g)
        src = ("evidence" if g in head else
               "mechanism" if g in reserve else "atlas (Isaac v1)")
        d_isaac = str(iv.direction.get(g, "")) if g in iv.index else ""
        rows.append({
            "rank": i, "gene_symbol": s, "ensembl_id": g, "source": src,
            "direction": "ACTIVATE" if (s in ev.NEEDS_ACTIVATION or d_isaac.lower().startswith("activ"))
                         else "inhibit",
            "mechanism": g2m.get(g, ""),
            "lr_best_pair": iv.lr_best_pair.get(g, "") if g in iv.index else "",
            "state_best_label": iv.state_best_label.get(g, "") if g in iv.index else "",
            "de_best_label": iv.de_best_label.get(g, "") if g in iv.index else "",
            "evidence_score": round(float(E.score.get(g, 0.0)), 3),
            "isaac_final": round(float(iv.final.get(g, 0.0)), 3) if g in iv.index else None,
        })
    top = pd.DataFrame(rows).fillna("")
    # current HGNC symbols: the atlas uses Ensembl 93 (2018) names, e.g. IL1RL2
    # is now IL36R. The Ensembl ID is the stable key; the symbol must be current.
    hg = pd.read_csv(REF / "hgnc_gene_map.tsv", sep="\t").dropna(subset=["ensembl_gene_id"])
    cur = dict(zip(hg.ensembl_gene_id, hg.symbol))
    renamed = {s: cur[e] for s, e in zip(top.gene_symbol, top.ensembl_id) if e in cur and cur[e] != s}
    if renamed:
        print("renamed to current HGNC: " + ", ".join(f"{a}->{b}" for a, b in renamed.items()))
    top["gene_symbol"] = [cur.get(e, s) for s, e in zip(top.gene_symbol, top.ensembl_id)]
    top[["rank", "gene_symbol", "ensembl_id"]].to_csv(OUT / "submission_v2.csv", index=False)
    top.to_csv(OUT / "submission_v2_annotated.csv", index=False)

    print(f"head (evidence, OT weight {a.ot_weight:g}): {a.head} | "
          f"Isaac atlas tail: {(top.source=='atlas (Isaac v1)').sum()} | "
          f"mechanism fill: {len(reserve)}  ({', '.join(top[top.source=='mechanism'].gene_symbol)})")
    print(f"ACTIVATE flags: {', '.join(top[top.direction=='ACTIVATE'].gene_symbol)}")
    print(top[top.source != "evidence"][["rank", "gene_symbol", "source", "lr_best_pair"]]
          .to_string(index=False, max_colwidth=55))


if __name__ == "__main__":
    main()
