#!/usr/bin/env python3
"""Lane A: v5b list build - OT Crohn's core plus coverage-driven tail swaps.

Core = Open Targets Crohn's top 100 by ot_overall minus the avoid set
(IL17A/F/RA, IFNG, CTLA4, PTGS1/2) and pipeline.genefilter exclusions.
Coverage targets:
    * all 7 rank_v3 axes with >= 4 genes,
    * all 24 fine mechanisms with >= 1 gene,
    * optionally (--reactome-gaps) the gap categories from B_mechanisms/gaps.csv
      under their consistent (scheme,k). OFF by default: S2 Reactome coverage is
      heavily biased by annotation (v3 79/100 annotated vs DE 26/100).
Greedy: fill the free slots, then up to 12 swaps - add the best-key pool gene
that fills an unmet target, drop the worst-cd_rank core gene that is removable.
A core gene is removable iff cd_rank >= 85, it is not protected, and removing it
keeps every met target met. Protected = tier <= 2 in
opentargets_ibd_clinical_precedence.csv plus PPARG (ACTIVATE-flagged).

Variants written to outputs/fable/A_list/:
    submission_v5b.csv            default (reactome gaps OFF)
    submission_v5b_reactome.csv   reactome gaps ON
    submission_v5b_osmr.csv       default + OSMR forced in over the worst
                                  removable core gene (rationale worked example)
    submission_v5b_drugonly.csv   default + 'no drug route' amass genes avoided

    PYTHONPATH=src python src/fable/rank_v5b.py [--reactome-gaps]
"""
from __future__ import annotations
import argparse
import pathlib
import sys
import pandas as pd

R = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(R / "src"))
import rank_v3  # noqa: E402
import rank_evidence_v1 as ev  # noqa: E402
from pipeline.genefilter import is_excluded  # noqa: E402

PRI, REF, OUT = R / "data/priors", R / "data/reference", R / "outputs/fable/A_list"
AMASS = R / "outputs/fable/v5_swap_candidates_amass.csv"
GAPS = R / "outputs/fable/B_mechanisms/gaps.csv"

AVOID = {"IL17A", "IL17RA", "IL17F", "IFNG", "CTLA4", "PTGS1", "PTGS2"}
MAX_SWAPS = 12
MIN_CD_RANK_REMOVABLE = 85
MISSING = 5000


def load_tables():
    cd = pd.read_csv(PRI / "opentargets_crohn.csv").sort_values("ot_overall", ascending=False).reset_index(drop=True)
    cd["cd_rank"] = cd.index + 1
    ibd = pd.read_csv(PRI / "opentargets_ibd.csv").sort_values("ot_overall", ascending=False).reset_index(drop=True)
    ibd["ibd_rank"] = ibd.index + 1
    return cd, ibd


def protected_genes() -> set[str]:
    cp = pd.read_csv(REF / "opentargets_ibd_clinical_precedence.csv")
    prot = set(cp.loc[cp.tier <= 2, "gene_symbol"])
    prot.add("PPARG")
    return prot


def key(cd_rank, ibd_rank):
    return 0.7 * (cd_rank or MISSING) + 0.3 * (ibd_rank or MISSING)


class Targets:
    """Named coverage targets: name -> (member set, required count)."""

    def __init__(self, reactome_gaps: bool = False):
        self.req: dict[str, tuple[set[str], int]] = {}
        for ax, blob in rank_v3.AXES.items():
            self.req[f"axis:{ax}"] = (set(blob.split()), 4)
        mech = pd.read_csv(REF / "ibd_mechanisms.tsv", sep="\t")
        for m, grp in mech.groupby("mechanism"):
            self.req[f"fine:{m}"] = (set(grp.gene_symbol), 1)
        if reactome_gaps and GAPS.exists():
            gaps = pd.read_csv(GAPS)
            scheme_defs = self._gap_schemes(gaps)
            for (sname, k), grp in gaps.groupby(["scheme", "k"]):
                cats = scheme_defs.get(sname, {})
                for cat in grp.category.unique():
                    members = cats.get(cat)
                    if members is not None:
                        self.req[f"gap:{sname}:{cat}"] = (members, int(k))

    @staticmethod
    def _gap_schemes(gaps: pd.DataFrame) -> dict[str, dict[str, set[str]]]:
        defs: dict[str, dict[str, set[str]]] = {}
        if "S2_reactome_top" in gaps.scheme.unique():
            pw = pd.read_csv(REF / "opentargets_pathways.csv")
            defs["S2_reactome_top"] = {c: set(g.gene_symbol) for c, g in pw.groupby("top_level")}
        if "S1_axes" in gaps.scheme.unique():
            defs["S1_axes"] = {a: set(b.split()) for a, b in rank_v3.AXES.items()}
        if "S3_fine24" in gaps.scheme.unique():
            mech = pd.read_csv(REF / "ibd_mechanisms.tsv", sep="\t")
            defs["S3_fine24"] = {m: set(g.gene_symbol) for m, g in mech.groupby("mechanism")}
        if "S4_hallmark" in gaps.scheme.unique():
            s4: dict[str, set[str]] = {}
            ms = R / "outputs/fable/B_mechanisms/msigdb_hallmark_2020.txt"
            for line in ms.read_text().splitlines():
                parts = line.split("\t")
                if len(parts) >= 3 and parts[0]:
                    s4[parts[0]] = set(x for x in parts[2:] if x)
            defs["S4_hallmark"] = s4
        return defs

    def count(self, name: str, genes: list[str]) -> int:
        members, _ = self.req[name]
        return sum(g in members for g in genes)

    def unmet(self, genes: list[str]) -> list[str]:
        return [n for n, (m, need) in self.req.items() if self.count(n, genes) < need]

    def fills(self, gene: str, unmet: list[str]) -> list[str]:
        return [n for n in unmet if gene in self.req[n][0]]


def build(cd: pd.DataFrame, ibd: pd.DataFrame, *, reactome_gaps: bool = False,
          extra_avoid: set[str] | None = None, force_add: str | None = None):
    avoid = AVOID | (extra_avoid or set())
    prot = protected_genes()
    cd_rank = dict(zip(cd.symbol, cd.cd_rank))
    ibd_rank = dict(zip(ibd.symbol, ibd.ibd_rank))
    ens = {**dict(zip(ibd.symbol, ibd.gene_id)), **dict(zip(cd.symbol, cd.gene_id))}

    core = [s for s in cd.symbol.head(100)
            if s not in avoid and not is_excluded(s)]
    removed: dict[str, str] = {}
    added: dict[str, str] = {}   # gene -> target it filled ('free' for slot fills)

    pool_syms = (set(cd.symbol.iloc[100:200]) | set(ibd.symbol.head(150)))
    pool = sorted(
        (g for g in pool_syms
         if g not in avoid and not is_excluded(g) and g not in core),
        key=lambda g: key(cd_rank.get(g), ibd_rank.get(g)))
    kmap = {g: key(cd_rank.get(g), ibd_rank.get(g)) for g in pool}

    T = Targets(reactome_gaps)
    genes = list(core)
    swaps = 0
    log: list[str] = []

    def pick_removable(genes_now: list[str], incoming: str) -> str | None:
        """Worst-cd_rank eligible core gene to drop for ``incoming``.

        Eligible: core member, cd_rank >= 85, not protected, and removing it
        (with incoming added) keeps every currently met target met.
        """
        met = [n for n in T.req if n not in T.unmet(genes_now)]
        elig = (g for g in genes_now
                if g in core and g not in prot
                and cd_rank.get(g, 0) >= MIN_CD_RANK_REMOVABLE)
        for g in sorted(elig, key=lambda g: -cd_rank.get(g, 0)):
            trial = [x for x in genes_now if x != g] + [incoming]
            still_unmet = T.unmet(trial)
            if not any(n in still_unmet for n in met):
                return g
        return None

    # 1) fill free slots (-> 100)
    while len(genes) < 100:
        unmet = T.unmet(genes)
        cands = [g for g in pool if g not in genes]
        if not cands:
            break
        best = min(cands, key=lambda g: (-len(T.fills(g, unmet)), kmap[g]))
        t = T.fills(best, unmet)
        added[best] = ";".join(t) if t else "free_slot"
        genes.append(best)
        log.append(f"add {best} (free slot, fills: {added[best]})")

    # 2) coverage swaps
    while swaps < MAX_SWAPS:
        unmet = T.unmet(genes)
        if not unmet:
            break
        cands = [g for g in pool if g not in genes and T.fills(g, unmet)]
        if not cands:
            log.append(f"UNMET targets with no pool candidates: {unmet}")
            break
        add = min(cands, key=lambda g: (-len(T.fills(g, unmet)), kmap[g]))
        removable = pick_removable(genes, add)
        if removable is None:
            log.append(f"cannot add {add}: no removable core gene "
                       "(all cd_rank>=85 removals are protected or break met targets)")
            break
        genes = [x for x in genes if x != removable] + [add]
        removed[removable] = f"swapped out for {add} (cd_rank {cd_rank[removable]})"
        added[add] = ";".join(T.fills(add, unmet))
        swaps += 1
        log.append(f"swap {swaps}: -{removable} (cd_rank {cd_rank[removable]}) +{add} fills {added[add]}")

    # 3) forced add (OSMR variant)
    if force_add and force_add not in genes:
        removable = pick_removable(genes, force_add)
        if removable is None:
            log.append(f"cannot force-add {force_add}: no removable core gene")
        else:
            genes = [x for x in genes if x != removable] + [force_add]
            removed[removable] = f"swapped out for forced {force_add} (cd_rank {cd_rank[removable]})"
            added[force_add] = "forced_in"
            log.append(f"forced: -{removable} (cd_rank {cd_rank[removable]}) +{force_add}")

    final_unmet = T.unmet(genes)
    if final_unmet:
        log.append(f"FINAL UNMET targets: {final_unmet}")

    order = [g for g in core if g in genes] + sorted(
        (g for g in genes if g not in core), key=lambda g: kmap.get(g, MISSING))
    assert len(order) == len(set(order)) == 100, f"bad list size {len(order)}"

    rows = []
    for i, g in enumerate(order):
        rows.append({"rank": i + 1, "gene_symbol": g, "ensembl_id": ens.get(g, "")})
    return pd.DataFrame(rows), added, removed, log, core


def annotate(df, added, core, cd_rank, ibd_rank):
    mech = pd.read_csv(REF / "ibd_mechanisms.tsv", sep="\t")
    g2m = mech.groupby("gene_symbol").mechanism.apply(lambda s: ";".join(sorted(s))).to_dict()
    verdict = {}
    if AMASS.exists():
        am = pd.read_csv(AMASS)
        verdict = dict(zip(am.gene, am.verdict))
    rows = []
    for _, r in df.iterrows():
        g = r.gene_symbol
        rows.append({**r.to_dict(),
                     "source": "core" if g in core else "coverage",
                     "cd_rank": cd_rank.get(g, ""), "ibd_rank": ibd_rank.get(g, ""),
                     "axis": rank_v3.GENE2AXIS.get(g, ""),
                     "fine_mechanisms": g2m.get(g, ""),
                     "direction": "ACTIVATE" if g in ev.NEEDS_ACTIVATION else "inhibit",
                     "amass_verdict": verdict.get(g, ""),
                     "target_filled": added.get(g, "")})
    return pd.DataFrame(rows)


def diff(new: pd.DataFrame, old_path: str, old_col: str, cd_rank, ibd_rank, removed, added, core):
    old = pd.read_csv(R / old_path)
    if "rank" in old:
        old = old.sort_values("rank")
    old_genes = set(old[old_col].astype(str))
    new_genes = set(new.gene_symbol)
    rows = []
    for g in new.gene_symbol:
        if g not in old_genes:
            rows.append({"gene": g, "in_out": "in", "cd_rank": cd_rank.get(g, ""),
                         "ibd_rank": ibd_rank.get(g, ""),
                         "reason": (f"coverage add: {added[g]}" if g in added
                                    else "core (OT Crohn top 100)")})
    for g in sorted(old_genes - new_genes):
        if g in removed:
            reason = removed[g]
        elif g in AVOID or is_excluded(g):
            reason = "avoid/excluded"
        else:
            reason = f"not in OT Crohn top 100 (cd_rank {cd_rank.get(g, 'NA')})"
        rows.append({"gene": g, "in_out": "out", "cd_rank": cd_rank.get(g, ""),
                     "ibd_rank": ibd_rank.get(g, ""), "reason": reason})
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--reactome-gaps", action="store_true",
                    help="also treat S2 Reactome gap categories as coverage targets "
                         "(only changes the _reactome variant; the default list is "
                         "always built without them)")
    ap.parse_args()  # flag documented; variants below pin the value explicitly

    OUT.mkdir(parents=True, exist_ok=True)
    cd, ibd = load_tables()
    cd_rank = dict(zip(cd.symbol, cd.cd_rank))
    ibd_rank = dict(zip(ibd.symbol, ibd.ibd_rank))

    am = pd.read_csv(AMASS)
    no_drug = set(am.loc[am.verdict == "no drug route", "gene"])

    variants = [
        ("submission_v5b", dict(reactome_gaps=False)),
        ("submission_v5b_reactome", dict(reactome_gaps=True)),
        ("submission_v5b_osmr", dict(reactome_gaps=False, force_add="OSMR")),
        ("submission_v5b_drugonly", dict(reactome_gaps=False, extra_avoid=no_drug)),
    ]
    dfs = {}
    for name, kw in variants:
        df, added, removed, log, core = build(cd, ibd, **kw)
        dfs[name] = (df, added, removed, core)
        df.to_csv(OUT / f"{name}.csv", index=False)
        annotate(df, added, core, cd_rank, ibd_rank).to_csv(
            OUT / f"{name}_annotated.csv", index=False)
        kept = len([g for g in df.gene_symbol if g in core])
        print(f"=== {name} ({len(df)} genes, core kept: {kept})")
        for line in log:
            print("  " + line)

    v5b, added, removed, core = dfs["submission_v5b"]
    diff(v5b, "outputs/submission_v4.csv", "gene", cd_rank, ibd_rank, removed, added, core
         ).to_csv(OUT / "diff_vs_v4.csv", index=False)
    diff(v5b, "outputs/submission_v5.csv", "gene", cd_rank, ibd_rank, removed, added, core
         ).to_csv(OUT / "diff_vs_v5.csv", index=False)

    sys.path.insert(0, str(R / "src/fable"))
    import proxy_score  # noqa: E402
    px = proxy_score.proxies()
    score_rows = []
    for name, path, col in [
        ("v3", "outputs/submission_v3.csv", "gene_symbol"),
        ("v4", "outputs/submission_v4.csv", "gene"),
        ("v5", "outputs/submission_v5.csv", "gene"),
        ("v5b", OUT / "submission_v5b.csv", "gene_symbol"),
        ("v5b_reactome", OUT / "submission_v5b_reactome.csv", "gene_symbol"),
        ("v5b_osmr", OUT / "submission_v5b_osmr.csv", "gene_symbol"),
        ("v5b_drugonly", OUT / "submission_v5b_drugonly.csv", "gene_symbol"),
    ]:
        d = pd.read_csv(R / path if isinstance(path, str) else path).sort_values("rank")
        score_rows.append(proxy_score.score(name, d[col].astype(str).tolist(), px))
    score_rows.append(proxy_score.score("CD100", px["CD"], px))
    st = pd.DataFrame(score_rows)
    st.to_csv(OUT / "scores.csv", index=False)
    show = ["list", "CD_hits", "CD_recovery", "IBD_hits", "IBD_recovery", "IBDgen_hits",
            "IBDgen_recovery", "worst_recovery", "fine_mechanisms_24", "axes_ge4_of_7"]
    print("\n" + st[show].to_string(index=False))


if __name__ == "__main__":
    main()
