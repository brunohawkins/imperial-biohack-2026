"""Sanity-check the optimiser in ``src/rank_final.py``.

    PYTHONPATH=src python scripts/optimiser_check.py [--drop-prefix "OT release"]

Rebuilds the same mixed-integer programme from
``outputs/calib_audit/candidate_lists.tsv`` and answers three questions: is the
worst-case floor binding, is the optimum unique, and what do other floors
change. Because the optimum is not unique, lists are compared through the
optimal list nearest to the one on file (``outputs/submission_final.csv``). ``--drop-prefix`` leaves out candidate lists whose name starts with the
given text, which reproduces an earlier state of the audit. Tables go to
``outputs/calib_audit/optimiser_*_<n>_survivors.tsv``.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import Bounds, LinearConstraint, milp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import rank_final as rf  # noqa: E402
from pipeline.genefilter import is_excluded  # noqa: E402

OUT = ROOT / "outputs" / "calib_audit"
FLOORS = (0, 40, 50, 55, 58, 60, 61, 62, 63, 64, 65)
MAX_OPTIMA, TIME_BUDGET = 500, 150.0


@dataclass
class Problem:
    """The programme of rank_final.main: candidate genes, objective and constraint matrices."""

    universe: list[str]
    p: np.ndarray
    member: np.ndarray
    cover: np.ndarray
    survivors: list[str]
    weights: dict[str, float]


def build(drop_prefix: str | None) -> Problem:
    """Build the programme exactly as ``rank_final.main`` does."""
    hyp, g2c, cats, v3 = rf.load()
    if drop_prefix:
        hyp = {h: genes for h, genes in hyp.items() if not h.startswith(drop_prefix)}
    err = {h: abs(len(set(v3) & set(genes)) - rf.OBS_HITS) for h, genes in hyp.items()}
    surv = [h for h in hyp if err[h] <= rf.WINDOW]
    raw = {h: math.exp(-(err[h] ** 2) / (2 * rf.SIGMA**2)) for h in surv}
    weights = {h: v / sum(raw.values()) for h, v in raw.items()}
    pool = ({g for h in surv for g in hyp[h]} | set(g2c)) - set(rf.AVOID)
    universe = sorted(g for g in pool if not is_excluded(g))
    index = {g: i for i, g in enumerate(universe)}
    p = np.zeros(len(universe))
    member = np.zeros((len(surv), len(universe)))
    for j, h in enumerate(surv):
        for g in hyp[h]:
            if g in index:
                p[index[g]] += weights[h]
                member[j, index[g]] = 1.0
    cover = np.zeros((len(cats), len(universe)))
    for j, category in enumerate(cats):
        for g in universe:
            if category in g2c.get(g, set()):
                cover[j, index[g]] = 1.0
    return Problem(universe, p, member, cover, surv, weights)


def solve(
    prob: Problem,
    floor: int,
    cuts: list[np.ndarray] | None = None,
    gap: float | None = 0.0,
    objective: np.ndarray | None = None,
    at_least: float | None = None,
) -> tuple[np.ndarray, float] | None:
    """Solve at ``floor`` and return (chosen gene indices, expected hits), or None if infeasible.

    ``cuts`` are lists already found and now excluded. ``gap=None`` uses scipy's
    default. ``objective`` replaces expected hits as the thing maximised, and
    ``at_least`` then keeps expected hits at or above that value.
    """
    n = len(prob.universe)
    cons = [
        LinearConstraint(np.ones((1, n)), 100, 100),
        LinearConstraint(prob.cover, 1, np.inf),
        LinearConstraint(prob.member, floor, np.inf),
    ]
    if at_least is not None:
        cons.append(LinearConstraint(prob.p.reshape(1, -1), at_least, np.inf))
    for chosen in cuts or []:
        row = np.zeros((1, n))
        row[0, chosen] = 1.0
        cons.append(LinearConstraint(row, -np.inf, 99))
    options = {} if gap is None else {"mip_rel_gap": gap}
    res = milp(
        c=-(prob.p if objective is None else objective),
        constraints=cons,
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        options=options,
    )
    if not res.success:
        return None
    chosen = np.flatnonzero(res.x > 0.5)
    return chosen, float(prob.p[chosen].sum())


def nearest(prob: Problem, floor: int, reference: set[str]) -> tuple[set[str], float] | None:
    """Return the optimal list at ``floor`` sharing the most genes with ``reference``, and its expected hits."""
    best = solve(prob, floor)
    if best is None:
        return None
    overlap = np.array([1.0 if g in reference else 0.0 for g in prob.universe])
    found = solve(prob, floor, objective=overlap, at_least=best[1] - 1e-6)
    return {prob.universe[i] for i in found[0]}, best[1]


def main() -> None:
    """Print the answers and write the tables."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--drop-prefix", default=None, help="leave out candidate lists whose name starts with this")
    parser.add_argument("--floor", type=int, default=60)
    args = parser.parse_args()
    prob = build(args.drop_prefix)
    index = {g: i for i, g in enumerate(prob.universe)}
    tag = f"{len(prob.survivors)}_survivors"
    crohn = prob.survivors.index("OT crohn / overall")
    start = time.time()

    def hits_of(genes: set[str]) -> np.ndarray:
        return prob.member[:, [index[g] for g in genes if g in index]].sum(axis=1)

    exact, default = solve(prob, args.floor), solve(prob, args.floor, gap=None)
    print(f"{len(prob.survivors)} survivors, {len(prob.universe)} candidate genes")
    print(
        f"floor {args.floor}: optimum {exact[1]:.4f} expected hits; scipy's default gap gives {default[1]:.4f}, same genes: {set(exact[0]) == set(default[0])}"
    )

    on_file = set(pd.read_csv(ROOT / "outputs/submission_final.csv")["gene"].astype(str))
    file_hits = hits_of(on_file)
    below = {h: int(v) for h, v in zip(prob.survivors, file_hits, strict=True) if v < args.floor}
    expected = float(sum(prob.p[index[g]] for g in on_file if g in index))
    print(
        f"list on file: {expected:.2f} expected hits ({exact[1] - expected:.2f} below the optimum); worst case {int(file_hits.min())}; below the floor under: {below}"
    )
    base, _ = nearest(prob, args.floor, on_file)
    print(
        f"nearest optimal list to the one on file changes {len(on_file - base)} genes: out {sorted(on_file - base)}, in {sorted(base - on_file)}"
    )

    table = pd.read_csv(ROOT / "data/reference/ibd_mechanisms.tsv", sep="\t")
    mech = table.groupby("gene_symbol")["mechanism"].agg("; ".join)
    rows, swaps = [], []
    for floor in FLOORS:
        found = nearest(prob, floor, base)
        if found is None:
            rows.append({"floor": floor, "feasible": False})
            continue
        genes, value = found
        hits = hits_of(genes)
        covered = table.loc[table["gene_symbol"].isin(genes), "mechanism"].nunique()
        rows.append(
            {
                "floor": floor,
                "feasible": True,
                "expected_hits": round(value, 2),
                "worst_case_hits": int(hits.min()),
                "hits_crohn_overall": int(hits[crohn]),
                "survivors_at_the_floor": int((hits == hits.min()).sum()),
                "fewest_genes_changed": len(base - genes),
                "curated_mechanisms_of_24": covered,
            }
        )
        for direction, changed in (("out", base - genes), ("in", genes - base)):
            swaps += [
                {
                    "floor": floor,
                    "vs_floor": args.floor,
                    "direction": direction,
                    "gene": g,
                    "p_hidden": round(float(prob.p[index[g]]), 3),
                    "mechanism": mech.get(g, ""),
                }
                for g in sorted(changed)
            ]
    frontier = pd.DataFrame(rows)
    frontier.to_csv(OUT / f"optimiser_frontier_{tag}.tsv", sep="\t", index=False)
    swap_table = pd.DataFrame(swaps)
    swap_table.to_csv(OUT / f"optimiser_swaps_{tag}.tsv", sep="\t", index=False)
    print(frontier.to_string(index=False))
    print(
        f"tight at floor {args.floor}:",
        [h for h, v in zip(prob.survivors, hits_of(base), strict=True) if v == args.floor],
    )
    print(
        f"curated mechanisms with no gene at floor {args.floor}:",
        sorted(set(table["mechanism"]) - set(table.loc[table["gene_symbol"].isin(base), "mechanism"])),
    )
    for floor in sorted(set(swap_table["floor"]) & {55, 62, 63}):
        part = swap_table[swap_table["floor"] == floor]
        print(
            f"floor {floor} vs {args.floor}: out {part.loc[part['direction'] == 'out', 'gene'].tolist()} | in {part.loc[part['direction'] == 'in', 'gene'].tolist()}"
        )

    optima, cuts, next_best = [exact[0]], [exact[0]], None
    while len(optima) < MAX_OPTIMA and time.time() - start < TIME_BUDGET:
        found = solve(prob, args.floor, cuts)
        if found is None or found[1] < exact[1] - 1e-6:
            next_best = None if found is None else found[1]
            break
        optima.append(found[0])
        cuts.append(found[0])
    sets = [{prob.universe[i] for i in o} for o in optima]
    core, union = set.intersection(*sets), set.union(*sets)
    complete = next_best is not None
    print(
        f"optimal lists at floor {args.floor}: {'' if complete else 'at least '}{len(optima)}; genes in every one {len(core)}; genes that vary {len(union - core)}: {sorted(union - core)}"
    )
    print(
        "p of the genes that vary:",
        sorted({round(float(prob.p[index[g]]), 3) for g in union - core}),
        "| lowest p among genes in every list:",
        round(float(min(prob.p[index[g]] for g in core)), 3),
    )
    if complete:
        print(f"next-best list: {next_best:.4f} expected hits ({exact[1] - next_best:.4f} below the optimum)")
    ordered = sorted(base, key=lambda g: (-prob.p[index[g]], g))
    pd.DataFrame(
        {"rank": range(1, 101), "gene": ordered, "p_hidden": [round(float(prob.p[index[g]]), 3) for g in ordered]}
    ).to_csv(OUT / f"list_floor_{args.floor}_{tag}.csv", index=False)


if __name__ == "__main__":
    main()
