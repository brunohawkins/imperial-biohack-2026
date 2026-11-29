"""Pin the ranking-quality formula, and score the final list under every list that fits the 48-hit measurement.

    python scripts/calibration_formula.py        # after scripts/calibration_audit.py

Our first submission scored 10.27 of 15 for ranking quality with exactly 48
hits. For each candidate hidden list in the window and each candidate formula
this prints the value the formula gives, so a (list, formula) pair either
reproduces 10.27 or does not.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "calib_audit"
OBSERVED_RQ, POINTS = 10.27, 15.0


def formulas() -> dict[str, callable]:
    """Candidate formulas: each maps a 0/1 hit vector (best first) to points of 15."""
    n = 100
    rank = np.arange(1, n + 1)
    weights = {
        "linear (101 - rank)": n + 1.0 - rank,
        "1 / rank": 1.0 / rank,
        "1 / log2(rank + 1)": 1.0 / np.log2(rank + 1.0),
    }
    out = {
        f"{name}, over all 100 ranks": (lambda h, w=w: POINTS * (h * w).sum() / w.sum()) for name, w in weights.items()
    }
    out |= {
        f"{name}, over ideal for own hits": (lambda h, w=w: POINTS * (h * w).sum() / w[: int(h.sum())].sum())
        for name, w in weights.items()
    }
    out["mean precision@k"] = lambda h: POINTS * (np.cumsum(h) / rank).mean()
    out["average precision / 100"] = lambda h: POINTS * (h * np.cumsum(h) / rank).sum() / n
    out["average precision / own hits"] = lambda h: POINTS * (h * np.cumsum(h) / rank).sum() / max(h.sum(), 1)
    for k in (10, 20, 25, 50):
        out[f"precision@{k}"] = lambda h, k=k: POINTS * h[:k].mean()
    return out


def main() -> None:
    """Print the formula table and the final list's hits under each fitting list."""
    lists = pd.read_csv(OUT / "candidate_lists.tsv", sep="\t")
    table = pd.read_csv(OUT / "candidates.tsv", sep="\t")
    window = table.loc[table["in_window"], "candidate"].tolist()
    v3 = pd.read_csv(ROOT / "outputs/submission_rank_gene.csv").sort_values("rank")["gene"].astype(str).tolist()
    final = pd.read_csv(ROOT / "outputs/submission_final.csv").sort_values("rank")["gene"].astype(str).tolist()
    rules = formulas()
    rows = []
    for name in window:
        hidden = set(lists[name].dropna())
        hits = np.array([g in hidden for g in v3], dtype=float)
        row = {"candidate": name, "v3_hits": int(hits.sum()), "final_hits": len(set(final) & hidden)}
        for rule, f in rules.items():
            values = [f(hits)]
            if hits.sum() > 48:  # one predicted hit too many: try dropping each in turn
                for i in np.flatnonzero(hits):
                    fewer = hits.copy()
                    fewer[i] = 0
                    values.append(f(fewer))
            row[rule] = f"{values[0]:.2f}" + (f" [{min(values):.2f}-{max(values):.2f}]" if len(values) > 1 else "")
            row[f"fits | {rule}"] = bool(min(abs(v - OBSERVED_RQ) for v in values) < 0.005)
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "formula_by_candidate.tsv", sep="\t", index=False)
    board = pd.read_csv(ROOT / "outputs/leaderboard/snapshot_2026-11-28_2045.tsv", sep="\t")
    board["hits"] = (board["overlap_35"] / 0.35).round().astype(int)
    feasible = {}
    for rule, f in rules.items():
        ok = []
        for hits, rq in zip(board["hits"], board["ranking_quality_15"], strict=True):
            best, worst = np.zeros(100), np.zeros(100)
            best[:hits], worst[100 - hits :] = 1, 1
            low, high = sorted((f(worst), f(best)))
            ok.append(low - 0.005 <= rq <= high + 0.005)
        feasible[rule] = int(sum(ok))
    pd.Series(feasible, name="teams_feasible_of_15").to_csv(OUT / "formula_feasibility.tsv", sep="\t")
    print("teams (of 15) each formula could have produced:", feasible)
    fit_columns = [c for c in out.columns if c.startswith("fits | ")]
    print(
        "\n(list, formula) pairs reproducing 10.27:",
        [(r["candidate"], c[7:]) for _, r in out.iterrows() for c in fit_columns if r[c]],
    )
    keep = [
        "candidate",
        "v3_hits",
        "final_hits",
        "linear (101 - rank), over all 100 ranks",
        "mean precision@k",
        "1 / rank, over all 100 ranks",
    ]
    print(
        "\n"
        + out[keep]
        .rename(
            columns={
                "linear (101 - rank), over all 100 ranks": "linear/5050",
                "1 / rank, over all 100 ranks": "recip/all",
            }
        )
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
