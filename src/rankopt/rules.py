"""Candidate formulas for the 15-point ranking-quality score, which we do not know.

Each rule maps a best-first hit vector to [0, 1], where 1 is a list whose every
position is a hit. All but ``mrr_hits`` have the form ``sum_i w_i * hit_i`` with
non-increasing weights, so in expectation each is maximised by sorting genes by
their probability of being a hit.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Sequence

import numpy as np
import pandas as pd

from pipeline.report import expect

QUALITY_POINTS = 15.0
# Leaderboard as copied into outputs/LEADERBOARD_ANALYSIS.md (28 Nov, evening): hits = overlap / 0.35, ranking-quality points.
TEAMS = {
    "EEEcon Tech": (60, 9.35),
    "Base Coders": (56, 10.19),
    "Nodal": (48, 10.27),
    "The Fourth Codon": (42, 7.87),
    "vit angels": (34, 7.51),
    "AY AYE": (29, 5.40),
    "Construct Bio": (26, 5.76),
    "14 Blubbery Farmers": (24, 3.34),
    "DE baseline": (2, 0.31),
    "panacea": (2, 0.29),
}


def _positions(hits: np.ndarray) -> np.ndarray:
    return np.arange(1, len(hits) + 1, dtype=float)


def ndcg(hits: np.ndarray) -> float:
    """DCG with binary gains over the ideal DCG of a list that is all hits."""
    discount = 1.0 / np.log2(_positions(hits) + 1.0)
    return float((hits * discount).sum() / discount.sum())


def mean_precision_at_k(hits: np.ndarray) -> float:
    """Precision@k averaged over every k from 1 to the list length."""
    return float((np.cumsum(hits) / _positions(hits)).mean())


def average_precision(hits: np.ndarray) -> float:
    """Sum of precision@k at each hit, over the size of the hidden list (taken as the list length)."""
    return float((hits * np.cumsum(hits) / _positions(hits)).sum() / len(hits))


def mrr_hits(hits: np.ndarray) -> float:
    """Mean reciprocal rank of the hits. Not monotone: a new hit low in the list lowers it."""
    return float((hits / _positions(hits)).sum() / hits.sum()) if hits.any() else 0.0


def reciprocal_rank_sum(hits: np.ndarray) -> float:
    """Sum of 1/rank over hits, over the same sum for a list that is all hits."""
    weight = 1.0 / _positions(hits)
    return float((hits * weight).sum() / weight.sum())


def linear_position(hits: np.ndarray) -> float:
    """Hits weighted linearly by position (first = N, last = 1), over the weight total."""
    weight = len(hits) + 1.0 - _positions(hits)
    return float((hits * weight).sum() / weight.sum())


RULES: dict[str, Callable[[np.ndarray], float]] = {
    "ndcg": ndcg,
    "mean_precision_at_k": mean_precision_at_k,
    "average_precision": average_precision,
    "mrr_hits": mrr_hits,
    "reciprocal_rank_sum": reciprocal_rank_sum,
    "linear_position": linear_position,
}


def hit_vector(ranked: Sequence[str], hidden: Iterable[str]) -> np.ndarray:
    """1.0 where the gene at that rank is in ``hidden``, else 0.0."""
    hidden = set(hidden)
    return np.array([gene in hidden for gene in ranked], dtype=float)


def score_rules(ranked: Sequence[str], hidden: Iterable[str]) -> dict[str, float]:
    """Every rule's value for one ranked list against one hidden list."""
    hits = hit_vector(ranked, hidden)
    return {name: rule(hits) for name, rule in RULES.items()}


def team_feasibility(list_size: int = 100) -> pd.DataFrame:
    """Check whether ``15 x rule`` could have produced each team's ranking-quality score from its hits.

    For a team with H hits the rule is bounded by H hits at the very top (best)
    and at the very bottom (worst). A rule is feasible for a team when its
    observed score lies between the two.
    """
    rows = []
    for rule_name, rule in RULES.items():
        for team, (n_hits, observed) in TEAMS.items():
            expect(0 < n_hits <= list_size, f"{team}: {n_hits} hits does not fit a list of {list_size}")
            top, bottom = np.zeros(list_size), np.zeros(list_size)
            top[:n_hits], bottom[-n_hits:] = 1.0, 1.0
            worst, best = sorted((QUALITY_POINTS * rule(bottom), QUALITY_POINTS * rule(top)))
            rows.append((rule_name, team, n_hits, observed, worst, best, worst - 0.005 <= observed <= best + 0.005))
    table = pd.DataFrame(
        rows, columns=["rule", "team", "hits", "observed", "worst_placement", "best_placement", "feasible"]
    )
    table["all_teams_feasible"] = table.groupby("rule")["feasible"].transform("all")
    return table
