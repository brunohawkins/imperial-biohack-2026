"""Benchmark a ranked gene list against gold standards, with CIs and three nulls.

Metrics: ``recall@100``, ``precision@25``, ``hits@20`` and ``AUPRC``.
Nulls: uniformly random genes, expression-matched random genes (the one that
matters: it removes "highly expressed genes are better studied") and
label-shuffled (the ranking re-derived with condition labels permuted).
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Sequence
from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd

from pipeline.evidence import load_clinical_precedence, load_pinnacle
from pipeline.geneids import to_ensembl
from pipeline.report import expect, log, log_loss

METRICS = ("recall@100", "precision@25", "hits@20", "auprc")
NULLS = ("random", "expression_matched", "label_shuffled")
# TL1A: two phase-3 IBD programmes, yet absent from clinical-precedence databases.
ALWAYS_POSITIVE = ("TNFSF15",)
MIN_RANKED = 100


def always_positive_ids() -> frozenset[str]:
    """Ensembl IDs of the genes hard-coded as positives in every gold standard."""
    ids, _ = to_ensembl(ALWAYS_POSITIVE, min_rate=1.0)
    return frozenset(i for i in ids if i is not None)


@dataclass(frozen=True)
class GoldStandard:
    """A named set of positive (and optionally explicit negative) Ensembl IDs.

    Cannot be constructed without the :data:`ALWAYS_POSITIVE` genes; use
    :func:`gold_standard` to have them added.
    """

    name: str
    positives: frozenset[str]
    negatives: frozenset[str] = frozenset()

    def __post_init__(self) -> None:
        missing = always_positive_ids() - self.positives
        if missing:
            raise ValueError(
                f"gold standard {self.name!r} lacks hard-coded positives {ALWAYS_POSITIVE} ({sorted(missing)})"
            )
        if self.positives & self.negatives:
            raise ValueError(
                f"gold standard {self.name!r}: {len(self.positives & self.negatives)} genes are both positive and negative"
            )


def gold_standard(name: str, positives: Collection[str], negatives: Collection[str] = ()) -> GoldStandard:
    """Build a :class:`GoldStandard` from Ensembl IDs, forcing TNFSF15 in as a positive."""
    forced = always_positive_ids()
    added = forced - set(positives)
    if added:
        log.info("gold standard %r: hard-coded positive(s) %s added", name, ALWAYS_POSITIVE)
    return GoldStandard(name, frozenset(positives) | forced, frozenset(negatives) - forced)


def load_gold_standards() -> dict[str, GoldStandard]:
    """Load both gold standards: PINNACLE 136 (with its 1,377 negatives) and Open Targets tiers 1-2."""
    pinnacle = load_pinnacle(out_dir=None).dropna(subset=["ensembl_id"])
    clinical = load_clinical_precedence(out_dir=None).dropna(subset=["ensembl_id"])
    return {
        "pinnacle_136": gold_standard(
            "pinnacle_136",
            pinnacle.loc[pinnacle["label"] == 1, "ensembl_id"],
            pinnacle.loc[pinnacle["label"] == 0, "ensembl_id"],
        ),
        "opentargets_tier1_2": gold_standard("opentargets_tier1_2", clinical.loc[clinical["tier"] <= 2, "ensembl_id"]),
    }


def expression_stats(adata: ad.AnnData) -> pd.DataFrame:
    """Per-gene ``mean_expression`` (mean raw count) and ``detection_rate`` (fraction of cells > 0)."""
    return pd.DataFrame(
        {
            "mean_expression": np.asarray(adata.X.mean(axis=0)).ravel(),
            "detection_rate": np.asarray((adata.X > 0).mean(axis=0)).ravel(),
        },
        index=adata.var_names,
    )


def expression_strata(expression: pd.DataFrame, n_mean_bins: int = 10, n_detection_bins: int = 5) -> pd.Series:
    """Stratum code per gene: quantile bin of mean expression x quantile bin of detection rate."""
    mean_bin = pd.qcut(expression["mean_expression"].rank(method="first"), n_mean_bins, labels=False)
    detection_bin = pd.qcut(expression["detection_rate"].rank(method="first"), n_detection_bins, labels=False)
    return (mean_bin * n_detection_bins + detection_bin).astype(int)


def _metrics(is_positive: np.ndarray, n_unranked_positives: int = 0) -> dict[str, float]:
    """Metrics for a best-first boolean vector; unranked positives only enter the denominators."""
    n_positives = int(is_positive.sum()) + n_unranked_positives
    if n_positives == 0:
        return dict.fromkeys(METRICS, 0.0)
    hits = np.cumsum(is_positive)
    precision_at_hits = hits[is_positive] / (np.flatnonzero(is_positive) + 1)
    return {
        "recall@100": float(hits[99] / n_positives),
        "precision@25": float(hits[24] / 25),
        "hits@20": float(hits[19]),
        "auprc": float(precision_at_hits.sum() / n_positives),
    }


def _ordered_ids(ranking: pd.DataFrame | Sequence[str], universe: Collection[str] | None, what: str) -> np.ndarray:
    if isinstance(ranking, pd.DataFrame):
        for column in ("ensembl_id", "rank"):
            if column not in ranking.columns:
                raise KeyError(f"evaluate: {what} has no column {column!r} (has {list(ranking.columns)})")
        ids = ranking.sort_values("rank")["ensembl_id"].astype(str).to_numpy()
    else:
        ids = np.asarray(list(ranking), dtype=str)
    expect(len(set(ids)) == len(ids), f"evaluate: duplicated genes in {what}")
    if universe is not None:
        keep = np.isin(ids, list(universe))
        log_loss(f"evaluate: {what} genes inside the benchmark universe", len(ids), int(keep.sum()), unit="genes")
        ids = ids[keep]
    expect(len(ids) >= MIN_RANKED, f"evaluate: {what} has {len(ids)} genes, need at least {MIN_RANKED} for recall@100")
    return ids


def evaluate(
    ranking: pd.DataFrame | Sequence[str],
    gold: GoldStandard,
    nulls: Sequence[str] = NULLS,
    *,
    expression: pd.DataFrame | None = None,
    rerank: Callable[[np.random.Generator], pd.DataFrame | Sequence[str]] | None = None,
    universe: Collection[str] | None = None,
    n_null: int = 200,
    n_boot: int = 1000,
    seed: int = 0,
) -> pd.DataFrame:
    """Score ``ranking`` against ``gold`` and against null rankings.

    ``ranking`` is a frame with ``ensembl_id`` and ``rank`` (1 = best) or a
    best-first sequence of Ensembl IDs. ``universe`` optionally restricts the
    benchmark to a set of genes (dropped genes are logged). Positives that are
    not ranked still count in the recall and AUPRC denominators.

    Nulls (each ``n_null`` draws):

    * ``random``              a uniformly random ordering of the same genes
    * ``expression_matched``  genes shuffled within strata of mean expression x
                              detection rate; needs ``expression`` (index
                              Ensembl ID, columns ``mean_expression`` and
                              ``detection_rate``) covering every ranked gene
    * ``label_shuffled``      needs ``rerank(rng)``, which must re-derive the
                              ranking with condition labels permuted

    Returns a long frame: ``gold``, ``metric``, ``kind`` (``observed`` or a
    null), ``value`` (observed value / null mean), ``ci_low``, ``ci_high``
    (bootstrap 95% CI over genes for ``observed``, central 95% of the null
    otherwise), ``p_value`` (share of null draws >= observed) and ``n_draws``.
    """
    unknown = sorted(set(nulls) - set(NULLS))
    if unknown:
        raise ValueError(f"evaluate: unknown null(s) {unknown}; choose from {NULLS}")
    ids = _ordered_ids(ranking, universe, "ranking")
    is_positive = np.isin(ids, list(gold.positives))
    n_unranked = len(gold.positives) - int(is_positive.sum())
    log_loss(
        f"evaluate[{gold.name}]: gold positives present in the ranking",
        len(gold.positives),
        int(is_positive.sum()),
        unit="genes",
    )
    rng = np.random.default_rng(seed)
    n = len(ids)
    observed = _metrics(is_positive, n_unranked)
    boot = pd.DataFrame([_metrics(is_positive[np.sort(rng.integers(0, n, n))], n_unranked) for _ in range(n_boot)])

    draws: dict[str, pd.DataFrame] = {}
    if "random" in nulls:
        draws["random"] = pd.DataFrame([_metrics(rng.permutation(is_positive), n_unranked) for _ in range(n_null)])
    if "expression_matched" in nulls:
        if expression is None:
            raise ValueError("evaluate: the expression_matched null needs expression=")
        absent = sorted(set(ids) - set(expression.index))
        if absent:
            raise ValueError(
                f"evaluate: {len(absent)} ranked genes have no expression statistics (e.g. {absent[:5]}); restrict with universe="
            )
        strata = expression_strata(expression).reindex(ids).to_numpy()
        slots = np.argsort(strata, kind="stable")
        matched = []
        for _ in range(n_null):
            shuffled = np.empty(n, dtype=bool)
            shuffled[slots] = is_positive[np.lexsort((rng.random(n), strata))]
            matched.append(_metrics(shuffled, n_unranked))
        draws["expression_matched"] = pd.DataFrame(matched)
    if "label_shuffled" in nulls:
        if rerank is None:
            raise ValueError("evaluate: the label_shuffled null needs rerank=")
        shuffled_runs = []
        for _ in range(n_null):
            null_ids = _ordered_ids(rerank(rng), universe, "label-shuffled ranking")
            null_positive = np.isin(null_ids, list(gold.positives))
            shuffled_runs.append(_metrics(null_positive, len(gold.positives) - int(null_positive.sum())))
        draws["label_shuffled"] = pd.DataFrame(shuffled_runs)

    rows = []
    for metric in METRICS:
        low, high = np.percentile(boot[metric], [2.5, 97.5])
        rows.append((gold.name, metric, "observed", observed[metric], low, high, np.nan, n_boot))
        for kind, frame in draws.items():
            low, high = np.percentile(frame[metric], [2.5, 97.5])
            p_value = (1 + int((frame[metric] >= observed[metric]).sum())) / (1 + len(frame))
            rows.append((gold.name, metric, kind, frame[metric].mean(), low, high, p_value, len(frame)))
    return pd.DataFrame(rows, columns=["gold", "metric", "kind", "value", "ci_low", "ci_high", "p_value", "n_draws"])
