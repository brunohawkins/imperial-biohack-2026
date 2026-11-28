"""Fuse scoring channels into one ranking. Missing genes are never silently zero."""

from __future__ import annotations

import numpy as np
import pandas as pd

from pipeline.channels import check_channel
from pipeline.report import log, log_loss

METHODS = ("weighted_rank", "borda")
MISSING_POLICIES = ("error", "drop", "worst", "ignore")


def fuse(
    channels: dict[str, pd.DataFrame],
    weights: dict[str, float],
    method: str = "weighted_rank",
    *,
    missing: str = "error",
) -> pd.DataFrame:
    """Combine channel scores into a single ranked gene table.

    ``channels`` maps channel name to a frame in the channel contract;
    ``weights`` must name exactly the same channels (non-negative, not all 0).

    ``weighted_rank``: each channel's scores become a percentile rank in [0, 1]
    (1 = best, ties averaged) and the fused score is the weighted mean.
    ``borda``: each channel awards ``n_genes_in_channel - rank + 1`` points
    (best = n, worst = 1, ties averaged) and the fused score is the weighted sum.

    ``missing`` says what to do with a gene that a channel does not score:

    * ``error`` (default)  raise - you must choose a policy explicitly
    * ``drop``             keep only genes scored by every channel
    * ``worst``            the gene scores 0 in that channel (ties the worst
                           percentile; below every Borda point)
    * ``ignore``           the channel is left out for that gene and the
                           remaining weights are renormalised

    Returns ``ensembl_id``, ``gene_symbol``, ``score``, ``rank`` (1 = best) and
    ``n_channels``, sorted by rank; ties break on ``ensembl_id``.
    """
    if method not in METHODS:
        raise ValueError(f"fuse: method must be one of {METHODS}, got {method!r}")
    if missing not in MISSING_POLICIES:
        raise ValueError(f"fuse: missing must be one of {MISSING_POLICIES}, got {missing!r}")
    if not channels:
        raise ValueError("fuse: no channels given")
    if set(weights) != set(channels):
        raise ValueError(f"fuse: weights {sorted(weights)} do not match channels {sorted(channels)}")
    if any(w < 0 for w in weights.values()) or sum(weights.values()) <= 0:
        raise ValueError(f"fuse: weights must be non-negative and not all zero, got {weights}")

    frames = {name: check_channel(frame, name) for name, frame in channels.items()}
    symbols = pd.concat(frames.values()).drop_duplicates("ensembl_id").set_index("ensembl_id")["gene_symbol"]
    points = {}
    for name, frame in frames.items():
        rank = frame["score"].rank(ascending=False, method="average").to_numpy()
        n = len(frame)
        if method == "weighted_rank":
            value = (n - rank) / (n - 1) if n > 1 else np.ones(n)
        else:
            value = n - rank + 1
        points[name] = pd.Series(value, index=frame["ensembl_id"].to_numpy())
    table = pd.DataFrame(points).reindex(symbols.index)
    present = table.notna()
    n_missing = (~present).sum()
    log.info(
        "fuse: %d genes in the union of %d channels; missing per channel %s",
        len(table),
        len(frames),
        n_missing.to_dict(),
    )

    if missing == "error" and n_missing.any():
        raise ValueError(
            f"fuse: channels do not score the same genes (missing per channel: {n_missing.to_dict()}); "
            f"choose missing= one of {MISSING_POLICIES[1:]}"
        )
    if missing == "drop":
        complete = present.all(axis=1)
        log_loss("fuse(missing='drop') genes scored by every channel", len(table), int(complete.sum()), unit="genes")
        table, present = table[complete], present[complete]
        if table.empty:
            raise ValueError("fuse(missing='drop'): no gene is scored by every channel")
    if missing == "worst" and n_missing.any():
        log.warning(
            "fuse(missing='worst'): %d gene-channel gaps scored 0, below every scored gene", int(n_missing.sum())
        )
        table = table.where(present, 0.0)
    weight = pd.Series(weights, dtype=float).reindex(table.columns)
    weighted = table.mul(weight, axis=1).sum(axis=1, skipna=True)  # gaps remain only under missing='ignore'
    if missing == "ignore":
        score = (
            weighted / present.mul(weight, axis=1).sum(axis=1) * (1.0 if method == "weighted_rank" else weight.sum())
        )
    else:
        if table.isna().any().any():
            raise AssertionError(f"fuse(missing={missing!r}): unhandled gaps remain")
        score = weighted / weight.sum() if method == "weighted_rank" else weighted
    fused = pd.DataFrame(
        {
            "ensembl_id": table.index,
            "gene_symbol": symbols.reindex(table.index).to_numpy(),
            "score": score.to_numpy(),
            "n_channels": present.sum(axis=1).to_numpy(),
        }
    )
    if fused["score"].isna().any():
        raise ValueError(
            f"fuse: {int(fused['score'].isna().sum())} genes have no score (all their channels have weight 0)"
        )
    fused = fused.sort_values(["score", "ensembl_id"], ascending=[False, True], ignore_index=True)
    fused.insert(3, "rank", range(1, len(fused) + 1))
    return fused
