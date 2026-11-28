"""Pseudobulk: sum raw counts per donor x cell type x condition.

Donors, not cells, are the unit of replication. Everything statistical
downstream works on these sums.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import NamedTuple

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from pipeline.report import log_loss
from pipeline.signatures import assert_raw_counts

# The spec lists "donor" for Garrido; the real file's column is "donor_id".
DEFAULT_GROUP_KEYS: dict[str, tuple[str, ...]] = {
    "ibdverse": ("individual_id", "label", "condition"),
    "smillie": ("Subject", "Cluster", "Health"),
    "garrido": ("donor_id", "annotation_fine", "disease"),
}
SAMPLE_SEP = "|"


class Pseudobulk(NamedTuple):
    """Summed counts (samples x genes) and the matching sample table."""

    counts: pd.DataFrame
    samples: pd.DataFrame


def pseudobulk(adata: ad.AnnData, group_keys: Sequence[str], min_cells: int = 10) -> Pseudobulk:
    """Sum raw counts over the cells of each ``group_keys`` combination.

    Groups with fewer than ``min_cells`` cells are dropped (and logged). Returns
    ``counts`` (int64, index ``sample_id``, columns ``adata.var_names``) and
    ``samples`` (index ``sample_id``, the group keys plus ``n_cells``). The
    result is dense: ~7,000 groups x 33,538 genes (real IBDverse) is ~2 GB.
    """
    keys = list(group_keys)
    missing = [k for k in keys if k not in adata.obs.columns]
    if missing:
        raise KeyError(f"pseudobulk: obs has no column(s) {missing}; available: {list(adata.obs.columns)}")
    obs = adata.obs[keys]
    if obs.isna().any().any():
        raise ValueError(f"pseudobulk: null values in group keys {obs.columns[obs.isna().any()].tolist()}")
    assert_raw_counts(adata.X, "pseudobulk")

    obs = obs.astype(str)
    sample_ids = obs[keys[0]].str.cat([obs[k] for k in keys[1:]], sep=SAMPLE_SEP) if len(keys) > 1 else obs[keys[0]]
    codes, uniques = pd.factorize(sample_ids, sort=True)
    n_cells = np.bincount(codes, minlength=len(uniques))
    keep = n_cells >= min_cells
    log_loss(f"pseudobulk groups with >= {min_cells} cells", len(uniques), int(keep.sum()), unit="groups")
    log_loss("pseudobulk cells in kept groups", adata.n_obs, int(n_cells[keep].sum()), unit="cells")
    if not keep.any():
        raise ValueError(f"pseudobulk: no group has >= {min_cells} cells (largest has {int(n_cells.max())})")

    indicator = sp.csr_matrix(
        (np.ones(adata.n_obs), (codes, np.arange(adata.n_obs))), shape=(len(uniques), adata.n_obs)
    )
    # float64 throughout: the atlases store counts as float32, which cannot hold totals above 2**24 exactly
    matrix = sp.csr_matrix(adata.X, dtype=np.float64)
    summed = np.asarray((indicator @ matrix).todense())[keep]
    counts = pd.DataFrame(
        np.rint(summed).astype(np.int64), index=pd.Index(uniques[keep], name="sample_id"), columns=adata.var_names
    )
    samples = (
        obs.assign(sample_id=sample_ids.to_numpy())
        .drop_duplicates("sample_id")
        .set_index("sample_id")
        .loc[counts.index]
    )
    samples["n_cells"] = n_cells[keep]
    expected = int(round(matrix[np.isin(codes, np.flatnonzero(keep))].sum()))
    if int(counts.to_numpy().sum()) != expected:
        raise AssertionError(
            f"pseudobulk: summed counts {int(counts.to_numpy().sum())} != {expected} counts in the cells kept"
        )
    return Pseudobulk(counts=counts, samples=samples)


def normalise(counts: pd.DataFrame, *, scale: float = 1e6, log: bool = True) -> pd.DataFrame:
    """Library-size normalise pseudobulk counts to counts-per-``scale`` (CPM), optionally ``log2(x + 1)``."""
    totals = counts.sum(axis=1)
    if (totals == 0).any():
        raise ValueError(f"normalise: samples with zero total counts: {totals.index[totals == 0].tolist()[:5]}")
    cpm = counts.div(totals, axis=0) * scale
    return np.log2(cpm + 1) if log else cpm
