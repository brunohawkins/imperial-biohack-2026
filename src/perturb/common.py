"""Shared constants and small helpers for the perturbation pipeline."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from pipeline.paths import OUTPUT_DIR, REPO_ROOT
from pipeline.report import expect

FM_INPUT_PATH = REPO_ROOT / "data" / "atlas" / "fm_input_focus.h5ad"
COMBINED_PATH = REPO_ROOT / "data" / "atlas" / "perturb_combined.h5ad"
PERTURB_DIR = OUTPUT_DIR / "perturb"
SHORTLIST_PATH = PERTURB_DIR / "shortlist.tsv"
DROPPED_PATH = PERTURB_DIR / "shortlist_dropped.tsv"
DESIGN_PATH = PERTURB_DIR / "design.tsv"

# The four focus types with replicability R >= 0.5 and enough healthy cells.
DEFAULT_CELL_TYPES = ("Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+")
REFERENCE_CONDITION = "Healthy"  # the state we want cells to move towards
CONTROL_CONDITION = "CD_inflamed"  # the cells that get perturbed
REFERENCE = "reference"
CONTROL = "control"
NULL_PREFIX = "null_"
COPY_SEP = "__"  # perturbed copies are named <cell>__<perturbation>
REQUIRED_OBS = ("individual_id", "condition", "label", "n_counts")
REQUIRED_VAR = ("ensembl_id", "gene_symbol")


def check_fm_input(adata: ad.AnnData, source: str) -> None:
    """Assert the model-input contract of ``fm_input_focus.h5ad`` (see ``src/fm_run/build_fm_input.py``)."""
    for column in REQUIRED_OBS:
        expect(column in adata.obs.columns, f"{source}: .obs has no column {column!r} (has {list(adata.obs.columns)})")
    for column in REQUIRED_VAR:
        expect(column in adata.var.columns, f"{source}: .var has no column {column!r} (has {list(adata.var.columns)})")
    expect(adata.obs_names.is_unique and adata.var_names.is_unique, f"{source}: obs_names and var_names must be unique")
    expect(adata.var["ensembl_id"].is_unique, f"{source}: .var['ensembl_id'] has duplicates")
    clash = [
        name
        for name in adata.obs_names[:1000]
        if COPY_SEP in name and name.rsplit(COPY_SEP, 1)[1] in (REFERENCE, CONTROL)
    ]
    expect(not clash, f"{source}: obs_names already look like perturbed copies, e.g. {clash[:3]}")


def read_cells(path: Path, keep: np.ndarray) -> ad.AnnData:
    """Load only the rows in boolean mask ``keep`` from an .h5ad (the rest never enters memory)."""
    backed = ad.read_h5ad(path, backed="r")
    try:
        return backed[np.flatnonzero(keep)].to_memory()
    finally:
        backed.file.close()


def read_obs(path: Path) -> pd.DataFrame:
    """Read just ``.obs`` of an .h5ad."""
    backed = ad.read_h5ad(path, backed="r")
    try:
        return backed.obs.copy()
    finally:
        backed.file.close()


def donor_balanced(obs: pd.DataFrame, n: int, rng: np.random.Generator) -> np.ndarray:
    """Pick ``n`` row positions of ``obs`` round-robin across donors, so no donor dominates.

    Mirrors ``donor_balanced_sample`` in ``src/fm_run/build_fm_input.py``. Raises if
    fewer than ``n`` rows are available.
    """
    expect(len(obs) >= n, f"donor_balanced: asked for {n} cells, only {len(obs)} available")
    queues = [
        rng.permutation(np.flatnonzero((obs["individual_id"] == donor).to_numpy())).tolist()
        for donor in sorted(obs["individual_id"].astype(str).unique())
    ]
    order = rng.permutation(len(queues))
    picked: list[int] = []
    while len(picked) < n:
        for q in order:
            if queues[q] and len(picked) < n:
                picked.append(queues[q].pop())
    return np.sort(np.array(picked))


def cell_type_list(values: Sequence[str] | None) -> list[str]:
    """Return the cell types to use, defaulting to :data:`DEFAULT_CELL_TYPES`."""
    return list(DEFAULT_CELL_TYPES if values is None else values)
