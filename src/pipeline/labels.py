"""Cell-label translation between the IBDverse h5ad and its supplementary tables.

Nine labels are spelled differently (``Macrophages CD163-lo`` in the atlas is
``Macrophages CD163+`` in the tables). Every join across that boundary goes
through :func:`join_on_label`, which raises instead of silently losing rows.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

import pandas as pd

from pipeline.paths import REFERENCE_DIR, require_file
from pipeline.report import log_loss

LABEL_MAP_PATH = REFERENCE_DIR / "label_map_h5ad_to_suppl.csv"
N_RENAMED_LABELS = 9


class LabelJoinError(ValueError):
    """Raised when a label join would lose rows."""


def load_label_map(path: Path = LABEL_MAP_PATH) -> dict[str, str]:
    """Return ``{h5ad_label: suppl_label}`` for the nine renamed labels."""
    table = pd.read_csv(require_file(path, "label map"))
    for column in ("h5ad_label", "suppl_label"):
        if column not in table.columns:
            raise ValueError(f"{path}: missing column {column!r}")
        if table[column].isna().any() or table[column].duplicated().any():
            raise ValueError(f"{path}: column {column!r} must be complete and unique")
    if len(table) != N_RENAMED_LABELS:
        raise ValueError(f"{path}: expected {N_RENAMED_LABELS} renamed labels, got {len(table)}")
    return dict(zip(table["h5ad_label"], table["suppl_label"], strict=True))


def to_suppl(labels: Iterable[str], path: Path = LABEL_MAP_PATH) -> list[str]:
    """Translate atlas (h5ad) labels to supplementary-table labels."""
    mapping = load_label_map(path)
    return [mapping.get(label, label) for label in labels]


def to_h5ad(labels: Iterable[str], path: Path = LABEL_MAP_PATH) -> list[str]:
    """Translate supplementary-table labels to atlas (h5ad) labels."""
    reverse = {suppl: h5ad for h5ad, suppl in load_label_map(path).items()}
    return [reverse.get(label, label) for label in labels]


def add_h5ad_label(
    table: pd.DataFrame, source: str, suppl_col: str = "manual_annotation", path: Path = LABEL_MAP_PATH
) -> pd.DataFrame:
    """Add a ``label`` column (atlas naming) to a supplementary table.

    Asserts that all nine renamed labels are actually present under their
    supplementary spelling, so a table that changes convention fails here.
    """
    mapping = load_label_map(path)
    missing = sorted(set(mapping.values()) - set(table[suppl_col]))
    if missing:
        raise LabelJoinError(f"{source}: column {suppl_col!r} lacks renamed supplementary labels {missing}")
    stray = sorted(set(mapping) & set(table[suppl_col]))
    if stray:
        raise LabelJoinError(f"{source}: column {suppl_col!r} mixes in atlas spellings {stray}")
    return table.assign(label=to_h5ad(table[suppl_col], path))


def join_on_label(
    atlas: pd.DataFrame,
    suppl: pd.DataFrame,
    *,
    atlas_col: str = "label",
    suppl_col: str = "manual_annotation",
    path: Path = LABEL_MAP_PATH,
) -> pd.DataFrame:
    """Inner-join an atlas-labelled frame to a supplementary table via the label map.

    Raises :class:`LabelJoinError` if any atlas label finds no partner, i.e. if
    the join would drop atlas rows. Supplementary rows without an atlas partner
    are logged, not fatal.
    """
    for frame, column, name in ((atlas, atlas_col, "atlas"), (suppl, suppl_col, "suppl")):
        if column not in frame.columns:
            raise KeyError(f"join_on_label: {name} frame has no column {column!r} (has {list(frame.columns)})")
    key = "_suppl_label"
    left = atlas.assign(**{key: to_suppl(atlas[atlas_col].astype(str), path)})
    unmatched = sorted(set(left[key]) - set(suppl[suppl_col].astype(str)))
    if unmatched:
        n_rows = int(left[key].isin(unmatched).sum())
        raise LabelJoinError(
            f"join on {atlas_col!r} -> {suppl_col!r} would lose {n_rows} of {len(left)} atlas rows: "
            f"labels with no supplementary partner {unmatched}"
        )
    merged = left.merge(suppl, left_on=key, right_on=suppl_col, how="inner").drop(columns=key)
    n_matched_suppl = int(suppl[suppl_col].astype(str).isin(set(left[key])).sum())
    log_loss(f"join_on_label supplementary rows with an atlas partner ({suppl_col})", len(suppl), n_matched_suppl)
    return merged
