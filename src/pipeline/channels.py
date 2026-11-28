"""The scoring-channel contract: ``outputs/scores/<channel>.parquet``.

Exactly three columns, nothing else: ``ensembl_id`` (str), ``gene_symbol``
(str), ``score`` (float64, higher is better). One row per gene.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from pipeline.geneids import ENSEMBL_RE
from pipeline.paths import SCORES_DIR, require_file
from pipeline.report import log

CHANNEL_COLUMNS = ["ensembl_id", "gene_symbol", "score"]
CHANNEL_SCHEMA = pa.schema([("ensembl_id", pa.string()), ("gene_symbol", pa.string()), ("score", pa.float64())])


def check_channel(frame: pd.DataFrame, channel: str) -> pd.DataFrame:
    """Validate ``frame`` against the channel contract and return a clean copy.

    Raises ``ValueError`` naming the channel and the offending field.
    """
    if list(frame.columns) != CHANNEL_COLUMNS:
        raise ValueError(f"channel {channel!r}: columns must be exactly {CHANNEL_COLUMNS}, got {list(frame.columns)}")
    if frame.empty:
        raise ValueError(f"channel {channel!r}: no rows")
    for column in ("ensembl_id", "gene_symbol"):
        if frame[column].isna().any():
            raise ValueError(f"channel {channel!r}: {int(frame[column].isna().sum())} null values in {column!r}")
    ids = frame["ensembl_id"].astype(str)
    bad = ids[~ids.str.fullmatch(ENSEMBL_RE.pattern) | ids.str.contains(".", regex=False)]
    if len(bad):
        raise ValueError(
            f"channel {channel!r}: {len(bad)} values in 'ensembl_id' are not unversioned Ensembl gene IDs, e.g. {bad.head(5).tolist()}"
        )
    if ids.duplicated().any():
        raise ValueError(f"channel {channel!r}: duplicated 'ensembl_id', e.g. {ids[ids.duplicated()].head(5).tolist()}")
    score = pd.to_numeric(frame["score"], errors="raise").astype("float64")
    if not np.isfinite(score.to_numpy()).all():
        raise ValueError(
            f"channel {channel!r}: {int((~np.isfinite(score.to_numpy())).sum())} non-finite values in 'score'"
        )
    return pd.DataFrame(
        {
            "ensembl_id": ids.to_numpy(),
            "gene_symbol": frame["gene_symbol"].astype(str).to_numpy(),
            "score": score.to_numpy(),
        }
    )


def write_channel(frame: pd.DataFrame, channel: str, out_dir: Path = SCORES_DIR) -> Path:
    """Validate and write ``<out_dir>/<channel>.parquet``; return the path."""
    clean = check_channel(frame, channel)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{channel}.parquet"
    if path.exists() and not _is_channel_file(path):
        raise FileExistsError(
            f"refusing to overwrite {path}: it exists and is not in the channel contract {CHANNEL_COLUMNS} "
            f"(columns {pq.read_schema(path).names}), so this pipeline did not write it"
        )
    table = pa.Table.from_pandas(clean, schema=CHANNEL_SCHEMA, preserve_index=False).replace_schema_metadata(None)
    pq.write_table(table, path)
    log.info("channel %r: wrote %d genes to %s", channel, len(clean), path)
    return path


def _schema(path: Path) -> list[tuple[str, str]]:
    return [(f.name, str(f.type).replace("large_", "")) for f in pq.read_schema(path)]


def _is_channel_file(path: Path) -> bool:
    return _schema(path) == [(f.name, str(f.type)) for f in CHANNEL_SCHEMA]


def read_channel(path: Path) -> pd.DataFrame:
    """Read a channel parquet, failing if it breaks the three-column contract."""
    path = require_file(Path(path), "channel parquet")
    if not _is_channel_file(path):
        raise ValueError(
            f"{path}: channel schema must be {[(f.name, str(f.type)) for f in CHANNEL_SCHEMA]}, got {_schema(path)}"
        )
    return check_channel(pq.read_table(path).to_pandas(), path.stem)


def read_channels(scores_dir: Path = SCORES_DIR) -> dict[str, pd.DataFrame]:
    """Read every ``*.parquet`` in ``scores_dir`` as ``{channel: frame}``."""
    paths = sorted(Path(scores_dir).glob("*.parquet"))
    if not paths:
        raise FileNotFoundError(f"no channel parquets in {scores_dir}")
    return {p.stem: read_channel(p) for p in paths}
