"""Loss reporting: every join, map and filter says how many rows went in and came out."""

from __future__ import annotations

import logging
from collections.abc import Iterable

log = logging.getLogger("pipeline")


def log_loss(step: str, n_in: int, n_out: int, lost: Iterable[object] = (), unit: str = "rows") -> int:
    """Log ``n_in -> n_out`` for one join/map/filter step and return the number lost.

    Losses are logged at WARNING with up to ten examples so they are never silent.
    """
    n_lost = n_in - n_out
    if n_lost == 0:
        log.info("%s: %d -> %d %s (no loss)", step, n_in, n_out, unit)
        return 0
    examples = [str(x) for x in list(lost)[:10]]
    suffix = f"; e.g. {examples}" if examples else ""
    log.warning("%s: %d -> %d %s (%d lost%s)", step, n_in, n_out, unit, n_lost, suffix)
    return n_lost


def expect(condition: bool, message: str) -> None:
    """Assert a data assumption; unlike a bare ``assert`` it survives ``python -O``."""
    if not condition:
        raise AssertionError(message)
