"""Gene exclusion rules: junk categories that must never reach the submission."""

from __future__ import annotations

import re
from collections.abc import Collection
from dataclasses import dataclass, field

import pandas as pd

from pipeline.report import log_loss

# Order matters: a symbol is counted under the first category it matches.
RULES: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("mitochondrial", re.compile(r"^MT-")),
    ("ribosomal", re.compile(r"^(RPL|RPS|MRPL|MRPS)")),
    ("abundant_lncrna", re.compile(r"^(MALAT1|NEAT1|XIST)$")),
    ("heat_shock", re.compile(r"^HSP")),
    # H1-/H2A/H2B/H3-/H4- are today's names; the atlases still carry the
    # pre-2019 ones (HIST1H4C, H1F0, H3F3A) and cluster genes are H3C*/H4C*.
    ("histone", re.compile(r"^(H1-|H2A|H2B|H3-|H4-|H3C|H4C|HIST\d|H1F|H3F)")),
    ("ig_tcr_segment", re.compile(r"^(IGH|IGK|IGL|TRBV|TRAV|TRGV|TRDV)")),
    # Loci with no symbol: clone-based names (AC004556.1, AL627309.1, AP000769.1,
    # RP11-34P13.7) or a bare Ensembl ID used as the name.
    ("ensembl_only", re.compile(r"\.\d+$|^ENSG\d{11}")),
)
# Real genes that merely share a prefix with a junk category.
NOT_EXCLUDED = re.compile(r"^(RPS6K|HSPG2$|IGHMBP2$|IGLON5$)")
TWIN_SUFFIX = "-1"
TWIN_CATEGORY = "duplicate_twin"
CATEGORIES = (*(name for name, _ in RULES), TWIN_CATEGORY)


def exclusion_category(symbol: str, universe: Collection[str] | None = None) -> str | None:
    """Return the exclusion category of ``symbol``, or ``None`` if it is kept.

    The ``-1`` twin rule needs context: it only fires when ``universe`` (the
    full set of symbols in the dataset) is given and contains the base symbol.
    """
    symbol = str(symbol)
    if not NOT_EXCLUDED.match(symbol):
        for category, pattern in RULES:
            if pattern.search(symbol):
                return category
    if universe is not None and symbol.endswith(TWIN_SUFFIX) and symbol[: -len(TWIN_SUFFIX)] in universe:
        return TWIN_CATEGORY
    return None


def is_excluded(symbol: str, universe: Collection[str] | None = None) -> bool:
    """Return True if ``symbol`` belongs to an excluded category (see :data:`RULES`)."""
    return exclusion_category(symbol, universe) is not None


RULE_DESCRIPTIONS = {
    "mitochondrial": "mitochondrial genome (MT-): cell-stress artefact, not a target",
    "ribosomal": "ribosomal proteins (RPL, RPS, MRPL, MRPS): housekeeping abundance",
    "abundant_lncrna": "ubiquitous lncRNAs (MALAT1, NEAT1, XIST)",
    "heat_shock": "heat-shock genes (HSP): tissue-dissociation stress response",
    "histone": "histones (H1-, H2A, H2B, H3-, H4-, HIST): proliferation abundance",
    "ig_tcr_segment": "immunoglobulin and T-cell-receptor segments (IGH, IGK, IGL, TR*V): clonotype, not target",
    "ensembl_only": "loci with no gene symbol (AC/AL/AP clone names, bare Ensembl IDs)",
    "duplicate_twin": "'-1' duplicate of a symbol that is already present",
}


@dataclass
class FilterReport:
    """What :func:`filter_genes` removed and why.

    ``dropped`` has one row per removed gene with the ``rule`` that removed it;
    ``counts`` and ``removed`` give the same per rule. :func:`filter_report`
    turns this into the short table for the write-up.
    """

    n_in: int
    n_out: int
    counts: dict[str, int] = field(default_factory=dict)
    removed: dict[str, list[str]] = field(default_factory=dict)
    dropped: pd.DataFrame = field(default_factory=pd.DataFrame)


def filter_genes(frame: pd.DataFrame, symbol_col: str = "gene_symbol") -> tuple[pd.DataFrame, FilterReport]:
    """Drop rows whose symbol is in an excluded category.

    Returns the kept rows and a :class:`FilterReport` naming, for every dropped
    gene, the rule that dropped it. The ``-1`` twin rule uses the symbols of
    ``frame`` itself as the universe.
    """
    if symbol_col not in frame.columns:
        raise KeyError(f"filter_genes: no column {symbol_col!r} (has {list(frame.columns)})")
    if frame[symbol_col].isna().any():
        raise ValueError(f"filter_genes: {int(frame[symbol_col].isna().sum())} null values in {symbol_col!r}")
    symbols = frame[symbol_col].astype(str)
    universe = set(symbols)
    category = symbols.map(lambda s: exclusion_category(s, universe))
    keep = category.isna().to_numpy()
    report = FilterReport(n_in=len(frame), n_out=int(keep.sum()))
    for name in CATEGORIES:
        hit = symbols[category == name]
        report.counts[name] = len(hit)
        report.removed[name] = sorted(set(hit))
    identifying = [c for c in ("rank", symbol_col, "ensembl_id") if c in frame.columns]
    report.dropped = frame.loc[~keep, identifying].assign(rule=category[~keep].to_numpy()).reset_index(drop=True)
    report.dropped["why"] = report.dropped["rule"].map(RULE_DESCRIPTIONS)
    log_loss(f"filter_genes {report.counts}", report.n_in, report.n_out, symbols[~keep])
    return frame[keep].copy(), report


def filter_report(report: FilterReport, n_examples: int = 5) -> pd.DataFrame:
    """Summarise a :class:`FilterReport` as a short table: one row per rule, then totals.

    Columns: ``rule``, ``what_it_removes``, ``n_dropped``, ``examples``. Rules
    that removed nothing are listed too, so the table shows every rule applied.
    """
    rows = [
        (name, RULE_DESCRIPTIONS[name], report.counts[name], ", ".join(report.removed[name][:n_examples]))
        for name in CATEGORIES
    ]
    rows.append(("TOTAL DROPPED", f"of {report.n_in} genes", report.n_in - report.n_out, ""))
    rows.append(("KEPT", "", report.n_out, ""))
    return pd.DataFrame(rows, columns=["rule", "what_it_removes", "n_dropped", "examples"])
