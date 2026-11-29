"""Gene identifier harmonisation: gene symbols -> Ensembl gene IDs, fully offline.

The mapping table ``data/reference/hgnc_gene_map.tsv`` is a slimmed copy of the
pinned HGNC release (see ``scripts/build_gene_map.py``); nothing here touches
the network. Ensembl IDs are the canonical key of the whole pipeline.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from pipeline.paths import REFERENCE_DIR, require_file
from pipeline.report import log, log_loss

HGNC_RELEASE = "2026-10-06"
GENE_MAP_PATH = REFERENCE_DIR / "hgnc_gene_map.tsv"
MIN_MAPPING_RATE = 0.90
ENSEMBL_RE = re.compile(r"^(ENSG\d{11})(\.\d+)?$")
# scanpy's var_names_make_unique() suffix on a symbol shared by two Ensembl genes
TWIN_SUFFIX = "-1"
# Clone-based names (AC000003.2, RP11-34P13.7) are loci that never had a gene
# symbol. They are reported separately and do not count against MIN_MAPPING_RATE.
UNNAMED_LOCUS_RE = re.compile(r"\.\d+$")
ENSEMBL_VAR_COLUMNS = ("gene_ids", "ensembl_id", "ensembl_gene_id")
SYMBOL_VAR_COLUMNS = ("gene_symbol", "gene_symbols", "feature_name")


class MappingRateError(ValueError):
    """Raised when fewer than the required fraction of symbols map to Ensembl."""


@dataclass
class MappingReport:
    """What happened to every input symbol in :func:`to_ensembl`."""

    n_input: int
    n_mapped: int
    unmapped: list[str] = field(default_factory=list)
    unnamed_loci: list[str] = field(default_factory=list)
    ambiguous: dict[str, list[str]] = field(default_factory=dict)
    via_previous: dict[str, str] = field(default_factory=dict)
    via_alias: dict[str, str] = field(default_factory=dict)
    twin_suffix: dict[str, str] = field(default_factory=dict)
    collisions: dict[str, list[str]] = field(default_factory=dict)

    @property
    def rate(self) -> float:
        """Fraction of gene symbols mapped to exactly one Ensembl ID.

        Unmapped clone-based loci (``unnamed_loci``) are excluded from the
        denominator: they are not symbols. ``raw_rate`` counts them.
        """
        n_symbols = self.n_input - len(self.unnamed_loci)
        return self.n_mapped / n_symbols if n_symbols else 1.0

    @property
    def raw_rate(self) -> float:
        """Fraction of *all* inputs that mapped, unnamed clone loci included."""
        return self.n_mapped / self.n_input if self.n_input else 1.0

    def summary(self) -> str:
        """One-line human-readable summary."""
        return (
            f"{self.n_mapped}/{self.n_input} mapped ({self.rate:.1%} of symbols, {self.raw_rate:.1%} of all inputs); "
            f"{len(self.unmapped)} unmapped symbols, {len(self.unnamed_loci)} unnamed clone loci, "
            f"{len(self.ambiguous)} ambiguous, "
            f"{len(self.via_previous)} via previous symbol, {len(self.via_alias)} via alias, "
            f"{len(self.twin_suffix)} '{TWIN_SUFFIX}' twins, {len(self.collisions)} Ensembl IDs hit more than once"
        )


@dataclass(frozen=True)
class GeneMap:
    """Lookup dictionaries derived from the committed HGNC table."""

    current: dict[str, str]  # approved symbol -> Ensembl ID ('' if HGNC has none)
    previous: dict[str, tuple[str, ...]]  # previous symbol -> approved symbols
    alias: dict[str, tuple[str, ...]]  # alias symbol -> approved symbols
    symbol_of: dict[str, str]  # Ensembl ID -> approved symbol
    locus_group: dict[str, str]  # approved symbol -> HGNC locus group


def _multi(table: pd.DataFrame, column: str) -> dict[str, tuple[str, ...]]:
    pairs = table.loc[table[column] != "", ["symbol", column]]
    pairs = pairs.assign(key=pairs[column].str.split("|")).explode("key")
    return {key: tuple(sorted(set(group))) for key, group in pairs.groupby("key")["symbol"]}


@lru_cache(maxsize=4)
def load_gene_map(path: Path = GENE_MAP_PATH) -> GeneMap:
    """Load the committed symbol <-> Ensembl table (cached)."""
    table = pd.read_csv(require_file(path, "HGNC gene map"), sep="\t", dtype=str, keep_default_na=False)
    expected = {"symbol", "ensembl_gene_id", "locus_group", "prev_symbol", "alias_symbol"}
    if not expected <= set(table.columns):
        raise ValueError(f"{path}: missing columns {sorted(expected - set(table.columns))}")
    if not table["symbol"].is_unique:
        raise ValueError(f"{path}: column 'symbol' has duplicated approved symbols")
    with_id = table[table["ensembl_gene_id"] != ""]
    return GeneMap(
        current=dict(zip(table["symbol"], table["ensembl_gene_id"], strict=True)),
        previous=_multi(with_id, "prev_symbol"),
        alias=_multi(with_id, "alias_symbol"),
        # three Ensembl IDs carry two approved symbols in HGNC; keep the first alphabetically
        symbol_of=dict(zip(with_id["ensembl_gene_id"][::-1], with_id["symbol"][::-1], strict=True)),
        locus_group=dict(zip(table["symbol"], table["locus_group"], strict=True)),
    )


def is_ensembl_id(value: str) -> bool:
    """Return True if ``value`` looks like an Ensembl gene ID (optionally versioned)."""
    return bool(ENSEMBL_RE.match(str(value)))


def strip_version(ensembl_id: str) -> str:
    """``ENSG00000123456.7`` -> ``ENSG00000123456``."""
    match = ENSEMBL_RE.match(ensembl_id)
    if not match:
        raise ValueError(f"not an Ensembl gene ID: {ensembl_id!r}")
    return match.group(1)


def _resolve(symbol: str, gmap: GeneMap) -> tuple[str | None, str, tuple[str, ...]]:
    """Resolve one symbol -> (ensembl_id | None, how, candidate approved symbols)."""
    if is_ensembl_id(symbol):
        return strip_version(symbol), "ensembl", ()
    if gmap.current.get(symbol):
        return gmap.current[symbol], "current", (symbol,)
    for how, table in (("previous", gmap.previous), ("alias", gmap.alias)):
        candidates = table.get(symbol, ())
        if len(candidates) == 1:
            return gmap.current[candidates[0]], how, candidates
        if len(candidates) > 1:
            return None, "ambiguous", candidates
    return None, "unmapped", ()


def to_ensembl(
    symbols: Iterable[str],
    *,
    min_rate: float = MIN_MAPPING_RATE,
    gene_map_path: Path = GENE_MAP_PATH,
) -> tuple[list[str | None], MappingReport]:
    """Map gene symbols to Ensembl gene IDs using the committed HGNC table.

    Resolution order per symbol: already an Ensembl ID (version stripped) >
    current approved symbol > previous (withdrawn) symbol > alias. A previous or
    alias symbol that points at more than one gene is *ambiguous* and is not
    mapped. A symbol ending in ``-1`` that does not resolve on its own but whose
    base does is treated as a make-unique twin of the base (``RGS5-1`` -> RGS5).

    Returns the Ensembl IDs aligned with the input (``None`` where unmapped or
    ambiguous) and a :class:`MappingReport`. Raises :class:`MappingRateError`
    when the mapped fraction of gene symbols is below ``min_rate``. Unmapped
    clone-based loci (names ending ``.<n>``) are listed in
    ``report.unnamed_loci`` and left out of that fraction.
    """
    gmap = load_gene_map(gene_map_path)
    symbols = [str(s).strip() for s in symbols]
    out: list[str | None] = []
    report = MappingReport(n_input=len(symbols), n_mapped=0)
    for symbol in symbols:
        ensembl_id, how, candidates = _resolve(symbol, gmap)
        if how == "unmapped" and symbol.endswith(TWIN_SUFFIX):
            base = symbol[: -len(TWIN_SUFFIX)]
            ensembl_id, base_how, candidates = _resolve(base, gmap)
            how = "twin" if ensembl_id else base_how
        if how == "twin":
            report.twin_suffix[symbol] = candidates[0] if candidates else base
        elif how == "previous":
            report.via_previous[symbol] = candidates[0]
        elif how == "alias":
            report.via_alias[symbol] = candidates[0]
        elif how == "ambiguous":
            report.ambiguous[symbol] = list(candidates)
        elif how == "unmapped":
            (report.unnamed_loci if UNNAMED_LOCUS_RE.search(symbol) else report.unmapped).append(symbol)
        out.append(ensembl_id)
    report.n_mapped = sum(e is not None for e in out)
    hits: dict[str, list[str]] = {}
    for symbol, ensembl_id in zip(symbols, out, strict=True):
        if ensembl_id is not None:
            hits.setdefault(ensembl_id, []).append(symbol)
    report.collisions = {e: s for e, s in hits.items() if len(set(s)) > 1}
    clean = not (report.unmapped or report.ambiguous or report.unnamed_loci or report.collisions)
    log.log(10 if clean else 20, "to_ensembl: %s", report.summary())
    if report.rate < min_rate:
        raise MappingRateError(
            f"only {report.rate:.1%} of gene symbols mapped to Ensembl (minimum {min_rate:.0%}; "
            f"{report.n_mapped} of {report.n_input} inputs, {len(report.unnamed_loci)} unnamed clone loci not counted); "
            f"{len(report.unmapped)} unmapped e.g. {report.unmapped[:10]}, "
            f"{len(report.ambiguous)} ambiguous e.g. {list(report.ambiguous)[:10]}"
        )
    return out, report


def to_symbol(ensembl_ids: Iterable[str], *, gene_map_path: Path = GENE_MAP_PATH) -> list[str | None]:
    """Approved HGNC symbol for each Ensembl ID (``None`` if HGNC has no symbol for it)."""
    symbol_of = load_gene_map(gene_map_path).symbol_of
    return [symbol_of.get(strip_version(e)) for e in ensembl_ids]


class Harmonised(dict):
    """``dict[str, AnnData]`` on Ensembl IDs, plus what the harmonisation did.

    ``intersections[(a, b)]`` is the number of Ensembl IDs shared by datasets
    ``a`` and ``b``; ``reports[name]`` is the :class:`MappingReport` for datasets
    that needed symbol mapping (``None`` for datasets that already carry IDs).
    """

    intersections: dict[tuple[str, str], int]
    reports: dict[str, MappingReport | None]


def _sum_columns(matrix: sp.spmatrix | np.ndarray, groups: np.ndarray, n_groups: int) -> sp.csr_matrix:
    """Sum the columns of ``matrix`` that share a group code (genes that collide on one ID)."""
    n_cols = matrix.shape[1]
    collapse = sp.csr_matrix(
        (np.ones(n_cols, dtype=matrix.dtype), (np.arange(n_cols), groups)), shape=(n_cols, n_groups)
    )
    return sp.csr_matrix(sp.csr_matrix(matrix) @ collapse)


def _refresh_retired_ids(name: str, ensembl: list[str], symbols: list[str]) -> list[str]:
    """Bring Ensembl IDs that HGNC no longer lists up to the current ID of the same symbol.

    An atlas annotated years ago carries a few retired IDs (IBDverse: SOD2 is
    ENSG00000112096, today ENSG00000291237), which would never join to evidence
    keyed on current IDs. An ID is replaced only if HGNC does not know it, the
    gene's own symbol resolves to exactly one current ID, and no other gene in
    the dataset already uses or claims that ID. Every replacement is logged.
    """
    gmap = load_gene_map()
    taken = set(ensembl)
    proposals = {}
    for position, (ensembl_id, symbol) in enumerate(zip(ensembl, symbols, strict=True)):
        if ensembl_id not in gmap.symbol_of:
            current, how, _ = _resolve(symbol, gmap)
            if how in ("current", "previous") and current not in taken:  # aliases are too loose to re-identify a gene
                proposals[position] = current
    claims = pd.Series(proposals).value_counts() if proposals else pd.Series(dtype=int)
    refreshed = list(ensembl)
    examples = []
    for position, current in proposals.items():
        if claims[current] == 1:
            examples.append(f"{symbols[position]} {ensembl[position]} -> {current}")
            refreshed[position] = current
    log.info(
        "harmonise[%s]: %d retired Ensembl IDs replaced by the current ID of the same symbol%s",
        name,
        len(examples),
        f", e.g. {examples[:8]}" if examples else "",
    )
    return refreshed


def _harmonise_one(name: str, adata: ad.AnnData, min_rate: float) -> tuple[ad.AnnData, MappingReport | None]:
    index = pd.Index(adata.var_names.astype(str))
    ensembl_cols = [c for c in ENSEMBL_VAR_COLUMNS if c in adata.var.columns]
    report: MappingReport | None = None
    if all(is_ensembl_id(v) for v in index):
        source = "var index"
        ensembl = [strip_version(v) for v in index]
        symbol_cols = [c for c in SYMBOL_VAR_COLUMNS if c in adata.var.columns]
        if symbol_cols:
            symbols = adata.var[symbol_cols[0]].astype(str).tolist()
        else:
            symbols = [s if s is not None else e for s, e in zip(to_symbol(ensembl), ensembl, strict=True)]
    elif ensembl_cols:
        source = f"var[{ensembl_cols[0]!r}]"
        raw = adata.var[ensembl_cols[0]].astype(str).tolist()
        bad = [v for v in raw if not is_ensembl_id(v)]
        if bad:
            raise ValueError(f"{name}: var[{ensembl_cols[0]!r}] has {len(bad)} non-Ensembl values, e.g. {bad[:5]}")
        ensembl, symbols = [strip_version(v) for v in raw], index.tolist()
    else:
        source = "symbols via HGNC"
        mapped, report = to_ensembl(index, min_rate=min_rate)
        ensembl, symbols = mapped, index.tolist()  # type: ignore[assignment]

    source_ids = [strip_version(v) if is_ensembl_id(v) else v for v in (index if report else ensembl)]
    if report is None:
        ensembl = _refresh_retired_ids(name, ensembl, symbols)
    keep = np.array([e is not None for e in ensembl])
    log_loss(
        f"harmonise[{name}] genes with an Ensembl ID ({source})", len(index), int(keep.sum()), index[~keep], "genes"
    )
    kept_ids = pd.Series([e for e in ensembl if e is not None], dtype=str)
    kept_symbols = pd.Series(symbols, dtype=str)[keep].reset_index(drop=True)
    codes, unique_ids = pd.factorize(kept_ids)
    matrix = adata.X[:, keep] if not keep.all() else adata.X
    if len(unique_ids) < len(kept_ids):
        if report is None:
            dup = kept_ids[kept_ids.duplicated()].tolist()
            raise ValueError(f"{name}: {source} has duplicated Ensembl IDs, e.g. {dup[:5]}")
        log_loss(
            f"harmonise[{name}] columns after summing symbols that share an Ensembl ID",
            len(kept_ids),
            len(unique_ids),
            unit="genes",
        )
        matrix = _sum_columns(matrix, codes, len(unique_ids))
    kept_sources = pd.Series(source_ids, dtype=str)[keep].reset_index(drop=True)
    var = pd.DataFrame(
        {
            "gene_symbol": kept_symbols.groupby(codes).first().to_numpy(),
            "source_id": kept_sources.groupby(codes).first().to_numpy(),
        },
        index=pd.Index(unique_ids, name="ensembl_id"),
    )
    out = ad.AnnData(X=matrix, obs=adata.obs.copy(), var=var)
    out.uns["harmonise"] = {"dataset": name, "id_source": source, "n_genes_in": len(index), "n_genes_out": out.n_vars}
    return out, report


def harmonise(adatas: dict[str, ad.AnnData], *, min_rate: float = MIN_MAPPING_RATE) -> Harmonised:
    """Put every dataset on current Ensembl gene IDs (``var_names``).

    ``var['gene_symbol']`` keeps the dataset's own symbol and ``var['source_id']``
    its original identifier (the atlas's Ensembl ID, or the symbol for Smillie).

    IDs come from the var index if it already holds Ensembl IDs (Garrido), else
    from an Ensembl column in ``.var`` (IBDverse ``gene_ids``), else from
    :func:`to_ensembl` on the symbols (Smillie). Genes that cannot be mapped are
    dropped and logged; symbols that collapse onto one ID have their counts
    summed; IDs retired since the atlas was annotated are refreshed (see
    ``_refresh_retired_ids``). The datasets are **not** integrated: each keeps
    its own matrix.

    Returns a :class:`Harmonised` dict; its ``intersections`` attribute holds the
    number of shared Ensembl IDs for each pair of datasets.
    """
    out = Harmonised()
    out.reports, out.intersections = {}, {}
    for name, adata in adatas.items():
        out[name], out.reports[name] = _harmonise_one(name, adata, min_rate)
    for a, b in combinations(out, 2):
        shared = len(out[a].var_names.intersection(out[b].var_names))
        out.intersections[(a, b)] = shared
        log.info(
            "harmonise: %s (%d genes) and %s (%d genes) share %d Ensembl IDs",
            a,
            out[a].n_vars,
            b,
            out[b].n_vars,
            shared,
        )
    return out


def ensembl_frame(symbols: Sequence[str], *, source: str, min_rate: float = MIN_MAPPING_RATE) -> pd.DataFrame:
    """Two-column frame (``gene_symbol``, ``ensembl_id``) for unique ``symbols``, losses logged.

    ``ensembl_id`` is ``<NA>`` where the symbol is unmapped or ambiguous; callers
    decide whether to drop those rows. ``source`` names the table in log lines.
    """
    unique = list(dict.fromkeys(str(s) for s in symbols))
    mapped, report = to_ensembl(unique, min_rate=min_rate)
    lost = [*report.unmapped, *report.ambiguous, *report.unnamed_loci]
    log_loss(f"{source}: symbols with an Ensembl ID", len(unique), report.n_mapped, lost, "symbols")
    return pd.DataFrame({"gene_symbol": unique, "ensembl_id": pd.Series(mapped, dtype="str")})
