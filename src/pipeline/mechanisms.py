"""IBD disease-mechanism coverage: count the known mechanisms a ranking recovers.

The functional score counts recovered mechanisms, so coverage is reported for
every candidate ranking next to recall@100. The gene -> mechanism table is the
curated ``data/reference/ibd_mechanisms.tsv`` (built by ``src/build_mechanisms.py``).
"""

from __future__ import annotations

from collections.abc import Sequence
from functools import lru_cache
from pathlib import Path

import pandas as pd

from pipeline.geneids import is_ensembl_id, to_ensembl
from pipeline.paths import REFERENCE_DIR, require_file
from pipeline.report import expect, log_loss

MECHANISMS_PATH = REFERENCE_DIR / "ibd_mechanisms.tsv"
MECHANISM_COLUMNS = ["mechanism", "gene_symbol", "ensembl_id", "evidence"]
# The seventeen established mechanisms, under the names the table uses.
CORE_MECHANISMS = (
    "TNF signalling",
    "IL-23 / Th17 axis",
    "IL-1 / inflammasome",
    "IL-6 / gp130 / OSM",
    "Integrin trafficking",
    "JAK / STAT signalling",
    "Innate sensing / autophagy",
    "Epithelial barrier",
    "IL-10 / regulatory tolerance",
    "Monocyte / chemokine recruitment",
    "Neutrophil recruitment",
    "Fibrosis / stromal remodelling",
    "S1P / lymphocyte egress",
    "Eicosanoid / prostaglandin",
    "Oxidative stress",
    "Complement",
    "Epigenetic state maintenance",
)


@lru_cache(maxsize=4)
def load_mechanisms(path: Path = MECHANISMS_PATH) -> pd.DataFrame:
    """Read the gene -> mechanism table (``mechanism``, ``gene_symbol``, ``ensembl_id``, ``evidence``).

    Asserts the columns, that nothing is null or duplicated, and that all
    seventeen :data:`CORE_MECHANISMS` are present under their expected names.
    """
    source = Path(path).name
    table = pd.read_csv(require_file(path, "mechanism table"), sep="\t", dtype=str)
    expect(
        list(table.columns) == MECHANISM_COLUMNS,
        f"{source}: expected columns {MECHANISM_COLUMNS}, found {list(table.columns)}",
    )
    expect(
        bool(table.notna().all().all()),
        f"{source}: null values in column(s) {table.columns[table.isna().any()].tolist()}",
    )
    expect(
        not table.duplicated(["mechanism", "ensembl_id"]).any(), f"{source}: duplicated (mechanism, ensembl_id) rows"
    )
    bad = table.loc[~table["ensembl_id"].map(is_ensembl_id), "ensembl_id"].tolist()
    expect(not bad, f"{source}: 'ensembl_id' values that are not Ensembl gene IDs: {bad[:5]}")
    missing = [m for m in CORE_MECHANISMS if m not in set(table["mechanism"])]
    expect(not missing, f"{source}: core mechanisms missing from column 'mechanism': {missing}")
    return table


def mechanisms_of(ensembl_ids: Sequence[str], path: Path = MECHANISMS_PATH) -> pd.Series:
    """Mechanisms of each gene as one ``'; '``-joined string (``<NA>`` if the gene is in none)."""
    table = load_mechanisms(path)
    joined = table.groupby("ensembl_id")["mechanism"].agg("; ".join)
    return joined.reindex(list(ensembl_ids)).set_axis(list(ensembl_ids))


def coverage(ranked_genes: Sequence[str], top_n: int = 100, path: Path = MECHANISMS_PATH) -> dict[str, object]:
    """Mechanism coverage of the first ``top_n`` genes of a best-first ranking.

    ``ranked_genes`` may be Ensembl IDs or gene symbols (symbols are resolved
    through the HGNC map; anything that does not resolve is logged and counts
    as covering nothing). Returns

    * ``mechanisms_hit`` / ``mechanisms_missed``  mechanism names, table order
    * ``genes_per_mechanism``  ``{mechanism: [gene symbols]}`` for every mechanism
    * ``core_hit`` / ``core_missed``  the same, restricted to the seventeen core mechanisms
    * ``n_genes``, ``n_assigned``  genes considered, and how many sit in any mechanism
    """
    table = load_mechanisms(path)
    genes = [str(g) for g in list(ranked_genes)[:top_n]]
    resolved, report = to_ensembl(genes, min_rate=0.0)
    log_loss(
        "coverage: ranked genes that resolve to an Ensembl ID",
        len(genes),
        report.n_mapped,
        [g for g, e in zip(genes, resolved, strict=True) if e is None],
        "genes",
    )
    top = table[table["ensembl_id"].isin({e for e in resolved if e is not None})]
    names = list(dict.fromkeys(table["mechanism"]))
    per_mechanism = {name: sorted(top.loc[top["mechanism"] == name, "gene_symbol"]) for name in names}
    hit = [name for name in names if per_mechanism[name]]
    return {
        "mechanisms_hit": hit,
        "mechanisms_missed": [name for name in names if not per_mechanism[name]],
        "genes_per_mechanism": per_mechanism,
        "core_hit": [name for name in CORE_MECHANISMS if per_mechanism[name]],
        "core_missed": [name for name in CORE_MECHANISMS if not per_mechanism[name]],
        "n_genes": len(genes),
        "n_assigned": int(top["ensembl_id"].nunique()),
    }


def coverage_table(result: dict[str, object]) -> pd.DataFrame:
    """One row per mechanism from a :func:`coverage` result: ``mechanism``, ``core``, ``n_genes``, ``genes``."""
    per_mechanism: dict[str, list[str]] = result["genes_per_mechanism"]  # type: ignore[assignment]
    rows = [(name, name in CORE_MECHANISMS, len(genes), ", ".join(genes)) for name, genes in per_mechanism.items()]
    table = pd.DataFrame(rows, columns=["mechanism", "core", "n_genes", "genes"])
    return table.sort_values(["n_genes", "mechanism"], ascending=[False, True], ignore_index=True)


def coverage_summary(result: dict[str, object]) -> str:
    """One line for logs and reports, e.g. ``mechanisms 15/24 (core 13/17); missed: ...``."""
    hit, missed = result["mechanisms_hit"], result["mechanisms_missed"]
    core_hit = result["core_hit"]
    total = len(hit) + len(missed)  # type: ignore[arg-type]
    return (
        f"mechanisms {len(hit)}/{total} (core {len(core_hit)}/{len(CORE_MECHANISMS)}) "  # type: ignore[arg-type]
        f"from {result['n_assigned']} of {result['n_genes']} genes; missed: {missed if missed else 'none'}"
    )
