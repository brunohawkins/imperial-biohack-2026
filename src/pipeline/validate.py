"""Submission validator.

    python -m pipeline.validate submission.csv

Exits non-zero if the CSV breaks a hard rule; pathway concentration only warns.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import NamedTuple

import pandas as pd

from pipeline.genefilter import exclusion_category
from pipeline.geneids import is_ensembl_id, load_gene_map, strip_version, to_ensembl
from pipeline.mechanisms import MECHANISMS_PATH
from pipeline.paths import require_file

GENE_COLUMNS = ("gene", "gene_symbol")
N_ROWS = 100
MAX_PER_PATHWAY = 10


class Validation(NamedTuple):
    """Hard failures and soft warnings found in a submission."""

    errors: list[str]
    warnings: list[str]

    @property
    def ok(self) -> bool:
        """True when there are no errors (warnings are allowed)."""
        return not self.errors


def validate_submission(
    path: Path,
    *,
    pathway_lookup: Path = MECHANISMS_PATH,
    pathway_column: str = "mechanism",
    max_per_pathway: int = MAX_PER_PATHWAY,
) -> Validation:
    """Check a submission CSV with ``rank`` and ``gene`` (or ``gene_symbol``), optionally ``ensembl_id``.

    Errors: not exactly 100 rows; ``rank`` not exactly 1..100; duplicate genes
    (after resolving to Ensembl, so two spellings of one gene count); a gene
    that does not resolve to a current Ensembl ID (unknown or ambiguous symbol,
    or an ID HGNC does not list); a gene in an excluded category; an
    ``ensembl_id`` column that disagrees with ``gene``.
    Warnings: a gene given under a non-current symbol; more than
    ``max_per_pathway`` genes in one group of the lookup. The lookup defaults
    to the IBD mechanism table (``pathway_column='mechanism'``); any table with
    ``ensembl_id``, ``gene_symbol`` and a grouping column works, e.g.
    ``opentargets_pathways.csv`` with ``pathway_column='pathway'``.
    """
    errors: list[str] = []
    warnings: list[str] = []
    table = pd.read_csv(require_file(Path(path), "submission CSV"), dtype=str, keep_default_na=False)
    gene_columns = [c for c in GENE_COLUMNS if c in table.columns]
    if "rank" not in table.columns or len(gene_columns) != 1:
        return Validation(
            [f"need a 'rank' column and exactly one of {GENE_COLUMNS}; found {list(table.columns)}"], warnings
        )
    table = table.rename(columns={gene_columns[0]: "gene"})
    if len(table) != N_ROWS:
        errors.append(f"expected exactly {N_ROWS} rows, got {len(table)}")
    ranks = pd.to_numeric(table["rank"], errors="coerce")
    if ranks.isna().any() or sorted(ranks.tolist()) != list(range(1, len(table) + 1)):
        dup = sorted({int(r) for r in ranks[ranks.duplicated()].dropna()})
        gaps = sorted(set(range(1, len(table) + 1)) - {int(r) for r in ranks.dropna()})
        errors.append(
            f"'rank' must be 1..{len(table)} with no gaps or duplicates (duplicated: {dup[:10]}, missing: {gaps[:10]})"
        )
    genes = table["gene"].str.strip()
    if (genes == "").any():
        errors.append(f"{int((genes == '').sum())} empty value(s) in 'gene'")

    gene_map = load_gene_map()
    resolved, report = to_ensembl(genes, min_rate=0.0)
    for gene in [*report.unmapped, *report.unnamed_loci]:
        errors.append(f"gene {gene!r} does not resolve to an Ensembl ID")
    for gene, candidates in report.ambiguous.items():
        errors.append(f"gene {gene!r} is ambiguous: it could be {candidates}")
    for gene, current in {**report.via_previous, **report.via_alias, **report.twin_suffix}.items():
        warnings.append(f"gene {gene!r} is not a current symbol; the approved symbol is {current!r}")
    for gene in genes[genes.map(is_ensembl_id)]:
        if strip_version(gene) not in gene_map.symbol_of:
            errors.append(f"gene {gene!r} is not a current Ensembl gene ID in the HGNC table")

    resolved_ids = pd.Series(resolved, index=table.index, dtype="str")
    for ensembl_id, group in genes[resolved_ids.notna()].groupby(resolved_ids[resolved_ids.notna()]):
        if len(group) > 1:
            errors.append(f"duplicate gene: {group.tolist()} all resolve to {ensembl_id}")
    for gene in sorted(set(genes[genes.duplicated() & resolved_ids.isna() & (genes != "")])):
        errors.append(f"duplicate gene: {gene!r} appears more than once")
    if "ensembl_id" in table.columns:
        for gene, given, found in zip(genes, table["ensembl_id"], resolved_ids, strict=True):
            if pd.notna(found) and given != found:
                errors.append(f"gene {gene!r} resolves to {found} but the 'ensembl_id' column says {given!r}")

    universe = set(genes)
    for gene, ensembl_id in zip(genes, resolved_ids, strict=True):
        approved = gene_map.symbol_of.get(ensembl_id) if pd.notna(ensembl_id) else None
        names = ([] if is_ensembl_id(gene) else [gene]) + ([approved] if approved else [])
        category = next(filter(None, (exclusion_category(name, universe) for name in names)), None)
        if category:
            errors.append(f"gene {gene!r} is in excluded category {category!r}")

    lookup = pd.read_csv(
        require_file(pathway_lookup, "pathway lookup"),
        sep="," if Path(pathway_lookup).suffix == ".csv" else "\t",
        dtype=str,
    )
    absent = [c for c in ("ensembl_id", "gene_symbol", pathway_column) if c not in lookup.columns]
    if absent:
        raise ValueError(f"{pathway_lookup}: missing column(s) {absent}; found {list(lookup.columns)}")
    members = lookup[lookup["ensembl_id"].isin(set(resolved_ids.dropna()))]
    for pathway, group in members.groupby(pathway_column):
        if group["ensembl_id"].nunique() > max_per_pathway:
            genes_in = sorted(group["gene_symbol"].unique())
            warnings.append(
                f"{pathway_column} {pathway!r} has {group['ensembl_id'].nunique()} genes (> {max_per_pathway}): {genes_in}"
            )
    return Validation(errors, warnings)


def main(argv: list[str] | None = None) -> int:
    """CLI entry point; returns the process exit code."""
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        print("usage: python -m pipeline.validate submission.csv", file=sys.stderr)
        return 2
    result = validate_submission(Path(argv[0]))
    for warning in result.warnings:
        print(f"WARNING {warning}")
    for error in result.errors:
        print(f"ERROR   {error}")
    print(
        f"{argv[0]}: {'OK' if result.ok else 'FAILED'} ({len(result.errors)} errors, {len(result.warnings)} warnings)"
    )
    return 0 if result.ok else 1


if __name__ == "__main__":
    sys.exit(main())
