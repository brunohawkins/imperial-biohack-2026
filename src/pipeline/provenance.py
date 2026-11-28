"""Per-gene provenance: one defensible line for every gene in the final list.

    python -m pipeline.provenance outputs/submission.csv     # any candidate top-100

writes ``provenance.tsv``, ``mechanism_coverage.tsv`` and the gene-filter report
next to it and prints the mechanism coverage and a worked example.

``provenance()`` builds the table behind ``outputs/provenance.tsv`` and
``explain(gene)`` writes a paragraph for a single gene across every channel
(the worked example for the write-up). Both read only committed tables and the
channel parquets, so they run offline and without the atlas.
"""

from __future__ import annotations

import argparse
import logging
import sys
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from pipeline import evidence as ev
from pipeline.channels import read_channels
from pipeline.genefilter import filter_genes, filter_report
from pipeline.geneids import to_ensembl, to_symbol
from pipeline.mechanisms import coverage, coverage_summary, coverage_table, mechanisms_of
from pipeline.paths import OUTPUT_DIR, REFERENCE_DIR, SCORES_DIR, require_file
from pipeline.report import expect, log, log_loss

PROVENANCE_PATH = OUTPUT_DIR / "provenance.tsv"
ANNOTATION_PATH = REFERENCE_DIR / "opentargets_target_annotation.csv"
# Loss of function of these genes causes or worsens IBD, so a drug has to
# ACTIVATE them; proposing to block them is a visible error. Same set as
# src/rank_v0.py NEEDS_ACTIVATION (docs/BIOLOGY_PRIMER.md, trap 1).
NEEDS_ACTIVATION = frozenset(
    {
        "IL10",
        "IL10RA",
        "IL10RB",
        "NOD2",
        "XIAP",
        "TNFAIP3",
        "NCF4",
        "NCF2",
        "CYBB",
        "FOXP3",
        "LRBA",
        "CTLA4",
        "IL2RA",
        "ADAM17",
        "TTC7A",
        "EPCAM",
    }
)
FIXED_COLUMNS = ["rank", "gene_symbol", "ensembl_id"]
TRAILING_COLUMNS = ["n_channels_supporting", "mechanism", "cell_type_expressed", "direction", "clinical_stage", "why"]


@dataclass(frozen=True)
class Evidence:
    """Everything known about genes, indexed by Ensembl ID where it is per-gene."""

    channels: dict[str, pd.DataFrame]
    dge: pd.DataFrame  # Full-cohort rows of the authors' DE table
    dge_contrast: str
    genetics: pd.DataFrame
    clinical: pd.DataFrame
    annotation: pd.DataFrame


def load_evidence(
    scores_dir: Path = SCORES_DIR, *, dge: pd.DataFrame | None = None, dge_contrast: str = "cd_inflamed_vs_healthy"
) -> Evidence:
    """Gather the channel parquets in ``scores_dir`` and the committed evidence tables.

    ``dge`` may be passed to reuse an already-loaded DGE frame (the workbook
    takes seconds to read); it must be the frame for ``dge_contrast``.
    """
    dge = ev.load_dge(contrast=dge_contrast, out_dir=None) if dge is None else dge
    annotation = pd.read_csv(require_file(ANNOTATION_PATH, "Open Targets target annotation"))
    for column in ("ensembl_id", "max_clinical_stage"):
        expect(column in annotation.columns, f"{ANNOTATION_PATH.name}: missing column {column!r}")
    expect(annotation["ensembl_id"].is_unique, f"{ANNOTATION_PATH.name}: duplicated 'ensembl_id'")
    return Evidence(
        channels=read_channels(scores_dir),
        dge=dge[(dge["cohort"] == "Full") & dge["ensembl_id"].notna()],
        dge_contrast=dge_contrast,
        genetics=ev.load_genetics(out_dir=None).dropna(subset=["ensembl_id"]),
        clinical=ev.load_clinical_precedence(out_dir=None).dropna(subset=["ensembl_id"]).set_index("ensembl_id"),
        annotation=annotation.set_index("ensembl_id"),
    )


@lru_cache(maxsize=2)
def _default_evidence(scores_dir: Path) -> Evidence:
    return load_evidence(scores_dir)


def direction_of(gene_symbol: str) -> str:
    """``'activate'`` for genes whose loss of function drives disease, else ``'inhibit'``.

    ``'inhibit'`` is the working assumption for every other gene, not evidence:
    check the direction of effect by hand for anything you present.
    """
    return "activate" if gene_symbol in NEEDS_ACTIVATION else "inhibit"


def _facts(ensembl_id: str, evidence: Evidence) -> dict[str, object]:
    """Collect every piece of evidence for one gene."""
    approved = to_symbol([ensembl_id])[0]
    channel_symbols = [
        f.loc[f["ensembl_id"] == ensembl_id, "gene_symbol"].iloc[0]
        for f in evidence.channels.values()
        if (f["ensembl_id"] == ensembl_id).any()
    ]
    symbol = approved or (channel_symbols[0] if channel_symbols else ensembl_id)
    facts: dict[str, object] = {"ensembl_id": ensembl_id, "gene_symbol": symbol, "direction": direction_of(symbol)}

    scores: dict[str, tuple[float, int, int] | None] = {}
    for name, frame in evidence.channels.items():
        hit = frame["ensembl_id"] == ensembl_id
        if hit.any():
            score = float(frame.loc[hit, "score"].iloc[0])
            scores[name] = (score, int((frame["score"] > score).sum()) + 1, len(frame))
        else:
            scores[name] = None
    facts["channels"] = scores
    facts["n_channels_supporting"] = sum(1 for s in scores.values() if s is not None and s[0] > 0)

    mechanism = mechanisms_of([ensembl_id]).iloc[0]
    facts["mechanism"] = mechanism if isinstance(mechanism, str) else None

    de = evidence.dge[evidence.dge["ensembl_id"] == ensembl_id]
    facts["de"] = None
    if len(de):
        strongest = de.loc[de["qvalue_bh_allcelltypes"].idxmin()]
        facts["de"] = {
            "n_cell_types": int(de["label"].nunique()),
            "strongest": str(strongest["label"]),
            "log2fc": float(strongest["log2fc"]),
            "q": float(strongest["qvalue_bh_allcelltypes"]),
            "most_expressed": str(de.loc[de["mean_counts"].idxmax(), "label"]),
        }

    genetics = evidence.genetics[evidence.genetics["ensembl_id"] == ensembl_id]
    facts["genetics"] = None
    if len(genetics):
        best = genetics.loc[genetics["max_pph4"].idxmax()]
        facts["genetics"] = {
            "pph4": float(best["max_pph4"]),
            "trait": str(best["gwas_trait"]),
            "monogenic": bool(genetics["monogenic"].any()),
        }

    facts["clinical"] = None
    if ensembl_id in evidence.clinical.index:
        row = evidence.clinical.loc[ensembl_id]
        note = row["note"] if isinstance(row["note"], str) else ""
        facts["clinical"] = {"tier": int(row["tier"]), "note": note}
    stage = evidence.annotation["max_clinical_stage"].get(ensembl_id, np.nan)
    facts["ot_stage"] = None if pd.isna(stage) else float(stage)
    return facts


def _clinical_stage(facts: dict[str, object]) -> str | None:
    if facts["clinical"]:
        return f"IBD clinical precedence tier {facts['clinical']['tier']}"  # type: ignore[index]
    if facts["ot_stage"] is not None:
        return f"Open Targets max clinical stage {facts['ot_stage']:g} (any indication)"
    return None


def _clauses(facts: dict[str, object], contrast: str) -> list[str]:
    """Evidence clauses shared by the one-line ``why`` and the ``explain`` paragraph."""
    clauses = []
    clinical, genetics, de = facts["clinical"], facts["genetics"], facts["de"]
    if clinical:
        note = f" ({clinical['note']})" if clinical["note"] else ""  # type: ignore[index]
        clauses.append(f"IBD clinical precedence tier {clinical['tier']}{note}")  # type: ignore[index]
    elif facts["ot_stage"] is not None:
        clauses.append(f"in the clinic for another indication (Open Targets max stage {facts['ot_stage']:g})")
    if genetics:
        monogenic = ", monogenic IBD gene" if genetics["monogenic"] else ""  # type: ignore[index]
        clauses.append(
            f"colocalises with an IBD GWAS locus (PPH4 {genetics['pph4']:.2f}, {genetics['trait']}){monogenic}"
        )  # type: ignore[index]
    if de:
        clauses.append(
            f"differentially expressed in {de['n_cell_types']} cell type(s) ({contrast.replace('_', ' ')}), "  # type: ignore[index]
            f"strongest in {de['strongest']} (log2FC {de['log2fc']:+.2f}, q={de['q']:.1e})"  # type: ignore[index]
        )
    if not clauses:
        clauses.append("no clinical, genetic or differential-expression evidence in the committed tables")
    clauses.append(f"mechanism: {facts['mechanism']}" if facts["mechanism"] else "no curated mechanism")
    if facts["direction"] == "activate":
        clauses.append("ACTIVATE, do not inhibit: loss of function causes disease")
    return clauses


def provenance(ranking: pd.DataFrame, evidence: Evidence, top_n: int = 100) -> pd.DataFrame:
    """One row of provenance for each of the ``top_n`` genes of ``ranking``.

    ``ranking`` needs ``ensembl_id`` and ``rank``. Columns: ``rank``,
    ``gene_symbol``, ``ensembl_id``, one ``score_<channel>`` per channel (empty
    where the channel does not score the gene), ``n_channels_supporting``
    (channels scoring it above zero), ``mechanism``, ``cell_type_expressed``
    (the cell type where it is most expressed among those in which it is
    differentially expressed; empty if it is DE nowhere), ``direction``
    (inhibit / activate), ``clinical_stage`` and a free-text ``why``.
    """
    for column in ("ensembl_id", "rank"):
        if column not in ranking.columns:
            raise KeyError(f"provenance: ranking has no column {column!r} (has {list(ranking.columns)})")
    expect(ranking["ensembl_id"].is_unique, "provenance: duplicated 'ensembl_id' in ranking")
    top = ranking.nsmallest(top_n, "rank")
    rows = []
    for rank, ensembl_id in zip(top["rank"], top["ensembl_id"], strict=True):
        facts = _facts(ensembl_id, evidence)
        row: dict[str, object] = {"rank": int(rank), "gene_symbol": facts["gene_symbol"], "ensembl_id": ensembl_id}
        for name, score in facts["channels"].items():  # type: ignore[union-attr]
            row[f"score_{name}"] = score[0] if score else np.nan
        row["n_channels_supporting"] = facts["n_channels_supporting"]
        row["mechanism"] = facts["mechanism"]
        row["cell_type_expressed"] = facts["de"]["most_expressed"] if facts["de"] else None  # type: ignore[index]
        row["direction"] = facts["direction"]
        row["clinical_stage"] = _clinical_stage(facts)
        row["why"] = "; ".join(_clauses(facts, evidence.dge_contrast))
        rows.append(row)
    table = pd.DataFrame(rows)
    channel_columns = [f"score_{name}" for name in evidence.channels]
    table = table[[*FIXED_COLUMNS, *channel_columns, *TRAILING_COLUMNS]]
    activate = table.loc[table["direction"] == "activate", "gene_symbol"].tolist()
    log.info("provenance: %d genes; %d need activation, not inhibition: %s", len(table), len(activate), activate)
    return table


def write_provenance(table: pd.DataFrame, path: Path = PROVENANCE_PATH) -> Path:
    """Write the provenance table as TSV (empty cell = no evidence of that kind)."""
    missing = [c for c in [*FIXED_COLUMNS, *TRAILING_COLUMNS] if c not in table.columns]
    expect(not missing, f"write_provenance: table lacks column(s) {missing}")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, sep="\t", index=False)
    return Path(path)


def explain(gene: str, evidence: Evidence | None = None, *, scores_dir: Path = SCORES_DIR) -> str:
    """Write a paragraph justifying one gene across every channel.

    ``gene`` is a symbol (current, previous or alias) or an Ensembl ID. Without
    ``evidence`` the channels are read from ``scores_dir`` and the committed
    tables are loaded (cached after the first call).
    """
    ids, report = to_ensembl([gene], min_rate=0.0)
    if ids[0] is None:
        raise ValueError(
            f"explain: {gene!r} does not resolve to one Ensembl gene (ambiguous: {report.ambiguous.get(gene)})"
        )
    evidence = _default_evidence(Path(scores_dir)) if evidence is None else evidence
    facts = _facts(ids[0], evidence)
    scored = []
    for name, score in facts["channels"].items():  # type: ignore[union-attr]
        scored.append(f"{name} {score[0]:.3g} (rank {score[1]} of {score[2]})" if score else f"{name} not scored")
    direction = (
        "A drug would have to ACTIVATE it: loss of function causes disease, so blocking it would be an error."
        if facts["direction"] == "activate"
        else "Proposed direction: inhibit (the working assumption; no loss-of-function flag)."
    )
    expressed = (
        f" Among the cell types where it responds, it is most expressed in {facts['de']['most_expressed']}."
        if facts["de"]
        else ""
    )  # type: ignore[index]
    evidence_text = "; ".join(
        _clauses(facts, evidence.dge_contrast)[:-1]
        if facts["direction"] == "activate"
        else _clauses(facts, evidence.dge_contrast)
    )
    return (
        f"{facts['gene_symbol']} ({facts['ensembl_id']}): {evidence_text}.{expressed} "
        f"Channel scores: {'; '.join(scored)}; {facts['n_channels_supporting']} of {len(scored)} channels support it. {direction}"
    )


def describe_candidate(
    submission: Path, scores_dir: Path = SCORES_DIR, out_dir: Path = OUTPUT_DIR
) -> dict[str, object]:
    """Everything the write-up needs for one candidate list, written into ``out_dir``.

    ``submission`` is a CSV with ``rank`` and ``gene`` (or ``gene_symbol``).
    Writes ``provenance.tsv``, ``mechanism_coverage.tsv``, ``filter_report.tsv``
    and ``filter_dropped.tsv`` (the filter applied to every gene scored by any
    channel in ``scores_dir``). Returns the tables and the coverage result.
    """
    table = pd.read_csv(require_file(Path(submission), "candidate CSV"), dtype=str)
    gene_columns = [c for c in ("gene", "gene_symbol") if c in table.columns]
    expect(
        "rank" in table.columns and len(gene_columns) == 1,
        f"{submission}: need 'rank' and one of 'gene'/'gene_symbol', found {list(table.columns)}",
    )
    genes = table[gene_columns[0]].astype(str).str.strip()
    ids, _ = to_ensembl(genes, min_rate=0.0)
    ranking = pd.DataFrame({"ensembl_id": ids, "rank": pd.to_numeric(table["rank"], errors="raise")})
    resolved = ranking.dropna(subset=["ensembl_id"]).drop_duplicates("ensembl_id")
    log_loss(
        f"{Path(submission).name}: genes that resolve to a distinct Ensembl ID",
        len(ranking),
        len(resolved),
        genes[ranking["ensembl_id"].isna()],
        "genes",
    )

    evidence = load_evidence(Path(scores_dir))
    out_dir = Path(out_dir)
    result: dict[str, object] = {"provenance": provenance(resolved, evidence, top_n=len(resolved))}
    write_provenance(result["provenance"], out_dir / "provenance.tsv")  # type: ignore[arg-type]
    result["coverage"] = coverage(resolved.sort_values("rank")["ensembl_id"], top_n=len(resolved))
    coverage_table(result["coverage"]).to_csv(out_dir / "mechanism_coverage.tsv", sep="\t", index=False)  # type: ignore[arg-type]
    scored = pd.concat(evidence.channels.values()).drop_duplicates("ensembl_id")[["ensembl_id", "gene_symbol"]]
    _, filtered = filter_genes(scored)
    result["n_scored"] = filtered.n_in
    result["filter_report"] = filter_report(filtered)
    result["filter_report"].to_csv(out_dir / "filter_report.tsv", sep="\t", index=False)  # type: ignore[union-attr]
    filtered.dropped.to_csv(out_dir / "filter_dropped.tsv", sep="\t", index=False)
    result["worked_example"] = explain(resolved.sort_values("rank")["ensembl_id"].iloc[0], evidence)
    return result


def main(argv: list[str] | None = None) -> int:
    """CLI: provenance, mechanism coverage and filter report for a candidate CSV."""
    parser = argparse.ArgumentParser(
        description="Provenance, mechanism coverage and gene-filter report for a candidate list."
    )
    parser.add_argument("submission", type=Path, help="CSV with rank and gene (or gene_symbol)")
    parser.add_argument(
        "--scores-dir", type=Path, default=SCORES_DIR, help="channel parquets (default: outputs/scores)"
    )
    parser.add_argument("--out-dir", type=Path, default=OUTPUT_DIR, help="where to write the tables (default: outputs)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.WARNING, format="%(levelname)-7s %(message)s")
    result = describe_candidate(args.submission, args.scores_dir, args.out_dir)
    table: pd.DataFrame = result["provenance"]  # type: ignore[assignment]
    print(f"{args.submission}: {len(table)} genes")
    print(coverage_summary(result["coverage"]))  # type: ignore[arg-type]
    print(f"need ACTIVATION, not inhibition: {table.loc[table['direction'] == 'activate', 'gene_symbol'].tolist()}")
    print(f"\ngene filter over the {result['n_scored']} genes scored by any channel:")
    print(result["filter_report"].to_string(index=False))  # type: ignore[union-attr]
    print(f"\nworked example:\n{result['worked_example']}")
    print(f"\nwrote provenance.tsv, mechanism_coverage.tsv, filter_report.tsv, filter_dropped.tsv to {args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
