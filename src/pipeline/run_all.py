"""End-to-end smoke run on synthetic fixtures (``make all``): offline, no real atlas.

Fixtures -> harmonise -> evidence loaders -> signature scores -> pseudobulk ->
channels -> fusion -> gene filter (with its report) -> top-100 CSV -> validation
-> mechanism coverage -> per-gene provenance -> benchmark with three nulls ->
cross-dataset replication. Everything lands in ``outputs/smoke/`` (channels in
``outputs/smoke/scores/``), never in ``outputs/scores/``.

The numbers it prints come from planted fixture signal and mean nothing; the
point is that every stage runs and hands the next one what it expects.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from pipeline import evidence
from pipeline.benchmark import NULLS, evaluate, expression_stats, load_gold_standards
from pipeline.channels import read_channels, write_channel
from pipeline.fixtures import build_fixtures
from pipeline.fuse import fuse
from pipeline.genefilter import FilterReport, filter_genes, filter_report
from pipeline.geneids import harmonise, to_ensembl, to_symbol
from pipeline.mechanisms import coverage, coverage_summary, coverage_table
from pipeline.paths import ATLAS_PATHS, FIXTURE_DIR, OUTPUT_DIR, SMOKE_DIR
from pipeline.provenance import explain, load_evidence, provenance, write_provenance
from pipeline.pseudobulk import DEFAULT_GROUP_KEYS, Pseudobulk, pseudobulk
from pipeline.replication import Contrast, check_replication, differential_expression
from pipeline.report import expect, log, log_loss
from pipeline.signatures import load_signatures, score_signatures
from pipeline.validate import validate_submission

PRIMARY_CONTRAST = Contrast(column="condition", case="CD_inflamed", control="Healthy", donor="individual_id")
REFERENCE_CONTRAST = Contrast(column="Health", case="Inflamed", control="Healthy", donor="Subject")
# Channels built from the gold standards themselves: fusing them and then
# benchmarking against those same lists would be circular.
GOLD_DERIVED_CHANNELS = ("clinical_precedence", "pinnacle")
FUSION_WEIGHTS = {"atlas_de": 1.0, "dge": 1.0, "genetics": 1.0, "replicability": 1.0}
# A gene without evidence in a channel ranks last there. Explicit, and yours to change.
MISSING_POLICY = "worst"


def atlas_de_channel(
    pb: Pseudobulk, symbols: pd.Series, contrast: Contrast = PRIMARY_CONTRAST
) -> tuple[pd.DataFrame, pd.Series]:
    """Data-driven channel from the primary atlas: ``-log10(p)`` of the donor-level contrast.

    Returns the channel frame and the direction (sign of log2 fold change) per
    Ensembl ID, which the replication check needs.
    """
    de = differential_expression(pb, contrast)
    tested = de.dropna(subset=["pvalue"])
    log_loss("atlas_de: genes with a testable contrast", len(de), len(tested), unit="genes")
    channel = pd.DataFrame(
        {
            "ensembl_id": tested.index.to_numpy(),
            "gene_symbol": symbols.reindex(tested.index).to_numpy(),
            "score": -np.log10(np.clip(tested["pvalue"].to_numpy(), 1e-300, None)),
        }
    )
    return channel, np.sign(tested["log2fc"]).rename("direction")


def ranked_candidates(channels: dict[str, pd.DataFrame]) -> tuple[pd.DataFrame, FilterReport]:
    """Fuse the non-gold channels and drop excluded-category genes; re-number ``rank``."""
    fused = fuse({name: channels[name] for name in FUSION_WEIGHTS}, FUSION_WEIGHTS, missing=MISSING_POLICY)
    kept, report = filter_genes(fused)
    return kept.assign(rank=np.arange(1, len(kept) + 1)).reset_index(drop=True), report


def default_out_dir() -> Path:
    """Return ``outputs/`` only when every atlas path is a real file; fixture-derived runs go to ``outputs/smoke/``."""
    return SMOKE_DIR if any(path.parent == FIXTURE_DIR for path in ATLAS_PATHS.values()) else OUTPUT_DIR


def main(out_dir: Path | None = None, fixture_dir: Path = FIXTURE_DIR, n_null: int = 100, n_boot: int = 1000) -> int:
    """Run the whole scaffold end to end; returns 0 on success."""
    out_dir = default_out_dir() if out_dir is None else Path(out_dir)
    scores_dir = out_dir / "scores"
    out_dir.mkdir(parents=True, exist_ok=True)

    log.info("== 1. fixtures")
    built = build_fixtures(fixture_dir) if any(path.parent == FIXTURE_DIR for path in ATLAS_PATHS.values()) else {}
    paths = {name: (built[name] if path.parent == FIXTURE_DIR else path) for name, path in ATLAS_PATHS.items()}
    log.info("atlases: %s -> writing to %s", {name: str(path) for name, path in paths.items()}, out_dir)
    atlases = harmonise({name: ad.read_h5ad(path) for name, path in paths.items()})
    expect(len(atlases.intersections) == 3, "harmonise: expected three pairwise intersections")

    log.info("== 2. evidence loaders")
    dge = evidence.load_dge(out_dir=scores_dir)
    evidence.load_replicability(dge=dge, out_dir=scores_dir)
    evidence.load_genetics(out_dir=scores_dir)
    evidence.load_celltype_variance()
    evidence.load_clinical_precedence(out_dir=scores_dir)
    evidence.load_pinnacle(out_dir=scores_dir)

    log.info("== 3. signature scores")
    signatures = {}
    for name, symbols in load_signatures().items():
        ids, _ = to_ensembl(symbols, min_rate=1.0)
        signatures[name] = [i for i in ids if i is not None]
    for name, adata in atlases.items():
        scores = score_signatures(adata, signatures)
        scores.to_csv(out_dir / f"signature_scores_{name}.csv", index_label="cell")
        log.info("signature scores for %s: %d cells x %d signatures", name, *scores.shape)

    log.info("== 4. pseudobulk and the atlas-derived channel")
    bulks = {name: pseudobulk(adata, DEFAULT_GROUP_KEYS[name]) for name, adata in atlases.items()}
    symbols = atlases["ibdverse"].var["gene_symbol"]
    atlas_channel, direction = atlas_de_channel(bulks["ibdverse"], symbols)
    write_channel(atlas_channel, "atlas_de", scores_dir)

    log.info("== 5. fusion, gene filter, submission")
    channels = read_channels(scores_dir)
    expect(len(channels) >= 3, f"expected at least 3 channel parquets in {scores_dir}, found {sorted(channels)}")
    log.info("fusing %s; not fusing gold-derived %s", sorted(FUSION_WEIGHTS), list(GOLD_DERIVED_CHANNELS))
    ranking, filtered = ranked_candidates(channels)
    filter_report(filtered).to_csv(out_dir / "filter_report.tsv", sep="\t", index=False)
    filtered.dropped.to_csv(out_dir / "filter_dropped.tsv", sep="\t", index=False)
    log.info("gene filter, rule by rule:\n%s", filter_report(filtered).to_string(index=False))
    ranking["direction"] = direction.reindex(ranking["ensembl_id"]).to_numpy()
    approved = pd.Series(to_symbol(ranking["ensembl_id"]), index=ranking.index, dtype="str")
    submittable = ranking[approved.notna()].assign(gene=approved.dropna())
    log_loss(
        "submission: ranked genes with an approved HGNC symbol",
        len(ranking),
        len(submittable),
        ranking.loc[approved.isna(), "gene_symbol"],
        "genes",
    )
    submission = submittable.head(100).assign(rank=np.arange(1, 101))[["rank", "gene", "ensembl_id"]]
    submission_path = out_dir / "submission_top100.csv"
    submission.to_csv(submission_path, index=False)
    ranking.to_csv(out_dir / "ranking_full.csv", index=False)

    log.info("== 6. validate the submission")
    verdict = validate_submission(submission_path)
    for warning in verdict.warnings:
        log.warning("validate: %s", warning)
    if not verdict.ok:
        for error in verdict.errors:
            log.error("validate: %s", error)
        return 1

    log.info("== 7. mechanism coverage and per-gene provenance of the submission")
    covered = coverage(submission["ensembl_id"])
    coverage_table(covered).to_csv(out_dir / "mechanism_coverage.tsv", sep="\t", index=False)
    log.info("submission %s", coverage_summary(covered))
    gene_evidence = load_evidence(scores_dir, dge=dge)
    write_provenance(provenance(submission, gene_evidence), out_dir / "provenance.tsv")
    log.info("worked example: %s", explain(submission["gene"].iloc[0], gene_evidence))

    log.info("== 8. benchmark against both gold standards, three nulls")
    expression = expression_stats(atlases["ibdverse"])
    static = {name: frame for name, frame in channels.items() if name != "atlas_de"}
    primary = bulks["ibdverse"]
    donor_condition = primary.samples.drop_duplicates("individual_id").set_index("individual_id")["condition"]

    def rerank(rng: np.random.Generator) -> pd.DataFrame:
        """Re-derive the ranking with condition labels permuted across donors."""
        permuted = pd.Series(rng.permutation(donor_condition.to_numpy()), index=donor_condition.index)
        samples = primary.samples.assign(condition=primary.samples["individual_id"].map(permuted).to_numpy())
        null_channel, _ = atlas_de_channel(Pseudobulk(primary.counts, samples), symbols)
        return ranked_candidates({**static, "atlas_de": null_channel})[0]

    golds = load_gold_standards()
    quiet = logging.getLogger("pipeline")
    level = quiet.level
    quiet.setLevel(logging.ERROR)  # the label-shuffled re-runs would repeat every loss line n_null times
    try:
        # The shuffled rankings do not depend on the gold standard: derive them once, replay per gold.
        shuffle_rng = np.random.default_rng(0)
        shuffled = [rerank(shuffle_rng) for _ in range(n_null)]
        results = []
        for gold in golds.values():
            replay = iter(shuffled)
            results.append(
                evaluate(
                    ranking,
                    gold,
                    NULLS,
                    expression=expression,
                    rerank=lambda _rng, replay=replay: next(replay),
                    universe=set(expression.index),
                    n_null=n_null,
                    n_boot=n_boot,
                )  # fmt: skip
            )
    finally:
        quiet.setLevel(level)
    benchmark = pd.concat(results, ignore_index=True)
    benchmark.to_csv(out_dir / "benchmark.csv", index=False)
    expect(
        set(benchmark["kind"]) == {"observed", *NULLS}, f"benchmark is missing a null: {sorted(set(benchmark['kind']))}"
    )
    log.info("benchmark (fixture signal, not biology):\n%s", benchmark.round(3).to_string(index=False))

    log.info("== 9. cross-dataset replication (ileal CD ranking vs UC colon reference)")
    replication = check_replication(submittable, bulks["smillie"], REFERENCE_CONTRAST)
    replication.table.to_csv(out_dir / "replication.csv", index=False)
    log.info("replication summary: %s", replication.summary)
    log.info("done: %s", sorted(p.name for p in out_dir.iterdir()))
    return 0


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)-7s %(message)s")
    sys.exit(main())
