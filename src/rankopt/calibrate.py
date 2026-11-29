"""Reproduce the calibration everything else rests on, before trusting it.

    python -m rankopt.calibrate

The leaderboard's DE baseline scored 0.70/35 on overlap, i.e. exactly 2 hits on
a 100-gene hidden list. A candidate hidden list is *consistent* if our own
DE-only top 100 also hits it exactly twice. This module rebuilds that DE-only
top 100 and every candidate list from committed files and raises if the three
surviving scenarios do not each score exactly 2.
"""

from __future__ import annotations

import logging
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from pipeline import evidence
from pipeline.geneids import ensembl_frame
from pipeline.paths import REFERENCE_DIR, REPO_ROOT, require_file
from pipeline.report import expect
from rankopt import rules

OT_PATH = REFERENCE_DIR / "opentargets_ibd_associations.csv"
CURATED_PATH = REFERENCE_DIR / "krzak_45_ibd_effector_genes.csv"
IBD, CROHN = "inflammatory bowel disease", "Crohn disease"
TEAM_STAND_IN_PATH = REPO_ROOT / "results" / "baseline_de_top100.csv"  # the team's own pseudobulk DE-only list
LIST_SIZE = 100
BASELINE_HITS = 2  # leaderboard: overlap 0.70 / 35 x 100
BASELINE_RANK_QUALITY = 0.31  # leaderboard: ranking quality of the DE baseline, of 15
BASELINE_MECHANISMS = 3  # leaderboard: functional 25 x 3 / 7
PRIMARY = "all_cell_types_log10q"  # the DE-only list the calibration was made with
STAND_IN = "team_stand_in_pseudobulk_focus"
# The three candidate hidden lists that survive calibration: (disease, score column) in the Open Targets table.
SCENARIO_COLUMNS = {
    "ot_ibd_overall": (IBD, "overall"),
    "ot_crohn_overall": (CROHN, "overall"),
    "ot_ibd_genetic": (IBD, "dt_genetic_association"),
}
SURVIVORS = tuple(SCENARIO_COLUMNS)
RULED_OUT = ("clinical_precedence", "pinnacle_136", "curated_45", "genetics_coloc_top100")


def load_associations() -> pd.DataFrame:
    """Open Targets associations: 500 rows per disease, keyed by ``ensembl_id``."""
    table = pd.read_csv(require_file(OT_PATH, "Open Targets associations"))
    for column in ("disease", "ensembl_id", "gene_symbol", "overall", "dt_genetic_association"):
        expect(column in table.columns, f"{OT_PATH.name}: missing column {column!r}")
    for disease in (IBD, CROHN):
        rows = table[table["disease"] == disease]
        expect(
            len(rows) >= LIST_SIZE and rows["ensembl_id"].is_unique,
            f"{OT_PATH.name}: need >= {LIST_SIZE} unique genes for {disease!r}, got {len(rows)}",
        )
    return table


def _top(table: pd.DataFrame, disease: str, column: str) -> pd.Series:
    """Top ``LIST_SIZE`` genes of one disease by ``column``: score indexed by Ensembl ID, best first."""
    rows = (
        table[table["disease"] == disease]
        .dropna(subset=[column])
        .sort_values([column, "ensembl_id"], ascending=[False, True])
    )
    cut = rows[column].iloc[LIST_SIZE - 1]
    expect(
        (rows[column] == cut).sum() == 1,
        f"{disease} / {column}: a tie at rank {LIST_SIZE} makes the top {LIST_SIZE} ambiguous",
    )
    return rows.head(LIST_SIZE).set_index("ensembl_id")[column]


def scenario_rankings() -> dict[str, pd.Series]:
    """Return every gene Open Targets scores for each scenario's (disease, column), best first: score by Ensembl ID."""
    table = load_associations()
    out = {}
    for name, (disease, column) in SCENARIO_COLUMNS.items():
        rows = (
            table[table["disease"] == disease]
            .dropna(subset=[column])
            .sort_values([column, "ensembl_id"], ascending=[False, True])
        )
        out[name] = rows.set_index("ensembl_id")[column]
    return out


def scenarios() -> dict[str, pd.Series]:
    """Return the three candidate hidden lists that survive calibration, each a score series of 100 genes."""
    table = load_associations()
    return {name: _top(table, disease, column) for name, (disease, column) in SCENARIO_COLUMNS.items()}


def other_ot_lists() -> dict[str, set[str]]:
    """Return every other top 100 the Open Targets table supports (disease x score column with >= 100 scored genes)."""
    table = load_associations()
    used = set(SCENARIO_COLUMNS.values())
    lists = {}
    for disease in table["disease"].unique():
        for column in ["overall", *[c for c in table.columns if c.startswith("dt_")]]:
            rows = table[table["disease"] == disease].dropna(subset=[column])
            if (disease, column) in used or len(rows) < LIST_SIZE:
                continue
            top = rows.sort_values([column, "ensembl_id"], ascending=[False, True]).head(LIST_SIZE)
            lists[f"ot {disease} / {column}"] = set(top["ensembl_id"])
    return lists


def ruled_out_lists() -> dict[str, set[str]]:
    """Return the four candidate lists the calibration rules out."""
    clinical = evidence.load_clinical_precedence(out_dir=None).dropna(subset=["ensembl_id"])
    pinnacle = evidence.load_pinnacle(out_dir=None).dropna(subset=["ensembl_id"])
    genetics = evidence.load_genetics(out_dir=None).dropna(subset=["ensembl_id"])
    curated = pd.read_csv(require_file(CURATED_PATH, "curated 45 table"))
    curated_ids = ensembl_frame(curated["gene_symbol"], source=CURATED_PATH.name)["ensembl_id"].dropna()
    return {
        "clinical_precedence": set(clinical["ensembl_id"]),
        "pinnacle_136": set(pinnacle.loc[pinnacle["label"] == 1, "ensembl_id"]),
        "curated_45": set(curated_ids),
        "genetics_coloc_top100": set(genetics.groupby("ensembl_id")["max_pph4"].max().nlargest(LIST_SIZE).index),
    }


def de_only_variants(dge: pd.DataFrame | None = None) -> dict[str, list[str]]:
    """DE-only top-100 lists under several definitions, each best first; the first is the calibration's.

    ``all_cell_types_log10q``: per gene, the best ``-log10 q`` over every cell
    type in the Full cohort of the authors' inflamed-vs-healthy table (the
    ``dge`` channel). Three more are cut from the same table, and
    ``team_stand_in_pseudobulk_focus`` is the team's own DE-only list
    (``results/baseline_de_top100.csv``). They show how far the calibration
    depends on that choice: we do not have the organisers' baseline list.
    """
    dge = evidence.load_dge(out_dir=None) if dge is None else dge
    full = dge[(dge["cohort"] == "Full") & dge["ensembl_id"].notna()]
    full = full.assign(log10q=-np.log10(full["qvalue_bh_allcelltypes"]), abs_log2fc=full["log2fc"].abs())
    focus = full[full["label"].str.startswith(("Fibroblasts", "Macrophages", "Monocytes"))]
    variants = {}
    for name, rows, column in (
        (PRIMARY, full, "log10q"),
        ("all_cell_types_abs_log2fc", full, "abs_log2fc"),
        ("focus_cell_types_log10q", focus, "log10q"),
        ("focus_cell_types_abs_log2fc", focus, "abs_log2fc"),
    ):
        best = rows.groupby("ensembl_id")[column].max().sort_values(ascending=False, kind="stable")
        variants[name] = list(best.index[:LIST_SIZE])
    stand_in = pd.read_csv(require_file(TEAM_STAND_IN_PATH, "the team's DE-only stand-in")).sort_values("rank")
    expect(
        len(stand_in) == LIST_SIZE and stand_in["ensembl_id"].is_unique,
        f"{TEAM_STAND_IN_PATH}: expected {LIST_SIZE} unique 'ensembl_id', got {len(stand_in)}",
    )
    variants[STAND_IN] = list(stand_in["ensembl_id"])
    return variants


def calibration_table(dge: pd.DataFrame | None = None) -> pd.DataFrame:
    """Hits of each DE-only variant (rows) under each candidate hidden list (columns)."""
    lists = {name: set(series.index) for name, series in scenarios().items()} | ruled_out_lists()
    variants = de_only_variants(dge)
    return pd.DataFrame(
        {
            name: {variant: len(set(genes) & members) for variant, genes in variants.items()}
            for name, members in lists.items()
        }
    )


def check_calibration(dge: pd.DataFrame | None = None) -> pd.DataFrame:
    """Return the calibration table, raising unless the three survivors each score exactly 2."""
    table = calibration_table(dge)
    observed = table.loc[PRIMARY, list(SURVIVORS)].to_dict()
    expect(
        all(hits == BASELINE_HITS for hits in observed.values()),
        f"calibration does not reproduce: the DE-only top 100 should hit each surviving list {BASELINE_HITS} times, got {observed}",
    )
    excluded = table.loc[PRIMARY, list(RULED_OUT)].to_dict()
    expect(
        all(hits != BASELINE_HITS for hits in excluded.values()),
        f"a ruled-out list also scores {BASELINE_HITS}: {excluded}",
    )
    return table


def discrimination() -> dict[str, float]:
    """Measure how much "exactly 2 hits" can tell us: the chance that a random list from the same table passes.

    Only a handful of the DE-only top 100 are scored by Open Targets for IBD at
    all, so most 100-gene lists drawn from that table share one to three of them.
    """
    ibd = set(load_associations().query("disease == @IBD")["ensembl_id"])
    de_top = set(de_only_variants()[PRIMARY])
    shared = len(ibd & de_top)
    return {
        "ot_ibd_genes": len(ibd),
        "de_top100_among_them": shared,
        "p_random_list_scores_exactly_2": float(hypergeom.pmf(BASELINE_HITS, len(ibd), shared, LIST_SIZE)),
        "p_random_list_scores_1_to_3": float(
            hypergeom.cdf(3, len(ibd), shared, LIST_SIZE) - hypergeom.cdf(0, len(ibd), shared, LIST_SIZE)
        ),
    }


def baseline_rank_quality(dge: pd.DataFrame | None = None) -> pd.DataFrame:
    """Predict the DE baseline's ranking-quality points under each rule and scenario (the leaderboard gave it 0.31).

    One row per DE-only list (the calibration's and the team's stand-in) and
    scenario: the ranks at which its hits fall and ``15 x rule`` for every rule.
    """
    variants = de_only_variants(dge)
    names = load_associations().drop_duplicates("ensembl_id").set_index("ensembl_id")["gene_symbol"]
    rows = []
    for de_list in (PRIMARY, STAND_IN):
        for scenario, members in scenarios().items():
            hits = {names[gene]: rank for rank, gene in enumerate(variants[de_list], 1) if gene in members.index}
            points = {
                rule: rules.QUALITY_POINTS * value
                for rule, value in rules.score_rules(variants[de_list], members.index).items()
            }
            rows.append(
                {
                    "de_list": de_list,
                    "scenario": scenario,
                    "hits": len(hits),
                    "hit_ranks": ", ".join(f"{g} {r}" for g, r in hits.items()),
                    **points,
                }
            )
    return pd.DataFrame(rows)


def main() -> int:
    """CLI: print the calibration table, whether it reproduces, and how far it can be trusted."""
    logging.basicConfig(level=logging.ERROR)
    pd.set_option("display.width", 250, "display.max_colwidth", 60)
    table = check_calibration()
    print(
        f"hits of a DE-only top {LIST_SIZE} under each candidate hidden list (the leaderboard baseline scored {BASELINE_HITS}):\n"
    )
    print(table.to_string())
    print(
        f"\nREPRODUCED with {PRIMARY}: {BASELINE_HITS} hits under each of {list(SURVIVORS)}; none of {list(RULED_OUT)} scores {BASELINE_HITS}."
    )
    stand_in = table.loc[STAND_IN, list(SURVIVORS)].tolist()
    print(
        f"NOT ROBUST: the team's own DE-only list ({TEAM_STAND_IN_PATH.relative_to(REPO_ROOT)}) scores {stand_in} under the same three lists."
    )
    de_top = set(de_only_variants()[PRIMARY])
    others = {name: len(genes & de_top) for name, genes in other_ot_lists().items()}
    print(f"\nother Open Targets top-{LIST_SIZE} lists, same DE list: {others}")
    print(f"also consistent ({BASELINE_HITS} hits): {[name for name, hits in others.items() if hits == BASELINE_HITS]}")
    power = discrimination()
    print(
        f"\nhow much this can tell us: {power['de_top100_among_them']} of the DE top {LIST_SIZE} are among the {power['ot_ibd_genes']} genes Open Targets scores for IBD; "
        f"a random {LIST_SIZE} of those scores exactly {BASELINE_HITS} with probability {power['p_random_list_scores_exactly_2']:.2f} "
        f"(1 to 3: {power['p_random_list_scores_1_to_3']:.2f})."
    )
    print(
        f"\nranking quality the rules predict for the DE baseline (the leaderboard gave it {BASELINE_RANK_QUALITY}):\n{baseline_rank_quality().round(3).to_string(index=False)}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
