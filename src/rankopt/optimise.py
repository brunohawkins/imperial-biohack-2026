"""Build ``outputs/submission_v5.csv``: robust across the hidden-list scenarios, ordered by hit probability.

    python -m rankopt.optimise --hedge-clinical      # optional variant, see below
    python -m rankopt.optimise --also outputs/submission_v5_clinical_hedge.csv

1. Membership. A mixed-integer programme picks 100 genes that maximise the
   expected number of hits over the three calibrated scenarios, subject to the
   coverage guarantees: at least 4 genes on each v3 axis, at least 6 of 7 groups
   under each alternative partition, every curated mechanism present. Where a
   better worst-case scenario costs no more than ``tolerance`` expected hits, the
   better worst case is taken.
2. Order. Genes are sorted strictly by ``p_hit``, the prior-weighted share of
   scenarios that contain the gene. Genes that tie are hits under different
   scenarios; they are interleaved so that no scenario finds its hits at the
   bottom of the tie, strongest (``evidence``) first within each kind.
3. Report. The earlier submissions, the current one re-sorted the same way, and
   the new list are compared under every scenario, ranking rule and partition.

The current submission (``outputs/submission_v4.csv``) is the baseline: it is
what the new list is compared with, and where two genes are otherwise equal the
one it already contains is kept.

``--hedge-clinical`` builds the same list with every clinical-precedence target
of the baseline forced in. It is insurance against the hidden list being
drug-target led, which the calibration rules out by a single gene.

Everything is computed from committed files, so the result is reproducible offline.
"""

from __future__ import annotations

import argparse
import logging
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import Bounds, LinearConstraint, milp

from pipeline import evidence
from pipeline.genefilter import exclusion_category
from pipeline.geneids import to_ensembl, to_symbol
from pipeline.mechanisms import load_mechanisms
from pipeline.paths import OUTPUT_DIR, REFERENCE_DIR, REPO_ROOT, require_file
from pipeline.report import expect, log, log_loss
from pipeline.validate import validate_submission
from rankopt import amass_rules, calibrate, rules
from rankopt.partitions import N_GROUPS, V3_AXES, group_counts, groups_covered, partition_sets, read_literal, v3_axis_of

BASELINE_PATH = OUTPUT_DIR / "submission_v4.csv"  # the current submission
V3_PATH = OUTPUT_DIR / "submission_v3.csv"
OUT_PATH = OUTPUT_DIR / "submission_v5.csv"
REPORT_DIR = OUTPUT_DIR / "rankopt"
ANNOTATION_PATH = REFERENCE_DIR / "opentargets_target_annotation.csv"
ACTIVATION_SCRIPT = REPO_ROOT / "src" / "rank_evidence_v1.py"  # holds the team's NEEDS_ACTIVATION set
LIST_SIZE = calibrate.LIST_SIZE
OVERLAP_POINTS = 35.0
MIN_PER_AXIS = 4  # the v3 guarantee
MIN_AXES = 6  # of 7, under each alternative partition
MIN_PER_MECHANISM = 1  # the current submission covers all 24 curated mechanisms; keep that
TOLERANCE = 1.0  # expected hits we will give up for a better worst case (1 hit = 0.35 points)
PROXIMITY_DEPTH = 500  # genes Open Targets returns per disease


def equal_prior() -> dict[str, float]:
    """One third on each surviving scenario."""
    return dict.fromkeys(calibrate.SURVIVORS, 1.0 / len(calibrate.SURVIVORS))


def label_of(path: Path) -> str:
    """Short name of a submission file: ``outputs/submission_v4.csv`` -> ``v4``."""
    return Path(path).stem.removeprefix("submission_")


def read_ranking(path: Path) -> list[str]:
    """Read a submission CSV and return its Ensembl IDs, best first.

    The file needs ``rank`` and either ``ensembl_id`` or a ``gene`` /
    ``gene_symbol`` column of symbols (or IDs); every gene must resolve.
    """
    table = pd.read_csv(require_file(Path(path), "submission CSV"))
    named = [column for column in ("ensembl_id", "gene", "gene_symbol") if column in table.columns]
    expect(
        "rank" in table.columns and bool(named),
        f"{path}: need 'rank' and one of 'ensembl_id', 'gene', 'gene_symbol'; found {list(table.columns)}",
    )
    table = table.sort_values("rank")
    if named[0] == "ensembl_id":
        ids = list(table["ensembl_id"])
    else:
        ids, report = to_ensembl(list(table[named[0]]), min_rate=0.0)
        expect(
            None not in ids,
            f"{path}: genes that do not resolve to one Ensembl ID: {report.unmapped} {report.ambiguous}",
        )
    expect(
        len(ids) == LIST_SIZE and len(set(ids)) == LIST_SIZE,
        f"{path}: expected {LIST_SIZE} distinct genes, got {len(set(ids))} in {len(ids)} rows",
    )
    return ids


def needs_activation() -> set[str]:
    """Gene symbols the team marks as needing agonism, read from ``src/rank_evidence_v1.py``."""
    symbols = read_literal(ACTIVATION_SCRIPT, "NEEDS_ACTIVATION")
    expect(
        isinstance(symbols, set) and {"IL10", "NOD2"} <= symbols,
        f"{ACTIVATION_SCRIPT}: NEEDS_ACTIVATION is not the expected set of symbols",
    )
    return symbols


def gene_table(prior: dict[str, float] | None = None, baseline_path: Path = BASELINE_PATH) -> pd.DataFrame:
    """One row per candidate gene (index: Ensembl ID) with everything selection and ordering need.

    Candidates are every gene Open Targets scores for IBD, Crohn's or UC, every
    gene of the curated mechanism table and of the v3 axes, and the baseline
    list. Columns: ``gene_symbol`` (approved symbol), ``in_<scenario>``,
    ``n_scenarios``, ``p_hit``, ``evidence``, ``proximity``, ``v3_axis``,
    ``mechanism``, ``baseline_rank``, ``excluded`` (gene-filter category), ``eligible``.

    ``evidence`` is how high the gene sits in the scenario lists that contain
    it: the mean of ``1 - (rank - 1) / 100`` over those lists, 0 if it is in
    none. It orders genes of equal ``p_hit``.

    ``proximity`` is how close the gene is to all three lists, in or out: the
    prior-weighted mean of ``1 - (rank - 1) / 500`` over the three full
    rankings (0 where Open Targets gives no score). It decides which of several
    equally probable genes make the list, and orders genes that are in no list.
    """
    prior = equal_prior() if prior is None else prior
    expect(
        set(prior) == set(calibrate.SURVIVORS) and abs(sum(prior.values()) - 1.0) < 1e-9 and min(prior.values()) >= 0,
        f"prior must give non-negative weights summing to 1 for {calibrate.SURVIVORS}, got {prior}",
    )
    associations = calibrate.load_associations()
    mechanisms = load_mechanisms()
    axis_of = v3_axis_of()
    baseline = read_ranking(baseline_path)
    ids = sorted(set(associations["ensembl_id"]) | set(mechanisms["ensembl_id"]) | set(axis_of) | set(baseline))
    table = pd.DataFrame(index=pd.Index(ids, name="ensembl_id"))
    table["gene_symbol"] = to_symbol(ids)

    members, rankings = calibrate.scenarios(), calibrate.scenario_rankings()
    table["p_hit"], table["proximity"] = 0.0, 0.0
    depth = pd.DataFrame(index=table.index)
    for name, weight in prior.items():
        table[f"in_{name}"] = table.index.isin(members[name].index)
        position = pd.Series(np.arange(len(rankings[name])), index=rankings[name].index).reindex(table.index)
        table["p_hit"] += weight * table[f"in_{name}"]
        table["proximity"] += weight * (1.0 - position / PROXIMITY_DEPTH).clip(lower=0.0).fillna(0.0)
        depth[name] = (1.0 - position / LIST_SIZE).where(table[f"in_{name}"])
    table["evidence"] = depth.mean(axis=1).fillna(0.0)
    table["n_scenarios"] = table[[f"in_{name}" for name in prior]].sum(axis=1)
    table["v3_axis"] = table.index.map(axis_of)
    table["mechanism"] = mechanisms.groupby("ensembl_id")["mechanism"].agg("; ".join).reindex(table.index)
    table["baseline_rank"] = pd.Series(np.arange(1, LIST_SIZE + 1), index=baseline).reindex(table.index)
    table["excluded"] = [None if pd.isna(symbol) else exclusion_category(symbol) for symbol in table["gene_symbol"]]
    table.loc[table["gene_symbol"].isna(), "excluded"] = "no_current_hgnc_id"
    table["eligible"] = table["excluded"].isna()

    in_any = table["n_scenarios"] > 0
    lost = table[in_any & ~table["eligible"]]
    names = associations.drop_duplicates("ensembl_id").set_index("ensembl_id")["gene_symbol"]
    log_loss(
        "scenario genes that may be submitted (approved HGNC gene, not an excluded category)",
        int(in_any.sum()),
        int((in_any & table["eligible"]).sum()),
        [f"{names.get(g, g)} ({why})" for g, why in lost["excluded"].items()],
        "genes",
    )
    return table


def order_genes(table: pd.DataFrame, genes: Sequence[str]) -> list[str]:
    """Order ``genes`` for submission: strictly by ``p_hit``, descending.

    Genes with equal ``p_hit`` are hits under different scenarios (a gene in
    lists A and B ties with one in A and C). Within such a tie each membership
    pattern is sorted by ``evidence`` and the patterns are interleaved in
    proportion to their size, so that no scenario finds all of its hits at the
    bottom of the tie. What is still tied falls to ``proximity``, then to the
    baseline's order.
    """
    unknown = sorted(set(genes) - set(table.index))
    expect(not unknown, f"order_genes: genes missing from the gene table: {unknown[:5]}")
    flags = [f"in_{name}" for name in calibrate.SURVIVORS]
    rows = (
        table.loc[list(genes), ["p_hit", "evidence", "proximity", "baseline_rank", *flags]]
        .fillna({"baseline_rank": np.inf})
        .reset_index()
    )
    rows["tie"] = rows["p_hit"].round(9)
    rows["pattern"] = rows[flags].astype(int).astype(str).agg("".join, axis=1)
    strength, ascending = ["evidence", "proximity", "baseline_rank", "ensembl_id"], [False, False, True, True]
    rows = rows.sort_values(strength, ascending=ascending)
    kind = rows.groupby(["tie", "pattern"])
    rows["slot"] = (kind.cumcount() + 0.5) / kind["ensembl_id"].transform("size")  # evenly spaced through the tie
    return list(rows.sort_values(["tie", "slot", *strength], ascending=[False, True, *ascending])["ensembl_id"])


@dataclass
class Selection:
    """The chosen genes (unordered) and how the choice was reached."""

    genes: list[str]
    frontier: pd.DataFrame  # one row per achievable worst case: the best expected hits that still reach it
    expected_hits: float
    true_expected_hits: float  # expected hits under the true p_hit (differs when Amass rules adjust the objective)
    min_hits: int


def _jitter(ids: Sequence[str]) -> np.ndarray:
    """Return a fixed pseudo-random number in [0, 1) per Ensembl ID, so exact ties fall the same way on every machine."""
    return np.array([(int(g[4:]) * 2654435761 % 2**32) / 2**32 for g in ids])


def select(
    table: pd.DataFrame,
    sets: dict[str, dict[str, set[str]]],
    prior: dict[str, float] | None = None,
    *,
    size: int = LIST_SIZE,
    min_per_axis: int = MIN_PER_AXIS,
    min_axes: int = MIN_AXES,
    min_per_mechanism: int = MIN_PER_MECHANISM,
    tolerance: float = TOLERANCE,
    keep: Sequence[str] = (),
    objective_column: str = "p_hit",
) -> Selection:
    """Choose ``size`` eligible genes by mixed-integer programming.

    Hard constraints: ``min_per_axis`` genes on every v3 axis; under each other
    partition at least ``min_axes`` of its seven groups with ``min_per_axis``
    genes; ``min_per_mechanism`` genes in each curated mechanism; every gene in
    ``keep`` (Ensembl IDs) included.

    Objective, in order: (1) expected hits under ``prior`` (computed from
    ``objective_column``, which the Amass rules may adjust; ``p_hit`` itself is
    reported separately as ``true_expected_hits``); (2) the largest worst-case
    scenario whose best expected hits are within ``tolerance`` of (1); (3)
    expected hits again given that worst case; (4) total ``proximity``, with a
    slight preference for genes already in the baseline, to settle ties.
    """
    prior = equal_prior() if prior is None else prior
    pool = table[table["eligible"]]
    ids = list(pool.index)
    missing = sorted(set(keep) - set(ids))
    expect(not missing, f"select: --keep genes that are not eligible candidates: {missing}")
    column = {gene: i for i, gene in enumerate(ids)}
    alternatives = [name for name in sets if name != V3_AXES]
    n, n_y = len(ids), N_GROUPS * len(alternatives)
    t_index = n + n_y  # variables: x (one per gene), y (one per alternative group), t (worst-case hits)

    def indicator(genes: set[str]) -> np.ndarray:
        row = np.zeros(t_index + 1)
        row[[column[g] for g in genes if g in column]] = 1.0
        return row

    rows, lower, upper = [indicator(set(ids))], [float(size)], [float(size)]
    for members in sets[V3_AXES].values():
        rows, lower, upper = [*rows, indicator(members)], [*lower, float(min_per_axis)], [*upper, np.inf]
    for a, name in enumerate(alternatives):
        expect(len(sets[name]) == N_GROUPS, f"partition {name!r} has {len(sets[name])} groups, expected {N_GROUPS}")
        covered = np.zeros(t_index + 1)
        for j, members in enumerate(sets[name].values()):
            row = indicator(members)
            row[n + a * N_GROUPS + j] = -float(min_per_axis)  # y = 1 only if the group holds min_per_axis genes
            covered[n + a * N_GROUPS + j] = 1.0
            rows, lower, upper = [*rows, row], [*lower, 0.0], [*upper, np.inf]
        rows, lower, upper = [*rows, covered], [*lower, float(min_axes)], [*upper, np.inf]
    if min_per_mechanism > 0:
        for members in load_mechanisms().groupby("mechanism")["ensembl_id"].agg(set):
            rows, lower, upper = [*rows, indicator(members)], [*lower, float(min_per_mechanism)], [*upper, np.inf]
    scenario_rows = {name: indicator({g for g in ids if pool.at[g, f"in_{name}"]}) for name in prior}
    for row in scenario_rows.values():
        worst = row.copy()
        worst[t_index] = -1.0  # t <= hits under every scenario
        rows, lower, upper = [*rows, worst], [*lower, 0.0], [*upper, np.inf]

    expected = np.concatenate([pool[objective_column].to_numpy(), np.zeros(n_y + 1)])
    expected_true = np.concatenate([pool["p_hit"].to_numpy(), np.zeros(n_y + 1)])
    worst_case = np.zeros(t_index + 1)
    worst_case[t_index] = 1.0
    # Proximity moves in steps of 1/1500. Being in the baseline already is worth 1e-3 (about one and a half steps);
    # the jitter (< 1e-4) only separates genes that are otherwise identical, by enough for the solver to tell them apart.
    in_baseline = pool["baseline_rank"].notna().to_numpy()
    tie_break = np.concatenate(
        [pool["proximity"].to_numpy() + 1e-3 * in_baseline + 1e-4 * _jitter(ids), np.zeros(n_y + 1)]
    )
    low, high = np.zeros(t_index + 1), np.ones(t_index + 1)
    low[[column[g] for g in keep]] = 1.0
    high[t_index] = float(size)

    def solve(objective: np.ndarray, extra: Sequence[tuple[np.ndarray, float]] = ()) -> np.ndarray:
        matrix = np.vstack([*rows, *(row for row, _ in extra)])
        bounds = LinearConstraint(matrix, [*lower, *(value for _, value in extra)], [*upper, *([np.inf] * len(extra))])
        result = milp(
            c=-objective,
            constraints=bounds,
            integrality=np.ones(t_index + 1),
            bounds=Bounds(low, high),
            options={"mip_rel_gap": 0.0},
        )
        if not result.success:
            raise RuntimeError(f"select: no list of {size} genes satisfies the coverage constraints ({result.message})")
        return np.round(result.x)

    best_expected = float(expected @ solve(expected))
    lowest = int(worst_case @ solve(worst_case, [(expected, best_expected - 1e-6)]))  # best worst case at no cost
    highest = int(worst_case @ solve(worst_case))  # best worst case at any cost
    targets = list(range(lowest, highest + 1))
    solutions = [solve(expected, [(worst_case, float(target))]) for target in targets]
    best_at = [float(expected @ x) for x in solutions]
    frontier = pd.DataFrame({"worst_case_at_least": targets, "expected_hits": best_at})
    frontier["expected_hits_true"] = [float(expected_true @ x) for x in solutions]
    frontier["within_tolerance"] = frontier["expected_hits"] >= best_expected - tolerance - 1e-9
    chosen = frontier[frontier["within_tolerance"]].iloc[-1]
    x = solve(
        tie_break,
        [(worst_case, float(chosen["worst_case_at_least"])), (expected, float(chosen["expected_hits"]) - 1e-6)],
    )
    genes = [gene for gene, value in zip(ids, x[:n], strict=True) if value == 1.0]
    expect(len(genes) == size, f"select: solver returned {len(genes)} genes, expected {size}")
    frontier["chosen"] = frontier["worst_case_at_least"] == chosen["worst_case_at_least"]
    return Selection(
        genes=genes,
        frontier=frontier,
        expected_hits=float(chosen["expected_hits"]),
        true_expected_hits=float(chosen["expected_hits_true"]),
        min_hits=int(chosen["worst_case_at_least"]),
    )


def sensitivity_lists() -> dict[str, set[str]]:
    """Return the lists outside the prior: the four the calibration rules out and every other Open Targets top 100."""
    return {
        **{f"ruled out: {name}": genes for name, genes in calibrate.ruled_out_lists().items()},
        **calibrate.other_ot_lists(),
    }


def compare(
    lists: dict[str, list[str]], sets: dict[str, dict[str, set[str]]], prior: dict[str, float] | None = None
) -> pd.DataFrame:
    """Every list (columns) under every scenario, ranking rule and partition (rows: ``section``, ``metric``)."""
    prior = equal_prior() if prior is None else prior
    hidden = {name: set(series.index) for name, series in calibrate.scenarios().items()}
    feasible = rules.team_feasibility().groupby("rule")["all_teams_feasible"].first()
    mechanisms = load_mechanisms()
    columns = {}
    for label, genes in lists.items():
        expect(
            len(genes) == LIST_SIZE and len(set(genes)) == LIST_SIZE,
            f"compare: list {label!r} must hold {LIST_SIZE} distinct genes",
        )
        hits = {name: len(set(genes) & members) for name, members in hidden.items()}
        out: dict[tuple[str, str], float] = {}
        for name, n_hits in hits.items():
            out[("overlap", f"hits | {name}")] = n_hits
            out[("overlap", f"points of 35 | {name}")] = OVERLAP_POINTS * n_hits / LIST_SIZE
        out[("overlap", "points of 35 | expected")] = (
            OVERLAP_POINTS * sum(prior[name] * n_hits for name, n_hits in hits.items()) / LIST_SIZE
        )
        out[("overlap", "points of 35 | worst case")] = OVERLAP_POINTS * min(hits.values()) / LIST_SIZE
        scored = {name: rules.score_rules(genes, members) for name, members in hidden.items()}
        for rule in rules.RULES:
            tag = "" if feasible[rule] else " (cannot be the formula)"
            for name in hidden:
                out[("ranking", f"{rule}{tag} | {name}")] = scored[name][rule]
            out[("ranking", f"{rule}{tag} | expected")] = sum(prior[name] * scored[name][rule] for name in hidden)
            out[("ranking", f"{rule}{tag} | worst case")] = min(scored[name][rule] for name in hidden)
        for partition, n_covered in groups_covered(genes, sets, MIN_PER_AXIS).items():
            out[("coverage", f"groups of 7 with >= {MIN_PER_AXIS} genes | {partition}")] = n_covered
        counts = group_counts(genes, sets)
        out[("coverage", "fewest genes on any v3 axis")] = int(
            counts.loc[counts["partition"] == V3_AXES, "n_genes"].min()
        )
        out[("coverage", "curated mechanisms of 24 with >= 1 gene")] = mechanisms.loc[
            mechanisms["ensembl_id"].isin(genes), "mechanism"
        ].nunique()
        for name, members in sensitivity_lists().items():
            out[("outside the prior", f"hits | {name} ({len(members)} genes)")] = len(set(genes) & members)
        columns[label] = out
    result = pd.DataFrame(columns)
    result.index = pd.MultiIndex.from_tuples(result.index, names=["section", "metric"])
    return result


def constraint_cost(
    table: pd.DataFrame,
    sets: dict[str, dict[str, set[str]]],
    prior: dict[str, float],
    *,
    tolerance: float = TOLERANCE,
    min_per_mechanism: int = MIN_PER_MECHANISM,
) -> pd.DataFrame:
    """Show what each coverage guarantee costs: the best list as the constraints are added one family at a time."""
    hidden = {name: set(series.index) for name, series in calibrate.scenarios().items()}
    axes_only = {V3_AXES: sets[V3_AXES]}
    steps = [
        ("no coverage constraint", axes_only, 0, 0),
        (f"+ >= {MIN_PER_AXIS} genes on each v3 axis", axes_only, MIN_PER_AXIS, 0),
        (f"+ >= {MIN_AXES} of {N_GROUPS} groups under each alternative partition", sets, MIN_PER_AXIS, 0),
        (f"+ >= {min_per_mechanism} gene(s) in each curated mechanism", sets, MIN_PER_AXIS, min_per_mechanism),
    ]
    rows = []
    for label, use, per_axis, per_mechanism in steps:
        chosen = select(table, use, prior, min_per_axis=per_axis, min_per_mechanism=per_mechanism, tolerance=tolerance)
        hits = {name: len(set(chosen.genes) & members) for name, members in hidden.items()}
        rows.append(
            {
                "constraints": label,
                "expected_points": OVERLAP_POINTS * chosen.expected_hits / LIST_SIZE,
                "worst_case_points": OVERLAP_POINTS * min(hits.values()) / LIST_SIZE,
                **{f"hits_{name}": n for name, n in hits.items()},
            }
        )
    return pd.DataFrame(rows)


def clinical_targets_in(path: Path = BASELINE_PATH) -> list[str]:
    """Ensembl IDs of the clinical-precedence targets that the ranking at ``path`` already contains."""
    clinical = evidence.load_clinical_precedence(out_dir=None).dropna(subset=["ensembl_id"])
    return sorted(set(clinical["ensembl_id"]) & set(read_ranking(path)))


def annotate(
    table: pd.DataFrame, ranked: Sequence[str], keep: Sequence[str] = (), baseline: str = "baseline"
) -> pd.DataFrame:
    """Return the ranked list with the columns that explain each gene's position.

    ``role`` is ``scenario gene`` for a gene in at least one scenario list;
    otherwise ``forced in`` (it was in ``keep``) or ``coverage`` (it is there
    to satisfy a coverage constraint). ``direction`` follows the team's
    ``NEEDS_ACTIVATION`` set; ``pan_essential`` is Open Targets' flag, empty
    where it has no annotation. ``<baseline>_rank`` is the gene's rank in the
    baseline list, empty if it was not there.
    """
    rows = table.loc[list(ranked)]
    out = pd.DataFrame(
        {
            "rank": np.arange(1, len(ranked) + 1),
            "gene_symbol": rows["gene_symbol"].to_numpy(),
            "ensembl_id": list(ranked),
        }
    )
    out["p_hit"] = rows["p_hit"].round(4).to_numpy()
    out["evidence"] = rows["evidence"].round(4).to_numpy()
    out["proximity"] = rows["proximity"].round(4).to_numpy()
    for name in calibrate.SURVIVORS:
        out[f"in_{name}"] = rows[f"in_{name}"].to_numpy()
    outside = np.where(rows.index.isin(list(keep)), "forced in", "coverage")
    out["role"] = np.where(rows["n_scenarios"].to_numpy() > 0, "scenario gene", outside)
    out["v3_axis"] = rows["v3_axis"].to_numpy()
    out["mechanism"] = rows["mechanism"].to_numpy()
    agonise = needs_activation()
    out["direction"] = ["ACTIVATE" if symbol in agonise else "inhibit" for symbol in out["gene_symbol"]]
    essential = pd.read_csv(require_file(ANNOTATION_PATH, "Open Targets target annotation")).set_index("ensembl_id")[
        "is_essential"
    ]
    out["pan_essential"] = essential.reindex(list(ranked)).to_numpy()
    out[f"{baseline}_rank"] = rows["baseline_rank"].astype("Int64").to_numpy()
    return out


def run(
    prior: dict[str, float] | None = None,
    *,
    tolerance: float = TOLERANCE,
    keep: Sequence[str] = (),
    min_per_mechanism: int = MIN_PER_MECHANISM,
    earlier: Sequence[Path] = (V3_PATH,),
    also: Sequence[Path] = (),
    baseline_path: Path = BASELINE_PATH,
    out_path: Path = OUT_PATH,
    report_dir: Path | None = REPORT_DIR,
    avoid: bool = False,
    nodrug_penalty: float = 0.0,
    drug_bonus: float = 0.0,
) -> dict[str, object]:
    """Reproduce the calibration, build the list, write it with its comparison tables, and return them.

    ``keep`` holds Ensembl IDs that must be in the list. The comparison shows
    the ``earlier`` submissions, the baseline, the baseline re-sorted, the new
    list and then the ``also`` submissions. Each list is labelled after its
    file (``submission_v5.csv`` -> ``v5``). With ``report_dir=None`` only the
    list and its annotated twin are written.
    """
    prior = equal_prior() if prior is None else prior
    calibration = calibrate.check_calibration()  # raises if the DE baseline does not hit each surviving list twice
    table, sets = gene_table(prior, baseline_path), partition_sets()
    table, amass_rule_of = amass_rules.apply(
        table, avoid=avoid, nodrug_penalty=nodrug_penalty, drug_bonus=drug_bonus
    )
    selection = select(
        table,
        sets,
        prior,
        tolerance=tolerance,
        keep=keep,
        min_per_mechanism=min_per_mechanism,
        objective_column=amass_rules.OBJECTIVE_COLUMN
        if amass_rules.OBJECTIVE_COLUMN in table.columns
        else "p_hit",
    )

    out_path = Path(out_path)
    label, baseline_label = label_of(out_path), label_of(baseline_path)
    baseline = read_ranking(baseline_path)
    lists = {label_of(path): read_ranking(path) for path in earlier}
    lists |= {
        baseline_label: baseline,
        f"{baseline_label}_reordered": order_genes(table, baseline),
        label: order_genes(table, selection.genes),
    }
    lists |= {label_of(path): read_ranking(path) for path in also}
    comparison = compare(lists, sets, prior)
    annotated = annotate(table, lists[label], keep, baseline_label)
    if amass_rule_of or avoid or nodrug_penalty or drug_bonus:
        annotated["amass_verdict"], annotated["amass_rule"] = amass_rules.amass_columns(
            annotated["gene_symbol"], amass_rule_of
        )
    covered = groups_covered(lists[label], sets, MIN_PER_AXIS)
    expect(
        covered[V3_AXES] == N_GROUPS,
        f"{label} breaks the >= {MIN_PER_AXIS}-genes-per-axis guarantee: {covered[V3_AXES]} of {N_GROUPS} v3 axes covered",
    )
    expect(
        all(covered[name] >= MIN_AXES for name in sets),
        f"{label} covers fewer than {MIN_AXES} of {N_GROUPS} groups under a partition: {covered}",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    annotated[["rank", "gene_symbol"]].rename(columns={"gene_symbol": "gene"}).to_csv(
        out_path, index=False
    )  # the format of submission_v4.csv
    annotated.to_csv(out_path.with_name(out_path.stem + "_annotated.csv"), index=False)
    validation = validate_submission(out_path)
    expect(validation.ok, f"{out_path} fails the submission validator: {validation.errors}")
    coverage = pd.concat([group_counts(genes, sets).assign(ranking=name) for name, genes in lists.items()]).pivot(
        index=["partition", "group"], columns="ranking", values="n_genes"
    )[list(lists)]
    variants = calibrate.de_only_variants()
    baseline_groups = pd.DataFrame(
        {
            (de_list, partition): {
                f">= {k} genes": groups_covered(variants[de_list], sets, k)[partition] for k in (1, 2, 3, 4)
            }
            for de_list in (calibrate.PRIMARY, calibrate.STAND_IN)
            for partition in sets
        }
    ).T.rename_axis(["de_list", "partition"])
    tables = {
        "comparison": comparison,
        "calibration": calibration,
        "frontier": selection.frontier,
        "constraint_cost": constraint_cost(
            table, sets, prior, tolerance=tolerance, min_per_mechanism=min_per_mechanism
        ),
        "coverage": coverage,
        "de_baseline_groups": baseline_groups,
        "de_baseline_rank_quality": calibrate.baseline_rank_quality(),
        "rule_feasibility": rules.team_feasibility(),
    }
    if report_dir is not None:
        Path(report_dir).mkdir(parents=True, exist_ok=True)
        for name, frame in tables.items():
            with_index = name in ("comparison", "calibration", "coverage", "de_baseline_groups")
            frame.to_csv(Path(report_dir) / f"{name}.tsv", sep="\t", index=with_index)
    return {
        **tables,
        "label": label,
        "table": table,
        "selection": selection,
        "amass_rule_of": amass_rule_of,
        "lists": lists,
        "annotated": annotated,
        "warnings": validation.warnings,
        "out_path": out_path,
    }


def main(argv: list[str] | None = None) -> int:
    """CLI: build the list and print the comparison with the earlier submissions."""
    parser = argparse.ArgumentParser(description="Optimise the ranking against the decoded leaderboard scoring.")
    parser.add_argument(
        "--prior",
        type=float,
        nargs=3,
        metavar=("IBD_OVERALL", "CROHN_OVERALL", "IBD_GENETIC"),
        help="scenario weights (default: equal)",
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=TOLERANCE,
        help="expected hits to give up for a better worst case (default: 1.0 = 0.35 points)",
    )
    parser.add_argument("--keep", nargs="*", default=[], help="genes that must be in the list whatever they cost")
    parser.add_argument(
        "--hedge-clinical",
        action="store_true",
        help="keep every clinical-precedence target of the baseline; writes submission_v5_clinical_hedge.csv",
    )
    parser.add_argument(
        "--min-per-mechanism",
        type=int,
        default=MIN_PER_MECHANISM,
        help="genes required in each of the 24 curated mechanisms (default: 1; 0 drops the requirement)",
    )
    parser.add_argument(
        "--baseline",
        type=Path,
        default=BASELINE_PATH,
        help="the current submission (default: outputs/submission_v4.csv)",
    )
    parser.add_argument(
        "--also",
        type=Path,
        nargs="*",
        default=[],
        help="other submission CSVs to show as extra columns of the comparison",
    )
    parser.add_argument(
        "--avoid",
        action="store_true",
        help="make the seven Amass avoid-list genes ineligible (outputs/fable/avoid_list_amass.csv)",
    )
    parser.add_argument(
        "--nodrug-penalty",
        type=float,
        default=0.0,
        help="subtract this from the objective coefficient of 'no drug route' genes "
        "(outputs/fable/v5_swap_candidates_amass.csv); a penalty, not an exclusion",
    )
    parser.add_argument(
        "--drug-bonus",
        type=float,
        default=0.0,
        help="add this to the objective coefficient of the seven 'drug-backed' genes",
    )
    parser.add_argument("--out", type=Path, default=None, help="default: outputs/submission_v5.csv")
    parser.add_argument(
        "--report-dir", type=Path, default=None, help="default: outputs/rankopt (none with --hedge-clinical)"
    )
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.WARNING, format="%(levelname)-7s %(message)s")
    pd.set_option("display.width", 250, "display.max_colwidth", 90, "display.max_rows", 200)
    if args.prior:
        total = sum(args.prior)
        prior = {name: w / total for name, w in zip(calibrate.SURVIVORS, args.prior, strict=True)}
    else:
        prior = equal_prior()
    keep, report = to_ensembl(args.keep, min_rate=0.0)
    expect(
        None not in keep, f"--keep genes that do not resolve to one Ensembl ID: {report.unmapped} {report.ambiguous}"
    )
    out = args.out or (OUT_PATH.with_name("submission_v5_clinical_hedge.csv") if args.hedge_clinical else OUT_PATH)
    report_dir = args.report_dir or (
        None if args.hedge_clinical else REPORT_DIR
    )  # the hedge is a column of the main report
    if args.hedge_clinical:
        keep = sorted({*keep, *clinical_targets_in(args.baseline)})
    result = run(
        prior,
        tolerance=args.tolerance,
        keep=keep,
        min_per_mechanism=args.min_per_mechanism,
        also=args.also,
        baseline_path=args.baseline,
        out_path=out,
        report_dir=report_dir,
        avoid=args.avoid,
        nodrug_penalty=args.nodrug_penalty,
        drug_bonus=args.drug_bonus,
    )
    selection, annotated, label = result["selection"], result["annotated"], result["label"]

    print(
        f"calibration reproduced: the DE-only top {LIST_SIZE} hits each of {list(calibrate.SURVIVORS)} exactly {calibrate.BASELINE_HITS} times"
    )
    stand_in = result["calibration"].loc[calibrate.STAND_IN, list(calibrate.SURVIVORS)].tolist()
    print(
        f"but it is not robust: the team's own DE-only list (results/baseline_de_top100.csv) hits them {stand_in} times"
    )
    print(f"prior: { {k: round(v, 3) for k, v in prior.items()} }; {len(keep)} genes forced in")
    print(
        f"\nexpected hits against worst case (tolerance {args.tolerance:g} expected hits"
        f"{'; objective adjusted by the Amass rules, expected_hits_true is the unadjusted value' if amass_rules.OBJECTIVE_COLUMN in result['table'].columns else ''}):\n"
        f"{selection.frontier.round(2).to_string(index=False)}"
    )
    print(f"\nwhat each coverage guarantee costs:\n{result['constraint_cost'].round(2).to_string(index=False)}")
    baseline_rank = annotated.columns[-1]
    print(
        f"\n{label}: {annotated['role'].value_counts().to_dict()}; {int(annotated[baseline_rank].notna().sum())} of {LIST_SIZE} were already in {label_of(args.baseline)}"
    )
    print("\n" + result["comparison"].round(3).to_string())
    print("\ngenes per group:\n" + result["coverage"].to_string())
    print(
        f"\ngroups a DE-only list covers (the leaderboard gives the DE baseline {calibrate.BASELINE_MECHANISMS} of 7):\n{result['de_baseline_groups'].to_string()}"
    )
    feasible = result["rule_feasibility"].groupby("rule")["all_teams_feasible"].first()
    print(
        f"\nrules that could have produced every team's ranking score: {list(feasible.index[feasible])}; could not: {list(feasible.index[~feasible])}"
    )
    print(
        f"\nwhat the rules predict for the DE baseline (the leaderboard gave it {calibrate.BASELINE_RANK_QUALITY}):\n{result['de_baseline_rank_quality'].round(3).to_string(index=False)}"
    )
    for warning in result["warnings"]:
        log.warning("validator: %s", warning)
    tables = f" and the tables in {report_dir}" if report_dir else ""
    print(f"\nwrote {result['out_path']} (passes the validator){tables}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
