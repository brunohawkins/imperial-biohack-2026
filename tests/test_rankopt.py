"""Ticket 5: calibration, scenario-robust selection, ordering rules and partition coverage."""

import numpy as np
import pandas as pd
import pytest

from pipeline.paths import OUTPUT_DIR
from pipeline.validate import validate_submission
from rankopt import amass_rules, calibrate, optimise, partitions, rules
from rankopt.partitions import V3_AXES

A, B, C = calibrate.SURVIVORS
FEASIBLE = ("mean_precision_at_k", "reciprocal_rank_sum", "linear_position")


@pytest.fixture(scope="module")
def cached_dge(dge):
    """Serve the session's DGE table instead of re-reading the workbook."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr("pipeline.evidence.load_dge", lambda **kwargs: dge)
        yield dge


@pytest.fixture(scope="module")
def built(cached_dge, tmp_path_factory):
    out = tmp_path_factory.mktemp("rankopt")
    return optimise.run(out_path=out / "submission_v5.csv", report_dir=out / "report")


# ---------------------------------------------------------------- calibration


def test_calibration_reproduces_the_leaderboard_baseline(cached_dge):
    table = calibrate.check_calibration()
    row = table.loc[calibrate.PRIMARY]
    assert row[list(calibrate.SURVIVORS)].tolist() == [2, 2, 2]  # 0.70 / 35 x 100 = 2 hits
    assert row[list(calibrate.RULED_OUT)].to_dict() == {
        "clinical_precedence": 3,
        "pinnacle_136": 3,
        "curated_45": 1,
        "genetics_coloc_top100": 1,
    }


def test_calibration_stops_when_the_baseline_does_not_hit_each_list_twice(cached_dge, monkeypatch):
    real = calibrate.de_only_variants()
    itga4 = "ENSG00000115232"  # one of the two hits under every surviving list
    assert itga4 in real[calibrate.PRIMARY]
    without = {**real, calibrate.PRIMARY: [g for g in real[calibrate.PRIMARY] if g != itga4]}
    monkeypatch.setattr(calibrate, "de_only_variants", lambda dge=None: without)
    with pytest.raises(
        AssertionError,
        match=r"calibration does not reproduce: .* got \{'ot_ibd_overall': 1, 'ot_crohn_overall': 1, 'ot_ibd_genetic': 1\}",
    ):
        calibrate.check_calibration()


def test_the_teams_own_de_only_list_does_not_reproduce_it(cached_dge):
    table = calibrate.calibration_table()
    stand_in = table.loc[calibrate.STAND_IN]
    assert stand_in[list(calibrate.SURVIVORS)].tolist() == [
        9,
        7,
        8,
    ]  # under results/baseline_de_top100.csv the three lists are far from 2
    assert stand_in[list(calibrate.RULED_OUT)].tolist() == [3, 3, 1, 1]  # and nothing scores exactly 2
    variants = calibrate.de_only_variants()
    assert (
        len(set(variants[calibrate.STAND_IN]) & set(variants[calibrate.PRIMARY])) == 4
    )  # the two DE-only lists barely overlap
    assert all(len(genes) == len(set(genes)) == 100 for genes in variants.values())


def test_calibration_hinges_on_the_de_definition_and_separates_lists_by_one_gene(cached_dge):
    table = calibrate.calibration_table()
    assert table.loc["focus_cell_types_log10q", list(calibrate.SURVIVORS)].tolist() == [
        3,
        2,
        3,
    ]  # another DE list, another verdict
    assert table.loc["all_cell_types_abs_log2fc", list(calibrate.SURVIVORS)].tolist() == [1, 0, 1]
    power = calibrate.discrimination()
    assert power["ot_ibd_genes"] == 500 and power["de_top100_among_them"] == 9
    assert power["p_random_list_scores_exactly_2"] == pytest.approx(0.30, abs=0.01)  # passing the test is not rare
    assert power["p_random_list_scores_1_to_3"] == pytest.approx(0.78, abs=0.01)


def test_three_scenarios_of_one_hundred_genes_and_how_they_overlap():
    lists = {name: set(series.index) for name, series in calibrate.scenarios().items()}
    assert list(lists) == [A, B, C] and all(len(genes) == 100 for genes in lists.values())
    assert (len(lists[A] & lists[B]), len(lists[A] & lists[C]), len(lists[B] & lists[C])) == (65, 73, 57)
    assert len(lists[A] | lists[B] | lists[C]) == 150 and len(lists[A] & lists[B] & lists[C]) == 45
    rankings = calibrate.scenario_rankings()
    for name, series in calibrate.scenarios().items():
        assert list(rankings[name].index[:100]) == list(series.index) and rankings[name].is_monotonic_decreasing


def test_other_open_targets_lists_also_pass_the_calibration(cached_dge):
    de_top = set(calibrate.de_only_variants()[calibrate.PRIMARY])
    hits = {name: len(genes & de_top) for name, genes in calibrate.other_ot_lists().items()}
    assert hits["ot ulcerative colitis / overall"] == 4  # ruled out
    assert (
        hits["ot inflammatory bowel disease / dt_literature"] == 2
        and hits["ot Crohn disease / dt_genetic_association"] == 2
    )  # not ruled out
    assert all(len(genes) == 100 for genes in calibrate.other_ot_lists().values())
    assert not any("dt_clinical" in name for name in hits)  # fewer than 100 genes carry a clinical score


def test_rules_are_checked_against_the_baselines_own_ranking_score(cached_dge):
    table = calibrate.baseline_rank_quality().set_index(["de_list", "scenario"])
    primary = table.loc[(calibrate.PRIMARY, A)]
    assert primary["hits"] == 2 and primary["hit_ranks"] == "EGFR 36, ITGA4 55"
    assert primary["linear_position"] == pytest.approx(
        15 * ((101 - 36) + (101 - 55)) / 5050
    )  # 0.33: nearest to the leaderboard's 0.31
    assert abs(primary["linear_position"] - calibrate.BASELINE_RANK_QUALITY) < 0.03
    assert primary["mean_precision_at_k"] == pytest.approx(0.248, abs=1e-3) and primary[
        "reciprocal_rank_sum"
    ] == pytest.approx(0.133, abs=1e-3)
    assert table.loc[(calibrate.PRIMARY, B), "hit_ranks"] == "ITGA4 55, IRF1 86"
    assert (
        table.loc[calibrate.STAND_IN, "linear_position"] > 0.85
    ).all()  # the team's list would have earned three times 0.31


def test_calibration_cli_prints_the_table_and_its_limits(cached_dge, capsys):
    assert calibrate.main() == 0
    printed = capsys.readouterr().out
    assert (
        "REPRODUCED with all_cell_types_log10q: 2 hits under each of ['ot_ibd_overall', 'ot_crohn_overall', 'ot_ibd_genetic']"
        in printed
    )
    assert "NOT ROBUST: the team's own DE-only list (results/baseline_de_top100.csv) scores [9, 7, 8]" in printed
    assert (
        "also consistent (2 hits): ['ot inflammatory bowel disease / dt_literature', 'ot Crohn disease / dt_genetic_association'"
        in printed
    )
    assert "a random 100 of those scores exactly 2 with probability 0.30" in printed


# ----------------------------------------------------------------- partitions


def test_v3_axes_come_from_rank_v3_and_count_what_v3_counts():
    axes = partitions.load_v3_axes()
    assert list(axes) == [
        "cytokine_signalling",
        "leukocyte_trafficking",
        "innate_sensing_autophagy",
        "epithelial_barrier",
        "tcell_tolerance",
        "fibrosis_stroma",
        "metabolic_oxidative",
    ]
    sets = partitions.partition_sets()
    v3 = pd.read_csv(OUTPUT_DIR / "submission_v3_annotated.csv")
    mine = partitions.group_counts(v3["ensembl_id"], {V3_AXES: sets[V3_AXES]}).set_index("group")["n_genes"]
    theirs = v3["axis"].value_counts()
    # v3 annotated IL36R under its old symbol IL1RL2 and so missed that it sits on the cytokine axis
    assert (mine - theirs.reindex(mine.index)).to_dict() == {**dict.fromkeys(axes, 0), "cytokine_signalling": 1}
    assert mine.min() == 4 and partitions.v3_axis_of()["ENSG00000115598"] == "cytokine_signalling"
    with pytest.raises(AssertionError, match="expected exactly one top-level assignment to NOT_THERE, found 0"):
        partitions.read_literal(partitions.V3_SCRIPT, "NOT_THERE")


def test_alternative_partitions_are_seven_way_and_use_every_mechanism_once(monkeypatch):
    sets = partitions.partition_sets()
    assert list(sets) == [V3_AXES, "pathway", "cell_type", "drug_class"] and all(
        len(groups) == 7 for groups in sets.values()
    )
    for name, groups in partitions.ALTERNATIVES.items():
        assigned = [m for members in groups.values() for m in members]
        assert len(assigned) == len(set(assigned)) == 24, name
    for path in ("submission_v3.csv", "submission_v4.csv"):
        assert partitions.groups_covered(optimise.read_ranking(OUTPUT_DIR / path), sets, 4) == {
            V3_AXES: 7,
            "pathway": 7,
            "cell_type": 6,
            "drug_class": 7,
        }
    assert partitions.groups_covered([], sets, 1) == dict.fromkeys(sets, 0)
    broken = {**partitions.ALTERNATIVES, "pathway": {**partitions.ALTERNATIVES["pathway"], "tnf_superfamily": ()}}
    monkeypatch.setattr(partitions, "ALTERNATIVES", broken)
    with pytest.raises(
        AssertionError,
        match=r"partition 'pathway' must use each of the 24 curated mechanisms exactly once; off by \['TNF signalling'\]",
    ):
        partitions.partition_sets()


def test_baseline_three_of_seven_is_not_reproduced_by_the_v3_axes(cached_dge):
    sets = partitions.partition_sets()
    variants = calibrate.de_only_variants()

    def covered(de_list, partition):
        return [partitions.groups_covered(variants[de_list], sets, k)[partition] for k in (1, 2, 3, 4)]

    assert calibrate.BASELINE_MECHANISMS == 3
    assert covered(calibrate.PRIMARY, V3_AXES) == [5, 1, 1, 1] and covered(calibrate.STAND_IN, V3_AXES) == [
        6,
        6,
        4,
        1,
    ]  # never 3
    assert covered(calibrate.PRIMARY, "pathway") == [5, 3, 3, 2] and covered(calibrate.PRIMARY, "drug_class") == [
        6,
        3,
        3,
        3,
    ]  # other carvings give 3


# ---------------------------------------------------------------------- rules


def test_rules_by_hand():
    hits = np.array([1.0, 0.0, 1.0, 0.0])
    assert rules.ndcg(hits) == pytest.approx((1 + 1 / np.log2(4)) / sum(1 / np.log2(i + 1) for i in range(1, 5)))
    assert rules.mean_precision_at_k(hits) == pytest.approx((1 + 1 / 2 + 2 / 3 + 2 / 4) / 4)
    assert rules.average_precision(hits) == pytest.approx((1 + 2 / 3) / 4)
    assert rules.mrr_hits(hits) == pytest.approx((1 + 1 / 3) / 2)
    assert rules.reciprocal_rank_sum(hits) == pytest.approx((1 + 1 / 3) / (1 + 1 / 2 + 1 / 3 + 1 / 4))
    assert rules.linear_position(hits) == pytest.approx((4 + 2) / 10)
    for rule in rules.RULES.values():
        assert rule(np.ones(7)) == pytest.approx(
            1.0 if rule is not rules.mrr_hits else sum(1 / i for i in range(1, 8)) / 7
        )
        assert rule(np.zeros(7)) == 0.0
    assert rules.score_rules(["a", "b", "c", "d"], {"a", "c", "z"}) == {
        name: rule(hits) for name, rule in rules.RULES.items()
    }


def test_a_low_ranked_extra_hit_lowers_only_the_mean_reciprocal_rank():
    few, more = np.array([1.0, 1.0, 0.0, 0.0]), np.array([1.0, 1.0, 0.0, 1.0])
    for name, rule in rules.RULES.items():
        assert (rule(more) < rule(few)) == (name == "mrr_hits"), name


def test_only_position_weighted_sums_could_have_produced_every_teams_score():
    table = rules.team_feasibility()
    assert table["team"].nunique() == 10 and len(table) == 60
    feasible = table.groupby("rule")["all_teams_feasible"].first()
    assert sorted(feasible.index[feasible]) == sorted(FEASIBLE) and sorted(feasible.index[~feasible]) == [
        "average_precision",
        "mrr_hits",
        "ndcg",
    ]
    best = table.set_index(["rule", "team"])["best_placement"]
    assert best[("ndcg", "Nodal")] == pytest.approx(8.99, abs=0.02)  # 48 hits cannot earn Nodal's 10.27 under nDCG
    assert best[("ndcg", "Base Coders")] < 10.19 and best[("ndcg", "The Fourth Codon")] > 7.87
    assert best[("mrr_hits", "The Fourth Codon")] == pytest.approx(1.55, abs=0.01) and best[
        ("average_precision", "EEEcon Tech")
    ] == pytest.approx(9.0)
    assert (table["worst_placement"] <= table["best_placement"]).all()
    linear = table[table["rule"] == "linear_position"].set_index("team")
    assert linear["feasible"].all() and linear.loc["Nodal", "best_placement"] == pytest.approx(15 * 48 * 153 / 2 / 5050)


# ------------------------------------------------------------------ selection


def synthetic(members: dict[str, str], evidence: dict[str, float] | None = None) -> tuple[pd.DataFrame, dict[str, str]]:
    """A small gene table: ``members`` maps a gene name to the scenario letters (a, b, c) that contain it."""
    ids = {name: f"ENSG{i:011d}" for i, name in enumerate(members, 1)}
    table = pd.DataFrame(index=pd.Index(list(ids.values()), name="ensembl_id"))
    table["gene_symbol"] = list(members)
    for letter, scenario in zip("abc", calibrate.SURVIVORS, strict=True):
        table[f"in_{scenario}"] = [letter in which for which in members.values()]
    table["p_hit"] = table[[f"in_{s}" for s in calibrate.SURVIVORS]].sum(axis=1) / 3
    table["evidence"] = [(evidence or {}).get(name, 0.0) for name in members]
    table["proximity"] = table["evidence"]
    table["baseline_rank"] = np.nan
    table["eligible"] = True
    return table, ids


POOL = {"T1": "abc", "AC1": "ac", "AC2": "ac", "B1": "b", "B2": "b", "N1": ""}
STRENGTH = {"T1": 1.0, "AC1": 0.9, "AC2": 0.8, "B1": 0.5, "B2": 0.4}
NO_AXES = {V3_AXES: {}}


def pick(table, ids, **kwargs):
    chosen = optimise.select(table, kwargs.pop("sets", NO_AXES), size=3, min_per_mechanism=0, **kwargs)
    names = {gene_id: name for name, gene_id in ids.items()}
    return chosen, sorted(names[g] for g in chosen.genes)


def test_selection_maximises_expected_hits_and_buys_a_better_worst_case_when_it_is_cheap():
    table, ids = synthetic(POOL, STRENGTH)
    greedy, genes = pick(table, ids, tolerance=0.2)
    assert (
        genes == ["AC1", "AC2", "T1"] and greedy.expected_hits == pytest.approx(7 / 3) and greedy.min_hits == 1
    )  # hits 3 / 1 / 3
    assert greedy.frontier[["worst_case_at_least", "expected_hits"]].round(3).values.tolist() == [[1, 2.333], [2, 2.0]]
    assert greedy.frontier["within_tolerance"].tolist() == [True, False] and greedy.frontier["chosen"].tolist() == [
        True,
        False,
    ]
    hedged, genes = pick(table, ids, tolerance=0.5)  # one more worst-case hit for a third of an expected hit
    assert (
        genes == ["AC1", "B1", "T1"] and hedged.expected_hits == pytest.approx(2.0) and hedged.min_hits == 2
    )  # hits 2 / 2 / 2
    assert hedged.frontier["chosen"].tolist() == [False, True]  # and the better-evidenced gene of each tied pair


def test_selection_prefers_a_gene_the_baseline_already_has_when_nothing_else_separates_two():
    table, ids = synthetic({"T1": "abc", "AC1": "ac", "AC2": "ac"}, {"T1": 1.0, "AC1": 0.9, "AC2": 0.9})
    table.loc[ids["AC2"], "baseline_rank"] = 40.0
    chosen = optimise.select(table, NO_AXES, size=2, min_per_mechanism=0)
    assert sorted(table.loc[chosen.genes, "gene_symbol"]) == ["AC2", "T1"]
    table.loc[ids["AC1"], "proximity"] = 0.95  # but a better gene still wins
    chosen = optimise.select(table, NO_AXES, size=2, min_per_mechanism=0)
    assert sorted(table.loc[chosen.genes, "gene_symbol"]) == ["AC1", "T1"]


def test_selection_honours_forced_genes_axis_floors_and_ineligibility():
    table, ids = synthetic(POOL, STRENGTH)
    _, genes = pick(table, ids, tolerance=0.5, keep=[ids["B2"]])
    assert genes == ["AC1", "B2", "T1"]
    floor = {V3_AXES: {"some_axis": {ids["N1"]}}}
    with_filler, genes = pick(table, ids, sets=floor, min_per_axis=1)
    assert genes == ["AC1", "N1", "T1"] and with_filler.expected_hits == pytest.approx(5 / 3)  # the filler costs a slot
    with pytest.raises(RuntimeError, match="no list of 3 genes satisfies the coverage constraints"):
        pick(table, ids, sets=floor, min_per_axis=2)
    table.loc[ids["T1"], "eligible"] = False
    _, genes = pick(table, ids, tolerance=0.0)
    assert "T1" not in genes
    with pytest.raises(AssertionError, match="--keep genes that are not eligible candidates"):
        pick(table, ids, keep=[ids["T1"]])


def test_selection_covers_six_of_seven_groups_of_an_alternative_partition():
    table, ids = synthetic(
        {"T1": "abc", "T2": "abc", "X": "", "Y": "", "Z": ""}, {"T1": 1.0, "T2": 0.9, "X": 0.3, "Y": 0.2, "Z": 0.1}
    )
    groups = {f"g{i}": {ids["X"]} for i in (1, 2, 3)} | {f"g{i}": {ids["Y"]} for i in (4, 5, 6)} | {"g7": {ids["Z"]}}
    sets = {V3_AXES: {}, "alt": groups}

    def choose(min_axes):
        chosen = optimise.select(table, sets, size=2, min_per_axis=1, min_axes=min_axes, min_per_mechanism=0)
        return sorted(table.loc[chosen.genes, "gene_symbol"])

    assert choose(0) == ["T1", "T2"]
    assert choose(3) == ["T1", "X"]  # one gene buys three groups
    assert choose(6) == ["X", "Y"]  # six of seven needs both, and no room is left for a hit
    with pytest.raises(RuntimeError, match="coverage constraints"):
        choose(7)
    with pytest.raises(AssertionError, match="partition 'alt' has 6 groups, expected 7"):
        optimise.select(table, {V3_AXES: {}, "alt": dict(list(groups.items())[:6])}, size=2, min_per_mechanism=0)


def test_ordering_is_strictly_by_hit_probability_and_spreads_each_scenarios_hits_through_a_tie():
    members = {"T1": "abc", "AB1": "ab", "AB2": "ab", "AC1": "ac", "BC1": "bc", "N1": "", "N2": "", "T2": "abc"}
    table, ids = synthetic(members, {"T1": 0.5, "T2": 0.9, "AB1": 0.9, "AB2": 0.8, "AC1": 0.95, "BC1": 0.7})
    table.loc[ids["N2"], "baseline_rank"] = 7.0
    order = [table.at[g, "gene_symbol"] for g in optimise.order_genes(table, list(ids.values()))]
    # p = 1 by evidence; then the p = 2/3 tie: the two AB genes take the quarter points, AC and BC the middle;
    # then the genes in no list, where the baseline's order decides
    assert order == ["T2", "T1", "AB1", "AC1", "BC1", "AB2", "N2", "N1"]
    by_evidence_alone = ["T2", "T1", "AC1", "AB1", "AB2", "BC1"]  # would leave scenario c's second hit last in the tie
    assert order[:6] != by_evidence_alone and sorted(order[2:6]) == sorted(by_evidence_alone[2:])
    table["p_hit"] = [1.0, 0.8, 0.8, 0.6, 0.6, 0.0, 0.0, 1.0]  # an unequal prior breaks the tie between AB and the rest
    assert [table.at[g, "gene_symbol"] for g in optimise.order_genes(table, list(ids.values()))][2:6] == [
        "AB1",
        "AB2",
        "AC1",
        "BC1",
    ]
    with pytest.raises(AssertionError, match="genes missing from the gene table"):
        optimise.order_genes(table, ["ENSG00000000000"])


def test_sorting_by_hit_probability_maximises_every_position_weighted_rule():
    rng = np.random.default_rng(0)
    p = rng.choice([0.0, 1 / 3, 2 / 3, 1.0], size=100)  # each linear rule's expectation is the rule applied to p
    for name in FEASIBLE:
        best = rules.RULES[name](np.sort(p)[::-1])
        assert all(rules.RULES[name](rng.permutation(p)) <= best + 1e-12 for _ in range(200)), name


# ------------------------------------------------------------ reading inputs


def test_submissions_are_read_in_either_format_and_must_resolve(tmp_path):
    v3, v4 = (
        optimise.read_ranking(OUTPUT_DIR / "submission_v3.csv"),
        optimise.read_ranking(OUTPUT_DIR / "submission_v4.csv"),
    )
    assert (
        v3[:2] == v4[:2] == ["ENSG00000115232", "ENSG00000096968"] and len(v3) == len(v4) == 100
    )  # rank,gene_symbol,ensembl_id and rank,gene
    assert v4 == list(pd.read_csv(OUTPUT_DIR / "submission_v4_annotated.csv")["ensembl_id"])
    assert optimise.label_of(OUTPUT_DIR / "submission_v4.csv") == "v4"
    bad = tmp_path / "submission_bad.csv"
    pd.DataFrame(
        {"rank": range(1, 101), "gene": ["NOTAGENE", *pd.read_csv(OUTPUT_DIR / "submission_v4.csv")["gene"][1:]]}
    ).to_csv(bad, index=False)
    with pytest.raises(AssertionError, match=r"genes that do not resolve to one Ensembl ID: \['NOTAGENE'\]"):
        optimise.read_ranking(bad)
    pd.DataFrame({"rank": range(1, 100), "ensembl_id": v3[:99]}).to_csv(bad, index=False)
    with pytest.raises(AssertionError, match="expected 100 distinct genes, got 99"):
        optimise.read_ranking(bad)
    pd.DataFrame({"position": range(1, 101), "gene": v3}).to_csv(bad, index=False)
    with pytest.raises(AssertionError, match="need 'rank' and one of 'ensembl_id', 'gene', 'gene_symbol'"):
        optimise.read_ranking(bad)


def test_direction_flags_follow_the_teams_current_list():
    agonise = optimise.needs_activation()
    assert {"IL10", "IL10RA", "IL10RB", "NOD2", "XIAP", "TNFAIP3"} <= agonise
    assert {"PPARG", "VDR"} <= agonise  # added after the UC validation caught PPARG in the top 3
    assert "TNF" not in agonise and "ITGA4" not in agonise


def test_gene_table_gives_each_gene_its_scenario_share_and_flags_what_cannot_be_submitted(caplog):
    with caplog.at_level("WARNING", logger="pipeline"):
        table = optimise.gene_table()
    assert (
        sorted(table["p_hit"].round(3).unique()) == [0.0, 0.333, 0.667, 1.0]
        and table["n_scenarios"].value_counts().to_dict()[3] == 45
    )
    nod2, hspa1l = table.loc["ENSG00000167207"], table.loc["ENSG00000204390"]
    assert (
        nod2["p_hit"] == pytest.approx(1.0)
        and nod2["evidence"] > 0.98
        and nod2["proximity"] > 0.99
        and nod2["eligible"]
    )
    assert hspa1l["excluded"] == "heat_shock" and not hspa1l["eligible"] and hspa1l["n_scenarios"] == 2
    assert "150 -> 149 genes (1 lost; e.g. ['HSPA1L (heat_shock)'])" in caplog.text
    assert table["evidence"].between(0, 1).all() and table["proximity"].between(0, 1).all()
    assert (table.loc[table["n_scenarios"] == 0, "evidence"] == 0).all() and (
        table.loc[table["n_scenarios"] > 0, "evidence"] > 0
    ).all()
    tnf = table.loc[
        "ENSG00000232810"
    ]  # in both overall lists, absent from the genetic one: judged on the lists it is in
    assert tnf["n_scenarios"] == 2 and tnf["evidence"] > 0.8 > tnf["proximity"]
    assert table["baseline_rank"].notna().sum() == 100 and table.loc[table["baseline_rank"].notna(), "eligible"].all()
    skewed = optimise.gene_table({A: 0.6, B: 0.3, C: 0.1})
    only_a = skewed[f"in_{A}"] & ~skewed[f"in_{B}"] & ~skewed[f"in_{C}"]
    assert skewed.loc[only_a, "p_hit"].round(6).unique().tolist() == [0.6]
    with pytest.raises(AssertionError, match="prior must give non-negative weights summing to 1"):
        optimise.gene_table({A: 0.6, B: 0.6, C: 0.1})


# --------------------------------------------------------- the list we submit


def test_v5_is_at_least_as_good_as_v4_under_every_scenario_and_better_in_the_worst_case(built):
    table = built["comparison"]
    assert list(table.columns) == ["v3", "v4", "v4_reordered", "v5"]
    hits = table.loc["overlap"].loc[[f"hits | {name}" for name in calibrate.SURVIVORS]]
    assert hits["v3"].tolist() == [61, 49, 44]  # 21.35 / 17.15 / 15.40 points
    assert hits["v5"].tolist() == [85, 77, 78]  # 29.75 / 26.95 / 27.30
    assert hits["v4"].tolist() == hits["v4_reordered"].tolist() and (hits["v5"] >= hits["v4"]).all()
    points = table.loc["overlap"]
    assert points.loc["points of 35 | expected", ["v3", "v5"]].round(2).tolist() == [17.97, 28.0]
    assert points.loc["points of 35 | worst case", ["v3", "v5"]].round(2).tolist() == [15.4, 26.95]
    for row in ("points of 35 | expected", "points of 35 | worst case"):
        assert (
            points.loc[row, "v5"] > points.loc[row, "v4"] + 2 > points.loc[row, "v3"] + 2
        )  # each version improves on the last
    selection = built["selection"]
    assert selection.expected_hits == pytest.approx(80.0) and selection.min_hits == 77 and len(selection.frontier) == 1


def test_v5_is_sorted_by_hit_probability_and_is_a_valid_submission(built):
    v5 = built["annotated"]
    assert (
        list(v5.columns[:3]) == ["rank", "gene_symbol", "ensembl_id"]
        and v5["rank"].tolist() == list(range(1, 101))
        and v5["ensembl_id"].is_unique
    )
    assert v5["p_hit"].is_monotonic_decreasing and v5["p_hit"].round(3).value_counts().to_dict() == {
        0.667: 52,
        1.0: 45,
        0.0: 2,
        0.333: 1,
    }
    assert v5["evidence"].head(45).is_monotonic_decreasing  # one kind of gene in the top block: strongest first
    assert v5["role"].value_counts().to_dict() == {"scenario gene": 98, "coverage": 2}
    assert v5.loc[v5["role"] == "coverage", "gene_symbol"].tolist() == [
        "GPX1",
        "CR1",
    ]  # oxidative stress and complement have no scenario gene
    assert v5["gene_symbol"].head(5).tolist() == ["NOD2", "IL12B", "ITGA4", "TYK2", "JAK2"]
    assert set(v5.loc[v5["direction"] == "ACTIVATE", "gene_symbol"]) == {
        "NOD2",
        "IL10",
        "PTPN2",
        "IL2RA",
        "CARD9",
        "IL10RA",
        "ADAM17",
        "IL10RB",
        "ATG16L1",
        "PPARG",
    }
    written = pd.read_csv(built["out_path"])
    assert (
        written.columns.tolist() == ["rank", "gene"] and written["gene"].tolist() == v5["gene_symbol"].tolist()
    )  # the format of submission_v4.csv
    assert validate_submission(built["out_path"]).ok
    v4 = optimise.read_ranking(OUTPUT_DIR / "submission_v4.csv")
    assert int(v5["v4_rank"].notna().sum()) == len(set(v4) & set(v5["ensembl_id"])) >= 70  # most of v4 survives
    assert v5.set_index("ensembl_id")["v4_rank"].dropna().astype(int).to_dict() == {
        g: r for r, g in enumerate(v4, 1) if g in set(v5["ensembl_id"])
    }
    flagged = v5.set_index("gene_symbol")["pan_essential"]
    assert (
        flagged["PPAT"] is True and flagged["TNF"] is False and flagged.isna().sum() == 40
    )  # carried as a flag, not used to drop genes


def test_v5_spreads_every_scenarios_hits_through_the_two_of_three_tie(built):
    v5 = built["annotated"]
    tie = v5[v5["p_hit"].round(3) == 0.667]
    assert tie["rank"].tolist() == list(range(46, 98))
    halves = [tie.iloc[:26], tie.iloc[26:]]
    for scenario in calibrate.SURVIVORS:  # each scenario misses about a third of the tie, in both halves alike
        misses = [int((~half[f"in_{scenario}"]).sum()) for half in halves]
        assert abs(misses[0] - misses[1]) <= 1, (scenario, misses)
        kind = tie[~tie[f"in_{scenario}"]]
        assert kind["evidence"].is_monotonic_decreasing  # strongest first within each kind
    assert (
        tie.set_index("gene_symbol").loc["TNF", "rank"] <= 50
    )  # an approved target is not left at the foot of the tie

    table, hidden = built["table"], {name: set(series.index) for name, series in calibrate.scenarios().items()}
    by_evidence = list(
        table.loc[built["lists"]["v5"]]
        .reset_index()
        .sort_values(["p_hit", "evidence"], ascending=False, kind="stable")["ensembl_id"]
    )
    gain = {}
    for name in FEASIBLE:
        interleaved = [rules.RULES[name](rules.hit_vector(built["lists"]["v5"], genes)) for genes in hidden.values()]
        plain = [rules.RULES[name](rules.hit_vector(by_evidence, genes)) for genes in hidden.values()]
        assert np.mean(interleaved) == pytest.approx(np.mean(plain))  # the expectation does not depend on how ties fall
        gain[name] = min(interleaved) - min(plain)  # the worst case does
    assert (
        gain["reciprocal_rank_sum"] > 0.003 and gain["mean_precision_at_k"] > 0.015 and gain["linear_position"] > 0.02
    )  # up to 0.4 points of 15


def test_v5_keeps_every_coverage_guarantee(built):
    coverage = built["comparison"].loc["coverage"]
    for column in ("v3", "v4", "v5"):
        assert (
            coverage.loc["groups of 7 with >= 4 genes | v3_axes", column] == 7
            and coverage.loc["fewest genes on any v3 axis", column] == 4
        )
        assert coverage.loc["curated mechanisms of 24 with >= 1 gene", column] == 24
        assert (
            min(
                coverage.loc[f"groups of 7 with >= 4 genes | {name}", column]
                for name in ("pathway", "cell_type", "drug_class")
            )
            == 6
        )
    assert (
        built["coverage"].loc[V3_AXES, "v5"].min() == 4
        and built["coverage"]["v5"].groupby("partition").size().eq(7).all()
    )


def test_reordering_v4_alone_helps_every_rule_under_every_scenario(built):
    ranking = built["comparison"].loc["ranking"]
    assert (
        len(ranking) == 6 * 5 and (ranking["v4_reordered"] >= ranking["v4"]).all()
    )  # no rule is traded off, feasible or not
    gain = ranking["v4_reordered"] - ranking["v4"]
    assert (
        gain["mean_precision_at_k | expected"] > 0.1 and gain["linear_position | expected"] > 0.08
    )  # 1.5 and 1.2 points of 15


def test_v5_ranks_better_than_reordered_v4_in_expectation_and_in_the_worst_case(built):
    ranking = built["comparison"].loc["ranking"]
    for rule in FEASIBLE:
        assert ranking.loc[f"{rule} | expected", "v5"] > ranking.loc[f"{rule} | expected", "v4_reordered"]
        assert ranking.loc[f"{rule} | worst case", "v5"] > ranking.loc[f"{rule} | worst case", "v4_reordered"] + 0.03
    assert ranking.loc["linear_position | expected", ["v3", "v5"]].round(3).tolist() == [0.665, 0.898]
    mrr = ranking[ranking.index.str.startswith("mrr_hits")]
    assert (
        mrr.index.str.contains("cannot be the formula").all()
        and ranking.index.str.contains("ndcg \\(cannot be the formula\\)").sum() == 5
    )
    p = built["table"].loc[built["lists"]["v5"], "p_hit"].to_numpy()
    assert ranking.loc["linear_position | expected", "v5"] == pytest.approx(
        rules.linear_position(p)
    )  # linear rule: its expectation is the rule of p


def test_what_each_guarantee_costs_and_what_v5_gives_up_outside_the_three_scenarios(built):
    cost = built["constraint_cost"].set_index("constraints")
    assert cost["expected_points"].round(2).tolist() == [
        28.47,
        28.47,
        28.47,
        28.0,
    ]  # only the 24-mechanism floor costs anything
    assert cost["worst_case_points"].round(2).tolist() == [27.3, 27.3, 27.3, 26.95]
    outside = built["comparison"].loc["outside the prior"]
    clinical = outside.loc["hits | ruled out: clinical_precedence (67 genes)"]
    assert (clinical["v3"], clinical["v5"]) == (45, 24) and clinical["v3"] > clinical["v4"] > clinical[
        "v5"
    ]  # each version drops clinical targets
    pinnacle = outside.loc["hits | ruled out: pinnacle_136 (136 genes)"]
    assert (pinnacle["v3"], pinnacle["v5"]) == (35, 17) and pinnacle["v3"] > pinnacle["v4"] > pinnacle["v5"]


def test_committed_outputs_are_what_the_code_produces(built):
    stale = "is stale: an input (Open Targets table, mechanisms, v3 axes or submission_v4.csv) changed; run `make rank-opt` and commit the result"
    committed = pd.read_csv(OUTPUT_DIR / "submission_v5.csv")
    assert committed.equals(pd.read_csv(built["out_path"])), f"outputs/submission_v5.csv {stale}"
    names = (
        "comparison",
        "calibration",
        "frontier",
        "constraint_cost",
        "coverage",
        "de_baseline_groups",
        "de_baseline_rank_quality",
        "rule_feasibility",
    )
    for name in names:
        assert (built["out_path"].parent / "report" / f"{name}.tsv").exists() and (
            OUTPUT_DIR / "rankopt" / f"{name}.tsv"
        ).exists(), name
    report = pd.read_csv(OUTPUT_DIR / "rankopt" / "comparison.tsv", sep="\t", index_col=[0, 1])
    assert list(report.columns) == ["v3", "v4", "v4_reordered", "v5", "v5_clinical_hedge"]
    fresh = built["comparison"]
    pd.testing.assert_frame_equal(
        report[list(fresh.columns)],
        fresh,
        check_dtype=False,
        check_names=False,
        obj=f"outputs/rankopt/comparison.tsv {stale}",
    )


def test_cli_builds_the_clinical_hedge_and_compares_it_with_other_lists(cached_dge, tmp_path, capsys):
    out = tmp_path / "submission_v5_clinical_hedge.csv"
    assert (
        optimise.main(
            [
                "--hedge-clinical",
                "--out",
                str(out),
                "--report-dir",
                str(tmp_path / "report"),
                "--also",
                str(OUTPUT_DIR / "submission_v5.csv"),
            ]
        )
        == 0
    )
    kept = optimise.clinical_targets_in()
    printed = capsys.readouterr().out
    assert (
        "calibration reproduced" in printed and "but it is not robust" in printed and "passes the validator" in printed
    )
    assert (
        f"{len(kept)} genes forced in" in printed and "could not: ['average_precision', 'mrr_hits', 'ndcg']" in printed
    )
    hedge = pd.read_csv(out)
    assert hedge.equals(pd.read_csv(OUTPUT_DIR / "submission_v5_clinical_hedge.csv")), (
        "outputs/submission_v5_clinical_hedge.csv is stale; run `make rank-opt`"
    )
    assert len(kept) > 25 and set(kept) <= set(optimise.read_ranking(out))
    table = pd.read_csv(tmp_path / "report" / "comparison.tsv", sep="\t", index_col=[0, 1])
    assert list(table.columns) == ["v3", "v4", "v4_reordered", "v5_clinical_hedge", "v5"]
    clinical = table.loc[("outside the prior", "hits | ruled out: clinical_precedence (67 genes)")]
    assert clinical["v5_clinical_hedge"] == clinical["v4"] == len(kept) > clinical["v5"]  # nothing v4 had is given up
    for row in ("points of 35 | expected", "points of 35 | worst case"):  # the hedge sits between v4 and v5
        assert (
            table.loc[("overlap", row), "v4"]
            < table.loc[("overlap", row), "v5_clinical_hedge"]
            < table.loc[("overlap", row), "v5"]
        )
    assert table.loc[("overlap", "points of 35 | expected"), ["v5_clinical_hedge", "v5"]].round(2).tolist() == [
        27.18,
        28.0,
    ]
    assert table.loc[("overlap", "points of 35 | worst case"), ["v5_clinical_hedge", "v5"]].round(2).tolist() == [
        26.25,
        26.95,
    ]
    roles = pd.read_csv(out.with_name("submission_v5_clinical_hedge_annotated.csv")).set_index("ensembl_id")["role"]
    assert set(roles[roles == "forced in"].index) <= set(kept) and (roles == "scenario gene").sum() >= 90


def test_cli_rejects_a_gene_it_cannot_resolve(cached_dge, tmp_path):
    with pytest.raises(AssertionError, match="--keep genes that do not resolve to one Ensembl ID"):
        optimise.main(["--keep", "NOTAGENE", "--out", str(tmp_path / "x.csv"), "--report-dir", str(tmp_path)])


# ------------------------------------------------------------------ amass rules


def _amass_files(tmp_path):
    """Minimal Amass inputs: the real avoid seven, and a verdicts file holding the real
    drug-backed seven plus a made-up no-drug-route gene."""
    avoid = tmp_path / "avoid.csv"
    pd.DataFrame({"gene": sorted(amass_rules.EXPECTED_AVOID)}).to_csv(avoid, index=False)
    verdicts = tmp_path / "verdicts.csv"
    pd.DataFrame(
        {
            "gene": sorted(amass_rules.EXPECTED_DRUG_BACKED) + ["NODRUG1", "NODRUG2"],
            "verdict": ["drug-backed"] * len(amass_rules.EXPECTED_DRUG_BACKED)
            + ["no drug route", "no drug route"],
        }
    ).to_csv(verdicts, index=False)
    return avoid, verdicts


def test_amass_avoid_marks_genes_ineligible(tmp_path):
    avoid, verdicts = _amass_files(tmp_path)
    table, ids = synthetic({"PTGS1": "abc", "T1": "abc", "N1": "a"})
    out, rule_of = amass_rules.apply(
        table, avoid=True, avoid_path=avoid, candidates_path=verdicts
    )
    assert out.loc[ids["PTGS1"], "eligible"] == False  # noqa: E712
    assert out.loc[ids["T1"], "eligible"] == True  # noqa: E712
    assert rule_of["PTGS1"] == "avoid"
    # and the solver cannot pick it
    chosen = optimise.select(out, NO_AXES, size=2, min_per_mechanism=0)
    assert ids["PTGS1"] not in chosen.genes


def test_amass_nodrug_penalty_changes_only_the_objective(tmp_path):
    avoid, verdicts = _amass_files(tmp_path)
    table, ids = synthetic({"NODRUG1": "abc", "T1": "abc", "AC1": "ac"})
    out, _ = amass_rules.apply(
        table, nodrug_penalty=0.5, avoid_path=avoid, candidates_path=verdicts
    )
    assert out.loc[ids["NODRUG1"], "p_hit"] == pytest.approx(1.0)  # true p_hit untouched
    assert out.loc[ids["NODRUG1"], amass_rules.OBJECTIVE_COLUMN] == pytest.approx(0.5)
    assert out.loc[ids["T1"], amass_rules.OBJECTIVE_COLUMN] == pytest.approx(1.0)
    # ordering still follows the true p_hit
    assert optimise.order_genes(out, list(ids.values()))[0] in {ids["NODRUG1"], ids["T1"]}
    # and with a big enough penalty the solver drops the penalised gene
    out, _ = amass_rules.apply(
        table, nodrug_penalty=0.9, avoid_path=avoid, candidates_path=verdicts
    )
    chosen = optimise.select(
        out, NO_AXES, size=2, min_per_mechanism=0, tolerance=0.0,
        objective_column=amass_rules.OBJECTIVE_COLUMN,
    )
    assert sorted(table.loc[chosen.genes, "gene_symbol"]) == ["AC1", "T1"]
    assert chosen.true_expected_hits == pytest.approx(5 / 3)


def test_amass_drug_bonus_applies_only_to_the_seven(tmp_path):
    avoid, verdicts = _amass_files(tmp_path)
    table, ids = synthetic({"IMPDH1": "a", "NODRUG1": "a", "T1": "abc"})
    out, rule_of = amass_rules.apply(
        table, drug_bonus=0.1, avoid_path=avoid, candidates_path=verdicts
    )
    assert out.loc[ids["IMPDH1"], amass_rules.OBJECTIVE_COLUMN] == pytest.approx(1 / 3 + 0.1)
    assert out.loc[ids["T1"], amass_rules.OBJECTIVE_COLUMN] == pytest.approx(1.0)
    assert out.loc[ids["NODRUG1"], amass_rules.OBJECTIVE_COLUMN] == pytest.approx(1 / 3)
    assert rule_of["IMPDH1"] == "drug_bonus" and "T1" not in rule_of


def test_amass_no_flags_leaves_the_table_untouched(tmp_path):
    avoid, verdicts = _amass_files(tmp_path)
    table, _ = synthetic(POOL, STRENGTH)
    out, rule_of = amass_rules.apply(table, avoid_path=avoid, candidates_path=verdicts)
    assert amass_rules.OBJECTIVE_COLUMN not in out.columns and rule_of == {}
