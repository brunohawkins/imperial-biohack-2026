import numpy as np
import pandas as pd
import pytest

from pipeline import benchmark
from pipeline.benchmark import (
    GoldStandard,
    evaluate,
    expression_stats,
    expression_strata,
    gold_standard,
    load_gold_standards,
)
from pipeline.mechanisms import load_mechanisms

TNFSF15 = "ENSG00000181634"
GENES = [f"ENSG{i:011d}" for i in range(1, 1001)]


def values(result: pd.DataFrame, kind: str = "observed", column: str = "value") -> dict[str, float]:
    return result[result["kind"] == kind].set_index("metric")[column].to_dict()


@pytest.fixture(scope="module")
def golds():
    return load_gold_standards()


def test_tnfsf15_is_a_positive_in_every_gold_standard(golds):
    assert set(golds) == {"pinnacle_136", "opentargets_tier1_2"}
    for name, gold in golds.items():
        assert TNFSF15 in gold.positives, f"{name} would grade TL1A as a false positive"
        assert TNFSF15 not in gold.negatives


def test_gold_standard_sizes(golds):
    assert len(golds["pinnacle_136"].positives) == 137  # the 136, plus TNFSF15 which PINNACLE lacks
    assert len(golds["pinnacle_136"].negatives) == 1377
    assert len(golds["opentargets_tier1_2"].positives) == 47  # 21 tier-1 + 26 tier-2 (TNFSF15 is among the tier 1)
    il12b = "ENSG00000113302"
    assert il12b in golds["pinnacle_136"].positives and il12b in golds["opentargets_tier1_2"].positives


def test_a_gold_standard_cannot_exist_without_tnfsf15():
    with pytest.raises(ValueError, match="lacks hard-coded positives"):
        GoldStandard("naive", frozenset(GENES[:5]))
    forced = gold_standard("fixed", GENES[:5], negatives=[TNFSF15, GENES[9]])
    assert TNFSF15 in forced.positives and forced.negatives == frozenset({GENES[9]})  # moved, not left as a negative
    with pytest.raises(ValueError, match="both positive and negative"):
        GoldStandard("clash", frozenset({TNFSF15, GENES[0]}), frozenset({GENES[0]}))
    assert benchmark.ALWAYS_POSITIVE == ("TNFSF15",)


def test_metrics_on_a_ranking_worked_by_hand():
    # positives at ranks 1, 2, 3 and 151; TNFSF15 (forced in) is never ranked -> 5 positives in all
    gold = gold_standard("demo", [GENES[0], GENES[1], GENES[2], GENES[150]])
    result = evaluate(GENES[:200], gold, nulls=(), n_boot=50)
    assert values(result) == {
        "recall@100": pytest.approx(3 / 5),
        "precision@25": pytest.approx(3 / 25),
        "hits@20": 3.0,
        "auprc": pytest.approx((1 + 1 + 1 + 4 / 151) / 5),
        "mechanisms@100": 0.0,  # made-up genes sit in no mechanism
    }
    assert set(result["kind"]) == {"observed"} and (result["gold"] == "demo").all()
    assert list(result.columns) == ["gold", "metric", "kind", "value", "ci_low", "ci_high", "p_value", "n_draws"]


def test_ranking_can_be_a_frame_and_is_sorted_by_rank():
    gold = gold_standard("demo", GENES[:10])
    frame = pd.DataFrame({"ensembl_id": GENES[:300], "rank": range(1, 301)}).sample(frac=1, random_state=0)
    assert values(evaluate(frame, gold, nulls=(), n_boot=20)) == values(
        evaluate(GENES[:300], gold, nulls=(), n_boot=20)
    )
    assert values(evaluate(frame, gold, nulls=(), n_boot=20))["hits@20"] == 10


def test_bootstrap_interval_brackets_the_observed_value():
    rng = np.random.default_rng(0)
    gold = gold_standard("demo", list(rng.choice(GENES[:300], 40, replace=False)))
    result = evaluate(GENES, gold, nulls=(), n_boot=500).set_index("metric")
    gold_metrics = result.drop(index="mechanisms@100")  # mechanism coverage carries no bootstrap interval
    assert (gold_metrics["ci_low"] <= gold_metrics["value"]).all() and (
        gold_metrics["value"] <= gold_metrics["ci_high"]
    ).all()
    assert (gold_metrics["ci_low"] < gold_metrics["ci_high"]).all() and (result["n_draws"] == 500).all()
    assert result.loc["mechanisms@100", ["ci_low", "ci_high"]].isna().all()
    again = evaluate(GENES, gold, nulls=(), n_boot=500).set_index("metric")
    pd.testing.assert_frame_equal(result, again)  # seeded: same numbers every run


def test_random_null_separates_a_good_ranking_from_a_shuffled_one():
    gold = gold_standard("demo", GENES[:40])
    good = evaluate(GENES, gold, nulls=("random",), n_null=200, n_boot=50)
    p_values = values(good, "random", "p_value")
    assert max(p for metric, p in p_values.items() if metric != "mechanisms@100") < 0.01
    assert values(good)["auprc"] > 10 * values(good, "random")["auprc"]
    shuffled = list(np.random.default_rng(3).permutation(GENES))
    bad = evaluate(shuffled, gold, nulls=("random",), n_null=200, n_boot=50)
    assert values(bad, "random", "p_value")["auprc"] > 0.05


def test_expression_matched_null_exposes_a_ranking_that_only_learned_expression():
    """The point of this null: rank genes by how busy they are and you 'find' targets, because
    targets are busy genes. Against random genes that looks like signal; against equally busy genes it is nothing."""
    rng = np.random.default_rng(1)
    mean_expression = np.sort(rng.lognormal(0, 1.5, len(GENES)))[::-1]  # GENES[0] is the most expressed
    expression = pd.DataFrame(
        {"mean_expression": mean_expression, "detection_rate": mean_expression / (1 + mean_expression)}, index=GENES
    )
    positives = list(rng.choice(GENES[:100], 30, replace=False))  # every target sits in the top expression decile
    gold = gold_standard("busy_targets", positives)
    by_expression = list(expression.sort_values("mean_expression", ascending=False).index)
    result = evaluate(
        by_expression, gold, nulls=("random", "expression_matched"), expression=expression, n_null=300, n_boot=50
    )
    assert values(result)["recall@100"] == pytest.approx(30 / 31)
    assert values(result, "random", "p_value")["recall@100"] < 0.01  # looks brilliant against random genes
    assert values(result, "expression_matched", "p_value")["recall@100"] > 0.2  # and is no better than busy genes
    assert values(result, "expression_matched")["recall@100"] > 5 * values(result, "random")["recall@100"]


def test_expression_strata_bin_on_both_mean_and_detection():
    rng = np.random.default_rng(2)
    expression = pd.DataFrame(
        {"mean_expression": rng.random(500), "detection_rate": rng.random(500)}, index=GENES[:500]
    )
    strata = expression_strata(expression, n_mean_bins=10, n_detection_bins=5)
    assert strata.index.equals(expression.index) and strata.nunique() == 50
    by_stratum = expression.groupby(strata)
    assert (
        by_stratum["mean_expression"].max() - by_stratum["mean_expression"].min()
    ).max() < 0.12  # one mean decile each
    assert (
        by_stratum["detection_rate"].max() - by_stratum["detection_rate"].min()
    ).max() < 0.22  # one detection quintile each


def test_label_shuffled_null_reruns_the_ranking():
    gold = gold_standard("demo", GENES[:40])
    calls = []

    def rerank(rng: np.random.Generator):
        calls.append(1)
        return list(rng.permutation(GENES))

    result = evaluate(GENES, gold, nulls=("label_shuffled",), rerank=rerank, n_null=25, n_boot=20)
    assert len(calls) == 25 and set(result["kind"]) == {"observed", "label_shuffled"}
    assert (result.loc[result["kind"] == "label_shuffled", "n_draws"] == 25).all()
    assert values(result, "label_shuffled", "p_value")["auprc"] == pytest.approx(1 / 26)


def test_all_three_nulls_are_reported_for_every_metric():
    gold = gold_standard("demo", GENES[:40])
    expression = pd.DataFrame(
        {"mean_expression": np.arange(1000.0), "detection_rate": np.linspace(0, 1, 1000)}, index=GENES
    )
    result = evaluate(
        GENES, gold, expression=expression, rerank=lambda rng: list(rng.permutation(GENES)), n_null=20, n_boot=20
    )
    assert set(result["kind"]) == {"observed", *benchmark.NULLS} and len(result) == 20
    assert set(result["metric"]) == set(benchmark.METRICS)
    assert result.loc[result["kind"] == "observed", "p_value"].isna().all()
    assert result.loc[result["kind"] != "observed", "p_value"].between(0, 1).all()


def test_universe_restricts_the_benchmark_and_reports_it(caplog):
    gold = gold_standard("demo", GENES[:10])
    with caplog.at_level("WARNING", logger="pipeline"):
        result = evaluate(GENES, gold, nulls=(), universe=GENES[5:400], n_boot=20)
    assert "ranking genes inside the benchmark universe: 1000 -> 395 genes (605 lost)" in caplog.text
    assert "gold positives present in the ranking: 11 -> 5 genes (6 lost)" in caplog.text
    assert values(result)["hits@20"] == 5 and values(result)["recall@100"] == pytest.approx(
        5 / 11
    )  # unranked positives still count


def test_nulls_without_their_inputs_fail_loudly():
    gold = gold_standard("demo", GENES[:10])
    with pytest.raises(ValueError, match="expression_matched null needs expression="):
        evaluate(GENES, gold, nulls=("expression_matched",))
    with pytest.raises(ValueError, match="label_shuffled null needs rerank="):
        evaluate(GENES, gold, nulls=("label_shuffled",))
    partial = pd.DataFrame({"mean_expression": 1.0, "detection_rate": 0.5}, index=GENES[:900])
    with pytest.raises(ValueError, match="100 ranked genes have no expression statistics"):
        evaluate(GENES, gold, nulls=("expression_matched",), expression=partial)
    with pytest.raises(ValueError, match=r"unknown null\(s\) \['bootstrap'\]"):
        evaluate(GENES, gold, nulls=("bootstrap",))
    with pytest.raises(AssertionError, match="ranking has 99 genes, need at least 100"):
        evaluate(GENES[:99], gold, nulls=())
    with pytest.raises(AssertionError, match="duplicated genes"):
        evaluate([*GENES[:150], GENES[0]], gold, nulls=())
    with pytest.raises(KeyError, match="no column 'rank'"):
        evaluate(pd.DataFrame({"ensembl_id": GENES}), gold, nulls=())


def test_expression_stats_from_an_atlas(atlases):
    adata = atlases["ibdverse"]
    stats = expression_stats(adata)
    assert list(stats.columns) == ["mean_expression", "detection_rate"] and stats.index.equals(adata.var_names)
    assert stats["detection_rate"].between(0, 1).all() and (stats["mean_expression"] >= 0).all()
    gene = adata.var_names[0]
    column = adata[:, gene].X.toarray().ravel()
    assert stats.loc[gene, "mean_expression"] == pytest.approx(column.mean()) and stats.loc[
        gene, "detection_rate"
    ] == pytest.approx((column > 0).mean())


def test_mechanism_coverage_is_reported_beside_recall_and_against_the_same_nulls():
    table = load_mechanisms()
    spread = list(table.drop_duplicates("mechanism")["ensembl_id"])  # one gene from each of the 24 mechanisms
    narrow = list(table.loc[table["mechanism"] == "JAK / STAT signalling", "ensembl_id"])
    filler = [g for g in GENES if g not in set(table["ensembl_id"])]
    gold = gold_standard("demo", spread[:10])
    wide_first = evaluate([*spread, *filler[:600]], gold, nulls=("random",), n_null=100, n_boot=50)
    narrow_first = evaluate([*narrow, *filler[:600]], gold, nulls=("random",), n_null=100, n_boot=50)
    assert benchmark.METRICS == ("recall@100", "precision@25", "hits@20", "auprc", "mechanisms@100")
    assert values(wide_first)["mechanisms@100"] == 24
    assert 1 <= values(narrow_first)["mechanisms@100"] < 8  # 22 JAK/STAT genes touch only a few mechanisms
    assert (
        values(wide_first, "random")["mechanisms@100"] < 8
        and values(wide_first, "random", "p_value")["mechanisms@100"] < 0.02
    )
    observed = wide_first[(wide_first["kind"] == "observed") & (wide_first["metric"] == "mechanisms@100")].iloc[0]
    assert np.isnan(observed["ci_low"]) and np.isnan(observed["ci_high"])  # a resample can only lose mechanisms
