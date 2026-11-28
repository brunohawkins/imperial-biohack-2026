import logging

import pandas as pd
import pytest

from pipeline import paths, run_all
from pipeline.benchmark import NULLS
from pipeline.channels import read_channels
from pipeline.replication import STATUSES
from pipeline.validate import Validation, validate_submission


@pytest.fixture(scope="module")
def smoke(tmp_path_factory):
    """The whole scaffold end to end, on fixtures, with small null/bootstrap sizes."""
    out_dir, fixture_dir = tmp_path_factory.mktemp("smoke"), tmp_path_factory.mktemp("fixtures")
    before = sorted(paths.SCORES_DIR.glob("*")) if paths.SCORES_DIR.exists() else None
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(logging.getLogger("pipeline"), "level", logging.WARNING)
        code = run_all.main(out_dir=out_dir, fixture_dir=fixture_dir, n_null=8, n_boot=40)
    after = sorted(paths.SCORES_DIR.glob("*")) if paths.SCORES_DIR.exists() else None
    return {"code": code, "out": out_dir, "fixtures": fixture_dir, "real_scores_untouched": before == after}


def test_runs_end_to_end_offline(smoke):
    assert smoke["code"] == 0
    assert {p.name for p in smoke["fixtures"].iterdir()} == {
        "fake_ibdverse.h5ad",
        "fake_smillie.h5ad",
        "fake_garrido.h5ad",
    }


def test_never_writes_into_the_real_scores_directory(smoke):
    assert smoke["real_scores_untouched"]
    assert paths.SMOKE_DIR != paths.OUTPUT_DIR and paths.SCORES_DIR not in paths.SMOKE_DIR.parents
    assert run_all.main.__defaults__[0] == paths.SMOKE_DIR


def test_writes_at_least_three_contract_channels(smoke):
    channels = read_channels(smoke["out"] / "scores")
    assert set(channels) == {"atlas_de", "clinical_precedence", "dge", "genetics", "pinnacle", "replicability"}
    assert set(run_all.FUSION_WEIGHTS) <= set(channels) and len(run_all.FUSION_WEIGHTS) >= 3
    assert not set(run_all.GOLD_DERIVED_CHANNELS) & set(run_all.FUSION_WEIGHTS)  # no circular benchmarking


def test_emits_a_valid_top_100(smoke):
    path = smoke["out"] / "submission_top100.csv"
    submission = pd.read_csv(path)
    assert list(submission.columns) == ["rank", "gene", "ensembl_id"] and submission["rank"].tolist() == list(
        range(1, 101)
    )
    assert validate_submission(path).ok
    ranking = pd.read_csv(smoke["out"] / "ranking_full.csv")
    assert ranking["rank"].tolist() == list(range(1, len(ranking) + 1)) and len(ranking) > 5000
    # the submission is the head of the ranking, minus genes without an approved symbol
    assert set(submission["ensembl_id"]) <= set(ranking.head(110)["ensembl_id"])


def test_benchmarks_both_gold_standards_against_all_three_nulls(smoke):
    result = pd.read_csv(smoke["out"] / "benchmark.csv")
    assert set(result["gold"]) == {"pinnacle_136", "opentargets_tier1_2"}
    for _, block in result.groupby(["gold", "metric"]):
        assert set(block["kind"]) == {"observed", *NULLS}
    assert len(result) == 2 * 4 * 4
    observed = result[result["kind"] == "observed"]
    assert (observed["ci_low"] <= observed["value"]).all() and (observed["value"] <= observed["ci_high"]).all()
    # the fixtures plant gold-standard genes as disease-responsive, so the ranking must beat random genes
    auprc = result[result["metric"] == "auprc"].set_index(["gold", "kind"])["value"]
    assert auprc["pinnacle_136", "observed"] > auprc["pinnacle_136", "random"]


def test_replication_table_covers_the_top_100(smoke):
    table = pd.read_csv(smoke["out"] / "replication.csv")
    assert len(table) == 100 and set(table["status"]) <= set(STATUSES)
    assert (table.loc[table["reason"] == "absent_from_reference", "status"] == "not_testable").all()
    assert {"ref_log2fc", "ref_padj", "direction", "reason"} <= set(table.columns)


def test_signature_scores_cover_every_cell(smoke, raw):
    for name, adata in raw.items():
        scores = pd.read_csv(smoke["out"] / f"signature_scores_{name}.csv", index_col="cell")
        assert len(scores) == adata.n_obs and scores.shape[1] == 4 and scores.notna().all().all()


def test_a_failing_submission_makes_the_run_fail(smoke, tmp_path, monkeypatch, caplog):
    monkeypatch.setattr(
        run_all, "validate_submission", lambda path: Validation(["gene 'MT-CO1' is in excluded category"], [])
    )
    with caplog.at_level(logging.ERROR, logger="pipeline"):
        assert run_all.main(out_dir=tmp_path / "out", fixture_dir=smoke["fixtures"], n_null=2, n_boot=5) == 1
    assert "validate: gene 'MT-CO1' is in excluded category" in caplog.text
    assert not (tmp_path / "out" / "benchmark.csv").exists()  # it stops at the failed validation
