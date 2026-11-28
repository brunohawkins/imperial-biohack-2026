"""End to end on the synthetic fixture with the toy models: the three planted-gene sanity checks."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from perturb import smoke, toy_models
from perturb.fixtures import PLANTED
from pipeline.channels import read_channel


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    out = tmp_path_factory.mktemp("perturb_smoke")
    assert smoke.main(out) == 0
    return out


@pytest.fixture(scope="module")
def checks(run):
    return smoke.sanity_checks(run)


@pytest.mark.parametrize("model", toy_models.MODELS)
def test_planted_driver_ranks_first(run, checks, model):
    scores = read_channel(run / "scores" / f"perturbation_{model}.parquet").sort_values("score", ascending=False)
    assert scores["gene_symbol"].iloc[0] == PLANTED["driver"] and scores["score"].iloc[0] > 5
    assert f"{model}: driver ranks first" in checks


def test_highly_expressed_bystander_does_not_rank_highly_once_the_null_is_applied(run, checks):
    detail = pd.read_csv(run / "toy_linear_detail.tsv", sep="\t")
    candidates = detail[detail["kind"] == "candidate"]
    raw_rank = candidates.groupby("gene_symbol")["shift"].max().rank(ascending=False)
    scores = read_channel(run / "scores" / "perturbation_toy_linear.parquet").set_index("gene_symbol")["score"]
    assert raw_rank[PLANTED["bystander"]] <= 5  # on raw shift it looks like one of the best targets
    assert (
        scores.rank(ascending=False)[PLANTED["bystander"]] > 20 and scores[PLANTED["bystander"]] < 1
    )  # against equally busy genes it is nothing
    nulls = detail[detail["kind"] == "matched_null"]
    assert (
        nulls.groupby("cell_type")[["mean_expression", "shift"]]
        .corr("spearman")
        .xs("shift", level=1)["mean_expression"]
        .max()
        > 0.2
    )  # raw shift tracks expression


@pytest.mark.parametrize("model", toy_models.MODELS)
def test_identity_check_catches_the_gene_that_collapses_cell_identity(run, checks, model):
    detail = pd.read_csv(run / f"{model}_detail.tsv", sep="\t")
    row = detail[(detail["gene_symbol"] == PLANTED["identity"]) & (detail["cell_type"] == "Fibroblasts")].iloc[0]
    assert row["identity_flag"] and row["status"] == "identity_flag" and row["identity_loss"] == 1.0
    others = detail[(detail["kind"] == "candidate") & (detail["gene_symbol"] != PLANTED["identity"])]
    assert others["identity_flag"].sum() == 0  # and nothing else is flagged
    assert (
        read_channel(run / "scores" / f"perturbation_{model}.parquet").set_index("gene_symbol")["score"][
            PLANTED["identity"]
        ]
        < 1
    )


def test_only_genes_that_beat_their_null_in_two_models_are_hits(run, checks):
    consensus = pd.read_csv(run / "consensus_detail.tsv", sep="\t").set_index("gene_symbol")
    assert consensus.index[consensus["hit"]].tolist() == [PLANTED["driver"]]
    one_model = consensus.loc[PLANTED["one_model"]]
    assert (
        one_model["z_toy_linear"] >= 2
        and one_model["z_toy_rank"] < 2
        and one_model["n_beating"] == 1
        and not one_model["hit"]
    )
    channel = read_channel(run / "scores" / "perturbation_consensus.parquet").set_index("gene_symbol")["score"]
    assert channel[PLANTED["driver"]] > 5 and channel[PLANTED["one_model"]] == 0 and (channel > 0).sum() == 1
    assert len(checks) == 7


def test_combined_file_changes_only_the_knocked_out_counts(run):
    combined, source = ad.read_h5ad(run / "perturb_combined.h5ad"), ad.read_h5ad(run / "fake_fm_input_focus.h5ad")
    design = pd.read_csv(run / "design.tsv", sep="\t")
    assert combined.var.equals(source.var) and list(combined.obs.columns) == [*source.obs.columns, "perturbation"]
    label = combined.obs["perturbation"].astype(str)
    control = combined[(label == "control").to_numpy()]
    n_blocks = design["perturbation"].nunique()
    assert (
        combined.n_obs == (label == "reference").sum() + control.n_obs * (1 + n_blocks) and combined.obs_names.is_unique
    )
    assert (control.X != source[control.obs_names].X).nnz == 0  # unedited cells are byte-for-byte the source cells
    assert (
        set(design["kind"]) == {"candidate", "matched_null"}
        and design.loc[design["kind"] == "matched_null", "perturbation"].str.startswith("null_").all()
    )
    for name in (PLANTED["driver"], "null_001"):
        block = combined[(label == name).to_numpy()]
        column = combined.var_names.get_loc(design.loc[design["perturbation"] == name, "atlas_symbol"].iloc[0])
        assert list(block.obs_names) == [f"{cell}__{name}" for cell in control.obs_names]
        changed = (block.X != control.X).nonzero()[1]
        assert block.X[:, column].nnz == 0 and set(changed) <= {column} and len(changed) == control.X[:, column].nnz
        assert (
            block.obs.drop(columns="perturbation")
            .reset_index(drop=True)
            .equals(control.obs.drop(columns="perturbation").reset_index(drop=True))
        )
    assert np.array_equal(combined.X.data, np.round(combined.X.data)) and combined.X.dtype == np.float32


def test_shortlist_says_why_each_gene_is_in_and_what_dropped_the_rest(run):
    shortlist, dropped = (
        pd.read_csv(run / "shortlist.tsv", sep="\t"),
        pd.read_csv(run / "shortlist_dropped.tsv", sep="\t"),
    )
    assert 150 <= len(shortlist) <= 400 and shortlist["reason"].notna().all() and shortlist["ensembl_id"].is_unique
    planted = shortlist.set_index("gene_symbol").loc[list(PLANTED.values())]
    assert planted["reason"].str.contains("included by hand").all()
    assert not set(shortlist["ensembl_id"]) & set(dropped["ensembl_id"]) and dropped["dropped_by"].notna().all()
    assert set(dropped["dropped_by"]) <= {
        "not_in_atlas",
        "not_expressed",
        "excluded_category",
        "pan_essential",
        "over_cap",
    }
    assert {"not_in_atlas", "excluded_category"} <= set(dropped["dropped_by"])
    assert (
        not shortlist["atlas_symbol"].str.match(r"^(MT-|RPL|RPS)").any() and (shortlist["max_detection"] >= 0.05).all()
    )
