import logging

import pandas as pd
import pytest

from pipeline.fuse import fuse

G1, G2, G3 = "ENSG00000000001", "ENSG00000000002", "ENSG00000000003"


def channel(scores: dict[str, float]) -> pd.DataFrame:
    return pd.DataFrame(
        {"ensembl_id": list(scores), "gene_symbol": [f"GENE{g[-1]}" for g in scores], "score": list(scores.values())}
    )


A = channel({G3: 3.0, G1: 2.0, G2: 1.0})  # percentile: G3 1.0, G1 0.5, G2 0.0   borda: 3, 2, 1
B = channel({G2: 5.0, G1: 1.0})  # percentile: G2 1.0, G1 0.0            borda: 2, 1     (G3 missing)
WEIGHTS = {"a": 2.0, "b": 1.0}


def scores(fused: pd.DataFrame) -> dict[str, float]:
    return fused.set_index("ensembl_id")["score"].round(6).to_dict()


def test_missing_genes_raise_by_default():
    with pytest.raises(
        ValueError, match=r"channels do not score the same genes \(missing per channel: \{'a': 0, 'b': 1\}\)"
    ):
        fuse({"a": A, "b": B}, WEIGHTS)
    complete = fuse({"a": A, "b": channel({G1: 1.0, G2: 5.0, G3: 3.0})}, WEIGHTS)
    assert len(complete) == 3  # nothing missing: the default is fine


def test_weighted_rank_under_each_missing_policy(caplog):
    with caplog.at_level(logging.WARNING, logger="pipeline"):
        worst = fuse({"a": A, "b": B}, WEIGHTS, missing="worst")
    assert scores(worst) == {G3: round(2 / 3, 6), G1: round(1 / 3, 6), G2: round(1 / 3, 6)}
    assert "1 gene-channel gaps scored 0" in caplog.text
    assert scores(fuse({"a": A, "b": B}, WEIGHTS, missing="ignore")) == {
        G3: 1.0,
        G1: round(1 / 3, 6),
        G2: round(1 / 3, 6),
    }
    dropped = fuse({"a": A, "b": B}, WEIGHTS, missing="drop")
    assert scores(dropped) == {G1: round(1 / 3, 6), G2: round(1 / 3, 6)} and G3 not in set(dropped["ensembl_id"])


def test_borda_under_each_missing_policy():
    assert scores(fuse({"a": A, "b": B}, WEIGHTS, "borda", missing="worst")) == {G3: 6.0, G1: 5.0, G2: 4.0}
    assert scores(fuse({"a": A, "b": B}, WEIGHTS, "borda", missing="ignore")) == {G3: 9.0, G1: 5.0, G2: 4.0}
    assert scores(fuse({"a": A, "b": B}, WEIGHTS, "borda", missing="drop")) == {G1: 5.0, G2: 4.0}


def test_output_is_ranked_with_deterministic_tie_break():
    fused = fuse({"a": A, "b": B}, WEIGHTS, missing="worst")
    assert list(fused.columns) == ["ensembl_id", "gene_symbol", "score", "rank", "n_channels"]
    assert fused["ensembl_id"].tolist() == [G3, G1, G2]  # G1 and G2 tie on score: lower Ensembl ID first
    assert fused["rank"].tolist() == [1, 2, 3] and fused["n_channels"].tolist() == [1, 2, 2]
    assert fused["gene_symbol"].tolist() == ["GENE3", "GENE1", "GENE2"]


def test_weights_change_the_order():
    assert fuse({"a": A, "b": B}, {"a": 1.0, "b": 0.0}, missing="worst")["ensembl_id"].tolist() == [G3, G1, G2]
    assert fuse({"a": A, "b": B}, {"a": 0.0, "b": 1.0}, missing="worst")["ensembl_id"].tolist() == [G2, G1, G3]


def test_ties_within_a_channel_share_a_rank():
    tied = channel({G1: 1.0, G2: 1.0, G3: 0.0})
    assert scores(fuse({"a": tied}, {"a": 1.0})) == {G1: 0.75, G2: 0.75, G3: 0.0}
    assert scores(fuse({"a": channel({G1: 4.2})}, {"a": 1.0})) == {G1: 1.0}  # a one-gene channel still scores its gene


def test_bad_arguments_raise():
    with pytest.raises(ValueError, match=r"weights \['a'\] do not match channels \['a', 'b'\]"):
        fuse({"a": A, "b": B}, {"a": 1.0})
    with pytest.raises(ValueError, match="non-negative and not all zero"):
        fuse({"a": A}, {"a": -1.0})
    with pytest.raises(ValueError, match="non-negative and not all zero"):
        fuse({"a": A}, {"a": 0.0})
    with pytest.raises(ValueError, match="method must be one of"):
        fuse({"a": A}, {"a": 1.0}, method="mean")
    with pytest.raises(ValueError, match="missing must be one of"):
        fuse({"a": A}, {"a": 1.0}, missing="zero")
    with pytest.raises(ValueError, match="no channels"):
        fuse({}, {})
    with pytest.raises(ValueError, match="channel 'a': columns must be exactly"):
        fuse({"a": A.assign(extra=1)}, {"a": 1.0})
    with pytest.raises(ValueError, match="no gene is scored by every channel"):
        fuse({"a": channel({G1: 1.0}), "b": channel({G2: 1.0})}, WEIGHTS, missing="drop")
    with pytest.raises(ValueError, match="genes have no score"):  # G3 is only in the zero-weight channel
        fuse({"a": A, "b": B}, {"a": 0.0, "b": 1.0}, missing="ignore")
