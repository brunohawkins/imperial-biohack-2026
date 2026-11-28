import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from perturb import agree, build_file, fixtures, score, shortlist
from perturb.common import donor_balanced
from pipeline.channels import read_channel

A, B = "TypeA", "TypeB"


def test_knockout_blocks_zero_one_column_per_copy():
    control = sp.csr_matrix(np.array([[1, 2, 0, 4], [0, 5, 6, 0], [7, 0, 8, 9]], dtype=np.float32))
    blocks = build_file.knockout_blocks(control, np.array([1, 3, 2]), chunk=2).toarray()
    assert blocks.shape == (9, 4)
    expected = [control.toarray() for _ in range(3)]
    expected[0][:, 1], expected[1][:, 3], expected[2][:, 2] = 0, 0, 0
    np.testing.assert_array_equal(blocks, np.vstack(expected))


def test_nulls_are_expression_matched_and_never_candidates_or_evidence_genes():
    rng = np.random.default_rng(0)
    stats = pd.DataFrame({"mean_expression": rng.lognormal(0, 1.5, 3000), "detection_rate": rng.uniform(0.01, 1, 3000)})
    candidates, excluded = np.arange(0, 200), np.arange(200, 600)
    nulls, strata = build_file.choose_nulls(stats, candidates, excluded, n_bins=10, per_bin=5, seed=1)
    assert not set(nulls["column"]) & set(range(600)) and nulls["column"].is_unique and len(strata) == 200
    assert (
        set(nulls["stratum"]) == set(strata) and (nulls.groupby("stratum").size() >= 5).all()
    )  # at least 5 per stratum
    assert list(nulls["perturbation"][:2]) == ["null_001", "null_002"]
    features = np.column_stack([np.log1p(stats["mean_expression"]), stats["detection_rate"]])
    features = features / features[candidates].std(axis=0)
    near = (
        np.linalg.norm(features[candidates][:, None] - features[nulls["column"]][None], axis=2)
        <= build_file.MATCH_RADIUS
    ).sum(axis=1)
    assert (near >= 5).all()  # every candidate, the extremes included, has 5 nulls close to it
    again, _ = build_file.choose_nulls(stats, candidates, excluded, n_bins=10, per_bin=5, seed=1)
    assert again.equals(nulls)
    with pytest.raises(AssertionError, match="nulls are mandatory"):
        build_file.choose_nulls(stats, np.arange(0, 1500), np.arange(1500, 3000))


def test_donor_balanced_sampling_spreads_cells_over_donors():
    obs = pd.DataFrame({"individual_id": ["a"] * 50 + ["b"] * 5 + ["c"] * 5})
    picked = donor_balanced(obs, 12, np.random.default_rng(0))
    assert len(set(picked)) == 12 and obs["individual_id"].iloc[picked].value_counts().to_dict() == {
        "a": 4,
        "b": 4,
        "c": 4,
    }
    with pytest.raises(AssertionError, match="asked for 99 cells"):
        donor_balanced(obs, 99, np.random.default_rng(0))


@pytest.fixture(scope="module")
def fixture_file(tmp_path_factory):
    return fixtures.write_fixture(tmp_path_factory.mktemp("fm") / "fm.h5ad", n_per_group=40)


@pytest.fixture(scope="module")
def small_shortlist(fixture_file, tmp_path_factory):
    control = shortlist.load_control_cells(fixture_file, ["Fibroblasts", "Macrophages CD163-hi"])
    selected, dropped = shortlist.build_shortlist(
        control, cell_types=["Fibroblasts", "Macrophages CD163-hi"], max_genes=30, include=["CHRM3"]
    )
    out = tmp_path_factory.mktemp("shortlist")
    shortlist.write_shortlist(selected, dropped, out)
    return out, selected, dropped


def test_shortlist_cap_filters_and_forced_genes(small_shortlist, fixture_file):
    _, selected, dropped = small_shortlist
    assert (
        len(selected) == 30
        and selected["gene_symbol"].iloc[0] == "CHRM3"
        and list(selected["priority"]) == list(range(1, 31))
    )
    assert (dropped["dropped_by"] == "over_cap").sum() > 100 and dropped["detail"].notna().all()
    assert selected["n_sources"].iloc[1:].is_monotonic_decreasing  # more evidence first
    control = shortlist.load_control_cells(fixture_file, ["Fibroblasts"])
    with pytest.raises(AssertionError, match="do not resolve"):
        shortlist.build_shortlist(control, cell_types=["Fibroblasts"], include=["NOTAGENE"])
    with pytest.raises(AssertionError, match="cell types not in the DGE table"):
        shortlist.build_shortlist(control, cell_types=["Fibroblasts", "Macrophages CD163+"])


def test_build_prints_the_projection_and_refuses_what_it_should(small_shortlist, fixture_file, tmp_path, capsys):
    out = small_shortlist[0]
    args = ["--input", str(fixture_file), "--shortlist", str(out / "shortlist.tsv"), "--dropped", str(out / "shortlist_dropped.tsv"), "--out", str(tmp_path / "c.h5ad"),
            "--out-dir", str(tmp_path), "--cell-types", "Fibroblasts", "Macrophages CD163-hi", "--control-per-type", "10", "--reference-per-type", "20"]  # fmt: skip
    assert build_file.main([*args, "--dry-run"]) == 0
    printed = capsys.readouterr().out
    assert (
        "projected cells" in printed and "= 40 + 20 x (1 + 30 + " in printed and "dry run: nothing written" in printed
    )
    assert not (tmp_path / "c.h5ad").exists() and not (tmp_path / "design.tsv").exists()
    assert (
        build_file.main([*args, "--max-cells", "500"]) == 1
        and "REFUSED" in capsys.readouterr().err
        and not (tmp_path / "c.h5ad").exists()
    )
    assert build_file.main(args) == 0 and (tmp_path / "c.h5ad").exists()
    assert build_file.main(args) == 1 and "pass --overwrite" in capsys.readouterr().err
    with pytest.raises(AssertionError, match="need 5000 CD_inflamed cells"):
        build_file.main([*args, "--control-per-type", "5000", "--dry-run"])
    with pytest.raises(FileNotFoundError, match="shortlist_dropped.tsv"):
        build_file.main([*args[:4], "--dropped", str(tmp_path / "absent.tsv"), "--dry-run"])


def hand_built(n: int = 12, n_nulls: int = 8, seed: int = 0):
    """Two cell types. Healthy A is (1,0,0), inflamed A (1,1,0); B is the same plus 1 on the third axis.

    Five more axes carry each cell's individuality, which its perturbed copies inherit.
    """
    rng = np.random.default_rng(seed)
    centre = {
        (A, "reference"): (1, 0, 0),
        (A, "control"): (1, 1, 0),
        (B, "reference"): (1, 0, 1),
        (B, "control"): (1, 1, 1),
    }
    names, labels, perturbation, vectors = [], [], [], []
    for (cell_type, block), point in centre.items():
        for i in range(n):
            names.append(f"{cell_type}_{block}_{i}")
            labels.append(cell_type)
            perturbation.append(block)
            vectors.append(np.concatenate([np.array(point, dtype=float), rng.normal(0, 0.2, 5)]))
    control = {name: vec for name, block, vec in zip(names, perturbation, vectors, strict=True) if block == "control"}
    moves = {"HEAL": {A: (0, -0.8, 0), B: (0, -0.8, 0)}, "COLLAPSE": {A: (0, -1.0, 0.8), B: (0, 0, 0)}}
    moves.update(
        {f"null_{i:03d}": {A: rng.normal(0, 0.02, 3), B: rng.normal(0, 0.02, 3)} for i in range(1, n_nulls + 1)}
    )
    for label, by_type in moves.items():
        for name, vec in control.items():
            names.append(f"{name}__{label}")
            labels.append(name.split("_")[0])
            perturbation.append(label)
            vectors.append(vec + np.concatenate([np.array(by_type[name.split("_")[0]], dtype=float), np.zeros(5)]))
    obs = pd.DataFrame({"label": labels, "perturbation": perturbation}, index=names)
    rows = [
        (
            label,
            "matched_null" if label.startswith("null_") else "candidate",
            f"ENSG{i:011d}",
            label,
            cell_type,
            1.0 + 0.01 * i,
            0.5,
        )
        for i, label in enumerate(moves)
        for cell_type in (A, B)
    ]
    design = pd.DataFrame(
        rows,
        columns=["perturbation", "kind", "ensembl_id", "gene_symbol", "cell_type", "mean_expression", "detection_rate"],
    )
    design.loc[(design["perturbation"] == "COLLAPSE") & (design["cell_type"] == B), "detection_rate"] = 0.0
    return np.array(vectors), obs, design


def test_shift_is_the_relative_cosine_move_toward_the_healthy_centroid():
    emb, obs, design = hand_built()
    detail, scores, diagnostics = score.score_embedding(emb, obs, design, model="hand", matched_nulls=8)
    heal = detail[(detail["perturbation"] == "HEAL") & (detail["cell_type"] == A)].iloc[0]
    # the same quantity, worked out directly from the vectors
    healthy = emb[((obs["label"] == A) & (obs["perturbation"] == "reference")).to_numpy()].mean(axis=0)

    def distance(vectors):
        return 1 - vectors @ healthy / (np.linalg.norm(vectors, axis=1) * np.linalg.norm(healthy))

    d_control = distance(emb[((obs["label"] == A) & (obs["perturbation"] == "control")).to_numpy()])
    d_healed = distance(emb[((obs["label"] == A) & (obs["perturbation"] == "HEAL")).to_numpy()])
    assert heal["shift"] == pytest.approx(((d_control - d_healed) / d_control).mean()) and heal["shift"] > 0.5
    assert (
        heal["z"] > 10
        and heal["p_empirical"] == pytest.approx(1 / 9)
        and heal["n_nulls"] == 8
        and not heal["identity_flag"]
    )
    assert scores["gene_symbol"].tolist() == ["HEAL", "COLLAPSE"] and scores["score"].iloc[0] > 10
    assert diagnostics["own_source_rate"] > 0.9 and diagnostics["baseline_identity_rate"] == {A: 1.0, B: 1.0}
    assert (
        list(detail.columns) == score.DETAIL_COLUMNS and detail.loc[detail["kind"] == "matched_null", "z"].isna().all()
    )
    assert (
        score.score_embedding(emb, obs, design)[0].query("perturbation == 'HEAL'")["n_nulls"].min() >= 5
    )  # never fewer than five


def test_a_gene_that_heals_by_erasing_identity_is_flagged_and_not_rewarded():
    emb, obs, design = hand_built()
    detail, scores, _ = score.score_embedding(emb, obs, design, model="hand")
    collapse = detail[detail["perturbation"] == "COLLAPSE"].set_index("cell_type")
    assert collapse.loc[A, "shift"] > 0.1 and collapse.loc[A, "z"] > 2  # it does move the cells toward healthy A ...
    assert (
        collapse.loc[A, "identity_loss"] == 1.0
        and collapse.loc[A, "identity_flag"]
        and collapse.loc[A, "status"] == "identity_flag"
    )  # ... by turning them into B
    assert collapse.loc[B, "status"] == "not_expressed" and np.isnan(collapse.loc[B, "z"])
    row = scores.set_index("gene_symbol").loc["COLLAPSE"]
    assert row["score"] == 0.0 and row["identity_flag"]  # capped at the null, never above it
    lenient_detail, lenient_scores, _ = score.score_embedding(emb, obs, design, max_identity_excess=1.0)
    assert (
        not lenient_detail["identity_flag"].any()
        and lenient_scores.set_index("gene_symbol").loc["COLLAPSE", "score"] > 2
    )  # the flag is what stops it


def test_misaligned_or_incomplete_embeddings_fail_loudly():
    emb, obs, design = hand_built()
    shuffled = emb[np.random.default_rng(1).permutation(len(emb))]
    with pytest.raises(AssertionError, match="do not line up with the obs table"):
        score.score_embedding(shuffled, obs, design)
    with pytest.raises(AssertionError, match="perturbed copies are missing"):
        score.score_embedding(emb[:-1], obs.iloc[:-1], design)
    with pytest.raises(AssertionError, match="embedding has 5 rows, obs has"):
        score.score_embedding(emb[:5], obs, design)
    with pytest.raises(AssertionError, match="perturbations differ between obs and design"):
        score.score_embedding(emb, obs, design[design["perturbation"] != "HEAL"])
    bad = emb.copy()
    bad[0, 0] = np.nan
    with pytest.raises(AssertionError, match="NaN or infinite"):
        score.score_embedding(bad, obs, design)


def test_score_cli_writes_the_channel_and_the_detail(tmp_path, capsys):
    emb, obs, design = hand_built()
    np.save(tmp_path / "emb.npy", emb.astype(np.float32))
    obs.to_csv(tmp_path / "obs.csv")
    design.to_csv(tmp_path / "design.tsv", sep="\t", index=False)
    args = [
        "--emb",
        str(tmp_path / "emb.npy"),
        "--obs",
        str(tmp_path / "obs.csv"),
        "--design",
        str(tmp_path / "design.tsv"),
        "--scores-dir",
        str(tmp_path / "scores"),
        "--out-dir",
        str(tmp_path),
    ]
    assert score.main([*args, "--model", "hand"]) == 0 and "own_source_rate" in capsys.readouterr().out
    channel = read_channel(tmp_path / "scores" / "perturbation_hand.parquet")
    assert channel["gene_symbol"].tolist() == ["HEAL", "COLLAPSE"] and (tmp_path / "hand_detail.tsv").exists()
    with pytest.raises(AssertionError, match="--model must be letters"):
        score.main([*args, "--model", "bad name"])
    obs.drop(columns="perturbation").to_csv(tmp_path / "obs.csv")
    with pytest.raises(AssertionError, match="no column 'perturbation'"):
        score.main([*args, "--model", "hand"])


def channel(scores: dict[str, float]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "ensembl_id": [f"ENSG{i:011d}" for i in scores],
            "gene_symbol": [f"G{i}" for i in scores],
            "score": list(scores.values()),
        }
    )


def test_a_hit_needs_two_models(tmp_path, capsys):
    m1, m2, m3 = (
        channel({1: 5.0, 2: 6.0, 3: 2.5, 4: 9.0}),
        channel({1: 3.0, 2: 0.5, 3: 1.9}),
        channel({1: 1.0, 2: -1.0, 3: 2.2}),
    )
    scores, detail = agree.consensus({"a": m1, "b": m2, "c": m3})
    detail = detail.set_index("gene_symbol")
    assert detail["hit"].to_dict() == {"G1": True, "G3": True, "G2": False, "G4": False}
    assert (
        detail.loc["G1", "agreed_z"] == 3.0
        and detail.loc["G3", "agreed_z"] == 2.2
        and detail.loc["G2", "n_beating"] == 1
    )
    assert (
        np.isnan(detail.loc["G4", "agreed_z"]) and detail.loc["G4", "n_models"] == 1
    )  # one model cannot agree with itself
    assert scores.set_index("gene_symbol")["score"].to_dict() == {
        "G1": 3.0,
        "G3": 2.2,
        "G2": 0.0,
    }  # G4 is left out, G2 earns nothing
    assert not agree.consensus({"a": m1, "b": m2}, min_z=5.5)[1]["hit"].any()
    with pytest.raises(ValueError, match="needs at least 2 models, got 1"):
        agree.consensus({"a": m1})
    m1.drop(columns="ensembl_id").to_parquet(tmp_path / "perturbation_a.parquet", index=False)
    m2.to_parquet(tmp_path / "perturbation_b.parquet", index=False)
    with pytest.raises(ValueError, match="channel schema must be"):  # only contract parquets are accepted
        agree.main(["--scores-dir", str(tmp_path), "--out-dir", str(tmp_path)])
