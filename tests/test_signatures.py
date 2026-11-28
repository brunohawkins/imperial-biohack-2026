import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from scipy.stats import mannwhitneyu, spearmanr

from pipeline import signatures
from pipeline.geneids import to_ensembl
from pipeline.signatures import load_signatures, log_normalise, score_signature, score_signatures, select_controls


def auc(high: pd.Series, low: pd.Series) -> float:
    """Probability that a random cell from ``high`` outscores one from ``low``."""
    return mannwhitneyu(high, low).statistic / (len(high) * len(low))


@pytest.fixture(scope="module")
def signature_ids():
    return {name: to_ensembl(symbols, min_rate=1.0)[0] for name, symbols in load_signatures().items()}


@pytest.fixture(scope="module")
def smillie(atlases):
    return atlases["smillie"]


def test_committed_signatures_match_the_spec():
    sets = load_signatures()
    assert sets == {
        "inflammatory_fibroblast": [
            "PDPN",
            "FAP",
            "THY1",
            "IL11",
            "IL13RA2",
            "IL24",
            "CXCL5",
            "CXCL6",
            "MMP1",
            "MMP3",
            "OSMR",
            "IL1R1",
            "TWIST1",
        ],
        "niche_fibroblast": ["F3", "SOX6", "GREM1", "RSPO3", "WNT2B", "PDGFRA"],
        "inflammatory_monocyte": ["S100A8", "S100A9", "FCN1", "CD14", "IL1B"],
        "resident_macrophage": ["CD163", "MAF", "CSF1R", "SELENOP", "C1QA", "C1QB", "C1QC"],
    }


def test_signature_yaml_is_validated(tmp_path):
    bad = tmp_path / "s.yaml"
    bad.write_text("a: [TNF, TNF]\n")
    with pytest.raises(ValueError, match="non-empty list of unique symbols"):
        load_signatures(bad)
    bad.write_text("- TNF\n")
    with pytest.raises(ValueError, match="expected a mapping"):
        load_signatures(bad)


def test_controls_come_from_the_targets_own_expression_bin():
    rng = np.random.default_rng(0)
    means = rng.gamma(2.0, 1.0, 2000)
    targets = [5, 700, 1500]
    controls = select_controls(means, targets, control_size=50, n_bins=25, seed=3)
    assert set(controls) == set(targets)
    order = pd.Series(means).rank(method="first").to_numpy() - 1
    for target, chosen in controls.items():
        assert len(chosen) == 50 and len(set(chosen)) == 50
        assert not set(chosen) & set(targets)  # a signature gene is never a control
        assert set(order[chosen] * 25 // 2000) == {order[target] * 25 // 2000}  # same bin of 80 genes
        assert abs(means[chosen].mean() - means[target]) < 0.25 * means.std()
    again = select_controls(means, targets, control_size=50, n_bins=25, seed=3)
    assert all(np.array_equal(controls[t], again[t]) for t in targets)  # reproducible
    other = select_controls(means, targets, control_size=50, n_bins=25, seed=4)
    assert any(not np.array_equal(controls[t], other[t]) for t in targets)


def test_controls_respect_eligibility_and_small_bins():
    means = np.arange(100, dtype=float)
    eligible = np.ones(100, dtype=bool)
    eligible[:10] = False
    controls = select_controls(means, [12], control_size=50, n_bins=10, eligible=eligible)
    assert set(controls[12]) == set(range(10, 20)) - {
        12
    }  # the whole bin, minus the target: fewer than asked, never padded
    with pytest.raises(ValueError, match="no eligible control genes"):
        select_controls(means, [3], n_bins=10, eligible=eligible)


@pytest.mark.parametrize("method", signatures.METHODS)
def test_inflammatory_signature_separates_inflammatory_fibroblasts_from_other_fibroblasts(
    smillie, signature_ids, method
):
    score = score_signature(smillie, signature_ids["inflammatory_fibroblast"], method=method)
    assert score.index.equals(smillie.obs_names) and score.notna().all()
    fibroblast = smillie.obs["lineage"] == "Fibroblasts"
    inflammatory = smillie.obs["Cluster"] == "Inflammatory Fibroblasts"
    iaf, others = score[fibroblast & inflammatory], score[fibroblast & ~inflammatory]
    assert len(iaf) > 50 and len(others) > 500 and others.index.map(smillie.obs["Cluster"]).nunique() == 7
    assert auc(iaf, others) > 0.9  # if this fails, the scoring is wrong
    assert iaf.mean() > others.mean() + 2 * others.std()


def test_a_random_gene_set_does_not_separate_them(smillie):
    rng = np.random.default_rng(11)
    fibroblast = smillie.obs["lineage"] == "Fibroblasts"
    inflammatory = smillie.obs["Cluster"] == "Inflammatory Fibroblasts"
    planted = set(sum((to_ensembl(g, min_rate=1.0)[0] for g in load_signatures().values()), []))
    pool = [g for g in smillie.var_names if g not in planted]
    for _ in range(3):
        score = score_signature(smillie, list(rng.choice(pool, 13, replace=False)))
        assert abs(auc(score[fibroblast & inflammatory], score[fibroblast & ~inflammatory]) - 0.5) < 0.15


def test_each_signature_marks_its_own_population(smillie, signature_ids):
    scores = score_signatures(smillie, signature_ids)
    assert list(scores.columns) == list(signature_ids) and len(scores) == smillie.n_obs
    cluster = smillie.obs["Cluster"].astype(str)
    niche = cluster.isin(["WNT2B+ Fos-hi", "WNT2B+ Fos-lo 1", "WNT2B+ Fos-lo 2", "RSPO3+"])
    assert (
        auc(
            scores.loc[niche, "niche_fibroblast"], scores.loc[cluster == "Inflammatory Fibroblasts", "niche_fibroblast"]
        )
        > 0.9
    )
    assert (
        auc(
            scores.loc[cluster == "Inflammatory Monocytes", "inflammatory_monocyte"],
            scores.loc[cluster == "Macrophages", "inflammatory_monocyte"],
        )
        > 0.9
    )
    assert (
        auc(
            scores.loc[cluster == "Macrophages", "resident_macrophage"],
            scores.loc[cluster == "Inflammatory Monocytes", "resident_macrophage"],
        )
        > 0.9
    )


def test_signature_genes_under_an_old_symbol_are_found_after_harmonisation(raw, smillie, signature_ids, caplog):
    assert "SELENOP" not in raw["smillie"].var_names  # a naive symbol match would silently score 6 of 7 genes
    with caplog.at_level("INFO", logger="pipeline"):
        score_signature(smillie, signature_ids["resident_macrophage"])
    assert "7 -> 7 genes (no loss)" in caplog.text


def test_agrees_with_scanpy_score_genes(smillie, signature_ids):
    genes = signature_ids["inflammatory_fibroblast"]
    reference = smillie.copy()
    sc.pp.normalize_total(reference, target_sum=1e4)
    sc.pp.log1p(reference)
    sc.tl.score_genes(reference, genes, ctrl_size=50, n_bins=25, score_name="scanpy_score", random_state=0)
    ours = score_signature(smillie, genes, method="mean_expression")
    assert spearmanr(ours, reference.obs["scanpy_score"]).statistic > 0.85


def test_missing_genes_are_logged_and_too_few_raise(smillie, signature_ids, caplog):
    genes = [*signature_ids["inflammatory_fibroblast"][:4], "ENSG00000999999"]
    with caplog.at_level("WARNING", logger="pipeline"):
        score_signature(smillie, genes)
    assert "5 -> 4 genes (1 lost; e.g. ['ENSG00000999999'])" in caplog.text
    with pytest.raises(ValueError, match="only 2 of 3 signature genes usable"):
        score_signature(smillie, [*genes[:2], "ENSG00000999999"])
    with pytest.raises(ValueError, match="method must be one of"):
        score_signature(smillie, genes, method="magic")


def test_scoring_needs_raw_counts(smillie, signature_ids):
    normalised = smillie.copy()
    normalised.X = log_normalise(smillie.X)
    with pytest.raises(ValueError, match="raw non-negative integer counts"):
        score_signature(normalised, signature_ids["inflammatory_fibroblast"])


def test_log_normalise_equalises_library_size(smillie):
    normalised = log_normalise(smillie.X)
    np.testing.assert_allclose(np.asarray(np.expm1(normalised).sum(axis=1)).ravel(), 1e4, rtol=1e-6)
    empty = smillie[:5].copy()
    empty.X = empty.X * 0
    with pytest.raises(ValueError, match="zero total counts"):
        log_normalise(empty.X)
