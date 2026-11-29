import anndata as ad
import numpy as np
import pytest
import scipy.sparse as sp

from pipeline import fixtures
from pipeline.geneids import is_ensembl_id

IBDVERSE_OBS = ["individual_id", "condition", "label", "category", "cohort", "sex", "age_binned_10",
                "bead_lot", "chip_lot", "gem_lot", "enzyme_lot_BLP"]  # fmt: skip
SMILLIE_OBS = [
    "Cluster",
    "Subject",
    "Health",
    "Sample",
    "Location",
    "lineage",
    "compartment",
    "disease",
    "nGene",
    "nUMI",
]
SMILLIE_KEY_CLUSTERS = ["Inflammatory Fibroblasts", "Inflammatory Monocytes", "Macrophages", "Myofibroblasts",
                        "WNT2B+ Fos-lo 1", "WNT5B+ 1", "RSPO3+"]  # fmt: skip
GARRIDO_KEY_LABELS = ["IDA macrophage", "M1 ACOD1", "M2", "Inflammatory fibroblasts", "S1", "S2a"]


@pytest.mark.parametrize("name", ["ibdverse", "smillie", "garrido"])
def test_counts_are_raw_integers_in_sparse_csr_at_realistic_depth(raw, name):
    matrix = raw[name].X
    assert sp.isspmatrix_csr(matrix) and matrix.dtype == np.float32  # as stored in the real files
    assert matrix.data.min() >= 1 and np.array_equal(matrix.data, np.round(matrix.data))
    per_cell = np.asarray(matrix.sum(axis=1)).ravel()
    assert 3000 < np.median(per_cell) < 4000  # ~3,500 median counts per cell
    assert raw[name].obs_names.is_unique and raw[name].var_names.is_unique


def test_default_sizes(raw):
    assert [raw[n].n_obs for n in ("ibdverse", "smillie", "garrido")] == [2000, 2000, 1000]
    assert fixtures.make_fake_garrido(n_cells=150).n_obs == 150


def test_ibdverse_structure(raw):
    adata = raw["ibdverse"]
    obs = adata.obs
    assert set(IBDVERSE_OBS) <= set(obs.columns)
    assert obs.index.name == "cell_id"
    assert not any(is_ensembl_id(v) for v in adata.var_names)  # the index is symbols ...
    assert (
        all(is_ensembl_id(v) for v in adata.var["gene_ids"]) and adata.var["gene_ids"].is_unique
    )  # ... Ensembl is a column
    twins = [v for v in adata.var_names if v.endswith("-1") and v[:-2] in adata.var_names]
    assert len(twins) == 24 and {"RGS5", "RGS5-1"} <= set(adata.var_names)
    assert adata.var.loc["RGS5", "gene_ids"] != adata.var.loc["RGS5-1", "gene_ids"]
    assert set(obs["condition"].cat.categories) == {"Healthy", "CD_uninflamed", "CD_inflamed"}
    assert set(obs["cohort"].cat.categories) == {"Discovery", "Replication"}
    assert obs["label"].nunique() == 57 and obs["category"].nunique() == 8
    assert set(fixtures.FOCUS_LABELS) <= set(obs["label"])  # the seven focus labels, by exact name
    assert obs["individual_id"].nunique() == 12
    assert (obs.groupby("individual_id", observed=True)["condition"].nunique() == 1).all()  # one biopsy per donor
    assert (obs.groupby("individual_id", observed=True)["bead_lot"].nunique() == 1).all()
    assert obs["age_binned_10"].dtype == np.int64 and obs["label"].dtype == "category"
    # the columns the handover warns against exist too, so code that picks the wrong one is testable
    assert {"disease_status", "ti_ses_inflamed"} <= set(obs.columns)


def test_ibdverse_disease_restricted_populations_are_rare_in_healthy_tissue(raw):
    obs = raw["ibdverse"].obs
    share = obs.groupby("condition", observed=True)["label"].apply(lambda s: s.isin(fixtures.DISEASE_RESTRICTED).mean())
    assert share["Healthy"] < 0.3 * share["CD_inflamed"]


def test_smillie_has_symbols_only_and_no_ensembl_anywhere(raw):
    adata = raw["smillie"]
    assert adata.var.shape[1] == 0  # no var columns at all, exactly like the real file
    assert not any(is_ensembl_id(v) for v in adata.var_names)
    assert not any(is_ensembl_id(str(v)) for column in adata.obs.columns for v in adata.obs[column].unique()[:5])
    assert "SEPP1" in adata.var_names and "SELENOP" not in adata.var_names  # 2019-era symbols


def test_smillie_structure(raw):
    obs = raw["smillie"].obs
    assert list(obs.columns) == [
        "Cluster",
        "nGene",
        "nUMI",
        "Subject",
        "Health",
        "Location",
        "Sample",
        "compartment",
        "disease",
        "lineage",
    ]
    assert set(SMILLIE_OBS) == set(obs.columns)
    assert set(obs["Health"].cat.categories) == {"Healthy", "Non-inflamed", "Inflamed"}
    assert set(obs["disease"].cat.categories) == {"normal", "ulcerative colitis"}  # the 2-level trap column
    assert set(SMILLIE_KEY_CLUSTERS) <= set(obs["Cluster"]) and len(fixtures.SMILLIE_CLUSTERS) == 51
    per_subject = obs.groupby("Subject", observed=True)["Health"].agg(lambda s: frozenset(s))
    assert set(per_subject) == {frozenset({"Healthy"}), frozenset({"Inflamed", "Non-inflamed"})}  # paired biopsies
    assert (obs.loc[obs["Health"] == "Healthy", "disease"] == "normal").all()
    counts = obs.groupby("Health", observed=True)["Cluster"].apply(lambda s: (s == "Inflammatory Fibroblasts").sum())
    assert counts["Healthy"] <= 5 and counts["Inflamed"] > 50  # disease-restricted, as in the real atlas (20 vs 1,319)
    np.testing.assert_array_equal(obs["nUMI"], np.asarray(raw["smillie"].X.sum(axis=1)).ravel())


def test_garrido_structure(raw):
    adata = raw["garrido"]
    obs = adata.obs
    assert all(is_ensembl_id(v) for v in adata.var_names) and adata.var.index.name == "gene_ids"
    assert {"gene_symbols", "feature_name", "feature_type"} <= set(adata.var.columns)
    assert {"cell_type", "annotation_fine", "disease", "treatment", "donor_id"} <= set(obs.columns)
    assert set(obs["disease"].cat.categories) == {"normal", "Crohn disease", "ulcerative colitis"}
    assert len(fixtures.GARRIDO_FINE) == 91 and set(GARRIDO_KEY_LABELS) <= set(obs["annotation_fine"])
    assert (
        set(obs["cell_type"]) <= set(fixtures.GARRIDO_FINE.values()) and len(set(fixtures.GARRIDO_FINE.values())) == 5
    )
    assert obs.groupby("disease", observed=True)["donor_id"].nunique().tolist() == [3, 3, 3]
    assert (obs.groupby("donor_id", observed=True)["disease"].nunique() == 1).all()


def test_gene_sets_overlap_only_partially(raw):
    ids = {
        "ibdverse": set(raw["ibdverse"].var["gene_ids"]),
        "garrido": set(raw["garrido"].var_names),
    }
    assert ids["ibdverse"] & ids["garrido"] and ids["ibdverse"] - ids["garrido"] and ids["garrido"] - ids["ibdverse"]
    symbols = set(raw["smillie"].var_names)
    assert symbols & set(raw["ibdverse"].var_names) and symbols - set(raw["ibdverse"].var_names)


def test_fixtures_are_deterministic_per_seed():
    first, again, other = (
        fixtures.make_fake_smillie(300, seed=1),
        fixtures.make_fake_smillie(300, seed=1),
        fixtures.make_fake_smillie(300, seed=7),
    )
    assert (first.X != again.X).nnz == 0 and first.obs.equals(again.obs)
    assert (first.X != other.X).nnz > 0
    assert list(first.var_names) == list(other.var_names)  # the gene axis does not depend on the seed


def test_build_fixtures_writes_three_readable_h5ads(tmp_path):
    paths = fixtures.build_fixtures(tmp_path)
    assert {p.name for p in paths.values()} == {"fake_ibdverse.h5ad", "fake_smillie.h5ad", "fake_garrido.h5ad"}
    back = ad.read_h5ad(paths["ibdverse"])
    assert back.shape == (2000, 1910) and back.obs["label"].dtype == "category" and "gene_ids" in back.var.columns
    assert sp.issparse(back.X) and back.obs.index.name == "cell_id"
