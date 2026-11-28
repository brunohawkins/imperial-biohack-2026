import logging

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from pipeline import fixtures
from pipeline.pseudobulk import DEFAULT_GROUP_KEYS, normalise, pseudobulk


def test_sums_raw_counts_per_group(atlases):
    adata = atlases["ibdverse"]
    counts, samples = pseudobulk(adata, DEFAULT_GROUP_KEYS["ibdverse"])
    assert list(samples.columns) == ["individual_id", "label", "condition", "n_cells"]
    assert counts.index.equals(samples.index) and counts.index.name == "sample_id"
    assert list(counts.columns) == list(adata.var_names) and (counts.dtypes == np.int64).all()
    sample = samples.index[0]
    donor, label, condition = samples.loc[sample, ["individual_id", "label", "condition"]]
    assert sample == f"{donor}|{label}|{condition}"
    cells = (
        (adata.obs["individual_id"] == donor) & (adata.obs["label"] == label) & (adata.obs["condition"] == condition)
    ).to_numpy()
    assert samples.loc[sample, "n_cells"] == cells.sum() >= 10
    np.testing.assert_array_equal(counts.loc[sample].to_numpy(), np.asarray(adata.X[cells].sum(axis=0)).ravel())


def test_shape_is_driven_by_donor_count_not_cell_count():
    keys = ("individual_id", "condition")
    small = pseudobulk(fixtures.make_fake_ibdverse(n_cells=2000, n_donors=12), keys)
    large = pseudobulk(fixtures.make_fake_ibdverse(n_cells=4000, n_donors=12), keys)
    more_donors = pseudobulk(fixtures.make_fake_ibdverse(n_cells=2000, n_donors=24), keys)
    assert small.counts.shape == large.counts.shape == (12, 1910)  # twice the cells, same shape
    assert more_donors.counts.shape == (24, 1910)  # twice the donors, twice the rows
    assert large.counts.to_numpy().sum() > 1.8 * small.counts.to_numpy().sum()


def test_duplicating_every_cell_doubles_counts_and_changes_nothing_else(atlases):
    adata = atlases["garrido"]
    doubled = ad.concat([adata, adata])
    doubled.obs_names_make_unique()
    once = pseudobulk(adata, DEFAULT_GROUP_KEYS["garrido"], min_cells=5)
    twice = pseudobulk(doubled, DEFAULT_GROUP_KEYS["garrido"], min_cells=10)
    assert twice.counts.index.equals(once.counts.index)
    np.testing.assert_array_equal(twice.counts.to_numpy(), 2 * once.counts.to_numpy())


@pytest.mark.parametrize("name", ["ibdverse", "smillie", "garrido"])
def test_default_keys_exist_in_every_dataset(atlases, name):
    counts, samples = pseudobulk(atlases[name], DEFAULT_GROUP_KEYS[name])
    assert len(counts) == len(samples) > 20 and (samples["n_cells"] >= 10).all()
    assert counts.to_numpy().sum() <= atlases[name].X.sum()


def test_garrido_donor_column_is_donor_id_as_in_the_real_file(atlases):
    assert DEFAULT_GROUP_KEYS["garrido"][0] == "donor_id"
    with pytest.raises(KeyError, match=r"no column\(s\) \['donor'\]; available: \['donor_id'"):
        pseudobulk(atlases["garrido"], ("donor", "annotation_fine", "disease"))


def test_small_groups_are_dropped_and_reported(atlases, caplog):
    adata = atlases["smillie"]
    with caplog.at_level(logging.WARNING, logger="pipeline"):
        strict = pseudobulk(adata, DEFAULT_GROUP_KEYS["smillie"], min_cells=10)
    everything = pseudobulk(adata, DEFAULT_GROUP_KEYS["smillie"], min_cells=1)
    assert len(strict.counts) < len(everything.counts)
    assert everything.samples["n_cells"].sum() == adata.n_obs and everything.counts.to_numpy().sum() == adata.X.sum()
    assert f"pseudobulk groups with >= 10 cells: {len(everything.counts)} -> {len(strict.counts)} groups" in caplog.text
    assert f"pseudobulk cells in kept groups: {adata.n_obs} -> {strict.samples['n_cells'].sum()} cells" in caplog.text
    with pytest.raises(ValueError, match="no group has >= 5000 cells"):
        pseudobulk(adata, DEFAULT_GROUP_KEYS["smillie"], min_cells=5000)


def test_rejects_non_count_data_and_null_keys(atlases):
    adata = atlases["garrido"][:200].copy()
    broken = adata.copy()
    broken.X = sp.csr_matrix(broken.X.toarray() * 0.5)
    with pytest.raises(ValueError, match="raw non-negative integer counts"):
        pseudobulk(broken, DEFAULT_GROUP_KEYS["garrido"], min_cells=1)
    adata.obs["donor_id"] = adata.obs["donor_id"].astype(object)
    adata.obs.iloc[0, adata.obs.columns.get_loc("donor_id")] = None
    with pytest.raises(ValueError, match=r"null values in group keys \['donor_id'\]"):
        pseudobulk(adata, DEFAULT_GROUP_KEYS["garrido"], min_cells=1)


def test_library_size_normalisation_is_a_separate_step():
    counts = pd.DataFrame({"a": [10, 0], "b": [30, 5], "c": [60, 5]}, index=["s1", "s2"])
    cpm = normalise(counts, log=False)
    np.testing.assert_allclose(cpm.sum(axis=1), 1e6)
    assert cpm.loc["s1", "c"] == pytest.approx(600_000)
    np.testing.assert_allclose(normalise(counts), np.log2(cpm + 1))
    with pytest.raises(ValueError, match="zero total counts"):
        normalise(pd.DataFrame({"a": [0], "b": [0]}, index=["empty"]))


def test_totals_beyond_float32_precision_are_summed_exactly():
    # the real atlases store counts as float32; a pseudobulk total above 2**24 is not representable there
    big = np.full((3, 2), 9_000_001, dtype=np.float32)
    adata = ad.AnnData(X=sp.csr_matrix(big), obs=pd.DataFrame({"donor": ["d1"] * 3}, index=["c1", "c2", "c3"]))
    assert float(big.sum(dtype=np.float32)) != 54_000_006  # float32 arithmetic gets this wrong ...
    counts, samples = pseudobulk(adata, ("donor",), min_cells=1)
    assert counts.to_numpy().tolist() == [[27_000_003, 27_000_003]] and samples["n_cells"].tolist() == [
        3
    ]  # ... int64 does not
