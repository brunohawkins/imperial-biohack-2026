import logging

import pandas as pd
import pytest

from pipeline import evidence
from pipeline.labels import LabelJoinError, add_h5ad_label, join_on_label, load_label_map, to_h5ad, to_suppl

MACROPHAGES = ["Macrophages CD163-lo", "Macrophages CD163-hi"]


@pytest.fixture(scope="module")
def table_s5():
    return pd.read_excel(evidence.SUPPL_TABLES_PATH, sheet_name="TableS5")


@pytest.fixture(scope="module")
def atlas_labels(raw):
    """One row per cell-type label as the h5ad spells it."""
    return pd.DataFrame({"label": sorted(raw["ibdverse"].obs["label"].astype(str).unique())})


def test_map_holds_the_nine_renamed_labels():
    mapping = load_label_map()
    assert len(mapping) == 9
    assert mapping["Macrophages CD163-lo"] == "Macrophages CD163+"
    assert mapping["Macrophages CD163-hi"] == "Macrophages CD163++"
    assert mapping["T cells CD4- CD8-lo"] == "T cells CD4- CD8- MBNL1+"


def test_translation_round_trips_and_leaves_other_labels_alone():
    labels = [*load_label_map(), "Fibroblasts", "Monocytes S100A8/9+"]
    assert to_h5ad(to_suppl(labels)) == labels
    assert to_suppl(["Fibroblasts"]) == ["Fibroblasts"]


def test_naive_merge_silently_drops_both_large_macrophage_populations(atlas_labels, table_s5):
    naive = atlas_labels.merge(table_s5, left_on="label", right_on="manual_annotation")
    lost = set(atlas_labels["label"]) - set(naive["label"])
    assert len(atlas_labels) == 57 and len(naive) == 48  # nine labels vanish without any error
    assert set(MACROPHAGES) <= lost


def test_join_through_the_map_loses_no_rows(atlas_labels, table_s5):
    joined = join_on_label(atlas_labels, table_s5)
    assert len(joined) == len(atlas_labels) == 57
    assert set(joined["label"]) == set(atlas_labels["label"])
    r = joined.set_index("label")["R"]
    assert r["Macrophages CD163-lo"] == pytest.approx(0.701) and r["Macrophages CD163-hi"] == pytest.approx(0.832)


def test_join_onto_the_dge_table_keeps_every_atlas_cell_type(atlas_labels, dge):
    per_type = dge.groupby("manual_annotation", as_index=False).size()
    joined = join_on_label(atlas_labels, per_type)
    assert len(joined) == 57 and joined["size"].sum() == len(dge)


def test_join_raises_instead_of_losing_rows(atlas_labels, table_s5, tmp_path):
    # the failure mode: a join that bypasses the map (here, a map missing the macrophage rows)
    broken = tmp_path / "label_map.csv"
    pd.read_csv(evidence.REFERENCE_DIR / "label_map_h5ad_to_suppl.csv").iloc[2:].to_csv(broken, index=False)
    with pytest.raises(ValueError, match="expected 9 renamed labels"):
        join_on_label(atlas_labels, table_s5, path=broken)
    with pytest.raises(LabelJoinError, match="would lose 2 of 59 atlas rows") as error:
        join_on_label(pd.concat([atlas_labels, pd.DataFrame({"label": ["Made-up cells", "Other cells"]})]), table_s5)
    assert "Made-up cells" in str(error.value)


def test_join_reports_supplementary_rows_without_a_partner(atlas_labels, table_s5, caplog):
    with caplog.at_level(logging.WARNING, logger="pipeline"):
        joined = join_on_label(atlas_labels[atlas_labels["label"].isin(MACROPHAGES)], table_s5)
    assert len(joined) == 2
    assert "57 -> 2 rows (55 lost" in caplog.text


def test_join_names_a_missing_column(atlas_labels, table_s5):
    with pytest.raises(KeyError, match="no column 'cell_type'"):
        join_on_label(atlas_labels, table_s5, atlas_col="cell_type")


def test_add_h5ad_label_checks_the_table_really_uses_supplementary_spelling(table_s5):
    labelled = add_h5ad_label(table_s5, "TableS5")
    assert set(MACROPHAGES) <= set(labelled["label"]) and len(labelled) == len(table_s5)
    already_atlas = table_s5.assign(manual_annotation=labelled["label"])
    with pytest.raises(LabelJoinError, match="lacks renamed supplementary labels"):
        add_h5ad_label(already_atlas, "TableS5")
    mixed = pd.concat(
        [table_s5, pd.DataFrame({"R": [0.5], "manual_annotation": ["Macrophages CD163-lo"], "category": ["Myeloid"]})]
    )
    with pytest.raises(LabelJoinError, match="mixes in atlas spellings"):
        add_h5ad_label(mixed, "TableS5")
