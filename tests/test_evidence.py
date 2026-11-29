import logging

import numpy as np
import pandas as pd
import pytest

from pipeline import evidence
from pipeline.channels import read_channel, read_channels
from pipeline.geneids import is_ensembl_id

TNFSF15 = "ENSG00000181634"


@pytest.fixture(scope="module")
def tidy(dge, scores_dir):
    """Every loader run once against the committed tables, channels written to a temp dir."""
    return {
        "dge": dge,
        "replicability": evidence.load_replicability(dge=dge, out_dir=scores_dir),
        "genetics": evidence.load_genetics(out_dir=scores_dir),
        "clinical_precedence": evidence.load_clinical_precedence(out_dir=scores_dir),
        "pinnacle": evidence.load_pinnacle(out_dir=scores_dir),
    }


def test_every_loader_emits_a_channel_in_the_contract(tidy, scores_dir):
    channels = read_channels(scores_dir)
    assert set(channels) == set(tidy)
    for name, channel in channels.items():
        assert list(channel.columns) == ["ensembl_id", "gene_symbol", "score"], name
        assert channel["ensembl_id"].is_unique and channel["ensembl_id"].map(is_ensembl_id).all()


def test_every_tidy_frame_is_ensembl_keyed(tidy):
    for name, frame in tidy.items():
        if name == "replicability":  # per cell type, not per gene
            continue
        assert "ensembl_id" in frame.columns, name
        mapped = frame["ensembl_id"].dropna()
        assert len(mapped) > 0.98 * len(frame) and mapped.map(is_ensembl_id).all(), name


def test_dge_is_the_inflamed_vs_healthy_contrast(dge):
    assert dge.shape == (57_972, 12)
    assert list(dge.columns[:10]) == evidence.DGE_COLUMNS and list(dge.columns[10:]) == ["label", "ensembl_id"]
    # genes that define inflamed tissue are in this sheet and absent from the uninflamed one
    inflamed = set(dge["gene_symbol"])
    assert {"S100A8", "IL1B", "CXCL9", "OSMR"} <= inflamed
    assert (dge.loc[dge["gene_symbol"] == "S100A8", "log2fc"] > 0).all()


def test_dge_sheet_names_mean_what_the_code_says():
    other = evidence.load_dge(contrast="cd_uninflamed_vs_healthy", out_dir=None)
    assert len(other) == 9_377
    assert not {"S100A8", "IL1B", "CXCL9", "OSMR"} & set(other["gene_symbol"])
    assert evidence.DGE_CONTRASTS["cd_inflamed_vs_healthy"][0] == "no_CD_uninflamed-disease"
    with pytest.raises(AssertionError, match="contrast must be one of"):
        evidence.load_dge(contrast="no_CD_inflamed-disease", out_dir=None)


def test_dge_labels_are_translated_to_atlas_spelling_without_losing_rows(dge):
    assert dge["label"].nunique() == dge["manual_annotation"].nunique() == 57
    macrophages = dge[dge["manual_annotation"].isin(["Macrophages CD163+", "Macrophages CD163++"])]
    assert len(macrophages) > 3000 and set(macrophages["label"]) == {"Macrophages CD163-lo", "Macrophages CD163-hi"}
    assert not {"Macrophages CD163+", "Macrophages CD163++"} & set(dge["label"])
    untouched = dge[dge["manual_annotation"] == "Fibroblasts"]
    assert (untouched["label"] == "Fibroblasts").all()


def test_dge_channel_takes_the_best_q_value_in_the_full_cohort(dge, scores_dir):
    channel = read_channel(scores_dir / "dge.parquet").set_index("ensembl_id")["score"]
    full = dge[(dge["cohort"] == "Full") & dge["ensembl_id"].notna()]
    assert len(channel) == full["ensembl_id"].nunique()
    stat1 = full[full["gene_symbol"] == "STAT1"]
    assert channel[stat1["ensembl_id"].iloc[0]] == pytest.approx(-np.log10(stat1["qvalue_bh_allcelltypes"].min()))
    assert (channel > 1.3).all()  # every row is significant at q < 0.05


def test_dge_asserts_the_row_count_it_was_written_against(tmp_path):
    workbook = tmp_path / "dge.xlsx"
    rows = pd.DataFrame(
        [["Full", "Fibroblasts", "Mesenchymal", "TNF", 1.0, 0.01, 3.0, 1.0, 100, True]], columns=evidence.DGE_COLUMNS
    )
    rows.to_excel(workbook, sheet_name="no_CD_uninflamed-disease", index=False)
    with pytest.raises(AssertionError, match=r"dge.xlsx\[no_CD_uninflamed-disease\]: expected 57972 rows, got 1"):
        evidence.load_dge(workbook, out_dir=None)
    rows.drop(columns="significant").to_excel(workbook, sheet_name="no_CD_uninflamed-disease", index=False)
    with pytest.raises(AssertionError, match=r"missing column\(s\) \['significant'\]"):
        evidence.load_dge(workbook, out_dir=None)
    rows.assign(extra=1).to_excel(workbook, sheet_name="no_CD_uninflamed-disease", index=False)
    with pytest.raises(AssertionError, match="expected columns"):
        evidence.load_dge(workbook, out_dir=None)
    with pytest.raises(FileNotFoundError, match="DGE workbook not found"):
        evidence.load_dge(tmp_path / "absent.xlsx", out_dir=None)


def test_replicability_flags_the_two_focus_types_that_fail_the_authors_bar(tidy):
    table = tidy["replicability"].set_index("label")
    assert len(table) == 57 and list(tidy["replicability"].columns) == [
        "R",
        "manual_annotation",
        "category",
        "label",
        "replicable",
    ]
    assert (
        not table.loc["Monocytes SOD2+", "replicable"] and not table.loc["Macrophages CCL3/4+ CXCL9/10+", "replicable"]
    )
    assert (
        table.loc["Macrophages ITGA4+", "R"] == pytest.approx(0.88, abs=0.005)
        and table.loc["Macrophages ITGA4+", "replicable"]
    )
    assert table.loc["Macrophages CD163-lo", "manual_annotation"] == "Macrophages CD163+"  # atlas spelling as the key
    assert (~tidy["replicability"]["replicable"]).sum() == 10


def test_replicability_channel_is_the_best_r_among_cell_types_where_the_gene_is_de(tidy, scores_dir):
    channel = read_channel(scores_dir / "replicability.parquet")
    assert channel["score"].between(0, 1).all() and len(channel) == len(read_channel(scores_dir / "dge.parquet"))
    full = tidy["dge"][tidy["dge"]["cohort"] == "Full"]
    r = tidy["replicability"].set_index("manual_annotation")["R"]
    expected = full.assign(R=full["manual_annotation"].map(r)).groupby("ensembl_id")["R"].max()
    got = channel.set_index("ensembl_id")["score"]
    assert got.to_dict() == pytest.approx(expected.to_dict())


def test_replicability_join_refuses_cell_types_without_an_r(tidy):
    stray = pd.concat([tidy["dge"].head(5), tidy["dge"].head(1).assign(manual_annotation="Mystery cells")])
    with pytest.raises(AssertionError, match=r"DGE cell types without a replicability R: \['Mystery cells'\]"):
        evidence.load_replicability(dge=stray.assign(cohort="Full"), out_dir=evidence.SCORES_DIR / "never-written")


def test_genetics_explodes_the_parallel_lists(tidy, scores_dir):
    genetics = tidy["genetics"]
    assert genetics["gene_symbol"].nunique() == 419 and len(genetics) == 426
    first_locus = genetics[genetics["locus_id"] == 1].set_index("gene_symbol")["max_pph4"]
    assert len(first_locus) == 9  # one file row, nine genes
    assert first_locus["INTS11"] == 0.952 and first_locus["ACAP3"] == 0.943 and first_locus["ANKRD65"] == 0.831
    assert genetics["max_pph4"].between(0.75, 1).all() and genetics["monogenic"].sum() == 10
    channel = read_channel(scores_dir / "genetics.parquet").set_index("ensembl_id")["score"]
    assert len(channel) == 419
    assert channel.to_dict() == pytest.approx(genetics.groupby("ensembl_id")["max_pph4"].max().to_dict())


def test_genetics_asserts_419_symbols_and_equal_list_lengths(tmp_path):
    table = pd.read_csv(evidence.GENETICS_PATH, sep="\t")
    short = tmp_path / "short.tsv"
    table[table["symbol"] != "SLC35D1"].to_csv(short, sep="\t", index=False)
    with pytest.raises(AssertionError, match="short.tsv: expected 419 unique symbols, got 418"):
        evidence.load_genetics(short, out_dir=None)
    ragged = tmp_path / "ragged.tsv"
    table.assign(symbol=table["symbol"].where(table["loci_ID"] != 3, "PARK7, ENO1")).to_csv(
        ragged, sep="\t", index=False
    )
    with pytest.raises(
        AssertionError, match=r"ragged.tsv: parallel lists \['symbol', 'max_PPH4'\] differ in length for loci_ID \[3\]"
    ):
        evidence.load_genetics(ragged, out_dir=None)
    table.drop(columns="max_PPH4").to_csv(short, sep="\t", index=False)
    with pytest.raises(AssertionError, match=r"missing column\(s\) \['max_PPH4'\]"):
        evidence.load_genetics(short, out_dir=None)


def test_celltype_variance_has_the_same_parallel_list_shape():
    variance = evidence.load_celltype_variance()
    assert variance["gene_symbol"].nunique() == 338 and len(variance) == 911
    ankrd65 = variance[variance["gene_symbol"] == "ANKRD65"]
    assert ankrd65["tissue"].tolist() == ["Cross-site", "Rectum", "Blood", "Terminal ileum"]
    assert ankrd65["variance_explained"].tolist() == [0.076, 0.066, 0.063, 0.063]


def test_clinical_precedence_keeps_tnfsf15_but_never_invents_its_score(tidy, scores_dir, caplog):
    table = tidy["clinical_precedence"].set_index("gene_symbol")
    assert (
        len(table) == 67
        and table.loc["TNFSF15", "tier"] == 1
        and pd.isna(table.loc["TNFSF15", "clinical_precedence_score"])
    )
    assert table.loc["TNFSF15", "ensembl_id"] == TNFSF15
    channel = read_channel(scores_dir / "clinical_precedence.parquet")
    assert len(channel) == 66 and TNFSF15 not in set(channel["ensembl_id"])
    with caplog.at_level(logging.WARNING, logger="pipeline"):
        evidence.load_clinical_precedence(out_dir=None)
    assert "rows with a clinical precedence score: 67 -> 66 rows (1 lost; e.g. ['TNFSF15'])" in caplog.text


def test_clinical_precedence_raises_on_any_other_missing_score(tmp_path):
    table = pd.read_csv(evidence.CLINICAL_PATH)
    broken = tmp_path / "clinical.csv"
    table.assign(
        clinical_precedence_score=table["clinical_precedence_score"].where(table["gene_symbol"] != "TNF")
    ).to_csv(broken, index=False)
    with pytest.raises(AssertionError, match=r"genes without 'clinical_precedence_score' are \['TNF', 'TNFSF15'\]"):
        evidence.load_clinical_precedence(broken, out_dir=None)
    pd.concat([table, table.head(1)]).to_csv(broken, index=False)
    with pytest.raises(AssertionError, match="duplicated 'gene_symbol'"):
        evidence.load_clinical_precedence(broken, out_dir=None)


def test_pinnacle_uses_the_136_not_the_114(tidy, scores_dir):
    pinnacle = tidy["pinnacle"]
    assert (pinnacle["label"] == 1).sum() == 136 and (pinnacle["label"] == 0).sum() == 1377
    positives = pinnacle[pinnacle["label"] == 1].set_index("gene_symbol")
    assert positives.loc["IL12B", "in_pinnacle_114"] == 0  # the approved target the 114-gene version drops
    assert pinnacle.loc[pinnacle["label"] == 0, "in_pinnacle_114"].isna().all()
    channel = read_channel(scores_dir / "pinnacle.parquet")
    assert channel["score"].sum() == 136 and set(channel["score"]) == {0.0, 1.0}
    with pytest.raises(
        AssertionError, match=r"pinnacle_ibd_positives_114.tsv: missing column\(s\) \['in_pinnacle_114'\]"
    ):
        evidence.load_pinnacle(positives_path=evidence.REFERENCE_DIR / "pinnacle_ibd_positives_114.tsv", out_dir=None)


def test_pinnacle_asserts_il12b_and_disjoint_labels(tmp_path):
    positives = pd.read_csv(evidence.PINNACLE_POSITIVES_PATH, sep="\t")
    no_il12b = tmp_path / "positives.tsv"
    positives.assign(gene_symbol=positives["gene_symbol"].replace("IL12B", "IL12RB1")).to_csv(
        no_il12b, sep="\t", index=False
    )
    with pytest.raises(AssertionError, match="IL12B missing"):
        evidence.load_pinnacle(positives_path=no_il12b, out_dir=None)
    negatives = pd.read_csv(evidence.PINNACLE_NEGATIVES_PATH, sep="\t")
    overlapping = tmp_path / "negatives.tsv"
    negatives.assign(gene_symbol=negatives["gene_symbol"].replace("A1BG", "TNF")).to_csv(
        overlapping, sep="\t", index=False
    )
    with pytest.raises(AssertionError, match=r"share genes: \['TNF'\]"):
        evidence.load_pinnacle(negatives_path=overlapping, out_dir=None)
