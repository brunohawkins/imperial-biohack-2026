import pandas as pd
import pytest

from pipeline import evidence as ev
from pipeline.provenance import (
    NEEDS_ACTIVATION,
    describe_candidate,
    direction_of,
    explain,
    load_evidence,
    main,
    provenance,
    write_provenance,
)

LOSS_OF_FUNCTION = ["IL10", "IL10RA", "IL10RB", "NOD2", "XIAP", "TNFAIP3"]
GENES = ["TNFSF15", "ITGA4", "JAK2", "OSMR", *LOSS_OF_FUNCTION, "OR4F5"]
IDS = ["ENSG00000181634", "ENSG00000115232", "ENSG00000096968", "ENSG00000145623", "ENSG00000136634", "ENSG00000110324",
       "ENSG00000243646", "ENSG00000167207", "ENSG00000101966", "ENSG00000118503", "ENSG00000186092"]  # fmt: skip


@pytest.fixture(scope="module")
def gene_evidence(dge, tmp_path_factory):
    scores = tmp_path_factory.mktemp("provenance_scores")
    ev.load_replicability(dge=dge, out_dir=scores)
    ev.load_genetics(out_dir=scores)
    ev.load_clinical_precedence(out_dir=scores)
    ev.load_pinnacle(out_dir=scores)
    return load_evidence(scores, dge=dge)


@pytest.fixture(scope="module")
def frame(gene_evidence):
    """The provenance table exactly as returned."""
    return provenance(pd.DataFrame({"ensembl_id": IDS, "rank": range(1, len(IDS) + 1)}), gene_evidence)


@pytest.fixture(scope="module")
def table(frame):
    """The same table indexed by gene symbol, for lookups."""
    return frame.set_index("gene_symbol")


def test_columns_are_the_ones_the_write_up_needs(frame, table, gene_evidence):
    assert list(gene_evidence.channels) == ["clinical_precedence", "genetics", "pinnacle", "replicability"]
    assert list(frame.columns) == [
        "rank", "gene_symbol", "ensembl_id",
        "score_clinical_precedence", "score_genetics", "score_pinnacle", "score_replicability",
        "n_channels_supporting", "mechanism", "cell_type_expressed", "direction", "clinical_stage", "why",
    ]  # fmt: skip
    assert table.index.tolist() == GENES and table["rank"].tolist() == list(range(1, 12))
    assert table["ensembl_id"].tolist() == IDS


def test_loss_of_function_genes_are_marked_activate_never_inhibit(table):
    assert set(LOSS_OF_FUNCTION) <= NEEDS_ACTIVATION
    assert (table.loc[LOSS_OF_FUNCTION, "direction"] == "activate").all()
    assert (
        table.loc[LOSS_OF_FUNCTION, "why"]
        .str.contains("ACTIVATE, do not inhibit: loss of function causes disease")
        .all()
    )
    assert (table.loc[["TNFSF15", "ITGA4", "JAK2", "OSMR"], "direction"] == "inhibit").all()
    assert not table.loc[["TNFSF15", "ITGA4"], "why"].str.contains("ACTIVATE").any()
    assert direction_of("IL10RA") == "activate" and direction_of("TNF") == "inhibit"


def test_channel_scores_and_support_counts(table):
    itga4 = table.loc["ITGA4"]
    assert itga4["score_genetics"] == pytest.approx(0.992) and itga4["score_pinnacle"] == 1.0
    assert itga4["score_clinical_precedence"] == pytest.approx(0.992) and itga4["n_channels_supporting"] == 4
    tnfsf15 = table.loc["TNFSF15"]
    assert pd.isna(tnfsf15["score_clinical_precedence"]) and pd.isna(tnfsf15["score_pinnacle"])  # absent, not zero
    assert tnfsf15["score_genetics"] == pytest.approx(0.989) and tnfsf15["n_channels_supporting"] == 1
    assert table.loc["OR4F5", "n_channels_supporting"] == 0


def test_mechanism_clinical_stage_and_cell_type(table):
    assert table.loc["TNFSF15", "mechanism"] == "TNF signalling"
    assert table.loc["JAK2", "mechanism"] == "IL-23 / Th17 axis; JAK / STAT signalling"
    assert table.loc["TNFSF15", "clinical_stage"] == "IBD clinical precedence tier 1"  # the blind spot is not blank
    assert table.loc["OSMR", "clinical_stage"] == "IBD clinical precedence tier 3"
    assert table.loc["IL10RA", "clinical_stage"] == "Open Targets max clinical stage 0.7 (any indication)"
    assert table.loc["OSMR", "cell_type_expressed"] == "Fibroblasts"
    assert table.loc["ITGA4", "cell_type_expressed"].startswith(
        "Macrophages"
    )  # atlas spelling, e.g. CD163-hi not CD163++
    assert pd.isna(table.loc["TNFSF15", "cell_type_expressed"])  # not DE anywhere: left empty, not guessed


def test_why_is_one_defensible_line_per_gene(table):
    assert table["why"].notna().all() and not table["why"].str.contains("\n").any()
    assert table.loc["ITGA4", "why"].startswith(
        "IBD clinical precedence tier 1 (vedolizumab/natalizumab); colocalises with an IBD GWAS locus (PPH4 0.99"
    )
    assert "strongest in Fibroblasts (log2FC +0.23" in table.loc["OSMR", "why"]
    assert "mechanism: Integrin trafficking" in table.loc["ITGA4", "why"]
    assert (
        table.loc["OR4F5", "why"]
        == "no clinical, genetic or differential-expression evidence in the committed tables; no curated mechanism"
    )


def test_top_n_and_input_checks(gene_evidence):
    ranking = pd.DataFrame({"ensembl_id": IDS, "rank": range(1, len(IDS) + 1)})
    assert provenance(ranking, gene_evidence, top_n=3)["gene_symbol"].tolist() == ["TNFSF15", "ITGA4", "JAK2"]
    with pytest.raises(KeyError, match="no column 'rank'"):
        provenance(ranking.drop(columns="rank"), gene_evidence)
    with pytest.raises(AssertionError, match="duplicated 'ensembl_id'"):
        provenance(pd.concat([ranking, ranking]), gene_evidence)


def test_written_as_tsv(frame, tmp_path):
    path = write_provenance(frame, tmp_path / "out" / "provenance.tsv")
    back = pd.read_csv(path, sep="\t")
    assert len(back) == 11 and back["gene_symbol"].tolist() == GENES and list(back.columns) == list(frame.columns)
    assert pd.isna(back.loc[0, "score_pinnacle"])  # an empty cell, not 0
    with pytest.raises(AssertionError, match=r"lacks column\(s\) \['why'\]"):
        write_provenance(frame.drop(columns="why"), tmp_path / "bad.tsv")


def test_explain_writes_a_paragraph_across_every_channel(gene_evidence):
    text = explain("ITGA4", gene_evidence)
    assert text.startswith("ITGA4 (ENSG00000115232): IBD clinical precedence tier 1 (vedolizumab/natalizumab)")
    for channel in gene_evidence.channels:
        assert channel in text
    assert "genetics 0.992 (rank 18 of 419)" in text and "pinnacle 1 (rank 1 of 1513)" in text
    assert "4 of 4 channels support it" in text and "mechanism: Integrin trafficking" in text
    assert "Proposed direction: inhibit" in text and "\n" not in text


def test_explain_flags_direction_and_missing_evidence(gene_evidence):
    il10ra = explain("IL10RA", gene_evidence)
    assert "A drug would have to ACTIVATE it" in il10ra and "Proposed direction: inhibit" not in il10ra
    tl1a = explain("TNFSF15", gene_evidence)
    assert "clinical_precedence not scored" in tl1a and "IBD clinical precedence tier 1" in tl1a
    assert "1 of 4 channels support it" in tl1a


def test_explain_accepts_ids_and_old_symbols_and_rejects_unknowns(gene_evidence):
    assert (
        explain("TL1A", gene_evidence) == explain("ENSG00000181634", gene_evidence) == explain("TNFSF15", gene_evidence)
    )
    with pytest.raises(ValueError, match="'NOTAGENE' does not resolve"):
        explain("NOTAGENE", gene_evidence)
    with pytest.raises(
        ValueError, match=r"'MUM1' does not resolve to one Ensembl gene \(ambiguous: \['IRF4', 'PWWP3A'\]\)"
    ):
        explain("MUM1", gene_evidence)


def test_explain_reads_the_scores_directory_by_default(gene_evidence, tmp_path, dge, monkeypatch):
    ev.load_genetics(out_dir=tmp_path)
    monkeypatch.setattr("pipeline.provenance.ev.load_dge", lambda **kwargs: dge)  # skip re-reading the workbook
    text = explain("NOD2", scores_dir=tmp_path)
    assert text.startswith("NOD2 (ENSG00000167207)") and "genetics" in text and "ACTIVATE" in text


def test_one_command_describes_any_candidate_list(tmp_path, dge, monkeypatch, capsys):
    monkeypatch.setattr("pipeline.evidence.load_dge", lambda **kwargs: dge)  # the workbook is already in memory
    scores = tmp_path / "scores"
    assert ev.main(["--out-dir", str(scores)]) == 0
    assert sorted(p.stem for p in scores.glob("*.parquet")) == [
        "clinical_precedence",
        "genetics",
        "pinnacle",
        "replicability",
    ]
    candidate = tmp_path / "candidate.csv"
    pd.DataFrame({"rank": range(1, 13), "gene_symbol": [*GENES, "NOTAGENE"]}).to_csv(candidate, index=False)
    out = tmp_path / "out"
    assert main([str(candidate), "--scores-dir", str(scores), "--out-dir", str(out)]) == 0
    printed = capsys.readouterr().out
    assert "mechanisms 7/24 (core 7/17) from 10 of 11 genes" in printed and "genes scored by any channel" in printed
    assert "need ACTIVATION, not inhibition: ['IL10', 'IL10RA', 'IL10RB', 'NOD2', 'XIAP', 'TNFAIP3']" in printed
    assert "worked example:\nTNFSF15 (ENSG00000181634)" in printed and "TOTAL DROPPED" in printed
    assert {p.name for p in out.iterdir()} == {
        "provenance.tsv",
        "mechanism_coverage.tsv",
        "filter_report.tsv",
        "filter_dropped.tsv",
    }
    table = pd.read_csv(out / "provenance.tsv", sep="\t")
    assert table["gene_symbol"].tolist() == GENES and table["rank"].tolist() == list(
        range(1, 12)
    )  # NOTAGENE is reported, not kept
    dropped = pd.read_csv(out / "filter_dropped.tsv", sep="\t")
    assert set(dropped["rule"]) >= {"ribosomal", "mitochondrial"} and dropped["rule"].notna().all()


def test_describe_candidate_rejects_a_csv_without_rank(tmp_path):
    bad = tmp_path / "bad.csv"
    pd.DataFrame({"gene": GENES}).to_csv(bad, index=False)
    with pytest.raises(AssertionError, match="need 'rank' and one of 'gene'/'gene_symbol'"):
        describe_candidate(bad, tmp_path, tmp_path)
