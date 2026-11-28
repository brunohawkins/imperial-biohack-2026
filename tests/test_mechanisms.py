import pandas as pd
import pytest

from pipeline.mechanisms import (
    CORE_MECHANISMS,
    MECHANISMS_PATH,
    coverage,
    coverage_summary,
    coverage_table,
    load_mechanisms,
    mechanisms_of,
)

# the first curated gene of each of the seventeen core mechanisms
ONE_PER_CORE = [load_mechanisms().query("mechanism == @name")["gene_symbol"].iloc[0] for name in CORE_MECHANISMS]


def test_table_covers_the_seventeen_established_mechanisms():
    table = load_mechanisms()
    assert list(table.columns) == ["mechanism", "gene_symbol", "ensembl_id", "evidence"]
    assert len(CORE_MECHANISMS) == 17 and set(CORE_MECHANISMS) <= set(table["mechanism"])
    assert table["mechanism"].nunique() == 24 and table["gene_symbol"].nunique() > 500
    assert (table.groupby("mechanism")["ensembl_id"].nunique() >= 7).all()  # no mechanism rests on a couple of genes
    by_gene = table.groupby("gene_symbol")["mechanism"].agg(set)
    assert by_gene["TNF"] == {"TNF signalling"} and by_gene["ITGA4"] == {"Integrin trafficking"}
    assert by_gene["JAK2"] == {"IL-23 / Th17 axis", "JAK / STAT signalling"}  # a gene may sit in several


def test_one_gene_per_mechanism_covers_all_seventeen():
    result = coverage(ONE_PER_CORE)
    assert result["core_hit"] == list(CORE_MECHANISMS) and result["core_missed"] == []
    assert len(result["mechanisms_hit"]) >= 17 and result["n_assigned"] == len(set(ONE_PER_CORE)) == 17


def test_coverage_of_a_small_list_by_hand():
    result = coverage(["TNF", "ITGA4", "JAK2", "A1BG", "NOTAGENE"])
    assert set(result) == {
        "mechanisms_hit",
        "mechanisms_missed",
        "genes_per_mechanism",
        "core_hit",
        "core_missed",
        "n_genes",
        "n_assigned",
    }
    assert result["mechanisms_hit"] == [
        "TNF signalling",
        "IL-23 / Th17 axis",
        "Integrin trafficking",
        "JAK / STAT signalling",
    ]
    assert len(result["mechanisms_missed"]) == 20 and "Complement" in result["mechanisms_missed"]
    assert result["genes_per_mechanism"]["TNF signalling"] == ["TNF"]
    assert (
        result["genes_per_mechanism"]["JAK / STAT signalling"] == ["JAK2"]
        and result["genes_per_mechanism"]["Complement"] == []
    )
    assert set(result["genes_per_mechanism"]) == set(load_mechanisms()["mechanism"])
    assert (result["n_genes"], result["n_assigned"]) == (5, 3)  # A1BG is in no mechanism, NOTAGENE is not a gene
    assert len(result["core_hit"]) == 4 and len(result["core_missed"]) == 13


def test_symbols_ensembl_ids_and_old_symbols_give_the_same_coverage(caplog):
    by_symbol = coverage(["TNFSF15", "SELENOP", "STING1"])
    by_id = coverage(["ENSG00000181634", "ENSG00000250722", "ENSG00000184584"])
    by_old_symbol = coverage(["TL1A", "SEPP1", "TMEM173"])
    assert by_symbol == by_id == by_old_symbol
    assert by_symbol["mechanisms_hit"] == ["TNF signalling", "Innate sensing / autophagy"]
    with caplog.at_level("WARNING", logger="pipeline"):
        coverage(["TNF", "NOTAGENE"])
    assert "ranked genes that resolve to an Ensembl ID: 2 -> 1 genes (1 lost; e.g. ['NOTAGENE'])" in caplog.text


def test_only_the_top_n_genes_count():
    ranked = [*(f"ENSG{i:011d}" for i in range(1, 101)), "TNF"]
    assert coverage(ranked)["mechanisms_hit"] == []  # TNF is rank 101
    assert coverage(ranked, top_n=101)["mechanisms_hit"] == ["TNF signalling"]
    assert coverage(["TNF", "ITGA4"], top_n=1)["mechanisms_hit"] == ["TNF signalling"]


def test_more_mechanisms_beats_fewer_at_equal_size():
    table = load_mechanisms()
    narrow = table.loc[table["mechanism"] == "JAK / STAT signalling", "gene_symbol"].tolist()[:17]
    assert len(coverage(ONE_PER_CORE)["core_hit"]) == 17 > len(coverage(narrow)["core_hit"])


def test_table_and_summary_are_ready_to_print():
    result = coverage(["TNF", "TNFRSF1A", "ITGA4", "A1BG"])
    table = coverage_table(result)
    assert list(table.columns) == ["mechanism", "core", "n_genes", "genes"] and len(table) == 24
    assert table.iloc[0].tolist() == ["TNF signalling", True, 2, "TNF, TNFRSF1A"]
    assert table["n_genes"].sum() == 3 and not table.loc[table["mechanism"] == "cAMP / PDE signalling", "core"].item()
    summary = coverage_summary(result)
    assert summary.startswith("mechanisms 2/24 (core 2/17) from 3 of 4 genes; missed: [")
    assert coverage_summary(coverage(load_mechanisms()["gene_symbol"], top_n=1000)).endswith("missed: none")


def test_mechanisms_of_joins_multiple_memberships():
    out = mechanisms_of(["ENSG00000096968", "ENSG00000232810", "ENSG00000121410"])
    assert out.tolist()[:2] == ["IL-23 / Th17 axis; JAK / STAT signalling", "TNF signalling"] and pd.isna(out.iloc[2])
    assert list(out.index) == ["ENSG00000096968", "ENSG00000232810", "ENSG00000121410"]


def test_a_changed_table_fails_loudly(tmp_path):
    table = pd.read_csv(MECHANISMS_PATH, sep="\t")
    broken = tmp_path / "mechanisms.tsv"
    table[table["mechanism"] != "Complement"].to_csv(broken, sep="\t", index=False)
    with pytest.raises(
        AssertionError, match=r"mechanisms.tsv: core mechanisms missing from column 'mechanism': \['Complement'\]"
    ):
        load_mechanisms(broken)
    table.drop(columns="ensembl_id").to_csv(broken, sep="\t", index=False)
    with pytest.raises(AssertionError, match="expected columns"):
        load_mechanisms(broken)
    pd.concat([table, table.head(1)]).to_csv(broken, sep="\t", index=False)
    with pytest.raises(AssertionError, match="duplicated"):
        load_mechanisms(broken)
    table.assign(ensembl_id=table["ensembl_id"].where(table["gene_symbol"] != "TNF")).to_csv(
        broken, sep="\t", index=False
    )
    with pytest.raises(AssertionError, match=r"null values in column\(s\) \['ensembl_id'\]"):
        load_mechanisms(broken)
