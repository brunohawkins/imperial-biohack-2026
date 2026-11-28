import logging

import pandas as pd
import pytest

from pipeline import fixtures
from pipeline.genefilter import (
    CATEGORIES,
    RULE_DESCRIPTIONS,
    exclusion_category,
    filter_genes,
    filter_report,
    is_excluded,
)

EXCLUDED = {
    "mitochondrial": ["MT-CO1", "MT-ND4L", "MT-ATP6"],
    "ribosomal": ["RPL13", "RPLP0", "RPS6", "RPSA", "MRPL20", "MRPS7"],
    "abundant_lncrna": ["MALAT1", "NEAT1", "XIST"],
    "heat_shock": ["HSPA1A", "HSP90AA1", "HSPB1", "HSPD1"],
    "histone": [
        "H1-4",
        "H2AZ1",
        "H2AC6",
        "H2BC5",
        "H3-3A",
        "H4-16",
        "H3C1",
        "H4C3",
        "HIST1H4C",
        "HIST2H2AA3",
        "H1F0",
        "H3F3A",
        "H2AFZ",
    ],
    "ig_tcr_segment": [
        "IGHA1",
        "IGHV3-23",
        "IGKC",
        "IGKV1-5",
        "IGLC2",
        "IGLV2-14",
        "TRBV7-9",
        "TRAV1-2",
        "TRGV9",
        "TRDV1",
    ],
    "ensembl_only": ["AC004556.1", "AL627309.1", "AP000769.1", "RP11-34P13.7", "Z98747.1", "ENSG00000228037"],
}
KEPT = ["TNF", "TNFSF15", "JAK2", "ITGA4", "MTOR", "MT1G", "RPS6KA1", "RPS6KB1", "HSPG2", "IGHMBP2", "IGLON5", "IGF2",
        "TRAF6", "TRBC1", "HIF1A", "H19", "HES1", "NKX2-1", "LINC01238", "HLA-DRB1", "MALAT1-AS", "XIAP"]  # fmt: skip


@pytest.mark.parametrize(("category", "symbol"), [(c, s) for c, symbols in EXCLUDED.items() for s in symbols])
def test_every_rule_excludes_its_genes(category, symbol):
    assert exclusion_category(symbol) == category
    assert is_excluded(symbol)


@pytest.mark.parametrize("symbol", KEPT)
def test_real_genes_that_only_resemble_a_rule_are_kept(symbol):
    assert exclusion_category(symbol) is None
    assert not is_excluded(symbol)


def test_minus_one_twin_is_excluded_only_when_its_base_is_present():
    assert not is_excluded("RGS5-1")  # no context: cannot know it is a twin
    assert exclusion_category("RGS5-1", universe={"RGS5", "RGS5-1"}) == "duplicate_twin"
    assert not is_excluded("RGS5-1", universe={"RGS5-1", "TNF"})
    assert not is_excluded("RGS5", universe={"RGS5", "RGS5-1"})  # the base copy stays
    assert not is_excluded("NKX2-1", universe={"NKX2-1", "NKX2-2"})  # real symbol, no NKX2 twin


def test_filter_genes_reports_counts_per_category(caplog):
    symbols = [
        "TNF",
        "JAK2",
        "MT-CO1",
        "RPL13",
        "RPS6",
        "MALAT1",
        "HSPA1A",
        "H2AZ1",
        "IGKC",
        "TRBV7-9",
        "AC004556.1",
        "RGS5",
        "RGS5-1",
        "RPS6KA1",
    ]
    frame = pd.DataFrame({"gene_symbol": symbols, "score": range(len(symbols))})
    with caplog.at_level(logging.WARNING, logger="pipeline"):
        kept, report = filter_genes(frame)
    assert kept["gene_symbol"].tolist() == ["TNF", "JAK2", "RGS5", "RPS6KA1"]
    assert kept["score"].tolist() == [0, 1, 11, 13]  # other columns travel with their rows
    assert (report.n_in, report.n_out) == (14, 4)
    assert report.counts == {"mitochondrial": 1, "ribosomal": 2, "abundant_lncrna": 1, "heat_shock": 1, "histone": 1,
                             "ig_tcr_segment": 2, "ensembl_only": 1, "duplicate_twin": 1}  # fmt: skip
    assert set(report.counts) == set(CATEGORIES) and sum(report.counts.values()) == report.n_in - report.n_out
    assert report.removed["ribosomal"] == ["RPL13", "RPS6"] and report.removed["duplicate_twin"] == ["RGS5-1"]
    assert "14 -> 4 rows (10 lost" in caplog.text


def test_filter_genes_on_the_fixture_gene_axis(raw):
    symbols = pd.DataFrame({"gene_symbol": raw["ibdverse"].var_names})
    kept, report = filter_genes(symbols)
    assert report.counts["duplicate_twin"] == 22  # 24 twins; HSPA14-1 and H2BFS-1 already fall under earlier rules
    assert report.counts["ensembl_only"] == 12 and report.counts["mitochondrial"] == 2
    assert not {f"{symbol}-1" for symbol, _, _ in fixtures.TWINS} & set(kept["gene_symbol"])
    assert {"TNFSF15", "ITGA4", "SOD2", "RGS5"} <= set(kept["gene_symbol"])


def test_filter_genes_rejects_bad_input():
    with pytest.raises(KeyError, match="no column 'gene_symbol'"):
        filter_genes(pd.DataFrame({"gene": ["TNF"]}))
    with pytest.raises(ValueError, match="1 null values in 'gene_symbol'"):
        filter_genes(pd.DataFrame({"gene_symbol": ["TNF", None]}))
    kept, report = filter_genes(pd.DataFrame({"gene": ["TNF", "MT-CO1"]}), symbol_col="gene")
    assert kept["gene"].tolist() == ["TNF"] and report.n_out == 1


def test_every_dropped_gene_names_the_rule_that_dropped_it():
    symbols = ["TNF", "MT-CO1", "RPL13", "RPS6", "HSPA1A", "IGKC", "AC004556.1", "RGS5", "RGS5-1", "JAK2"]
    frame = pd.DataFrame(
        {"rank": range(1, 11), "gene_symbol": symbols, "ensembl_id": [f"ENSG{i:011d}" for i in range(10)], "score": 1.0}
    )
    _, report = filter_genes(frame)
    dropped = report.dropped
    assert list(dropped.columns) == ["rank", "gene_symbol", "ensembl_id", "rule", "why"]
    assert dropped["gene_symbol"].tolist() == ["MT-CO1", "RPL13", "RPS6", "HSPA1A", "IGKC", "AC004556.1", "RGS5-1"]
    assert dropped["rule"].tolist() == [
        "mitochondrial",
        "ribosomal",
        "ribosomal",
        "heat_shock",
        "ig_tcr_segment",
        "ensembl_only",
        "duplicate_twin",
    ]
    assert dropped["rank"].tolist() == [2, 3, 4, 5, 6, 7, 9] and dropped["why"].notna().all()
    assert len(dropped) == report.n_in - report.n_out == 7
    assert dropped["rule"].value_counts().to_dict() == {k: v for k, v in report.counts.items() if v}


def test_filter_report_is_a_short_table_a_judge_can_read():
    symbols = ["TNF", "MT-CO1", "MT-ND1", "RPL13", "MALAT1", "RGS5", "RGS5-1"]
    _, report = filter_genes(pd.DataFrame({"gene_symbol": symbols}))
    table = filter_report(report)
    assert list(table.columns) == ["rule", "what_it_removes", "n_dropped", "examples"]
    assert table["rule"].tolist() == [
        *CATEGORIES,
        "TOTAL DROPPED",
        "KEPT",
    ]  # every rule is listed, even those that removed nothing
    counts = table.set_index("rule")["n_dropped"]
    assert (
        counts["mitochondrial"] == 2
        and counts["heat_shock"] == 0
        and counts["TOTAL DROPPED"] == 5
        and counts["KEPT"] == 2
    )
    assert counts[list(CATEGORIES)].sum() == counts["TOTAL DROPPED"]
    row = table.set_index("rule").loc["mitochondrial"]
    assert row["examples"] == "MT-CO1, MT-ND1" and row["what_it_removes"] == RULE_DESCRIPTIONS["mitochondrial"]
    assert set(RULE_DESCRIPTIONS) == set(CATEGORIES)
    assert filter_report(report, n_examples=1).set_index("rule").loc["mitochondrial", "examples"] == "MT-CO1"
    assert "ribosomal proteins" in table.to_string()
