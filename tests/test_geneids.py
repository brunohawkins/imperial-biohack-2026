import logging

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from pipeline import fixtures
from pipeline.geneids import (
    MappingRateError,
    ensembl_frame,
    harmonise,
    is_ensembl_id,
    load_gene_map,
    strip_version,
    to_ensembl,
    to_symbol,
)

TNFSF15, SELENOP, RGS5, SOD2_NOW, SOD2_2018 = (
    "ENSG00000181634",
    "ENSG00000250722",
    "ENSG00000143248",
    "ENSG00000291237",
    "ENSG00000112096",
)


def test_current_previous_and_alias_symbols_resolve():
    ids, report = to_ensembl(["TNFSF15", "SEPP1", "C10orf54", "TL1A", "SELENOP"])
    assert ids == [TNFSF15, SELENOP, "ENSG00000107738", TNFSF15, SELENOP]
    assert report.via_previous == {"SEPP1": "SELENOP", "C10orf54": "VSIR"}
    assert report.via_alias == {"TL1A": "TNFSF15"}
    assert report.n_input == 5 and report.n_mapped == 5 and report.rate == 1.0
    assert set(report.collisions) == {TNFSF15, SELENOP}  # two spellings landed on one gene: reported, not hidden


def test_one_to_many_symbols_are_ambiguous_not_guessed():
    ids, report = to_ensembl(["MUM1", "QARS", "TNF"], min_rate=0.0)
    assert ids[:2] == [None, None] and ids[2] is not None
    assert report.ambiguous == {"MUM1": ["IRF4", "PWWP3A"], "QARS": ["EPRS1", "QARS1"]}
    assert report.unmapped == [] and report.n_mapped == 1


def test_unknown_symbols_are_listed():
    ids, report = to_ensembl(["TNF", "NOTAGENE", "FLJ99999"], min_rate=0.0)
    assert ids[1:] == [None, None]
    assert report.unmapped == ["NOTAGENE", "FLJ99999"] and report.n_mapped == 1


def test_minus_one_twin_resolves_to_its_base_and_is_reported():
    ids, report = to_ensembl(["RGS5", "RGS5-1", "NKX2-1"])
    assert ids[0] == ids[1] == RGS5
    assert report.twin_suffix == {"RGS5-1": "RGS5"}
    assert report.collisions == {RGS5: ["RGS5", "RGS5-1"]}
    assert ids[2] == load_gene_map().current["NKX2-1"]  # a real symbol that merely ends in -1
    assert "NKX2-1" not in report.twin_suffix


def test_ensembl_ids_pass_through_with_version_stripped():
    ids, report = to_ensembl(["ENSG00000228037", "ENSG00000181634.12"])
    assert ids == ["ENSG00000228037", TNFSF15] and report.n_mapped == 2
    assert is_ensembl_id("ENSG00000181634.12") and not is_ensembl_id("TNFSF15")
    with pytest.raises(ValueError, match="not an Ensembl gene ID"):
        strip_version("TNFSF15")


def test_fails_loudly_below_ninety_percent():
    symbols = ["TNF", "JAK2", "ITGA4", "IL23A", "NOD2", "OSMR", "IL1B", "TYK2", "BOGUS1", "BOGUS2"]
    with pytest.raises(MappingRateError, match=r"only 80.0% of gene symbols mapped.*BOGUS1"):
        to_ensembl(symbols)
    ids, report = to_ensembl([*symbols[:9], "STAT3"])  # exactly 90% passes
    assert report.rate == pytest.approx(0.9) and ids[8] is None


def test_unnamed_clone_loci_are_counted_separately_from_failed_symbols():
    symbols = ["TNF", "JAK2", "AC000003.2", "RP11-34P13.7", "AL627309.1"]
    ids, report = to_ensembl(symbols)  # 2 of 5 inputs map, yet no real symbol failed
    assert ids == [ids[0], ids[1], None, None, None]
    assert report.unnamed_loci == symbols[2:] and report.unmapped == []
    assert report.rate == 1.0 and report.raw_rate == pytest.approx(0.4)
    assert "3 unnamed clone loci" in report.summary()


def test_to_symbol_is_the_reverse_lookup():
    assert to_symbol([TNFSF15, "ENSG00000250722.3", "ENSG00000999999"]) == ["TNFSF15", "SELENOP", None]


def test_ensembl_frame_logs_what_it_lost(caplog):
    with caplog.at_level(logging.WARNING, logger="pipeline"):
        out = ensembl_frame(
            ["TNF", "TNF", "JAK2", "ITGA4", "IL23A", "NOD2", "OSMR", "IL1B", "TYK2", "STAT3", "BOGUS1"],
            source="demo.tsv",
        )
    assert len(out) == 10 and out["ensembl_id"].isna().sum() == 1
    assert "demo.tsv: symbols with an Ensembl ID: 10 -> 9 symbols (1 lost; e.g. ['BOGUS1'])" in caplog.text


def test_harmonise_puts_every_dataset_on_unique_ensembl_ids(atlases, raw):
    assert set(atlases) == {"ibdverse", "smillie", "garrido"}
    for name, adata in atlases.items():
        assert adata.var_names.is_unique and all(is_ensembl_id(v) for v in adata.var_names), name
        assert adata.n_obs == raw[name].n_obs and list(adata.obs.columns) == list(raw[name].obs.columns)
        assert {"gene_symbol", "source_id"} <= set(adata.var.columns)
        assert adata.uns["harmonise"]["n_genes_out"] == adata.n_vars


def test_harmonise_returns_the_intersection_size_for_each_pair(atlases):
    assert set(atlases.intersections) == {("ibdverse", "smillie"), ("ibdverse", "garrido"), ("smillie", "garrido")}
    for (a, b), shared in atlases.intersections.items():
        assert shared == len(set(atlases[a].var_names) & set(atlases[b].var_names))
        # the fixtures overlap only partially, so each side also has genes the other lacks
        assert 0 < shared < min(atlases[a].n_vars, atlases[b].n_vars)


def test_ibdverse_uses_its_own_gene_ids_and_keeps_both_twins(atlases, raw):
    source, out = raw["ibdverse"], atlases["ibdverse"]
    assert out.n_vars == source.n_vars  # nothing dropped, no symbol mapping involved
    assert atlases.reports["ibdverse"] is None
    twin = dict(zip(out.var["gene_symbol"], out.var_names, strict=True))
    assert twin["RGS5"] == "ENSG00000143248" and twin["RGS5-1"] == "ENSG00000232995"
    np.testing.assert_array_equal(out.X.toarray(), source.X.toarray())


def test_retired_ensembl_ids_are_refreshed_and_traceable(atlases, raw, caplog):
    assert SOD2_2018 in set(raw["ibdverse"].var["gene_ids"])  # what the 2018 annotation calls SOD2
    out = atlases["ibdverse"]
    assert SOD2_NOW in out.var_names and SOD2_2018 not in out.var_names
    assert out.var.loc[SOD2_NOW, "gene_symbol"] == "SOD2" and out.var.loc[SOD2_NOW, "source_id"] == SOD2_2018
    with caplog.at_level(logging.INFO, logger="pipeline"):
        harmonise({"ibdverse": raw["ibdverse"]})
    assert f"SOD2 {SOD2_2018} -> {SOD2_NOW}" in caplog.text
    # IGF2's canonical ID is carried by the "-1" twin, so the plain entry must keep its own ID
    assert out.var.loc["ENSG00000167244", "gene_symbol"] == "IGF2-1" and "ENSG00000284779" in out.var_names


def test_smillie_genes_present_under_an_old_symbol_are_not_dropped(atlases, raw):
    source, out, report = raw["smillie"], atlases["smillie"], atlases.reports["smillie"]
    assert "SEPP1" in source.var_names and "SELENOP" not in source.var_names
    assert len(report.via_previous) > 50  # the fixture ages a good share of its symbols, like a 2019 annotation
    resolved = dict(zip(out.var["source_id"], out.var_names, strict=True))
    current = load_gene_map().current
    for old_symbol, approved in report.via_previous.items():
        assert current[approved] in out.var_names, f"{old_symbol} (now {approved}) was dropped"
        if old_symbol in resolved:  # not merged with another column: counts must be untouched
            np.testing.assert_array_equal(out[:, resolved[old_symbol]].X.toarray(), source[:, old_symbol].X.toarray())
    assert out.var.loc[SELENOP, "gene_symbol"] == "SEPP1"


def test_smillie_losses_are_counted_exactly(atlases, raw):
    source, out, report = raw["smillie"], atlases["smillie"], atlases.reports["smillie"]
    assert not report.unmapped
    assert set(report.ambiguous) == set(fixtures.SMILLIE_AMBIGUOUS)
    assert len(report.unnamed_loci) > 300 and all(s.startswith("RP11-") for s in report.unnamed_loci)
    assert 0.75 < report.raw_rate < 0.85 and report.rate > 0.99  # like the real axis: 81.0% of inputs, 99.2% of symbols
    n_collapsed = sum(len(set(s)) - 1 for s in report.collisions.values())
    assert out.n_vars == source.n_vars - len(report.unnamed_loci) - len(report.ambiguous) - n_collapsed
    assert out.uns["harmonise"]["n_genes_in"] == source.n_vars


def test_symbols_that_share_an_ensembl_id_have_their_counts_summed(atlases, raw):
    source, out = raw["smillie"], atlases["smillie"]
    old, new = fixtures.SMILLIE_COLLISION
    areg = load_gene_map().current[new]
    assert atlases.reports["smillie"].collisions == {areg: [new, old]}
    expected = source[:, new].X.toarray() + source[:, old].X.toarray()
    np.testing.assert_array_equal(out[:, areg].X.toarray(), expected)
    mapped = [
        s for s, e in zip(source.var_names, to_ensembl(source.var_names, min_rate=0)[0], strict=True) if e is not None
    ]
    assert out.X.sum() == source[:, mapped].X.sum()  # no count created or destroyed among mapped genes


def test_garrido_keeps_its_ensembl_index(atlases, raw):
    source, out = raw["garrido"], atlases["garrido"]
    assert list(out.var_names) == list(source.var_names)
    assert out.var["gene_symbol"].tolist() == source.var["gene_symbols"].tolist()


def _tiny(var: pd.DataFrame) -> ad.AnnData:
    return ad.AnnData(X=sp.csr_matrix(np.ones((3, len(var)), dtype=np.float32)), var=var)


def test_harmonise_raises_on_a_broken_ensembl_column():
    not_ids = _tiny(pd.DataFrame({"gene_ids": ["ENSG00000181634", "oops"]}, index=["TNFSF15", "X"]))
    with pytest.raises(ValueError, match=r"bad: var\['gene_ids'\] has 1 non-Ensembl values"):
        harmonise({"bad": not_ids})
    duplicated = _tiny(pd.DataFrame({"gene_ids": [TNFSF15, TNFSF15]}, index=["TNFSF15", "TL1A"]))
    with pytest.raises(ValueError, match="duplicated Ensembl IDs"):
        harmonise({"bad": duplicated})


def test_harmonise_fails_loudly_when_symbols_do_not_map():
    garbage = _tiny(pd.DataFrame(index=["TNF", "JAK2", "junk1", "junk2", "junk3"]))
    with pytest.raises(MappingRateError, match="only 40.0%"):
        harmonise({"garbage": garbage})
    assert harmonise({"garbage": garbage}, min_rate=0.3)["garbage"].n_vars == 2


def test_gene_map_table_is_validated(tmp_path):
    broken = tmp_path / "map.tsv"
    broken.write_text("symbol\tensembl_gene_id\nTNF\tENSG00000232810\n")
    with pytest.raises(ValueError, match="missing columns"):
        load_gene_map(broken)
    with pytest.raises(FileNotFoundError, match="HGNC gene map not found"):
        load_gene_map(tmp_path / "absent.tsv")
