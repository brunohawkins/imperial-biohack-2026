import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from pipeline.genefilter import is_excluded
from pipeline.geneids import load_gene_map
from pipeline.mechanisms import load_mechanisms
from pipeline.paths import REFERENCE_DIR
from pipeline.validate import main, validate_submission

MECHANISM = "Monocyte / chemokine recruitment"
CHEMOKINES = load_mechanisms().query("mechanism == @MECHANISM")["gene_symbol"].tolist()[:11]


@pytest.fixture(scope="module")
def good_genes():
    """100 current, non-excluded symbols, with the famous targets up front."""
    gene_map = load_gene_map()
    famous = ["TNFSF15", "ITGA4", "JAK2", "TNF", "IL23A", "IL12B", "TYK2", "S1PR1", "OSMR", "NOD2"]
    coding = sorted(
        s
        for s, group in gene_map.locus_group.items()
        if group == "protein-coding gene" and gene_map.current[s] and not is_excluded(s)
    )
    filler = [g for g in np.random.default_rng(5).choice(coding, 150, replace=False) if g not in famous]
    return [*famous, *filler][:100]


def write(tmp_path, genes, ranks=None, name="submission.csv", **extra):
    frame = pd.DataFrame({"rank": range(1, len(genes) + 1) if ranks is None else ranks, "gene": genes, **extra})
    path = tmp_path / name
    frame.to_csv(path, index=False)
    return path


def test_a_clean_submission_passes(tmp_path, good_genes, capsys):
    path = write(tmp_path, good_genes)
    result = validate_submission(path)
    assert result.ok and result.errors == [] and result.warnings == []
    assert main([str(path)]) == 0
    assert "OK (0 errors, 0 warnings)" in capsys.readouterr().out


def test_gene_symbol_header_and_ensembl_column_are_accepted(tmp_path, good_genes):
    ids = [load_gene_map().current[g] for g in good_genes]
    frame = pd.DataFrame({"rank": range(1, 101), "gene_symbol": good_genes, "ensembl_id": ids})
    frame.to_csv(tmp_path / "s.csv", index=False)
    assert validate_submission(tmp_path / "s.csv").ok
    assert validate_submission(write(tmp_path, ids)).ok  # Ensembl IDs in the gene column resolve too


@pytest.mark.parametrize(
    ("mutate", "message"),
    [
        (lambda g: g[:99], "expected exactly 100 rows, got 99"),
        (lambda g: [*g, "STAT3"], "expected exactly 100 rows, got 101"),
        (lambda g: [*g[:99], g[0]], "duplicate gene: ['TNFSF15', 'TNFSF15'] all resolve to ENSG00000181634"),
        (lambda g: ["IL36R", "IL1RL2", *g[2:]], "duplicate gene: ['IL36R', 'IL1RL2'] all resolve to ENSG00000115598"),
        (lambda g: ["NOTAGENE", *g[1:]], "gene 'NOTAGENE' does not resolve to an Ensembl ID"),
        (lambda g: ["MUM1", *g[1:]], "gene 'MUM1' is ambiguous: it could be ['IRF4', 'PWWP3A']"),
        (lambda g: ["MT-CO1", *g[1:]], "gene 'MT-CO1' is in excluded category 'mitochondrial'"),
        (lambda g: ["RPL13", *g[1:]], "gene 'RPL13' is in excluded category 'ribosomal'"),
        (lambda g: ["HIST1H4C", *g[1:]], "gene 'HIST1H4C' is in excluded category 'histone'"),
        (lambda g: ["AC004556.1", *g[1:]], "gene 'AC004556.1' does not resolve to an Ensembl ID"),
        (
            lambda g: ["ENSG00000999999", *g[1:]],
            "gene 'ENSG00000999999' is not a current Ensembl gene ID in the HGNC table",
        ),
        (lambda g: ["", *g[1:]], "1 empty value(s) in 'gene'"),
    ],
)
def test_each_hard_rule_fails_with_a_specific_message(tmp_path, good_genes, mutate, message, capsys):
    path = write(tmp_path, mutate(list(good_genes)))
    result = validate_submission(path)
    assert not result.ok and message in result.errors
    assert main([str(path)]) == 1
    assert f"ERROR   {message}" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("ranks", "detail"),
    [
        ([*range(1, 100), 99], "duplicated: [99], missing: [100]"),
        ([*range(1, 100), 101], "duplicated: [], missing: [100]"),
        ([*range(0, 100)], "duplicated: [], missing: [100]"),
        ([*range(1, 100), "x"], "duplicated: [], missing: [100]"),
    ],
)
def test_rank_must_be_one_to_hundred_without_gaps_or_duplicates(tmp_path, good_genes, ranks, detail):
    result = validate_submission(write(tmp_path, good_genes, ranks=ranks))
    assert result.errors == [f"'rank' must be 1..100 with no gaps or duplicates ({detail})"]


def test_rank_order_in_the_file_does_not_matter(tmp_path, good_genes):
    assert validate_submission(write(tmp_path, good_genes, ranks=list(range(100, 0, -1)))).ok


def test_missing_columns_and_mismatched_ensembl_ids(tmp_path, good_genes):
    pd.DataFrame({"position": range(1, 101), "gene": good_genes}).to_csv(tmp_path / "s.csv", index=False)
    result = validate_submission(tmp_path / "s.csv")
    assert not result.ok and "need a 'rank' column and exactly one of ('gene', 'gene_symbol')" in result.errors[0]
    wrong = ["ENSG00000232810", *[load_gene_map().current[g] for g in good_genes[1:]]]  # TNF's ID next to TNFSF15
    result = validate_submission(write(tmp_path, good_genes, ensembl_id=wrong))
    assert result.errors == [
        "gene 'TNFSF15' resolves to ENSG00000181634 but the 'ensembl_id' column says 'ENSG00000232810'"
    ]
    with pytest.raises(FileNotFoundError, match="submission CSV not found"):
        validate_submission(tmp_path / "absent.csv")


def test_outdated_symbols_warn_but_pass(tmp_path, good_genes):
    result = validate_submission(write(tmp_path, ["SEPP1", "TL1A", *good_genes[2:]]))
    assert result.ok
    assert "gene 'SEPP1' is not a current symbol; the approved symbol is 'SELENOP'" in result.warnings
    assert "gene 'TL1A' is not a current symbol; the approved symbol is 'TNFSF15'" in result.warnings


def test_a_minus_one_twin_of_a_listed_gene_is_rejected(tmp_path, good_genes):
    result = validate_submission(write(tmp_path, ["RGS5", "RGS5-1", *good_genes[2:]]))
    assert "duplicate gene: ['RGS5', 'RGS5-1'] all resolve to ENSG00000143248" in result.errors
    assert "gene 'RGS5-1' is in excluded category 'duplicate_twin'" in result.errors


def test_more_than_ten_genes_in_one_mechanism_warns_without_failing(tmp_path, good_genes, capsys):
    keep = [g for g in good_genes if g not in CHEMOKINES][: 100 - len(CHEMOKINES)]
    path = write(tmp_path, [*CHEMOKINES, *keep])
    result = validate_submission(path)
    assert result.ok and len(result.warnings) == 1
    assert result.warnings[0].startswith(f"mechanism {MECHANISM!r} has 11 genes (> 10): [")
    ten = write(tmp_path, [*CHEMOKINES[:10], *[g for g in good_genes if g not in CHEMOKINES][:90]], name="ten.csv")
    assert validate_submission(ten).warnings == []  # ten is allowed
    assert validate_submission(path, max_per_pathway=11).warnings == []
    assert main([str(path)]) == 0 and f"WARNING mechanism {MECHANISM!r}" in capsys.readouterr().out


def test_pathway_lookup_can_be_swapped_and_is_checked(tmp_path, good_genes):
    path = write(tmp_path, good_genes)
    axes = tmp_path / "axes.tsv"
    ids = [load_gene_map().current[g] for g in good_genes[:12]]
    pd.DataFrame({"ensembl_id": ids, "gene_symbol": good_genes[:12], "axis": "axis_under_test"}).to_csv(
        axes, sep="\t", index=False
    )
    swapped = validate_submission(path, pathway_lookup=axes, pathway_column="axis")
    assert swapped.ok and swapped.warnings[0].startswith("axis 'axis_under_test' has 12 genes (> 10)")
    with pytest.raises(ValueError, match=r"missing column\(s\) \['mechanism'\]"):
        validate_submission(path, pathway_lookup=axes)
    reactome = validate_submission(
        path, pathway_lookup=REFERENCE_DIR / "opentargets_pathways.csv", pathway_column="pathway"
    )
    assert reactome.ok  # a comma-separated lookup with another grouping column works too


def test_command_line_exit_codes(tmp_path, good_genes, capsys):
    assert main([]) == 2 and "usage: python -m pipeline.validate submission.csv" in capsys.readouterr().err
    bad = write(tmp_path, good_genes[:50], name="bad.csv")
    run = subprocess.run([sys.executable, "-m", "pipeline.validate", str(bad)], capture_output=True, text=True)
    assert run.returncode == 1 and "FAILED (1 errors, 0 warnings)" in run.stdout
    good = write(tmp_path, good_genes, name="good.csv")
    assert subprocess.run([sys.executable, "-m", "pipeline.validate", str(good)], capture_output=True).returncode == 0
