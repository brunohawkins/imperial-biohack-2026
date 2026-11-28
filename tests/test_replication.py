import numpy as np
import pandas as pd
import pytest

from pipeline.pseudobulk import DEFAULT_GROUP_KEYS, Pseudobulk, pseudobulk
from pipeline.replication import STATUSES, Contrast, check_replication, differential_expression

CONTRAST = Contrast(column="Health", case="Inflamed", control="Healthy", donor="Subject")
# gene -> mean count per sample in (case, control)
GENES = {"UP": (400, 100), "DOWN": (100, 400), "UP_BUT_RANKED_DOWN": (400, 100), "FLAT": (250, 250),
         "NO_DIRECTION": (400, 100), "SILENT": (0, 0), "BULK": (50_000, 50_000)}  # fmt: skip


def make_reference(n_donors: int = 6, seed: int = 0) -> Pseudobulk:
    """Two cell types per donor, so the donor-level collapse is exercised."""
    rng = np.random.default_rng(seed)
    rows, meta = [], []
    for arm, health in ((0, "Inflamed"), (1, "Healthy")):
        for donor in range(n_donors):
            for cluster in ("Macrophages", "Fibroblasts"):
                rows.append([rng.poisson(means[arm]) for means in GENES.values()])
                meta.append((f"{health[:3]}{donor}", cluster, health))
    samples = pd.DataFrame(meta, columns=["Subject", "Cluster", "Health"])
    samples.index = pd.Index(samples["Subject"] + "|" + samples["Cluster"], name="sample_id")
    return Pseudobulk(pd.DataFrame(rows, index=samples.index, columns=list(GENES)), samples.assign(n_cells=20))


RANKING = pd.DataFrame(
    {
        "ensembl_id": [
            "UP",
            "DOWN",
            "UP_BUT_RANKED_DOWN",
            "FLAT",
            "NO_DIRECTION",
            "SILENT",
            "NOT_IN_REFERENCE",
            "BULK",
        ],
        "rank": [1, 2, 3, 4, 5, 6, 7, 8],
        "direction": [1, -1, -1, 1, np.nan, 1, 1, 1],
    }
)


def test_differential_expression_recovers_planted_direction():
    de = differential_expression(make_reference(), CONTRAST)
    assert list(de.columns) == ["log2fc", "pvalue", "padj", "n_case", "n_control"]
    assert de.loc["UP", "log2fc"] == pytest.approx(2, abs=0.2) and de.loc["DOWN", "log2fc"] == pytest.approx(
        -2, abs=0.2
    )
    assert de.loc["UP", "padj"] < 0.001 and de.loc["FLAT", "padj"] > 0.05
    assert np.isnan(de.loc["SILENT", "pvalue"]) and np.isnan(de.loc["SILENT", "padj"])
    assert (de["n_case"] == 6).all() and (de["n_control"] == 6).all()  # donors, not the 12 samples per arm


def test_each_gene_gets_the_right_status_and_reason():
    table, summary = check_replication(RANKING, make_reference(), CONTRAST, top_n=7)
    status = table.set_index("ensembl_id")[["status", "reason"]].apply(tuple, axis=1).to_dict()
    assert status == {
        "UP": ("replicated", "same_direction"),
        "DOWN": ("replicated", "same_direction"),
        "UP_BUT_RANKED_DOWN": ("not_replicated", "opposite_direction"),
        "FLAT": ("not_replicated", "not_significant"),
        "NO_DIRECTION": ("not_testable", "no_primary_direction"),
        "SILENT": ("not_testable", "not_expressed_in_reference"),
        "NOT_IN_REFERENCE": ("not_testable", "absent_from_reference"),
    }
    assert set(table["status"]) <= set(STATUSES) and len(table) == 7  # BULK is rank 8: outside the top 7
    assert summary == {"top_n": 7, "n_replicated": 2, "n_not_replicated": 2, "n_not_testable": 3,
                       "fraction_replicated": pytest.approx(2 / 7), "fraction_replicated_of_testable": pytest.approx(0.5)}  # fmt: skip


def test_genes_absent_from_the_reference_are_never_called_not_replicated():
    absent = pd.DataFrame({"ensembl_id": [f"MISSING{i}" for i in range(5)], "rank": range(1, 6), "direction": 1})
    table, summary = check_replication(absent, make_reference(), CONTRAST, top_n=5)
    assert (table["status"] == "not_testable").all() and (table["reason"] == "absent_from_reference").all()
    assert summary["n_not_replicated"] == 0 and summary["fraction_replicated"] == 0
    assert np.isnan(summary["fraction_replicated_of_testable"])  # nothing was testable: undefined, not zero


def test_paired_contrast_uses_donors_with_both_biopsies():
    reference = make_reference()
    paired_samples = reference.samples.assign(
        Subject=[s[3:] for s in reference.samples["Subject"]]
    )  # same donors in both arms
    paired = Contrast(column="Health", case="Inflamed", control="Healthy", donor="Subject", paired=True)
    de = differential_expression(Pseudobulk(reference.counts, paired_samples), paired)
    assert de.loc["UP", "padj"] < 0.01 and de.loc["FLAT", "padj"] > 0.05 and (de["n_case"] == 6).all()


def test_too_few_donors_and_bad_inputs_raise():
    reference = make_reference(n_donors=2)
    with pytest.raises(ValueError, match="need >= 3 donors per group, got 2 Inflamed and 2 Healthy"):
        differential_expression(reference, CONTRAST)
    with pytest.raises(KeyError, match="no column 'Donor'"):
        differential_expression(make_reference(), Contrast("Health", "Inflamed", "Healthy", donor="Donor"))
    with pytest.raises(AssertionError, match="need 'Flaring' and 'Healthy'"):
        differential_expression(make_reference(), Contrast("Health", "Flaring", "Healthy", donor="Subject"))
    with pytest.raises(KeyError, match="no column 'direction'"):
        check_replication(RANKING.drop(columns="direction"), make_reference(), CONTRAST, top_n=5)
    with pytest.raises(AssertionError, match="ranking has 8 genes, need at least top_n=100"):
        check_replication(RANKING, make_reference(), CONTRAST)
    with pytest.raises(AssertionError, match="duplicated 'ensembl_id'"):
        check_replication(pd.concat([RANKING, RANKING]), make_reference(), CONTRAST, top_n=5)


def test_runs_on_the_fixture_reference(atlases):
    reference = pseudobulk(atlases["smillie"], DEFAULT_GROUP_KEYS["smillie"])
    genes = list(atlases["ibdverse"].var_names[:150])
    ranking = pd.DataFrame({"ensembl_id": genes, "rank": range(1, 151), "direction": 1.0})
    table, summary = check_replication(ranking, reference, CONTRAST)
    assert len(table) == 100 and set(table["status"]) <= set(STATUSES)
    absent = ~table["ensembl_id"].isin(reference.counts.columns)
    assert absent.any() and (table.loc[absent, "status"] == "not_testable").all()
    assert summary["n_replicated"] + summary["n_not_replicated"] + summary["n_not_testable"] == 100
