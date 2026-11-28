"""Cross-dataset replication: check whether a ranked target also moves in a second dataset.

Intended use: a target found in Crohn's ileum (IBDverse) checked against UC
colon (Smillie). The reference is used for validation only; nothing is
integrated or batch-corrected.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
import pandas as pd
from scipy import stats

from pipeline.pseudobulk import Pseudobulk, normalise
from pipeline.report import expect, log, log_loss

STATUSES = ("replicated", "not_replicated", "not_testable")


@dataclass(frozen=True)
class Contrast:
    """``case`` vs ``control`` levels of ``column``, with ``donor`` as the unit of replication.

    ``paired=True`` tests within donors that have both levels (Smillie's
    Inflamed vs Non-inflamed biopsies); otherwise the two donor groups are
    compared with Welch's t-test.
    """

    column: str
    case: str
    control: str
    donor: str
    paired: bool = False


class Replication(NamedTuple):
    """Per-gene replication table and its summary."""

    table: pd.DataFrame
    summary: dict[str, float]


def differential_expression(pseudobulk: Pseudobulk, contrast: Contrast, *, min_donors: int = 3) -> pd.DataFrame:
    """Donor-level differential expression on a pseudobulk.

    Counts are summed per donor and condition (over cell types), converted to
    log2 CPM and tested gene by gene with a t-test; p-values are BH-adjusted.
    Returns ``log2fc`` (case minus control), ``pvalue``, ``padj``, ``n_case``,
    ``n_control`` indexed like the pseudobulk genes. Genes with no variation get
    NaN p-values. This is a deliberately simple stand-in for edgeR/DESeq2.
    """
    samples, counts = pseudobulk.samples, pseudobulk.counts
    for column in (contrast.column, contrast.donor):
        if column not in samples.columns:
            raise KeyError(
                f"differential_expression: sample table has no column {column!r} (has {list(samples.columns)})"
            )
    levels = set(samples[contrast.column])
    expect(
        {contrast.case, contrast.control} <= levels,
        f"differential_expression: {contrast.column!r} has levels {sorted(levels)}, need {contrast.case!r} and {contrast.control!r}",
    )
    used = samples[contrast.column].isin([contrast.case, contrast.control])
    log_loss(
        f"differential_expression samples in {contrast.case} vs {contrast.control}",
        len(samples),
        int(used.sum()),
        unit="samples",
    )
    donor_level = (
        counts[used.to_numpy()]
        .groupby([samples.loc[used, contrast.donor].to_numpy(), samples.loc[used, contrast.column].to_numpy()])
        .sum()
    )
    logcpm = normalise(donor_level)
    case = logcpm.xs(contrast.case, level=1)
    control = logcpm.xs(contrast.control, level=1)
    if contrast.paired:
        both = case.index.intersection(control.index)
        log_loss(
            "differential_expression donors with both conditions (paired)",
            len(case.index.union(control.index)),
            len(both),
            unit="donors",
        )
        case, control = case.loc[both], control.loc[both]
    if len(case) < min_donors or len(control) < min_donors:
        raise ValueError(
            f"differential_expression: need >= {min_donors} donors per group, got {len(case)} {contrast.case} and {len(control)} {contrast.control}"
        )
    with np.errstate(divide="ignore", invalid="ignore"):
        if contrast.paired:
            pvalue = stats.ttest_rel(case.to_numpy(), control.to_numpy(), axis=0).pvalue
        else:
            pvalue = stats.ttest_ind(case.to_numpy(), control.to_numpy(), axis=0, equal_var=False).pvalue
    result = pd.DataFrame({"log2fc": case.mean() - control.mean(), "pvalue": pvalue}, index=counts.columns)
    result.loc[donor_level.sum() == 0, "pvalue"] = np.nan
    testable = result["pvalue"].notna()
    result["padj"] = np.nan
    result.loc[testable, "padj"] = stats.false_discovery_control(result.loc[testable, "pvalue"])
    return result.assign(n_case=len(case), n_control=len(control))


def check_replication(
    ranking: pd.DataFrame,
    reference_pseudobulk: Pseudobulk,
    contrast: Contrast,
    *,
    top_n: int = 100,
    alpha: float = 0.05,
) -> Replication:
    """Check whether the top-ranked genes are DE in the same direction in a reference dataset.

    ``ranking`` needs ``ensembl_id``, ``rank`` and ``direction`` (+1 up / -1 down
    in our primary data; NaN if the gene was not ranked on expression). Each of
    the ``top_n`` genes gets a ``status``:

    * ``replicated``      significant (``padj < alpha``) with the same sign
    * ``not_replicated``  tested, but not significant or the opposite sign
    * ``not_testable``    absent from the reference gene space, not expressed
                          there, or no primary direction - never counted as a
                          failure to replicate

    ``reason`` says which. The summary gives the replicated fraction both of the
    whole top ``top_n`` and of the testable genes only.
    """
    for column in ("ensembl_id", "rank", "direction"):
        if column not in ranking.columns:
            raise KeyError(f"check_replication: ranking has no column {column!r} (has {list(ranking.columns)})")
    expect(ranking["ensembl_id"].is_unique, "check_replication: duplicated 'ensembl_id' in ranking")
    expect(len(ranking) >= top_n, f"check_replication: ranking has {len(ranking)} genes, need at least top_n={top_n}")
    top = ranking.nsmallest(top_n, "rank").reset_index(drop=True)
    reference = differential_expression(reference_pseudobulk, contrast)
    top = top.join(reference[["log2fc", "pvalue", "padj"]].add_prefix("ref_"), on="ensembl_id")

    direction = np.sign(top["direction"].astype(float))
    present = top["ensembl_id"].isin(reference.index)
    significant = top["ref_padj"] < alpha
    same_sign = np.sign(top["ref_log2fc"]) == direction
    conditions = [
        ~present,
        direction.isna() | (direction == 0),
        top["ref_pvalue"].isna(),
        significant & same_sign,
        significant & ~same_sign,
    ]
    reasons = [
        "absent_from_reference",
        "no_primary_direction",
        "not_expressed_in_reference",
        "same_direction",
        "opposite_direction",
    ]
    top["reason"] = np.select(conditions, reasons, default="not_significant")
    top["status"] = (
        top["reason"]
        .map(
            {
                "same_direction": "replicated",
                "opposite_direction": "not_replicated",
                "not_significant": "not_replicated",
            }
        )
        .fillna("not_testable")
    )

    n = top["status"].value_counts().reindex(STATUSES, fill_value=0)
    n_testable = int(n["replicated"] + n["not_replicated"])
    summary = {
        "top_n": top_n,
        "n_replicated": int(n["replicated"]),
        "n_not_replicated": int(n["not_replicated"]),
        "n_not_testable": int(n["not_testable"]),
        "fraction_replicated": float(n["replicated"] / top_n),
        "fraction_replicated_of_testable": float(n["replicated"] / n_testable) if n_testable else float("nan"),
    }
    log.info(
        "check_replication (%s %s vs %s): %s; reasons %s",
        contrast.column,
        contrast.case,
        contrast.control,
        summary,
        top["reason"].value_counts().to_dict(),
    )
    return Replication(table=top, summary=summary)
