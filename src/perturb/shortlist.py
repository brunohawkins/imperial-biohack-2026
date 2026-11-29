"""Step 1: the candidate shortlist. We re-rank a short evidence-backed list, not the genome.

    python -m perturb.shortlist                     # -> outputs/perturb/shortlist.tsv

Union of five evidence sources, then three filters (expressed in the cells that
will be perturbed, not an excluded gene category, not pan-essential), then a cap.
Every gene that enters the union and is not selected is written to
``shortlist_dropped.tsv`` with the rule that dropped it.
"""

from __future__ import annotations

import argparse
import logging
import sys
from collections.abc import Sequence
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from perturb.common import (
    CONTROL_CONDITION,
    FM_INPUT_PATH,
    PERTURB_DIR,
    cell_type_list,
    check_fm_input,
    read_cells,
    read_obs,
)
from pipeline import evidence
from pipeline.genefilter import exclusion_category
from pipeline.geneids import ensembl_frame, harmonise, to_ensembl, to_symbol
from pipeline.paths import REFERENCE_DIR, require_file
from pipeline.report import expect, log, log_loss

CURATED_PATH = REFERENCE_DIR / "krzak_45_ibd_effector_genes.csv"
ANNOTATION_PATH = REFERENCE_DIR / "opentargets_target_annotation.csv"
SOURCES = ("genetics", "clinical_precedence", "pinnacle", "curated45", "de_focus")
PRIOR_SOURCES = SOURCES[:4]
MIN_GENES, MAX_GENES = 150, 400
MIN_DETECTION = 0.05
SHORTLIST_COLUMNS = ["ensembl_id", "gene_symbol", "atlas_symbol", "atlas_ensembl_id", "priority", "n_sources", "sources", "reason",
                     "max_detection", "expressed_in", "is_essential"]  # fmt: skip
DROPPED_COLUMNS = ["ensembl_id", "gene_symbol", "atlas_ensembl_id", "sources", "dropped_by", "detail"]


def evidence_union(cell_types: Sequence[str], dge: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per Ensembl ID in the union of the five sources, with what each source says.

    Columns: ``gene_symbol``, one boolean per source, ``n_sources``, ``max_pph4``,
    ``clinical_tier``, ``de_log10q`` (best ``-log10 q`` over ``cell_types``, Full
    cohort), ``de_direction`` and ``de_cell_types``. ``dge`` may be passed to
    avoid re-reading the workbook.
    """
    genetics = evidence.load_genetics(out_dir=None).dropna(subset=["ensembl_id"])
    clinical = evidence.load_clinical_precedence(out_dir=None).dropna(subset=["ensembl_id"])
    pinnacle = evidence.load_pinnacle(out_dir=None).dropna(subset=["ensembl_id"]).query("label == 1")
    curated = pd.read_csv(require_file(CURATED_PATH, "curated 45 table"))
    expect(
        curated["gene_symbol"].nunique() == 45,
        f"{CURATED_PATH.name}: expected 45 unique genes, got {curated['gene_symbol'].nunique()}",
    )
    curated = curated.merge(
        ensembl_frame(curated["gene_symbol"], source=CURATED_PATH.name),
        on="gene_symbol",
        how="left",
        validate="one_to_one",
    )
    curated = curated.dropna(subset=["ensembl_id"])

    dge = evidence.load_dge(out_dir=None) if dge is None else dge
    unknown = sorted(set(cell_types) - set(dge["label"]))
    expect(not unknown, f"cell types not in the DGE table (atlas spelling expected): {unknown}")
    focus = dge[(dge["cohort"] == "Full") & dge["label"].isin(cell_types) & dge["ensembl_id"].notna()]
    log_loss(f"DGE rows in the Full cohort for {len(cell_types)} focus cell types", len(dge), len(focus))
    focus = focus.assign(log10q=-np.log10(focus["qvalue_bh_allcelltypes"]))
    strongest = focus.loc[focus.groupby("ensembl_id")["log10q"].idxmax()].set_index("ensembl_id")
    de = pd.DataFrame(
        {
            "gene_symbol": strongest["gene_symbol"],
            "de_log10q": strongest["log10q"],
            "de_direction": np.where(strongest["log2fc"] > 0, "up", "down"),
            "de_strongest": strongest["label"],
            "de_cell_types": focus.groupby("ensembl_id")["label"].agg(lambda s: ", ".join(sorted(set(s)))),
        }
    )

    members = {
        "genetics": genetics.groupby("ensembl_id")["gene_symbol"].first(),
        "clinical_precedence": clinical.set_index("ensembl_id")["gene_symbol"],
        "pinnacle": pinnacle.set_index("ensembl_id")["gene_symbol"],
        "curated45": curated.set_index("ensembl_id")["gene_symbol"],
        "de_focus": de["gene_symbol"],
    }
    union = pd.Index(sorted(set().union(*(m.index for m in members.values()))), name="ensembl_id")
    table = pd.DataFrame(index=union)
    for source in SOURCES:
        table[source] = table.index.isin(members[source].index)
        log.info("shortlist source %-20s %5d genes", source, int(table[source].sum()))
    symbols = pd.concat(list(members.values()))
    approved = pd.Series(to_symbol(union), index=union)
    table.insert(0, "gene_symbol", approved.fillna(symbols[~symbols.index.duplicated()].reindex(union)))
    table["n_sources"] = table[list(SOURCES)].sum(axis=1)
    table["max_pph4"] = genetics.groupby("ensembl_id")["max_pph4"].max().reindex(union)
    table["clinical_tier"] = clinical.set_index("ensembl_id")["tier"].reindex(union)
    table = table.join(de.drop(columns="gene_symbol"))
    log.info("shortlist union: %d genes (%s)", len(table), table["n_sources"].value_counts().sort_index().to_dict())
    return table


def detection_by_cell_type(control: ad.AnnData, cell_types: Sequence[str]) -> pd.DataFrame:
    """Fraction of control cells with a non-zero count, per gene (rows, in ``.var`` order) and cell type."""
    out = {}
    for cell_type in cell_types:
        rows = (control.obs["label"] == cell_type).to_numpy()
        expect(rows.any(), f"no control cells of type {cell_type!r} in the input")
        out[cell_type] = np.asarray((control.X[rows] > 0).mean(axis=0)).ravel()
    return pd.DataFrame(out, index=control.var_names)


def _reason(row: pd.Series) -> str:
    parts = []
    if row["genetics"]:
        parts.append(f"genetics: colocalises with an IBD GWAS locus (PPH4 {row['max_pph4']:.2f})")
    if row["clinical_precedence"]:
        parts.append(f"clinical precedence tier {int(row['clinical_tier'])}")
    if row["pinnacle"]:
        parts.append("PINNACLE phase 2+ target")
    if row["curated45"]:
        parts.append("curated IBD effector gene")
    if row["de_focus"]:
        parts.append(
            f"DE {row['de_direction']} in inflamed {row['de_strongest']} (q=1e-{row['de_log10q']:.0f}; also: {row['de_cell_types']})"
        )
    if row["manual"]:
        parts.append("included by hand")
    return "; ".join(parts)


def build_shortlist(
    control: ad.AnnData,
    *,
    cell_types: Sequence[str] | None = None,
    max_genes: int = MAX_GENES,
    min_detection: float = MIN_DETECTION,
    include: Sequence[str] = (),
    dge: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Select the candidate genes to perturb.

    ``control`` holds the cells that will be perturbed (inflamed cells of
    ``cell_types``) in the ``fm_input_focus.h5ad`` layout. A gene is kept if it
    is in the evidence union, is detected in at least ``min_detection`` of the
    control cells of at least one cell type, is not in an excluded category
    (``pipeline.genefilter``) and is not pan-essential. ``is_essential`` is
    left empty for genes Open Targets does not annotate; they are kept.

    If more than ``max_genes`` survive, they are ranked by number of prior
    sources (genetics, clinical precedence, PINNACLE, curated 45), then by DE
    strength in the focus cell types, then by colocalisation posterior, then by
    clinical tier, and the top ``max_genes`` are kept. Genes in ``include`` are always kept and skip
    the filters.

    Returns ``(shortlist, dropped)``; ``dropped`` names the rule that removed
    each union gene that was not selected.
    """
    cell_types = cell_type_list(cell_types)
    check_fm_input(control, "shortlist input")
    union = evidence_union(cell_types, dge)
    union["manual"] = False
    forced, report = to_ensembl(list(include), min_rate=0.0)
    expect(
        None not in forced,
        f"--include genes that do not resolve to one Ensembl ID: {[g for g, e in zip(include, forced, strict=True) if e is None]} ({report.ambiguous})",
    )
    for ensembl_id, symbol in zip(forced, include, strict=True):
        if ensembl_id not in union.index:
            union.loc[ensembl_id, ["gene_symbol", *SOURCES, "n_sources"]] = [
                to_symbol([ensembl_id])[0] or symbol,
                *[False] * len(SOURCES),
                0,
            ]
        union.loc[ensembl_id, "manual"] = True
    union[list(SOURCES)] = union[list(SOURCES)].astype(bool)

    atlas = harmonise({"fm_input": control})["fm_input"]
    expect(atlas.n_vars == control.n_vars, "harmonise changed the number of genes of an Ensembl-keyed input")
    detection = detection_by_cell_type(control, cell_types).set_axis(atlas.var_names)
    union["atlas_symbol"] = atlas.var["gene_symbol"].reindex(union.index)
    union["atlas_ensembl_id"] = atlas.var["source_id"].reindex(union.index)
    union["max_detection"] = detection.max(axis=1).reindex(union.index)
    expressed = detection.reindex(union.index) >= min_detection
    union["expressed_in"] = [", ".join(expressed.columns[row]) for row in expressed.fillna(False).to_numpy(dtype=bool)]
    essential = pd.read_csv(require_file(ANNOTATION_PATH, "Open Targets target annotation"))
    expect(
        "is_essential" in essential.columns and essential["ensembl_id"].is_unique,
        f"{ANNOTATION_PATH.name}: need unique 'ensembl_id' and 'is_essential'",
    )
    union["is_essential"] = essential.set_index("ensembl_id")["is_essential"].reindex(union.index)
    log.info("essentiality known for %d of %d union genes", int(union["is_essential"].notna().sum()), len(union))

    atlas_symbols = set(atlas.var["gene_symbol"])
    category = [
        None if pd.isna(atlas_symbol) else exclusion_category(atlas_symbol, atlas_symbols) or exclusion_category(symbol)
        for atlas_symbol, symbol in zip(union["atlas_symbol"], union["gene_symbol"], strict=True)
    ]
    union["dropped_by"] = None
    union["detail"] = None
    remaining = ~union["manual"]
    steps = [
        ("not_in_atlas", union["atlas_symbol"].isna(), "no column for this gene in the input"),
        (
            "not_expressed",
            union["max_detection"] < min_detection,
            f"detected in < {min_detection:.0%} of control cells of every cell type",
        ),
        ("excluded_category", pd.Series([c is not None for c in category], index=union.index), None),
        ("pan_essential", union["is_essential"].eq(True), "Open Targets is_essential"),
    ]
    for rule, hit, detail in steps:
        drop = remaining & hit.fillna(False)
        union.loc[drop, "dropped_by"] = rule
        union.loc[drop, "detail"] = [category[i] for i in np.flatnonzero(drop)] if detail is None else detail
        log_loss(
            f"shortlist filter {rule}",
            int(remaining.sum()),
            int((remaining & ~drop).sum()),
            union.index[drop].map(union["gene_symbol"]),
            "genes",
        )
        remaining &= ~drop

    missing_forced = union.index[union["manual"] & union["atlas_symbol"].isna()].tolist()
    expect(
        not missing_forced,
        f"--include genes with no column in the input: {union.loc[missing_forced, 'gene_symbol'].tolist()}",
    )
    union["n_prior"] = union[list(PRIOR_SOURCES)].sum(axis=1)
    # Missing evidence sorts last within each key; nothing is imputed into the output columns.
    order = union.assign(
        de=union["de_log10q"].fillna(0.0), pph4=union["max_pph4"].fillna(0.0), tier=union["clinical_tier"].fillna(9)
    ).sort_values(
        ["manual", "n_prior", "de", "pph4", "tier", "gene_symbol"], ascending=[False, False, False, False, True, True]
    )
    eligible = order[order["manual"] | remaining.reindex(order.index)]
    selected = eligible.head(max_genes)
    over = eligible.index[max_genes:]
    union.loc[over, "dropped_by"] = "over_cap"
    union.loc[over, "detail"] = f"ranked below the cap of {max_genes}"
    log_loss(f"shortlist cap of {max_genes}", len(eligible), len(selected), union.loc[over, "gene_symbol"], "genes")
    if not MIN_GENES <= len(selected) <= MAX_GENES:
        log.warning("shortlist has %d genes, outside the 150-400 target", len(selected))

    shortlist = selected.assign(
        ensembl_id=selected.index,
        priority=np.arange(1, len(selected) + 1),
        sources=[
            ", ".join(s for s in SOURCES if row[s]) + (", manual" if row["manual"] else "")
            for _, row in selected.iterrows()
        ],
        reason=[_reason(row) for _, row in selected.iterrows()],
    ).reset_index(drop=True)
    shortlist["sources"] = shortlist["sources"].str.strip(", ")
    dropped = union[union["dropped_by"].notna()]
    dropped = dropped.assign(
        ensembl_id=dropped.index, sources=[", ".join(s for s in SOURCES if row[s]) for _, row in dropped.iterrows()]
    )
    expect(
        len(shortlist) + len(dropped) == len(union),
        f"shortlist ({len(shortlist)}) + dropped ({len(dropped)}) != union ({len(union)})",
    )
    expect(shortlist["atlas_symbol"].is_unique and shortlist["ensembl_id"].is_unique, "shortlist has duplicated genes")
    return shortlist[SHORTLIST_COLUMNS], dropped.reset_index(drop=True)[DROPPED_COLUMNS]


def load_control_cells(path: Path, cell_types: Sequence[str]) -> ad.AnnData:
    """Read the inflamed cells of ``cell_types`` from the model-input file."""
    obs = read_obs(require_file(Path(path), "foundation-model input"))
    keep = (obs["condition"] == CONTROL_CONDITION).to_numpy() & obs["label"].isin(list(cell_types)).to_numpy()
    expect(keep.any(), f"{path}: no {CONTROL_CONDITION} cells of types {list(cell_types)}")
    log_loss(
        f"cells that are {CONTROL_CONDITION} and of a perturbed cell type", len(obs), int(keep.sum()), unit="cells"
    )
    return read_cells(Path(path), keep)


def write_shortlist(shortlist: pd.DataFrame, dropped: pd.DataFrame, out_dir: Path = PERTURB_DIR) -> tuple[Path, Path]:
    """Write ``shortlist.tsv`` and ``shortlist_dropped.tsv`` into ``out_dir``."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    shortlist.to_csv(out_dir / "shortlist.tsv", sep="\t", index=False)
    dropped.to_csv(out_dir / "shortlist_dropped.tsv", sep="\t", index=False)
    return out_dir / "shortlist.tsv", out_dir / "shortlist_dropped.tsv"


def read_shortlist(path: Path) -> pd.DataFrame:
    """Read a shortlist TSV, checking the columns the later steps rely on."""
    table = pd.read_csv(require_file(Path(path), "shortlist"), sep="\t")
    missing = [c for c in ("ensembl_id", "gene_symbol", "atlas_symbol", "atlas_ensembl_id") if c not in table.columns]
    expect(not missing, f"{path}: missing column(s) {missing}; found {list(table.columns)}")
    expect(
        len(table) > 0 and table["atlas_symbol"].is_unique and table["ensembl_id"].is_unique,
        f"{path}: needs at least one gene and no duplicates",
    )
    return table


def main(argv: list[str] | None = None) -> int:
    """CLI: build and write the shortlist."""
    parser = argparse.ArgumentParser(description="Build the candidate shortlist for in-silico perturbation.")
    parser.add_argument(
        "--input", type=Path, default=FM_INPUT_PATH, help="model-input .h5ad (default: data/atlas/fm_input_focus.h5ad)"
    )
    parser.add_argument(
        "--cell-types", nargs="+", default=None, help="cell types to perturb (default: the four R >= 0.5 focus types)"
    )
    parser.add_argument("--max-genes", type=int, default=MAX_GENES, help="cap on the shortlist (default: 400)")
    parser.add_argument(
        "--min-detection",
        type=float,
        default=MIN_DETECTION,
        help="minimum detection rate in control cells (default: 0.05)",
    )
    parser.add_argument("--include", nargs="*", default=[], help="genes to include regardless of evidence and filters")
    parser.add_argument("--out-dir", type=Path, default=PERTURB_DIR, help="output directory (default: outputs/perturb)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)-7s %(message)s")
    cell_types = cell_type_list(args.cell_types)
    control = load_control_cells(args.input, cell_types)
    shortlist, dropped = build_shortlist(
        control, cell_types=cell_types, max_genes=args.max_genes, min_detection=args.min_detection, include=args.include
    )
    path, dropped_path = write_shortlist(shortlist, dropped, args.out_dir)
    print(f"{len(shortlist)} genes -> {path}")
    print(f"by number of sources: {shortlist['n_sources'].value_counts().sort_index(ascending=False).to_dict()}")
    print(
        f"{len(dropped)} union genes not selected -> {dropped_path}: {dropped['dropped_by'].value_counts().to_dict()}"
    )
    with_prior = dropped[dropped["sources"] != "de_focus"]
    for rule, group in with_prior.groupby("dropped_by"):
        print(
            f"  genes with prior evidence dropped as {rule} ({len(group)}): {', '.join(group['gene_symbol'].head(40))}{' ...' if len(group) > 40 else ''}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
