"""Loaders for the published evidence tables in ``data/reference/``.

    python -m pipeline.evidence            # write the five evidence channels to outputs/scores/

One function per source. Each returns a tidy frame keyed by ``ensembl_id`` and,
unless ``out_dir=None``, writes a gene-level channel parquet. Every structural
assumption about a table is asserted with the file and field in the message.
The channel scores are simple placeholders; the real ranking logic is yours.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from pipeline.channels import write_channel
from pipeline.geneids import ensembl_frame
from pipeline.labels import add_h5ad_label
from pipeline.paths import REFERENCE_DIR, SCORES_DIR, require_file
from pipeline.report import expect, log_loss

DGE_PATH = REFERENCE_DIR / "krzak_natgenet2026_table4_DGE.xlsx"
SUPPL_TABLES_PATH = REFERENCE_DIR / "krzak_natgenet2026_tables_1-2-5-6.xlsx"
GENETICS_PATH = REFERENCE_DIR / "alegbe_nature2026_table2_419_effector_genes.tsv"
CELLTYPE_VARIANCE_PATH = REFERENCE_DIR / "alegbe_nature2026_table3_celltype_variance.tsv"
CLINICAL_PATH = REFERENCE_DIR / "opentargets_ibd_clinical_precedence.csv"
PINNACLE_POSITIVES_PATH = REFERENCE_DIR / "pinnacle_ibd_positives_136_raw.tsv"
PINNACLE_NEGATIVES_PATH = REFERENCE_DIR / "pinnacle_ibd_negatives_1377.tsv"

# Sheet names read "no_<group left out>-<variable tested>", so the sheet that
# *omits* CD_uninflamed is the CD_inflamed-vs-Healthy contrast (57,972 rows) and
# "no_CD_inflamed-disease" is CD_uninflamed vs Healthy (9,377 rows).
DGE_CONTRASTS: dict[str, tuple[str, int]] = {
    "cd_inflamed_vs_healthy": ("no_CD_uninflamed-disease", 57_972),
    "cd_uninflamed_vs_healthy": ("no_CD_inflamed-disease", 9_377),
}
DGE_COLUMNS = ["cohort", "manual_annotation", "category", "gene_symbol", "log2fc", "qvalue_bh_allcelltypes",
               "test_statistic", "mean_counts", "n_cells", "significant"]  # fmt: skip
N_CELL_TYPES = 57
N_GENETICS_SYMBOLS = 419
N_CELLTYPE_VARIANCE_SYMBOLS = 338
N_PINNACLE_POSITIVES = 136
N_PINNACLE_NEGATIVES = 1377
UNSCORED_CLINICAL = {"TNFSF15"}  # tier 1 by hand; Open Targets has no clinical score for it


def _columns(table: pd.DataFrame, required: list[str], source: str, exact: bool = False) -> None:
    missing = [c for c in required if c not in table.columns]
    expect(not missing, f"{source}: missing column(s) {missing}; found {list(table.columns)}")
    expect(
        not exact or list(table.columns) == required,
        f"{source}: expected columns {required}, found {list(table.columns)}",
    )


def _with_ensembl(table: pd.DataFrame, source: str) -> pd.DataFrame:
    """Add ``ensembl_id`` (``<NA>`` where the symbol does not map); row count is unchanged."""
    expect(table["gene_symbol"].notna().all(), f"{source}: null values in 'gene_symbol'")
    table = table.assign(gene_symbol=table["gene_symbol"].astype(str).str.strip())
    mapping = ensembl_frame(table["gene_symbol"], source=source)
    merged = table.merge(mapping, on="gene_symbol", how="left", validate="many_to_one")
    expect(len(merged) == len(table), f"{source}: Ensembl merge changed the row count {len(table)} -> {len(merged)}")
    return merged


def _emit(table: pd.DataFrame, channel: str, source: str, out_dir: Path | None) -> None:
    """Collapse ``table`` (needs ``ensembl_id``, ``gene_symbol``, ``score``) to one row per gene and write it."""
    if out_dir is None:
        return
    mapped = table.dropna(subset=["ensembl_id"])
    log_loss(
        f"{source} -> channel {channel!r}: rows with an Ensembl ID",
        len(table),
        len(mapped),
        table.loc[table["ensembl_id"].isna(), "gene_symbol"].unique(),
    )
    gene_level = mapped.groupby("ensembl_id", sort=True).agg(
        gene_symbol=("gene_symbol", "first"), score=("score", "max")
    )
    write_channel(gene_level.reset_index()[["ensembl_id", "gene_symbol", "score"]], channel, out_dir)


def _explode(table: pd.DataFrame, list_columns: list[str], row_id: str, source: str) -> pd.DataFrame:
    """Explode comma-separated parallel lists, asserting they have equal lengths in every row."""
    expect(table[list_columns].notna().all().all(), f"{source}: null values in list column(s) {list_columns}")
    lists = {c: table[c].astype(str).str.split(",").map(lambda items: [i.strip() for i in items]) for c in list_columns}
    lengths = pd.DataFrame({c: v.str.len() for c, v in lists.items()})
    ragged = table.loc[lengths.nunique(axis=1) > 1, row_id].tolist()
    expect(not ragged, f"{source}: parallel lists {list_columns} differ in length for {row_id} {ragged[:10]}")
    exploded = table.assign(**lists).explode(list_columns, ignore_index=True)
    expect(
        len(exploded) == int(lengths.iloc[:, 0].sum()),
        f"{source}: explode produced {len(exploded)} rows, expected {int(lengths.iloc[:, 0].sum())}",
    )
    return exploded


def load_dge(
    path: Path = DGE_PATH, *, contrast: str = "cd_inflamed_vs_healthy", out_dir: Path | None = SCORES_DIR
) -> pd.DataFrame:
    """Krzak et al. per-cell-type differential expression for one ``contrast``.

    Tidy frame: the sheet's ten columns plus ``label`` (atlas spelling of
    ``manual_annotation``, via the label map) and ``ensembl_id``. Channel
    ``dge``: per gene, the largest ``-log10(q)`` over cell types in the ``Full``
    cohort.
    """
    expect(contrast in DGE_CONTRASTS, f"load_dge: contrast must be one of {sorted(DGE_CONTRASTS)}, got {contrast!r}")
    sheet, n_rows = DGE_CONTRASTS[contrast]
    source = f"{Path(path).name}[{sheet}]"
    table = pd.read_excel(require_file(path, "DGE workbook"), sheet_name=sheet)
    _columns(table, DGE_COLUMNS, source, exact=True)
    expect(len(table) == n_rows, f"{source}: expected {n_rows} rows, got {len(table)}")
    expect(
        set(table["cohort"]) == {"Full", "Discovery", "Replication"},
        f"{source}: unexpected 'cohort' values {sorted(set(table['cohort']))}",
    )
    expect(
        not table.duplicated(["cohort", "manual_annotation", "gene_symbol"]).any(),
        f"{source}: duplicated (cohort, manual_annotation, gene_symbol)",
    )
    expect(
        table["manual_annotation"].nunique() == N_CELL_TYPES,
        f"{source}: expected {N_CELL_TYPES} cell types, got {table['manual_annotation'].nunique()}",
    )
    expect(
        bool((table["qvalue_bh_allcelltypes"] > 0).all()), f"{source}: non-positive values in 'qvalue_bh_allcelltypes'"
    )
    table = _with_ensembl(add_h5ad_label(table, source), source)
    full = table[table["cohort"] == "Full"]
    _emit(full.assign(score=-np.log10(full["qvalue_bh_allcelltypes"])), "dge", source, out_dir)
    return table


def load_replicability(
    path: Path = SUPPL_TABLES_PATH,
    *,
    dge: pd.DataFrame | None = None,
    min_r: float = 0.5,
    out_dir: Path | None = SCORES_DIR,
) -> pd.DataFrame:
    """Discovery-vs-replication agreement R per cell type (Krzak Table S5).

    Tidy frame: ``R``, ``manual_annotation``, ``category``, ``label`` (atlas
    spelling) and ``replicable`` (``R >= min_r``, the authors' own bar). Channel
    ``replicability``: per gene, the largest R among the cell types in which the
    gene is differentially expressed (``dge``, loaded if not passed).
    """
    source = f"{Path(path).name}[TableS5]"
    table = pd.read_excel(require_file(path, "supplementary tables workbook"), sheet_name="TableS5")
    _columns(table, ["R", "manual_annotation", "category"], source, exact=True)
    expect(
        len(table) == N_CELL_TYPES and table["manual_annotation"].is_unique,
        f"{source}: expected {N_CELL_TYPES} unique cell types, got {len(table)}",
    )
    expect(bool(table["R"].between(0, 1).all()), f"{source}: 'R' outside [0, 1]")
    table = add_h5ad_label(table, source).assign(replicable=lambda t: t["R"] >= min_r)
    if out_dir is not None:
        dge = load_dge(out_dir=None) if dge is None else dge
        full = dge[dge["cohort"] == "Full"]
        merged = full.merge(
            table[["manual_annotation", "R"]], on="manual_annotation", how="left", validate="many_to_one"
        )
        orphans = sorted(set(merged.loc[merged["R"].isna(), "manual_annotation"]))
        expect(not orphans, f"{source}: DGE cell types without a replicability R: {orphans}")
        log_loss("replicability: DGE rows joined to a cell-type R", len(full), len(merged))
        _emit(merged.assign(score=merged["R"]), "replicability", source, out_dir)
    return table


def load_genetics(path: Path = GENETICS_PATH, *, out_dir: Path | None = SCORES_DIR) -> pd.DataFrame:
    """Alegbe et al. colocalising effector genes: one row per (locus, gene).

    The file has one row per *locus* with ``symbol`` and ``max_PPH4`` as
    comma-separated parallel lists; they are exploded and zipped here. Channel
    ``genetics``: the largest colocalisation posterior ``max_pph4`` per gene.
    """
    source = Path(path).name
    table = pd.read_csv(require_file(path, "genetics table"), sep="\t")
    _columns(table, ["loci_ID", "gwas_trait", "symbol", "max_PPH4", "monogenic_ibd_genes"], source)
    tidy = _explode(table, ["symbol", "max_PPH4"], "loci_ID", source)
    tidy = tidy.rename(columns={"symbol": "gene_symbol", "max_PPH4": "max_pph4", "loci_ID": "locus_id"})
    tidy["max_pph4"] = pd.to_numeric(tidy["max_pph4"], errors="raise")
    n_symbols = tidy["gene_symbol"].nunique()
    expect(n_symbols == N_GENETICS_SYMBOLS, f"{source}: expected {N_GENETICS_SYMBOLS} unique symbols, got {n_symbols}")
    expect(bool(tidy["max_pph4"].between(0, 1).all()), f"{source}: 'max_PPH4' outside [0, 1]")
    monogenic = tidy["monogenic_ibd_genes"].fillna("").str.split(",").map(lambda items: {i.strip() for i in items})
    tidy["monogenic"] = [gene in genes for gene, genes in zip(tidy["gene_symbol"], monogenic, strict=True)]
    tidy = _with_ensembl(tidy[["locus_id", "gwas_trait", "gene_symbol", "max_pph4", "monogenic"]], source)
    _emit(tidy.assign(score=tidy["max_pph4"]), "genetics", source, out_dir)
    return tidy


def load_celltype_variance(path: Path = CELLTYPE_VARIANCE_PATH) -> pd.DataFrame:
    """Alegbe et al. Table 3: variance explained per (gene, tissue, cell type). No channel."""
    source = Path(path).name
    lists = ["tissue", "label_new", "category_new", "variance_explained", "median_expression"]
    table = pd.read_csv(require_file(path, "cell-type variance table"), sep="\t")
    _columns(table, ["loci_ID", "symbol", *lists], source, exact=True)
    tidy = _explode(table.assign(_row=np.arange(len(table))), lists, "_row", source).drop(columns="_row")
    tidy = tidy.rename(columns={"symbol": "gene_symbol", "loci_ID": "locus_id"})
    for column in ("variance_explained", "median_expression"):
        tidy[column] = pd.to_numeric(tidy[column], errors="raise")
    n_symbols = tidy["gene_symbol"].nunique()
    expect(
        n_symbols == N_CELLTYPE_VARIANCE_SYMBOLS,
        f"{source}: expected {N_CELLTYPE_VARIANCE_SYMBOLS} unique symbols, got {n_symbols}",
    )
    return _with_ensembl(tidy, source)


def load_clinical_precedence(path: Path = CLINICAL_PATH, *, out_dir: Path | None = SCORES_DIR) -> pd.DataFrame:
    """Open Targets clinical precedence for IBD, tiered (1 approved ... 3 early phase).

    Channel ``clinical_precedence``: ``clinical_precedence_score``. TNFSF15 is
    tier 1 with no score in the source; it stays in the tidy frame (and in the
    gold standard) but is left out of the channel rather than given a made-up
    score. Any other missing score raises.
    """
    source = Path(path).name
    table = pd.read_csv(require_file(path, "clinical precedence table"))
    _columns(table, ["tier", "gene_symbol", "clinical_precedence_score", "note"], source, exact=True)
    expect(table["gene_symbol"].is_unique, f"{source}: duplicated 'gene_symbol'")
    expect(set(table["tier"]) <= {1, 2, 3}, f"{source}: unexpected 'tier' values {sorted(set(table['tier']))}")
    unscored = set(table.loc[table["clinical_precedence_score"].isna(), "gene_symbol"])
    expect(
        unscored == UNSCORED_CLINICAL,
        f"{source}: genes without 'clinical_precedence_score' are {sorted(unscored)}, expected {sorted(UNSCORED_CLINICAL)}",
    )
    table = _with_ensembl(table, source)
    scored = table.dropna(subset=["clinical_precedence_score"])
    log_loss(f"{source}: rows with a clinical precedence score", len(table), len(scored), sorted(unscored))
    _emit(scored.assign(score=scored["clinical_precedence_score"]), "clinical_precedence", source, out_dir)
    return table


def load_pinnacle(
    positives_path: Path = PINNACLE_POSITIVES_PATH,
    negatives_path: Path = PINNACLE_NEGATIVES_PATH,
    *,
    out_dir: Path | None = SCORES_DIR,
) -> pd.DataFrame:
    """PINNACLE IBD labels: 136 positives (phase 2+) and 1,377 druggable non-IBD negatives.

    Tidy frame: ``gene_symbol``, ``label`` (1/0), ``in_pinnacle_114`` (``<NA>``
    for negatives), ``ensembl_id``. Channel ``pinnacle``: the label as a score.
    """
    pos_source, neg_source = Path(positives_path).name, Path(negatives_path).name
    positives = pd.read_csv(require_file(positives_path, "PINNACLE positives"), sep="\t")
    negatives = pd.read_csv(require_file(negatives_path, "PINNACLE negatives"), sep="\t")
    _columns(positives, ["gene_symbol", "in_pinnacle_114"], pos_source, exact=True)
    _columns(negatives, ["gene_symbol", "label"], neg_source)
    expect(
        len(positives) == N_PINNACLE_POSITIVES and positives["gene_symbol"].is_unique,
        f"{pos_source}: expected {N_PINNACLE_POSITIVES} unique positives, got {len(positives)}",
    )
    expect(
        "IL12B" in set(positives["gene_symbol"]),
        f"{pos_source}: IL12B missing - this looks like the 114-gene version, use the 136",
    )
    expect(
        len(negatives) == N_PINNACLE_NEGATIVES and negatives["gene_symbol"].is_unique,
        f"{neg_source}: expected {N_PINNACLE_NEGATIVES} unique negatives, got {len(negatives)}",
    )
    expect(bool((negatives["label"] == 0).all()), f"{neg_source}: 'label' is not 0 everywhere")
    overlap = sorted(set(positives["gene_symbol"]) & set(negatives["gene_symbol"]))
    expect(not overlap, f"{pos_source} and {neg_source} share genes: {overlap[:10]}")
    tidy = pd.concat(
        [
            positives.assign(label=1, in_pinnacle_114=positives["in_pinnacle_114"].astype("Int64")),
            negatives[["gene_symbol"]].assign(
                label=0, in_pinnacle_114=pd.array([pd.NA] * len(negatives), dtype="Int64")
            ),
        ],
        ignore_index=True,
    )
    tidy = _with_ensembl(tidy, f"{pos_source} + {neg_source}")
    _emit(tidy.assign(score=tidy["label"].astype(float)), "pinnacle", f"{pos_source} + {neg_source}", out_dir)
    return tidy


def write_all(out_dir: Path = SCORES_DIR) -> dict[str, pd.DataFrame]:
    """Run every loader, writing its channel parquet into ``out_dir``; return the tidy frames."""
    dge = load_dge(out_dir=out_dir)
    return {
        "dge": dge,
        "replicability": load_replicability(dge=dge, out_dir=out_dir),
        "genetics": load_genetics(out_dir=out_dir),
        "clinical_precedence": load_clinical_precedence(out_dir=out_dir),
        "pinnacle": load_pinnacle(out_dir=out_dir),
    }


def main(argv: list[str] | None = None) -> int:
    """CLI: write the evidence channels."""
    parser = argparse.ArgumentParser(description="Write the evidence channel parquets.")
    parser.add_argument("--out-dir", type=Path, default=SCORES_DIR, help="scores directory (default: outputs/scores)")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)-7s %(message)s")
    frames = write_all(args.out_dir)
    print(f"wrote {len(frames)} channels to {args.out_dir}: {sorted(frames)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
