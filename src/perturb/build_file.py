"""Step 2: one combined .h5ad with every perturbation, so each model needs exactly one embedding job.

    python -m perturb.build_file --dry-run      # print the projected size, write nothing
    python -m perturb.build_file                # -> data/atlas/perturb_combined.h5ad + outputs/perturb/design.tsv

A perturbation is an edit to the expression matrix: the model has to see the
perturbed counts. Blocks, in row order, labelled in ``.obs['perturbation']``:

    reference   healthy cells of each cell type, unedited
    control     inflamed cells of each cell type, unedited
    <symbol>    a copy of the control cells with that candidate gene set to 0
    null_<n>    a copy of the control cells with a random expression-matched gene set to 0

Only count values change and one ``.obs`` column is added; ``.var`` and every
existing ``.obs`` column are carried over untouched.
"""

from __future__ import annotations

import argparse
import logging
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from perturb.common import (
    COMBINED_PATH,
    CONTROL,
    CONTROL_CONDITION,
    COPY_SEP,
    DROPPED_PATH,
    FM_INPUT_PATH,
    NULL_PREFIX,
    PERTURB_DIR,
    REFERENCE,
    REFERENCE_CONDITION,
    SHORTLIST_PATH,
    cell_type_list,
    check_fm_input,
    donor_balanced,
    read_cells,
    read_obs,
)
from perturb.shortlist import read_shortlist
from pipeline.paths import require_file
from pipeline.report import expect, log, log_loss
from pipeline.signatures import assert_raw_counts

CONTROL_PER_TYPE = 40
REFERENCE_PER_TYPE = 200
MIN_REFERENCE = 20
MAX_CELLS = 150_000
NULL_BINS = 10
NULLS_PER_BIN = 5
MATCH_RADIUS = 0.5  # in candidate standard deviations of (log mean expression, detection rate)
DESIGN_COLUMNS = ["perturbation", "kind", "ensembl_id", "gene_symbol", "atlas_symbol", "stratum", "cell_type", "n_control_cells",
                  "mean_expression", "detection_rate"]  # fmt: skip


@dataclass
class Plan:
    """Everything decided before any matrix is built: which cells, which genes, how big."""

    reference: ad.AnnData
    control: ad.AnnData
    candidates: pd.DataFrame  # shortlist rows plus 'column' (position in .var) and 'stratum'
    nulls: pd.DataFrame  # perturbation, atlas_symbol, atlas_ensembl_id, column, stratum

    @property
    def n_cells(self) -> int:
        """Projected rows of the combined file."""
        return self.reference.n_obs + self.control.n_obs * (1 + len(self.candidates) + len(self.nulls))

    def describe(self) -> str:
        """Human-readable projection, printed before anything is written."""
        per_type = self.control.obs["label"].astype(str).value_counts().to_dict()
        return (
            f"reference cells : {self.reference.n_obs:>8,}  {self.reference.obs['label'].astype(str).value_counts().to_dict()}\n"
            f"control cells   : {self.control.n_obs:>8,}  {per_type}\n"
            f"candidate genes : {len(self.candidates):>8,}  x {self.control.n_obs} control cells\n"
            f"matched nulls   : {len(self.nulls):>8,}  x {self.control.n_obs} control cells, {self.nulls['stratum'].nunique()} expression strata\n"
            f"projected cells : {self.n_cells:>8,}  = {self.reference.n_obs} + {self.control.n_obs} x (1 + {len(self.candidates)} + {len(self.nulls)})\n"
            f"projected nnz   : {self.control.X.nnz * (1 + len(self.candidates) + len(self.nulls)) + self.reference.X.nnz:>8,}"
        )


def expression_table(control: ad.AnnData) -> pd.DataFrame:
    """Mean raw count and detection rate of every gene (``.var`` order) across the control cells."""
    return pd.DataFrame(
        {
            "mean_expression": np.asarray(control.X.mean(axis=0)).ravel(),
            "detection_rate": np.asarray((control.X > 0).mean(axis=0)).ravel(),
        }
    )


def choose_nulls(
    stats: pd.DataFrame,
    candidate_columns: np.ndarray,
    excluded_columns: np.ndarray,
    *,
    n_bins: int = NULL_BINS,
    per_bin: int = NULLS_PER_BIN,
    seed: int = 0,
) -> tuple[pd.DataFrame, np.ndarray]:
    """Draw expression-matched null genes for the candidates.

    ``stats`` has ``mean_expression`` and ``detection_rate`` per gene position,
    measured in the control cells. Candidates are cut into ``n_bins`` quantile
    bins of mean expression, each split at its median detection rate; every
    stratum that holds a candidate gets ``per_bin`` genes drawn without
    replacement from the non-candidate, non-excluded, expressed genes that fall
    in the same stratum. A stratum with too few such genes yields what there is
    and logs it. Strata are wide at the extremes, so a second pass tops up any
    candidate that still has fewer than ``per_bin`` nulls within
    ``MATCH_RADIUS`` of it with its nearest unused genes.

    Returns the null table (``column``, ``stratum``) and the stratum of each candidate.
    """
    expect(per_bin >= 1 and n_bins >= 1, "choose_nulls: n_bins and per_bin must be at least 1")
    log_mean = np.log1p(stats["mean_expression"].to_numpy())
    detection = stats["detection_rate"].to_numpy()
    expect(
        bool((detection[candidate_columns] > 0).all()),
        "choose_nulls: a candidate gene is not detected in any control cell",
    )
    edges = np.unique(np.quantile(log_mean[candidate_columns], np.linspace(0, 1, n_bins + 1)))
    mean_bin = np.clip(np.digitize(log_mean, edges[1:-1]), 0, max(len(edges) - 2, 0))
    # the pool reaches one bin-width beyond the extreme candidates, so that they too are bracketed by nulls
    margin_low, margin_high = (edges[1] - edges[0], edges[-1] - edges[-2]) if len(edges) > 1 else (0.0, 0.0)
    in_range = (log_mean >= edges[0] - margin_low) & (log_mean <= edges[-1] + margin_high)
    split = pd.Series(detection[candidate_columns]).groupby(mean_bin[candidate_columns]).median()
    high = detection > split.reindex(mean_bin).to_numpy()
    stratum = mean_bin * 2 + high
    pool = np.ones(len(stats), dtype=bool)
    pool[candidate_columns] = False
    pool[excluded_columns] = False
    pool &= in_range & (detection > 0)

    rng = np.random.default_rng(seed)
    rows = []
    for code in np.unique(stratum[candidate_columns]):
        available = np.flatnonzero(pool & (stratum == code))
        n_candidates = int((stratum[candidate_columns] == code).sum())
        if len(available) < per_bin:
            log.warning(
                "choose_nulls: stratum %d holds %d candidates but only %d matched non-candidate genes (wanted %d)",
                code,
                n_candidates,
                len(available),
                per_bin,
            )
        for column in rng.choice(available, size=min(per_bin, len(available)), replace=False):
            rows.append((int(column), int(code)))
    # Top-up: strata are wide at the extremes, so make sure every candidate has per_bin nulls close to it.
    features = np.column_stack([log_mean, detection])
    features = features / np.where(
        features[candidate_columns].std(axis=0) > 0, features[candidate_columns].std(axis=0), 1.0
    )
    chosen = [column for column, _ in rows]
    unused = np.setdiff1d(np.flatnonzero(pool), chosen)
    for column in candidate_columns[np.argsort(-log_mean[candidate_columns])]:
        near = int((np.linalg.norm(features[chosen] - features[column], axis=1) <= MATCH_RADIUS).sum()) if chosen else 0
        if near < per_bin and len(unused):
            closest = unused[np.argsort(np.linalg.norm(features[unused] - features[column], axis=1))[: per_bin - near]]
            rows += [(int(c), int(stratum[column])) for c in closest]
            chosen += closest.tolist()
            unused = np.setdiff1d(unused, closest)
    expect(len(rows) > 0, "choose_nulls: no expression-matched null gene could be drawn; nulls are mandatory")
    nulls = pd.DataFrame(rows, columns=["column", "stratum"]).sort_values(["stratum", "column"], ignore_index=True)
    nulls.insert(0, "perturbation", [f"{NULL_PREFIX}{i:03d}" for i in range(1, len(nulls) + 1)])
    return nulls, stratum[candidate_columns]


def make_plan(
    input_path: Path,
    shortlist: pd.DataFrame,
    dropped: pd.DataFrame | None,
    *,
    cell_types: Sequence[str] | None = None,
    control_per_type: int = CONTROL_PER_TYPE,
    reference_per_type: int = REFERENCE_PER_TYPE,
    n_bins: int = NULL_BINS,
    per_bin: int = NULLS_PER_BIN,
    seed: int = 0,
) -> Plan:
    """Choose the reference and control cells, locate the candidate columns and draw the nulls.

    Cells are sampled round-robin across donors. Only the chosen cells are read
    from ``input_path``, so this is cheap enough for ``--dry-run``.
    """
    cell_types = cell_type_list(cell_types)
    obs = read_obs(require_file(Path(input_path), "foundation-model input"))
    for column in ("condition", "label", "individual_id"):
        expect(column in obs.columns, f"{input_path}: .obs has no column {column!r}")
    rng = np.random.default_rng(seed)
    picks = {REFERENCE: [], CONTROL: []}
    for cell_type in cell_types:
        of_type = (obs["label"] == cell_type).to_numpy()
        expect(
            of_type.any(),
            f"{input_path}: no cells with label {cell_type!r} (labels: {sorted(obs['label'].astype(str).unique())})",
        )
        for block, condition, wanted in (
            (REFERENCE, REFERENCE_CONDITION, reference_per_type),
            (CONTROL, CONTROL_CONDITION, control_per_type),
        ):
            rows = np.flatnonzero(of_type & (obs["condition"] == condition).to_numpy())
            if block == REFERENCE and MIN_REFERENCE <= len(rows) < wanted:
                log.warning(
                    "%s: only %d %s cells, using all of them instead of %d", cell_type, len(rows), condition, wanted
                )
                wanted = len(rows)
            expect(
                len(rows) >= wanted and wanted > 0,
                f"{cell_type}: need {wanted} {condition} cells for the {block} block, found {len(rows)}",
            )
            picks[block].append(rows[donor_balanced(obs.iloc[rows], wanted, rng)])
    rows = {block: np.concatenate(parts) for block, parts in picks.items()}
    keep = np.zeros(len(obs), dtype=bool)
    keep[np.concatenate(list(rows.values()))] = True
    cells = read_cells(Path(input_path), keep)
    check_fm_input(cells, str(input_path))
    assert_raw_counts(cells.X, str(input_path))
    cells.X = sp.csr_matrix(cells.X)
    position = pd.Series(np.arange(cells.n_obs), index=np.flatnonzero(keep))
    reference, control = (
        cells[position[rows[REFERENCE]].to_numpy()].copy(),
        cells[position[rows[CONTROL]].to_numpy()].copy(),
    )

    column_of = pd.Series(np.arange(cells.n_vars), index=cells.var["ensembl_id"].astype(str))
    absent = shortlist.loc[~shortlist["atlas_ensembl_id"].isin(column_of.index), "gene_symbol"].tolist()
    expect(not absent, f"shortlist genes with no column in {input_path}: {absent[:10]}")
    candidates = shortlist.assign(column=column_of[shortlist["atlas_ensembl_id"]].to_numpy())
    mismatch = candidates.loc[
        cells.var_names[candidates["column"]] != candidates["atlas_symbol"], "atlas_symbol"
    ].tolist()
    expect(
        not mismatch,
        f"shortlist 'atlas_symbol' disagrees with var_names of {input_path} for {mismatch[:10]}: was it built from another file?",
    )
    reserved = [
        s for s in candidates["atlas_symbol"] if s in (REFERENCE, CONTROL) or s.startswith(NULL_PREFIX) or COPY_SEP in s
    ]
    expect(not reserved, f"gene symbols that clash with perturbation labels: {reserved}")

    excluded = np.array([], dtype=int)
    if dropped is not None:
        known = dropped["atlas_ensembl_id"].dropna()
        excluded = column_of.reindex(known).dropna().astype(int).to_numpy()
        log.info("null pool: %d evidence genes that missed the shortlist are kept out as well", len(excluded))
    stats = expression_table(control)
    undetected = candidates.loc[stats["detection_rate"].to_numpy()[candidates["column"]] == 0, "atlas_symbol"].tolist()
    if undetected:
        log_loss(
            "candidates detected in at least one sampled control cell",
            len(candidates),
            len(candidates) - len(undetected),
            undetected,
            "genes",
        )
        candidates = candidates[~candidates["atlas_symbol"].isin(undetected)].reset_index(drop=True)
    nulls, candidate_stratum = choose_nulls(
        stats, candidates["column"].to_numpy(), excluded, n_bins=n_bins, per_bin=per_bin, seed=seed
    )
    candidates = candidates.assign(stratum=candidate_stratum)
    nulls["atlas_symbol"] = cells.var_names[nulls["column"]].to_numpy()
    nulls["atlas_ensembl_id"] = cells.var["ensembl_id"].to_numpy()[nulls["column"]]
    return Plan(reference=reference, control=control, candidates=candidates, nulls=nulls)


def knockout_blocks(control: sp.csr_matrix, columns: np.ndarray, chunk: int = 64) -> sp.csr_matrix:
    """Stack one copy of ``control`` per entry of ``columns``, with that column set to 0 in its copy."""
    control = sp.csr_matrix(control)
    parts = []
    for start in range(0, len(columns), chunk):
        cols = np.asarray(columns[start : start + chunk])
        k, nnz = len(cols), control.nnz
        data, indices = np.tile(control.data, k), np.tile(control.indices, k)
        data[indices == np.repeat(cols, nnz).astype(indices.dtype)] = 0
        indptr = np.concatenate(
            [(control.indptr[:-1][None, :] + (np.arange(k, dtype=np.int64) * nnz)[:, None]).ravel(), [k * nnz]]
        )
        block = sp.csr_matrix((data, indices, indptr), shape=(k * control.shape[0], control.shape[1]))
        block.eliminate_zeros()
        parts.append(block)
    return sp.vstack(parts, format="csr")


def design_table(plan: Plan) -> pd.DataFrame:
    """One row per perturbation and cell type: what was knocked out and how expressed it is there."""
    genes = pd.concat(
        [
            plan.candidates.assign(perturbation=plan.candidates["atlas_symbol"], kind="candidate")[
                ["perturbation", "kind", "ensembl_id", "gene_symbol", "atlas_symbol", "stratum", "column"]
            ],
            plan.nulls.assign(
                kind="matched_null", ensembl_id=plan.nulls["atlas_ensembl_id"], gene_symbol=plan.nulls["atlas_symbol"]
            )[["perturbation", "kind", "ensembl_id", "gene_symbol", "atlas_symbol", "stratum", "column"]],
        ],
        ignore_index=True,
    )
    parts = []
    labels = plan.control.obs["label"].astype(str).to_numpy()
    for cell_type in dict.fromkeys(labels):
        counts = plan.control.X[labels == cell_type][:, genes["column"].to_numpy()]
        parts.append(
            genes.assign(
                cell_type=cell_type,
                n_control_cells=int((labels == cell_type).sum()),
                mean_expression=np.asarray(counts.mean(axis=0)).ravel(),
                detection_rate=np.asarray((counts > 0).mean(axis=0)).ravel(),
            )
        )
    return pd.concat(parts, ignore_index=True)[DESIGN_COLUMNS]


def build_combined(plan: Plan) -> ad.AnnData:
    """Assemble the combined AnnData from a plan and verify that only the intended counts changed."""
    control_x = sp.csr_matrix(plan.control.X)
    labels = [*plan.candidates["atlas_symbol"], *plan.nulls["perturbation"]]
    columns = np.concatenate([plan.candidates["column"].to_numpy(), plan.nulls["column"].to_numpy()])
    knocked = knockout_blocks(control_x, columns)
    n_control, n_blocks = plan.control.n_obs, len(labels)

    removed = np.asarray(control_x.sum(axis=0, dtype=np.float64)).ravel()[columns].sum()
    expect(
        float(knocked.sum(dtype=np.float64)) == float(control_x.sum(dtype=np.float64)) * n_blocks - removed,
        "knockout changed counts other than the knocked-out genes",
    )
    for block in np.unique(np.linspace(0, n_blocks - 1, 12).astype(int)):
        rows = knocked[block * n_control : (block + 1) * n_control]
        expect(rows[:, columns[block]].nnz == 0, f"{labels[block]}: gene not zeroed in its block")
        expect(
            (rows != control_x).nnz == control_x[:, columns[block]].nnz,
            f"{labels[block]}: counts of other genes changed",
        )

    copies = plan.control.obs.iloc[np.tile(np.arange(n_control), n_blocks)].copy()
    copies["perturbation"] = np.repeat(labels, n_control)
    copies.index = pd.Index(
        np.tile(plan.control.obs_names, n_blocks) + COPY_SEP + np.repeat(labels, n_control),
        name=plan.control.obs.index.name,
    )
    obs = pd.concat(
        [plan.reference.obs.assign(perturbation=REFERENCE), plan.control.obs.assign(perturbation=CONTROL), copies]
    )
    matrix = sp.vstack([sp.csr_matrix(plan.reference.X), control_x, knocked], format="csr").astype(plan.control.X.dtype)
    combined = ad.AnnData(X=matrix, obs=obs, var=plan.control.var.copy(), uns=dict(plan.control.uns))
    expect(
        combined.n_obs == plan.n_cells and combined.obs_names.is_unique,
        "combined file has the wrong number of rows or duplicate obs_names",
    )
    expect(list(combined.obs.columns[:-1]) == list(plan.control.obs.columns), "existing .obs columns changed")
    expect(combined.var.equals(plan.control.var), ".var changed")
    return combined


def main(argv: list[str] | None = None) -> int:
    """CLI: plan, print the projected size, and (unless --dry-run) write the combined file and its design table."""
    parser = argparse.ArgumentParser(description="Build the combined perturbation .h5ad.")
    parser.add_argument(
        "--input", type=Path, default=FM_INPUT_PATH, help="model-input .h5ad (default: data/atlas/fm_input_focus.h5ad)"
    )
    parser.add_argument("--shortlist", type=Path, default=SHORTLIST_PATH, help="default: outputs/perturb/shortlist.tsv")
    parser.add_argument(
        "--dropped", default=str(DROPPED_PATH), help="shortlist_dropped.tsv, kept out of the null pool; 'none' to skip"
    )
    parser.add_argument("--out", type=Path, default=COMBINED_PATH, help="default: data/atlas/perturb_combined.h5ad")
    parser.add_argument(
        "--out-dir", type=Path, default=PERTURB_DIR, help="where design.tsv goes (default: outputs/perturb)"
    )
    parser.add_argument(
        "--cell-types", nargs="+", default=None, help="cell types to perturb (default: the four R >= 0.5 focus types)"
    )
    parser.add_argument(
        "--control-per-type", type=int, default=CONTROL_PER_TYPE, help="inflamed cells per cell type (default: 40)"
    )
    parser.add_argument(
        "--reference-per-type", type=int, default=REFERENCE_PER_TYPE, help="healthy cells per cell type (default: 200)"
    )
    parser.add_argument(
        "--null-bins",
        type=int,
        default=NULL_BINS,
        help="expression bins for the nulls (default: 10, each split by detection)",
    )
    parser.add_argument("--nulls-per-bin", type=int, default=NULLS_PER_BIN, help="null genes per stratum (default: 5)")
    parser.add_argument(
        "--max-cells", type=int, default=MAX_CELLS, help="refuse to build above this many cells (default: 150000)"
    )
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--dry-run", action="store_true", help="print the projected size and stop")
    parser.add_argument("--overwrite", action="store_true", help="replace an existing output file")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)-7s %(message)s")

    dropped = (
        None
        if args.dropped.lower() == "none"
        else pd.read_csv(require_file(Path(args.dropped), "shortlist_dropped.tsv (or pass --dropped none)"), sep="\t")
    )
    plan = make_plan(
        args.input,
        read_shortlist(args.shortlist),
        dropped,
        cell_types=args.cell_types,
        control_per_type=args.control_per_type,
        reference_per_type=args.reference_per_type,
        n_bins=args.null_bins,
        per_bin=args.nulls_per_bin,
        seed=args.seed,
    )
    print(plan.describe())
    if plan.n_cells > args.max_cells:
        print(
            f"REFUSED: {plan.n_cells:,} cells is above --max-cells {args.max_cells:,}. Lower --control-per-type or the shortlist cap.",
            file=sys.stderr,
        )
        return 1
    if args.dry_run:
        print("dry run: nothing written")
        return 0
    if args.out.exists() and not args.overwrite:
        print(f"REFUSED: {args.out} exists; pass --overwrite to replace it", file=sys.stderr)
        return 1
    combined = build_combined(plan)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    combined.write_h5ad(args.out, compression="gzip")
    design_table(plan).to_csv(args.out_dir / "design.tsv", sep="\t", index=False)
    print(
        f"wrote {args.out} ({combined.n_obs:,} cells x {combined.n_vars:,} genes, {args.out.stat().st_size / 1e6:.0f} MB) and {args.out_dir / 'design.tsv'}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
