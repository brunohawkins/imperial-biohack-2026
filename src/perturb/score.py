"""Step 3: score each candidate from a model's embedding of the combined file.

    python -m perturb.score --emb emb_geneformer.npy --obs emb_geneformer_obs.csv --model geneformer

Within each cell type, in the model's own embedding space: ``H`` is the centroid
of the reference (healthy) cells and, for control cell ``i`` and perturbation ``g``,

    shift = (d(control_i, H) - d(g_i, H)) / d(control_i, H)        cosine distance

so positive means the knockout moved the cell toward healthy. A raw shift is
largely an expression ranking, so a gene is only ever reported as a margin over
its expression-matched nulls: a z-score and an empirical p.
"""

from __future__ import annotations

import argparse
import logging
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from perturb.common import CONTROL, COPY_SEP, DESIGN_PATH, PERTURB_DIR, REFERENCE
from pipeline.channels import write_channel
from pipeline.paths import SCORES_DIR, require_file
from pipeline.report import expect, log, log_loss

MATCHED_NULLS = 5
MATCH_RADIUS = 0.5  # standard deviations of (log mean expression, detection rate) within a cell type
MIN_DETECTION = 0.05
MAX_IDENTITY_EXCESS = 0.10
MIN_ALIGNMENT = 0.5
DETAIL_COLUMNS = ["model", "perturbation", "kind", "ensembl_id", "gene_symbol", "cell_type", "n_cells", "mean_expression", "detection_rate",
                  "shift", "n_nulls", "null_mean", "null_sd", "z", "p_empirical", "identity_loss", "null_identity_loss", "identity_flag",
                  "status"]  # fmt: skip


def load_embedding(emb_path: Path, obs_path: Path) -> tuple[np.ndarray, pd.DataFrame]:
    """Read an embedding ``.npy`` and its row-aligned obs CSV (as written by ``src/fm_run/modal_embed.py``)."""
    emb = np.load(require_file(Path(emb_path), "embedding"))
    obs = pd.read_csv(require_file(Path(obs_path), "embedding obs CSV"), index_col=0, dtype=str, keep_default_na=False)
    expect(emb.ndim == 2, f"{emb_path}: expected a 2-D array (cells x dims), got shape {emb.shape}")
    expect(
        len(obs) == emb.shape[0],
        f"{emb_path} has {emb.shape[0]} rows but {obs_path} has {len(obs)}: they are not row-aligned",
    )
    for column in ("label", "perturbation"):
        expect(
            column in obs.columns,
            f"{obs_path}: no column {column!r} (has {list(obs.columns)}); is this the combined perturbation file?",
        )
    return emb, obs


def _unit(vectors: np.ndarray, what: str) -> np.ndarray:
    norms = np.linalg.norm(vectors, axis=-1, keepdims=True)
    expect(bool((norms > 0).all()), f"{what}: zero-length embedding vectors")
    return vectors / norms


def _copy_index(obs: pd.DataFrame) -> pd.DataFrame:
    """Row position of every perturbed copy: perturbations (rows) x control cells (columns, in file order)."""
    control = obs.index[obs["perturbation"] == CONTROL]
    expect(len(control) > 0 and (obs["perturbation"] == REFERENCE).any(), "obs has no 'reference' or no 'control' rows")
    copies = obs[~obs["perturbation"].isin([REFERENCE, CONTROL])]
    parts = copies.index.str.rsplit(COPY_SEP, n=1)
    source, suffix = parts.str[0], parts.str[1]
    expect(
        bool((suffix == copies["perturbation"]).all()),
        f"obs names of perturbed copies do not end in '{COPY_SEP}<perturbation>'",
    )
    table = pd.DataFrame(
        {
            "perturbation": copies["perturbation"].to_numpy(),
            "source": source,
            "row": np.flatnonzero(~obs["perturbation"].isin([REFERENCE, CONTROL])),
        }
    )
    expect(
        not table.duplicated(["perturbation", "source"]).any(), "a control cell appears twice under one perturbation"
    )
    index = table.pivot(index="perturbation", columns="source", values="row").reindex(columns=control)
    missing = int(index.isna().to_numpy().sum())
    expect(
        missing == 0,
        f"{missing} perturbed copies are missing: every perturbation needs every control cell (was a subsample embedded?)",
    )
    return index.astype(int)


def score_embedding(
    emb: np.ndarray,
    obs: pd.DataFrame,
    design: pd.DataFrame,
    *,
    model: str = "model",
    matched_nulls: int = MATCHED_NULLS,
    min_detection: float = MIN_DETECTION,
    max_identity_excess: float = MAX_IDENTITY_EXCESS,
    min_alignment: float = MIN_ALIGNMENT,
    sd_floor_scale: float = 1.0,
    match_radius: float = MATCH_RADIUS,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, object]]:
    """Score every candidate against its expression-matched nulls, per cell type, then combine.

    ``design`` is the table written by ``perturb.build_file`` (one row per
    perturbation and cell type, with the knocked-out gene's expression there).

    Per cell type a candidate is compared with its matched nulls: every null
    gene within ``match_radius`` of it in (log mean expression, detection rate)
    *in that cell type*, and never fewer than the ``matched_nulls`` nearest.
    ``z = (shift - null mean) / null sd`` and ``p_empirical`` is the share of
    those nulls with a shift at least as large. ``null sd`` is the spread of the
    matched nulls or, if larger, ``sd_floor_scale`` times the spread of every
    null shift in that cell type, so a negligible shift cannot earn a large z
    just because its few matched nulls happen to agree. A candidate detected in
    fewer than ``min_detection`` of that type's control cells is not scored there.

    Identity check: a cell's identity is the cell type of its nearest centroid
    (reference and control centroids of every type). ``identity_loss`` is the
    share of control cells that sat with their own type and no longer do once
    perturbed. If it exceeds the matched nulls' by more than
    ``max_identity_excess`` the pair is flagged and its z is capped at 0: a gene
    that "heals" cells by erasing what they are is not rewarded.

    Before anything is scored the row order is verified: a perturbed copy must
    usually be nearest its own source cell. Below ``min_alignment`` this raises,
    because it means the embedding rows do not line up with the obs table.

    Returns ``(detail, scores, diagnostics)``. ``scores`` has one row per
    candidate with ``score`` = the largest (capped) z over cell types.
    """
    expect(len(obs) == emb.shape[0], f"embedding has {emb.shape[0]} rows, obs has {len(obs)}")
    expect(bool(np.isfinite(emb).all()), "embedding contains NaN or infinite values")
    copies = _copy_index(obs)
    in_obs, in_design = set(copies.index), set(design["perturbation"])
    expect(
        in_obs == in_design,
        f"perturbations differ between obs and design: only in obs {sorted(in_obs - in_design)[:5]}, only in design {sorted(in_design - in_obs)[:5]}",
    )
    unit = _unit(emb.astype(np.float64), "embedding")
    control_rows = np.flatnonzero((obs["perturbation"] == CONTROL).to_numpy())
    control_label = obs["label"].to_numpy()[control_rows]
    cell_types = list(dict.fromkeys(control_label))
    expect(
        set(cell_types) == set(design["cell_type"]),
        f"cell types differ between obs {cell_types} and design {sorted(set(design['cell_type']))}",
    )

    centroids, centroid_type = [], []
    for cell_type in cell_types:
        of_type = (obs["label"] == cell_type).to_numpy()
        reference = emb[of_type & (obs["perturbation"] == REFERENCE).to_numpy()]
        expect(len(reference) > 0, f"no reference cells of type {cell_type!r}")
        centroids += [reference.mean(axis=0), emb[control_rows[control_label == cell_type]].mean(axis=0)]
        centroid_type += [cell_type, cell_type]
    centroids = _unit(np.array(centroids, dtype=np.float64), "centroids")
    centroid_type = np.array(centroid_type)

    perturbations = copies.index.to_numpy()
    rows, own_source, baseline = [], [], {}
    for t, cell_type in enumerate(cell_types):
        columns = np.flatnonzero(control_label == cell_type)
        control = unit[control_rows[columns]]  # (cells, dim)
        perturbed = unit[copies.to_numpy()[:, columns]]  # (perturbations, cells, dim)
        healthy = centroids[2 * t]
        d_control = 1.0 - control @ healthy
        expect(bool((d_control > 0).all()), f"{cell_type}: a control cell coincides with the reference centroid")
        shift = ((d_control - (1.0 - perturbed @ healthy)) / d_control).mean(axis=1)
        own_source.append(
            (np.einsum("pcd,kd->pck", perturbed, control).argmax(axis=2) == np.arange(len(columns))).mean(axis=1)
        )
        stays = centroid_type[(control @ centroids.T).argmax(axis=1)] == cell_type
        baseline[cell_type] = float(stays.mean())
        left = centroid_type[(perturbed @ centroids.T).argmax(axis=2)] != cell_type
        identity_loss = left[:, stays].mean(axis=1) if stays.any() else np.full(len(perturbations), np.nan)
        rows.append(
            pd.DataFrame(
                {
                    "perturbation": perturbations,
                    "cell_type": cell_type,
                    "n_cells": len(columns),
                    "shift": shift,
                    "identity_loss": identity_loss,
                }
            )
        )
    alignment = float(np.mean(own_source))
    expect(
        alignment >= min_alignment,
        f"only {alignment:.0%} of perturbed copies are nearest their own source cell (need {min_alignment:.0%}): "
        "the embedding rows do not line up with the obs table, so nothing here can be trusted",
    )
    weak = {k: round(v, 2) for k, v in baseline.items() if v < 0.5}
    if weak:
        log.warning(
            "identity check is weak: fewer than half the unedited control cells sit with their own cell type for %s",
            weak,
        )

    detail = pd.concat(rows, ignore_index=True).merge(
        design, on=["perturbation", "cell_type"], how="left", validate="one_to_one"
    )
    expect(bool(detail["kind"].notna().all()), "design lacks rows for some (perturbation, cell type) pairs")
    for column in ("n_nulls", "null_mean", "null_sd", "z", "p_empirical", "null_identity_loss"):
        detail[column] = np.nan
    detail["identity_flag"] = False
    detail["status"] = np.where(detail["kind"] == "candidate", "scored", "null")
    bias = {}
    for cell_type, group in detail.groupby("cell_type", sort=False):
        nulls, candidates = group[group["kind"] != "candidate"], group[group["kind"] == "candidate"]
        expect(
            len(nulls) >= 2,
            f"{cell_type}: {len(nulls)} null perturbations; at least 2 are needed for a null distribution",
        )
        bias[cell_type] = (
            float(spearmanr(nulls["mean_expression"], nulls["shift"]).statistic)
            if nulls["shift"].nunique() > 1
            else float("nan")
        )
        features = np.column_stack([np.log1p(group["mean_expression"]), group["detection_rate"]])
        spread = features.std(axis=0)
        features = (features - features.mean(axis=0)) / np.where(spread > 0, spread, 1.0)
        feature = pd.DataFrame(features, index=group.index)
        candidate_f, null_f = feature.loc[candidates.index].to_numpy(), feature.loc[nulls.index].to_numpy()
        distance = np.linalg.norm(candidate_f[:, None, :] - null_f[None, :, :], axis=2)
        nearest = np.argsort(distance, axis=1)
        floor = sd_floor_scale * nulls["shift"].std(ddof=1)
        null_shift_all, null_identity_all = nulls["shift"].to_numpy(), nulls["identity_loss"].to_numpy()
        k, mean, sd, exceed, null_identity = (np.empty(len(candidates)) for _ in range(5))
        for row in range(len(candidates)):
            # every null within the matching radius, and never fewer than `matched_nulls` nearest ones
            n = int(min(len(nulls), max(matched_nulls, (distance[row] <= match_radius).sum())))
            matched = nearest[row, :n]
            k[row], mean[row], sd[row] = n, null_shift_all[matched].mean(), null_shift_all[matched].std(ddof=1)
            exceed[row] = (null_shift_all[matched] >= candidates["shift"].to_numpy()[row]).sum()
            null_identity[row] = (
                np.nanmean(null_identity_all[matched]) if np.isfinite(null_identity_all[matched]).any() else np.nan
            )
        # The spread of a few matched nulls can be almost nil, which would turn a negligible shift into a huge z.
        # It is therefore never taken to be smaller than the spread of all null shifts in this cell type.
        sd = np.maximum(sd, floor)
        with np.errstate(divide="ignore", invalid="ignore"):
            z = (candidates["shift"].to_numpy() - mean) / sd
        detail.loc[candidates.index, "n_nulls"] = k
        detail.loc[candidates.index, "null_mean"] = mean
        detail.loc[candidates.index, "null_sd"] = sd
        detail.loc[candidates.index, "z"] = np.where(sd > 0, z, np.nan)
        detail.loc[candidates.index, "p_empirical"] = (1 + exceed) / (k + 1)
        detail.loc[candidates.index, "null_identity_loss"] = null_identity
        detail.loc[candidates.index[sd == 0], "status"] = "null_has_no_variance"
    candidate = detail["kind"] == "candidate"
    unexpressed = candidate & (detail["detection_rate"] < min_detection)
    detail.loc[unexpressed, ["z", "p_empirical"]] = np.nan
    detail.loc[unexpressed, "status"] = "not_expressed"
    detail["identity_flag"] = candidate & (
        (detail["identity_loss"] - detail["null_identity_loss"]) > max_identity_excess
    )
    detail.loc[detail["identity_flag"] & (detail["status"] == "scored"), "status"] = "identity_flag"
    detail.insert(0, "model", model)

    scored = detail[candidate & detail["z"].notna()].assign(
        capped=lambda d: np.where(d["identity_flag"], np.minimum(d["z"], 0.0), d["z"])
    )
    best = scored.loc[scored.groupby("perturbation")["capped"].idxmax()]
    scores = pd.DataFrame(
        {
            "ensembl_id": best["ensembl_id"].to_numpy(),
            "gene_symbol": best["gene_symbol"].to_numpy(),
            "score": best["capped"].to_numpy(),
            "best_cell_type": best["cell_type"].to_numpy(),
            "p_empirical": best["p_empirical"].to_numpy(),
            "identity_flag": scored.groupby("perturbation")["identity_flag"]
            .any()
            .reindex(best["perturbation"])
            .to_numpy(),
        }
    ).sort_values(["score", "ensembl_id"], ascending=[False, True], ignore_index=True)
    all_candidates = detail.loc[candidate, "gene_symbol"].unique()
    log_loss(
        f"{model}: candidates scored in at least one cell type",
        len(all_candidates),
        len(scores),
        sorted(set(all_candidates) - set(scores["gene_symbol"])),
        "genes",
    )
    diagnostics = {
        "model": model,
        "own_source_rate": round(alignment, 3),
        "baseline_identity_rate": {k: round(v, 3) for k, v in baseline.items()},
        "null_shift_vs_expression_spearman": {k: round(v, 3) for k, v in bias.items()},
        "n_candidates_scored": len(scores),
        "n_identity_flagged": int(scores["identity_flag"].sum()),
    }
    return detail[DETAIL_COLUMNS], scores, diagnostics


def read_design(path: Path) -> pd.DataFrame:
    """Read ``design.tsv`` written by ``perturb.build_file``."""
    design = pd.read_csv(
        require_file(Path(path), "perturbation design table"), sep="\t", keep_default_na=False, na_values=[""]
    )
    needed = ["perturbation", "kind", "ensembl_id", "gene_symbol", "cell_type", "mean_expression", "detection_rate"]
    missing = [c for c in needed if c not in design.columns]
    expect(not missing, f"{path}: missing column(s) {missing}")
    expect(
        set(design["kind"]) <= {"candidate", "matched_null"},
        f"{path}: unexpected 'kind' values {sorted(set(design['kind']))}",
    )
    expect(not design.duplicated(["perturbation", "cell_type"]).any(), f"{path}: duplicated (perturbation, cell_type)")
    return design[needed]


def main(argv: list[str] | None = None) -> int:
    """CLI: score one model's embedding of the combined file."""
    parser = argparse.ArgumentParser(
        description="Score candidates from an embedding of the combined perturbation file."
    )
    parser.add_argument("--emb", type=Path, required=True, help="embedding .npy (rows aligned to the combined file)")
    parser.add_argument("--obs", type=Path, required=True, help="the obs CSV written beside the embedding")
    parser.add_argument("--model", required=True, help="model name used in output file names, e.g. geneformer")
    parser.add_argument("--design", type=Path, default=DESIGN_PATH, help="default: outputs/perturb/design.tsv")
    parser.add_argument(
        "--scores-dir", type=Path, default=SCORES_DIR, help="channel parquet directory (default: outputs/scores)"
    )
    parser.add_argument(
        "--out-dir", type=Path, default=PERTURB_DIR, help="where <model>_detail.tsv goes (default: outputs/perturb)"
    )
    parser.add_argument(
        "--matched-nulls",
        type=int,
        default=MATCHED_NULLS,
        help="minimum matched nulls per gene and cell type (default: 5)",
    )
    parser.add_argument("--min-detection", type=float, default=MIN_DETECTION)
    parser.add_argument("--max-identity-excess", type=float, default=MAX_IDENTITY_EXCESS)
    parser.add_argument(
        "--min-alignment",
        type=float,
        default=MIN_ALIGNMENT,
        help="minimum share of copies nearest their own source cell (default: 0.5; 0 disables the row-order check)",
    )
    args = parser.parse_args(argv)
    expect(
        bool(re.fullmatch(r"[A-Za-z0-9_]+", args.model)),
        f"--model must be letters, digits or underscores, got {args.model!r}",
    )
    logging.basicConfig(level=logging.INFO, format="%(levelname)-7s %(message)s")
    emb, obs = load_embedding(args.emb, args.obs)
    detail, scores, diagnostics = score_embedding(
        emb, obs, read_design(args.design), model=args.model, matched_nulls=args.matched_nulls,
        min_detection=args.min_detection, max_identity_excess=args.max_identity_excess, min_alignment=args.min_alignment,
    )  # fmt: skip
    args.out_dir.mkdir(parents=True, exist_ok=True)
    detail.to_csv(args.out_dir / f"{args.model}_detail.tsv", sep="\t", index=False)
    path = write_channel(scores[["ensembl_id", "gene_symbol", "score"]], f"perturbation_{args.model}", args.scores_dir)
    print(f"{args.model}: {diagnostics}")
    print(scores.head(15).round(3).to_string(index=False))
    print(f"wrote {path} and {args.out_dir / f'{args.model}_detail.tsv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
