"""Step 4: agreement across models. A gene is a hit only if it beats its null in at least two models.

python -m perturb.agree                       # every outputs/scores/perturbation_<model>.parquet
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from perturb.common import PERTURB_DIR
from pipeline.channels import read_channel, write_channel
from pipeline.paths import SCORES_DIR
from pipeline.report import expect, log, log_loss

PREFIX = "perturbation_"
CONSENSUS = "perturbation_consensus"
MIN_MODELS = 2
MIN_Z = 2.0


def consensus(
    channels: dict[str, pd.DataFrame], *, min_models: int = MIN_MODELS, min_z: float = MIN_Z
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Combine per-model perturbation channels (score = z over the matched nulls).

    A gene beats its null in a model when its z is at least ``min_z``; it is a
    **hit** when that happens in at least ``min_models`` models. ``agreed_z`` is
    the ``min_models``-th largest z, i.e. the margin that many models agree on.
    The consensus score is ``agreed_z`` for hits and 0 for everything else, so
    a gene that only one model likes earns nothing. Genes scored by fewer than
    ``min_models`` models cannot be judged and are left out (and logged).

    Returns ``(channel, detail)``: the channel frame in the contract, and one
    row per gene with every model's z, ``n_models``, ``n_beating``, ``agreed_z``, ``hit``.
    """
    expect(min_models >= 2, "consensus: agreement needs min_models >= 2")
    if len(channels) < min_models:
        raise ValueError(f"consensus needs at least {min_models} models, got {len(channels)}: {sorted(channels)}")
    z = pd.DataFrame({name: frame.set_index("ensembl_id")["score"] for name, frame in channels.items()})
    symbols = pd.concat([frame.set_index("ensembl_id")["gene_symbol"] for frame in channels.values()])
    detail = z.add_prefix("z_")
    detail.insert(0, "gene_symbol", symbols[~symbols.index.duplicated()].reindex(z.index))
    detail["n_models"] = z.notna().sum(axis=1)
    detail["n_beating"] = (z >= min_z).sum(axis=1)
    ordered = -np.sort(-z.to_numpy(dtype=float, na_value=-np.inf), axis=1)  # largest first; a missing model sorts last
    agreed = ordered[:, min_models - 1]
    detail["agreed_z"] = np.where(detail["n_models"] >= min_models, agreed, np.nan)
    detail["hit"] = detail["n_beating"] >= min_models
    detail = detail.reset_index().sort_values(
        ["hit", "agreed_z", "ensembl_id"], ascending=[False, False, True], ignore_index=True
    )
    judged = detail[detail["n_models"] >= min_models]
    log_loss(
        f"consensus: genes scored by at least {min_models} of {len(channels)} models",
        len(detail),
        len(judged),
        detail.loc[detail["n_models"] < min_models, "gene_symbol"],
        "genes",
    )
    channel = pd.DataFrame(
        {
            "ensembl_id": judged["ensembl_id"].to_numpy(),
            "gene_symbol": judged["gene_symbol"].to_numpy(),
            "score": np.where(judged["hit"], judged["agreed_z"], 0.0),
        }
    )
    log.info(
        "consensus: %d hits of %d genes (z >= %.2f in >= %d of %d models)",
        int(judged["hit"].sum()),
        len(judged),
        min_z,
        min_models,
        len(channels),
    )
    return channel, detail


def main(argv: list[str] | None = None) -> int:
    """CLI: write ``perturbation_consensus.parquet`` and ``consensus_detail.tsv``."""
    parser = argparse.ArgumentParser(description="Two-model agreement over perturbation_<model>.parquet channels.")
    parser.add_argument(
        "channels", nargs="*", type=Path, help="default: every perturbation_<model>.parquet in --scores-dir"
    )
    parser.add_argument("--scores-dir", type=Path, default=SCORES_DIR)
    parser.add_argument("--out-dir", type=Path, default=PERTURB_DIR)
    parser.add_argument(
        "--min-models", type=int, default=MIN_MODELS, help="models a gene must beat its null in (default: 2)"
    )
    parser.add_argument(
        "--min-z", type=float, default=MIN_Z, help="z over the matched nulls that counts as beating them (default: 2.0)"
    )
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)-7s %(message)s")
    paths = args.channels or sorted(p for p in args.scores_dir.glob(f"{PREFIX}*.parquet") if p.stem != CONSENSUS)
    bad = [p.name for p in paths if not p.stem.startswith(PREFIX) or p.stem == CONSENSUS]
    expect(not bad, f"expected files named {PREFIX}<model>.parquet, got {bad}")
    channel, detail = consensus(
        {p.stem[len(PREFIX) :]: read_channel(p) for p in paths}, min_models=args.min_models, min_z=args.min_z
    )
    args.out_dir.mkdir(parents=True, exist_ok=True)
    detail.to_csv(args.out_dir / "consensus_detail.tsv", sep="\t", index=False)
    path = write_channel(channel, CONSENSUS, args.scores_dir)
    hits = detail[detail["hit"]]
    print(
        f"{len(hits)} hits of {len(channel)} genes across {len(paths)} models: {hits['gene_symbol'].head(40).tolist()}"
    )
    print(f"wrote {path} and {args.out_dir / 'consensus_detail.tsv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
