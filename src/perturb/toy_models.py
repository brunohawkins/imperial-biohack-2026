"""Two toy "foundation models" for the fixture. They are test doubles, not models of biology.

Each maps a count matrix to an embedding, deterministically, so the whole
pipeline (build -> embed -> score -> agree) can run without a GPU. Like the real
models they see only the expression matrix, and like the real models their
raw perturbation shifts grow with how highly expressed the deleted gene is.

``toy_linear`` reads log counts; ``toy_rank`` reads within-cell gene ranks, as
Geneformer does. They share the driver and disagree about ``PLANTED['one_model']``.

    python -m perturb.toy_models --input combined.h5ad --model toy_linear --out-dir outputs/smoke/perturb
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
from scipy.stats import rankdata

from perturb.fixtures import FOCUS, gene_sets
from pipeline.paths import require_file

MODELS = ("toy_linear", "toy_rank")
DISEASE_WEIGHTS = {
    "toy_linear": {"driver": 0.7, "one_model": 0.1, "disease": 0.2},
    "toy_rank": {"driver": 0.75, "disease": 0.25},
}
# Level of the abundant block in healthy cells, so that the abundance axis is ~0 there and positive in inflamed cells.
ABUNDANCE_CENTRE = {"toy_linear": 2.9, "toy_rank": 5.6}
N_NOISE = 12


def embed(adata: ad.AnnData, model: str, chunk: int = 2000) -> np.ndarray:
    """Embed every cell of ``adata`` with a toy model; returns ``(cells, dims)`` float32, rows in input order."""
    if model not in MODELS:
        raise ValueError(f"unknown toy model {model!r}; choose from {MODELS}")
    sets = gene_sets(adata.var_names)
    projection = np.random.default_rng(MODELS.index(model) + 100).normal(size=(adata.n_vars, N_NOISE)) / np.sqrt(
        adata.n_vars
    )
    out = []
    for start in range(0, adata.n_obs, chunk):
        counts = adata.X[start : start + chunk]
        counts = np.asarray(counts.todense()) if hasattr(counts, "todense") else np.asarray(counts)
        if model == "toy_linear":
            x = np.log1p(counts)
        else:  # only the top-ranked 30% of a cell's genes are "seen", like a truncated rank encoding
            x = 6.0 * np.clip((rankdata(counts, axis=1) / adata.n_vars - 0.7) / 0.3, 0.0, 1.0)
        identity = [
            x[:, sets["identity"]].mean(axis=1) if cell_type == "Fibroblasts" else x[:, sets[cell_type]].mean(axis=1)
            for cell_type in FOCUS
        ]
        disease = sum(weight * x[:, sets[name]].mean(axis=1) for name, weight in DISEASE_WEIGHTS[model].items())
        abundance = x[:, np.concatenate([sets["abundant"], sets["bystander"]])].mean(axis=1) - ABUNDANCE_CENTRE[model]
        out.append(np.column_stack([*identity, 4.0 * disease, 6.0 * abundance, 0.3 * (x @ projection)]))
    return np.vstack(out).astype(np.float32)


def embed_file(input_path: Path, model: str, out_dir: Path) -> tuple[Path, Path]:
    """Write ``emb_<model>.npy`` and ``emb_<model>_obs.csv``, the layout of ``src/fm_run/modal_embed.py``."""
    adata = ad.read_h5ad(require_file(Path(input_path), "input .h5ad"))
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    np.save(out_dir / f"emb_{model}.npy", embed(adata, model))
    adata.obs.to_csv(out_dir / f"emb_{model}_obs.csv")
    return out_dir / f"emb_{model}.npy", out_dir / f"emb_{model}_obs.csv"


def main(argv: list[str] | None = None) -> int:
    """CLI: embed an .h5ad with a toy model."""
    parser = argparse.ArgumentParser(
        description="Embed the fixture with a toy model (test double, not a foundation model)."
    )
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--model", choices=MODELS, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    emb_path, obs_path = embed_file(args.input, args.model, args.out_dir)
    print(f"wrote {emb_path} and {obs_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
