"""Per-cell signature scores against expression-matched control genes.

The ileal atlas has one undifferentiated fibroblast label, so instead of
clustering we score cells on published marker sets (``signatures.yaml``).
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml

from pipeline.paths import REFERENCE_DIR, require_file
from pipeline.report import log_loss

SIGNATURES_PATH = REFERENCE_DIR / "signatures.yaml"
METHODS = ("mean_zscore", "mean_expression")


def load_signatures(path: Path = SIGNATURES_PATH) -> dict[str, list[str]]:
    """Read ``{signature_name: [gene symbols]}`` from the committed YAML."""
    signatures = yaml.safe_load(require_file(path, "signatures YAML").read_text())
    if not isinstance(signatures, dict) or not signatures:
        raise ValueError(f"{path}: expected a mapping of signature name -> gene list")
    for name, genes in signatures.items():
        if not isinstance(genes, list) or not genes or len(set(genes)) != len(genes):
            raise ValueError(f"{path}: signature {name!r} must be a non-empty list of unique symbols")
    return signatures


def assert_raw_counts(matrix: sp.spmatrix | np.ndarray, what: str) -> None:
    """Raise unless ``matrix`` holds non-negative integer counts."""
    values = matrix.data if sp.issparse(matrix) else np.asarray(matrix).ravel()
    if values.size and (values.min() < 0 or not np.array_equal(values, np.round(values))):
        raise ValueError(f"{what}: .X must hold raw non-negative integer counts")


def log_normalise(matrix: sp.spmatrix | np.ndarray, target_sum: float = 1e4) -> sp.csr_matrix:
    """Library-size normalise raw counts to ``target_sum`` per cell, then ``log1p``."""
    counts = sp.csr_matrix(matrix, dtype=np.float64)
    totals = np.asarray(counts.sum(axis=1)).ravel()
    if (totals == 0).any():
        raise ValueError(f"log_normalise: {int((totals == 0).sum())} cells have zero total counts")
    normalised = sp.diags(target_sum / totals) @ counts
    normalised.data = np.log1p(normalised.data)
    return sp.csr_matrix(normalised)


def select_controls(
    gene_means: np.ndarray,
    targets: Sequence[int],
    *,
    control_size: int = 50,
    n_bins: int = 25,
    eligible: np.ndarray | None = None,
    seed: int = 0,
) -> dict[int, np.ndarray]:
    """Pick background-matched control genes for each target gene.

    Genes are ranked by mean expression and cut into ``n_bins`` equal-sized
    bins. Each target gets ``control_size`` genes drawn without replacement from
    its own bin, never a target and only from ``eligible`` genes (default all).
    A bin with fewer eligible genes than ``control_size`` yields all of them; a
    bin with none raises.
    """
    gene_means = np.asarray(gene_means, dtype=float)
    targets = [int(t) for t in targets]
    n_genes = gene_means.size
    bins = (pd.Series(gene_means).rank(method="first").to_numpy() - 1) * n_bins // n_genes
    allowed = np.ones(n_genes, dtype=bool) if eligible is None else np.asarray(eligible, dtype=bool).copy()
    allowed[targets] = False
    rng = np.random.default_rng(seed)
    controls: dict[int, np.ndarray] = {}
    for target in targets:
        pool = np.flatnonzero((bins == bins[target]) & allowed)
        if pool.size == 0:
            raise ValueError(f"select_controls: no eligible control genes in the expression bin of gene index {target}")
        controls[target] = np.sort(rng.choice(pool, size=min(control_size, pool.size), replace=False))
    return controls


def score_signature(
    adata: ad.AnnData,
    genes: Sequence[str],
    *,
    method: str = "mean_zscore",
    control_size: int = 50,
    n_bins: int = 25,
    min_genes: int = 3,
    seed: int = 0,
) -> pd.Series:
    """Score every cell for a gene signature against matched control genes.

    ``genes`` must be in the same identifier space as ``adata.var_names``
    (Ensembl IDs after :func:`pipeline.geneids.harmonise`). ``adata.X`` must be
    raw counts; they are library-size normalised and log-transformed here.

    ``mean_zscore`` (default): each gene is z-scored across cells and the score
    is the mean over signature genes of (gene z-score minus the mean z-score of
    that gene's ``control_size`` expression-matched controls). ``mean_expression``
    is the same without z-scoring (the Seurat / ``scanpy.tl.score_genes`` form).

    Signature genes absent from the dataset or never expressed are logged; fewer
    than ``min_genes`` usable genes raises.
    """
    if method not in METHODS:
        raise ValueError(f"score_signature: method must be one of {METHODS}, got {method!r}")
    assert_raw_counts(adata.X, "score_signature")
    genes = list(dict.fromkeys(genes))
    expr = log_normalise(adata.X)
    means = np.asarray(expr.mean(axis=0)).ravel()
    variances = np.asarray(expr.multiply(expr).mean(axis=0)).ravel() - means**2
    expressed = variances > 1e-12
    positions = adata.var_names.get_indexer(genes)
    usable = [int(p) for p in positions if p >= 0 and expressed[p]]
    lost = [g for g, p in zip(genes, positions, strict=True) if p < 0 or not expressed[p]]
    log_loss("score_signature genes present and expressed", len(genes), len(usable), lost, "genes")
    if len(usable) < min_genes:
        raise ValueError(
            f"score_signature: only {len(usable)} of {len(genes)} signature genes usable (need {min_genes}); missing {lost}"
        )

    controls = select_controls(means, usable, control_size=control_size, n_bins=n_bins, eligible=expressed, seed=seed)
    weights = np.zeros(adata.n_vars)
    for target, control in controls.items():
        weights[target] += 1.0 / len(usable)
        weights[control] -= 1.0 / (len(usable) * len(control))
    if method == "mean_zscore":
        scale = np.where(expressed, np.sqrt(np.clip(variances, 1e-12, None)), 1.0)
        weights = weights / scale
    score = expr @ weights - float(means @ weights)
    return pd.Series(np.asarray(score).ravel(), index=adata.obs_names, name=method)


def score_signatures(adata: ad.AnnData, signatures: dict[str, Sequence[str]], **kwargs: object) -> pd.DataFrame:
    """Score several signatures; one column per signature, one row per cell."""
    return pd.DataFrame({name: score_signature(adata, genes, **kwargs) for name, genes in signatures.items()})
