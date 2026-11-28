#!/usr/bin/env python3
"""Smoke test: tokenise 1,000 cells of the IBDverse atlas for Geneformer.

Proves the whole input path works before you depend on it:
  raw counts -> ensembl_id in .var -> n_counts in .obs -> tokenizer -> dataset

Usage:  python tokenise_smoke.py /path/to/IBDverse_TI_atlas_300k_cells.h5ad
"""
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    src = Path(sys.argv[1])

    print(f"reading {src.name} (backed) ...")
    a = ad.read_h5ad(src, backed="r")
    print(f"  {a.n_obs:,} cells x {a.n_vars:,} genes")

    # Subsample across all three conditions so the test is representative.
    rng = np.random.default_rng(0)
    idx = np.sort(rng.choice(a.n_obs, size=1000, replace=False))
    sub = a[idx].to_memory()

    # --- the three things Geneformer requires -------------------------------
    # 1. raw integer counts in X
    X = sub.X
    vals = X.data if hasattr(X, "data") else np.asarray(X).ravel()
    nz = vals[vals != 0]
    assert np.allclose(nz, np.round(nz)), "X is not raw counts — tokenizer needs counts"
    print(f"  X raw counts OK (min {nz.min():.0f}, max {nz.max():.0f})")

    # 2. ensembl_id in .var  (the file ships them as 'gene_ids')
    if "ensembl_id" not in sub.var.columns:
        assert "gene_ids" in sub.var.columns, "no gene_ids column to map from"
        sub.var["ensembl_id"] = sub.var["gene_ids"].astype(str)
    print(f"  ensembl_id set ({sub.var['ensembl_id'].iloc[0]})")

    # 3. n_counts in .obs
    sub.obs["n_counts"] = np.asarray(X.sum(axis=1)).ravel()
    print(f"  n_counts median {np.median(sub.obs['n_counts']):.0f}")

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        in_dir, out_dir = tmp / "in", tmp / "out"
        in_dir.mkdir()
        out_dir.mkdir()
        sub.write_h5ad(in_dir / "smoke.h5ad")

        from geneformer import TranscriptomeTokenizer

        tk = TranscriptomeTokenizer(
            custom_attr_name_dict={
                "label": "cell_type",
                "condition": "condition",
                "individual_id": "donor",
            },
            nproc=4,
            model_version="V2",
        )
        tk.tokenize_data(in_dir, out_dir, "smoke", file_format="h5ad")

        from datasets import load_from_disk

        ds = load_from_disk(str(out_dir / "smoke.dataset"))
        print(f"\ntokenised: {len(ds):,} cells, columns {ds.column_names}")
        row = ds[0]
        print(f"  first cell: {row['length']} tokens, "
              f"starts {row['input_ids'][:8]}")
        print(f"  cell_type={row.get('cell_type')!r} condition={row.get('condition')!r}")

    print("\nSmoke test passed — the Geneformer input path works on this box.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
