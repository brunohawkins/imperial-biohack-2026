"""Run Helical foundation models on a Modal GPU and save cell embeddings.

Uses the open-source `helical` package, so these are Helical's model wrappers.
Data lives on a Modal Volume; embeddings are written back to it.

One-off setup (from repo root):
    modal volume create biohack-data
    modal volume put biohack-data data/atlas/fm_input_focus.h5ad /fm_input_focus.h5ad

Smoke test then full run:
    modal run src/fm_run/modal_embed.py --model geneformer --n-cells 200
    modal run src/fm_run/modal_embed.py --model geneformer

Fetch results:
    modal volume get biohack-data /emb_geneformer.npy outputs/embeddings/

Another input on the same volume (e.g. the combined perturbation file):
    modal run src/fm_run/modal_embed.py --model geneformer --input-name perturb_combined.h5ad
    # -> /emb_perturb_combined_geneformer.npy and /emb_perturb_combined_geneformer_obs.csv
"""
import modal

app = modal.App("biohack-fm")
vol = modal.Volume.from_name("biohack-data", create_if_missing=True)

image = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git", "build-essential")
    .pip_install("helical", "anndata", "scanpy", "numpy<2.3")
)

GPU = "T4"


@app.function(image=image, gpu=GPU, volumes={"/data": vol}, timeout=60 * 90,
              memory=65536)
def embed(model: str, n_cells: int = 0, batch_size: int = 32,
          input_name: str = "fm_input_focus.h5ad") -> dict:
    import time
    import numpy as np
    import anndata as ad
    import torch

    t0 = time.time()
    assert torch.cuda.is_available(), "no CUDA device visible"
    adata = ad.read_h5ad(f"/data/{input_name}")
    if n_cells:
        rng = np.random.default_rng(0)
        adata = adata[np.sort(rng.choice(adata.n_obs, n_cells, replace=False))].copy()
    n_in = adata.n_obs
    print(f"[{model}] {n_in:,} cells x {adata.n_vars:,} genes on "
          f"{torch.cuda.get_device_name(0)}")

    if model == "geneformer":
        from helical.models.geneformer import Geneformer, GeneformerConfig
        cfg = GeneformerConfig(model_name="gf-12L-38M-i4096",
                               batch_size=batch_size, device="cuda")
        m = Geneformer(configurer=cfg)
        ds = m.process_data(adata, gene_names="ensembl_id")
        emb = m.get_embeddings(ds)

    elif model == "transcriptformer":
        from helical.models.transcriptformer import (TranscriptFormer,
                                                     TranscriptFormerConfig)
        cfg = TranscriptFormerConfig(model_name="tf_sapiens", batch_size=batch_size)
        m = TranscriptFormer(configurer=cfg)
        ds = m.process_data([adata])
        emb = m.get_embeddings(ds)

    elif model == "scgpt":
        from helical.models.scgpt import scGPT, scGPTConfig
        cfg = scGPTConfig(batch_size=batch_size, device="cuda")
        m = scGPT(configurer=cfg)
        ds = m.process_data(adata, gene_names="gene_symbol")
        emb = m.get_embeddings(ds)

    elif model == "uce":
        from helical.models.uce import UCE, UCEConfig
        # Helical defaults to the 4-layer model; 4- and 33-layer embeddings are
        # NOT comparable. Pin the layer count explicitly.
        cfg = UCEConfig(model_name="33l_8ep_1024t_1280", batch_size=batch_size,
                        device="cuda")
        m = UCE(configurer=cfg)
        a2 = adata.copy()
        a2.var_names = a2.var["gene_symbol"].astype(str)
        a2.var_names_make_unique()
        ds = m.process_data(a2)
        emb = m.get_embeddings(ds)
    else:
        raise ValueError(f"unknown model {model!r}")

    emb = np.asarray(emb)
    if emb.ndim == 3:            # some wrappers return (cells, tokens, dim)
        emb = emb.mean(axis=1)
    assert emb.shape[0] == n_in, (
        f"row count changed: {n_in} cells in, {emb.shape[0]} embeddings out. "
        "Cannot assume row order - investigate before using.")

    # any input other than the default gets its name in the output, so nothing is overwritten
    stem = "" if input_name == "fm_input_focus.h5ad" else input_name.rsplit(".", 1)[0] + "_"
    tag = f"{stem}{model}" + (f"_smoke{n_cells}" if n_cells else "")
    np.save(f"/data/emb_{tag}.npy", emb.astype(np.float32))
    adata.obs.to_csv(f"/data/emb_{tag}_obs.csv")
    vol.commit()
    out = {"model": model, "cells": n_in, "dim": int(emb.shape[1]),
           "seconds": round(time.time() - t0, 1), "file": f"/emb_{tag}.npy"}
    print(out)
    return out


@app.local_entrypoint()
def main(model: str = "geneformer", n_cells: int = 0, batch_size: int = 32,
         input_name: str = "fm_input_focus.h5ad"):
    print(embed.remote(model, n_cells, batch_size, input_name))
