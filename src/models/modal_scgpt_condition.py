"""Fine-tune scGPT on Healthy vs CD_inflamed on Modal, then run the model's own classifier.

    modal run src/models/modal_scgpt_condition.py               # full run on a GPU
    modal run src/models/modal_scgpt_condition.py --smoke       # 200 cells, checks the plumbing

Twin of modal_geneformer_condition.py (same data, split, seed and output layout) so the
two models can be compared in src/models/condition_probe.py.

Recipe: scGPT whole-human checkpoint (helical's scGPT_CP), 1 epoch, AdamW lr 1e-4
(weight decay 0.01), no scheduler, seed 42, top 2 of 12 transformer layers + head
trainable. Differences from the Geneformer run, forced by helical's scGPT trainer:
- it has no freeze_layers option, so layers are frozen here via requires_grad;
- it walks the dataset in order without shuffling, and the train file is sorted in
  condition blocks, so training uses a seeded random permutation of the train cells;
- all genes in the scGPT vocabulary are kept (no HVG step), and the collator samples
  up to 1200 expressed genes per cell, as in helical's embedding path.

Writes outputs/modal/scgpt_condition.npz with the same keys as the Geneformer npz.
"""
from __future__ import annotations
import io
import pathlib
import modal

R = pathlib.Path(__file__).resolve().parent.parent.parent
TRAINABLE = 2
CLASSES = ["Healthy", "CD_inflamed"]

image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install("helical==3.1.9")
    .env({"CACHE_DIR_HELICAL_PREFIX": "/vol"})  # a volume cannot mount over a non-empty /root/.cache
    .add_local_dir(R / "data/helical", "/data", ignore=["*.npy"])
)
app = modal.App("ibd-scgpt-condition", image=image)
cache = modal.Volume.from_name("helical-model-cache", create_if_missing=True)


@app.function(gpu="L40S", timeout=3 * 3600, volumes={"/vol": cache})
def run(smoke: bool = False) -> bytes:
    import numpy as np
    import pandas as pd
    import torch
    import anndata as ad
    from torch.utils.data import Subset
    from helical.models.scgpt import scGPTConfig, scGPTFineTuningModel

    torch.manual_seed(42)
    np.random.seed(42)
    tr, va = ad.read_h5ad("/data/ibdverse_focus_train.h5ad"), ad.read_h5ad("/data/ibdverse_focus_val.h5ad")
    if smoke:
        tr, va = tr[:: tr.n_obs // 100][:100].copy(), va[:: va.n_obs // 100][:100].copy()
    for a in (tr, va):  # helical's gene-name handling fails on pandas string-dtype indices
        a.obs.index = pd.Index(a.obs_names.tolist(), dtype=object)
        a.var.index = pd.Index(a.var_names.tolist(), dtype=object)
    cfg = scGPTConfig(batch_size=24, device="cuda")

    ft = scGPTFineTuningModel(cfg, fine_tuning_head="classification", output_size=len(CLASSES))
    dtr = ft.process_data(tr, gene_names="index")
    dva = ft.process_data(va, gene_names="index")
    assert len(dtr) == tr.n_obs and len(dva) == va.n_obs, "dataset dropped cells; row order would break"
    ytr = np.array([CLASSES.index(c) for c in tr.obs["condition"]])
    yva = np.array([CLASSES.index(c) for c in va.obs["condition"]])

    emb_base_tr, emb_base_va = ft.get_embeddings(dtr), ft.get_embeddings(dva)

    for p in ft.model.parameters():
        p.requires_grad = False
    for p in ft.model.transformer_encoder.layers[-TRAINABLE:].parameters():
        p.requires_grad = True
    perm = np.random.default_rng(42).permutation(len(dtr))
    ft.train(train_input_data=Subset(dtr, perm.tolist()), train_labels=ytr[perm], epochs=1,
             optimizer_params={"lr": 1e-4, "weight_decay": 0.01},
             validation_input_data=dva, validation_labels=yva)
    logits = ft.get_outputs(dva)
    emb_ft_tr, emb_ft_va = ft.get_embeddings(dtr), ft.get_embeddings(dva)

    buf = io.BytesIO()
    np.savez_compressed(buf, val_logits=np.asarray(logits, dtype=np.float32),
                        val_obs_names=np.asarray(va.obs_names), train_obs_names=np.asarray(tr.obs_names),
                        emb_base_train=emb_base_tr, emb_base_val=emb_base_va,
                        emb_ft_train=emb_ft_tr, emb_ft_val=emb_ft_va, classes=np.asarray(CLASSES),
                        model=np.asarray("scgpt"))
    return buf.getvalue()


@app.local_entrypoint()
def main(smoke: bool = False) -> None:
    out = R / "outputs/modal" / ("scgpt_condition_smoke.npz" if smoke else "scgpt_condition.npz")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(run.remote(smoke))
    print(f"wrote {out}")
