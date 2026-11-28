"""Fine-tune Geneformer on Healthy vs CD_inflamed on Modal, then run the model's own classifier.

    modal run src/models/modal_geneformer_condition.py               # full run on a GPU
    modal run src/models/modal_geneformer_condition.py --smoke       # 200 cells, checks the plumbing

Why Modal and not Helical's hosted fine-tune: Helical keeps the weights and has no
predict call, so its model can be embedded but never asked for its predictions.
Here the same recipe runs with the open-source `helical` package and the classifier
head is kept, so we get per-cell probabilities directly.

Same settings as the hosted run: gf-12L-40M-i2048, 1 epoch, top 2 of 12 layers
trainable, AdamW lr 1e-4, constant schedule, seed 42. One difference: the package
supports one head, so this trains `condition` only (the hosted run also trained
`label`).

Inputs come from src/data_build/helical_finetune_subset.py (Discovery = train,
Replication = validation). Writes outputs/modal/geneformer_condition.npz with
validation logits, fine-tuned embeddings, and zero-shot embeddings (no training
on this data) from the base model and from the CZI CELLxGENE variant, which was
multi-task tuned on cell type, tissue and disease across CELLxGENE. The fine-tuned
weights are saved to the `helical-model-cache` volume at CKPT, where
src/models/modal_geneformer_deletion.py picks them up.
"""
from __future__ import annotations
import io
import pathlib
import modal

R = pathlib.Path(__file__).resolve().parent.parent.parent
MODEL = "gf-12L-40M-i2048"
ZERO_SHOT = {"base": MODEL, "czi": "gf-12L-40M-i2048-CZI-CellxGene"}  # embedded with no training
N_LAYERS = 12
TRAINABLE = 2
CLASSES = ["Healthy", "CD_inflamed"]
CKPT = "/cache/finetuned/geneformer_condition{}.pt"  # on the volume; "_smoke" suffix for smoke runs

image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install("helical==3.1.9")
    .env({"CACHE_DIR_HELICAL_PREFIX": "/cache", "HF_HOME": "/cache/hf"})  # model weights persist across runs
    .add_local_dir(R / "data/helical", "/data", ignore=["*.npy"])
)
app = modal.App("ibd-geneformer-condition", image=image)
cache = modal.Volume.from_name("helical-model-cache", create_if_missing=True)


@app.function(gpu="H100", timeout=3 * 3600, volumes={"/cache": cache})
def run(smoke: bool = False) -> bytes:
    import numpy as np
    import torch
    import anndata as ad
    from helical.models.geneformer import Geneformer, GeneformerConfig, GeneformerFineTuningModel

    torch.manual_seed(42)
    np.random.seed(42)
    import pandas as pd
    tr, va = ad.read_h5ad("/data/ibdverse_focus_train.h5ad"), ad.read_h5ad("/data/ibdverse_focus_val.h5ad")
    if smoke:
        tr, va = tr[:: tr.n_obs // 100][:100].copy(), va[:: va.n_obs // 100][:100].copy()
    for a in (tr, va):  # helical's gene-collapsing step fails on pandas string-dtype indices
        a.obs.index = pd.Index(a.obs_names.tolist(), dtype=object)
        a.var.index = pd.Index(a.var_names.tolist(), dtype=object)
    cfg = GeneformerConfig(model_name=MODEL, batch_size=16, device="cuda")

    ft = GeneformerFineTuningModel(cfg, fine_tuning_head="classification", output_size=len(CLASSES))
    dtr = ft.process_data(tr, gene_names="ensembl_id")
    dva = ft.process_data(va, gene_names="ensembl_id")
    assert len(dtr) == tr.n_obs and len(dva) == va.n_obs, "tokenizer dropped cells; row order would break"
    dtr = dtr.add_column("condition", [CLASSES.index(c) for c in tr.obs["condition"]])
    dva = dva.add_column("condition", [CLASSES.index(c) for c in va.obs["condition"]])

    zero = {}
    for key, name in ZERO_SHOT.items():  # both models share the V1 vocabulary, so one tokenisation serves all
        m = Geneformer(GeneformerConfig(model_name=name, batch_size=16, device="cuda"))
        zero[f"emb_{key}_train"], zero[f"emb_{key}_val"] = m.get_embeddings(dtr), m.get_embeddings(dva)
        del m
        torch.cuda.empty_cache()

    ft.train(train_dataset=dtr, label="condition", epochs=1, freeze_layers=N_LAYERS - TRAINABLE,
             optimizer_params={"lr": 1e-4, "weight_decay": 0.01}, validation_dataset=dva)
    ckpt = pathlib.Path(CKPT.format("_smoke" if smoke else ""))
    ckpt.parent.mkdir(parents=True, exist_ok=True)
    torch.save(ft.state_dict(), ckpt)
    cache.commit()
    logits = ft.get_outputs(dva)
    emb_ft_tr, emb_ft_va = ft.get_embeddings(dtr), ft.get_embeddings(dva)

    buf = io.BytesIO()
    np.savez_compressed(buf, val_logits=np.asarray(logits, dtype=np.float32),
                        val_obs_names=np.asarray(va.obs_names, dtype=str), train_obs_names=np.asarray(tr.obs_names, dtype=str),
                        **zero,
                        emb_ft_train=emb_ft_tr, emb_ft_val=emb_ft_va, classes=np.asarray(CLASSES))
    return buf.getvalue()


@app.local_entrypoint()
def main(smoke: bool = False) -> None:
    out = R / "outputs/modal" / ("geneformer_condition_smoke.npz" if smoke else "geneformer_condition.npz")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(run.remote(smoke))
    print(f"wrote {out}")
