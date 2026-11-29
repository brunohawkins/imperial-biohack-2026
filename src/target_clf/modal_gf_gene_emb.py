"""Contextual Geneformer gene embeddings from the IBDverse focus cells, on Modal.

    modal run src/target_clf/modal_gf_gene_emb.py --smoke     # 200 cells
    modal run src/target_clf/modal_gf_gene_emb.py             # all train + val focus cells

For every gene token, the hidden state at the second-to-last layer (Geneformer's default
embedding layer) is summed over the cells that express it, separately for Healthy and
CD_inflamed cells. The pretrained model is used, not the condition-tuned one, so the embedding
carries no label information. Downstream (features.py):
  * gene embedding = mean over all cells -> cosine similarity to the training-fold positives
  * context shift  = 1 - cos(mean in Healthy cells, mean in CD_inflamed cells)

Writes outputs/target_clf/gf_gene_emb[_smoke].npz: gene_id, sum_healthy, sum_inflamed,
n_healthy, n_inflamed (float32 sums, so means are sum / n).
"""
from __future__ import annotations
import io
import pathlib
import modal

R = pathlib.Path(__file__).resolve().parent.parent.parent
MODEL = "gf-12L-40M-i2048"

image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install("helical==3.1.9")
    .env({"CACHE_DIR_HELICAL_PREFIX": "/cache", "HF_HOME": "/cache/hf"})
    .add_local_dir(R / "data/helical", "/data", ignore=["*.npy"])
)
app = modal.App("ibd-target-clf-gene-emb", image=image)
cache = modal.Volume.from_name("helical-model-cache", create_if_missing=True)


@app.function(gpu="H100", timeout=2 * 3600, volumes={"/cache": cache})
def run(smoke: bool = False, batch_size: int = 64) -> bytes:
    import numpy as np
    import pandas as pd
    import torch
    import anndata as ad
    from helical.models.geneformer import Geneformer, GeneformerConfig

    a = ad.concat([ad.read_h5ad("/data/ibdverse_focus_train.h5ad"), ad.read_h5ad("/data/ibdverse_focus_val.h5ad")],
                  merge="first")
    if smoke:
        a = a[:: a.n_obs // 200][:200].copy()
    a.obs.index = pd.Index(a.obs_names.tolist(), dtype=object)
    a.var.index = pd.Index(a.var_names.tolist(), dtype=object)
    gf = Geneformer(GeneformerConfig(model_name=MODEL, batch_size=batch_size, device="cuda"))
    ds = gf.process_data(a, gene_names="ensembl_id")
    assert len(ds) == a.n_obs, "tokenizer dropped cells"
    inflamed = (a.obs["condition"] == "CD_inflamed").to_numpy()
    seqs = [np.asarray(s, dtype=np.int64) for s in ds["input_ids"]]
    model = gf.model.eval()
    pad = gf.tk.gene_token_dict.get("<pad>", 0)
    n_tok = len(gf.tk.gene_token_dict)
    dim = model.config.hidden_size
    S = torch.zeros(2, n_tok, dim, device="cuda", dtype=torch.float64)
    N = torch.zeros(2, n_tok, device="cuda", dtype=torch.float64)
    order = np.argsort([len(s) for s in seqs])
    for i in range(0, len(order), batch_size):
        ix = order[i:i + batch_size]
        L = max(len(seqs[j]) for j in ix)
        ids = torch.full((len(ix), L), pad, dtype=torch.long)
        for r, j in enumerate(ix):
            ids[r, :len(seqs[j])] = torch.as_tensor(seqs[j])
        ids = ids.cuda()
        mask = (ids != pad).long()
        with torch.no_grad(), torch.autocast("cuda", dtype=torch.float16):
            h = model(input_ids=ids, attention_mask=mask, output_hidden_states=True).hidden_states[-2].double()
        grp = torch.as_tensor(inflamed[ix].astype(np.int64), device="cuda")[:, None].expand_as(ids)
        m = mask.bool()
        flat = grp[m] * n_tok + ids[m]
        S.view(-1, dim).index_add_(0, flat, h[m])
        N.view(-1).index_add_(0, flat, torch.ones_like(flat, dtype=torch.float64))
    tok2gene = {v: k for k, v in gf.tk.gene_token_dict.items()}
    keep = np.flatnonzero((N.sum(0) > 0).cpu().numpy())
    keep = np.array([t for t in keep if not str(tok2gene.get(t, "<")).startswith("<")])
    buf = io.BytesIO()
    np.savez_compressed(buf, gene_id=np.array([tok2gene[t] for t in keep]),
                        sum_healthy=S[0, keep].float().cpu().numpy(), sum_inflamed=S[1, keep].float().cpu().numpy(),
                        n_healthy=N[0, keep].cpu().numpy(), n_inflamed=N[1, keep].cpu().numpy())
    print(f"{len(seqs)} cells ({inflamed.sum()} inflamed), {len(keep)} genes with embeddings")
    return buf.getvalue()


@app.local_entrypoint()
def main(smoke: bool = False) -> None:
    out = R / "outputs/target_clf" / f"gf_gene_emb{'_smoke' if smoke else ''}.npz"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(run.remote(smoke))
    print(f"wrote {out}")
