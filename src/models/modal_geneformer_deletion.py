"""In-silico gene deletion against the fine-tuned Geneformer Healthy-vs-CD_inflamed classifier.

    modal run src/models/modal_geneformer_condition.py --smoke        # once: trains + saves the smoke checkpoint
    modal run src/models/modal_geneformer_deletion.py --smoke         # 20 genes + 20 null genes, plumbing check
    modal run src/models/modal_geneformer_deletion.py                 # full screen (needs the full checkpoint)
    modal run src/models/modal_geneformer_deletion.py --genes my_genes.txt --cells-per-label 100
    python src/models/rank_deletion.py                                # turn the raw output into rankings

What it measures: for each gene, take held-out (Replication-donor) CD_inflamed cells that
the classifier already calls inflamed and that express the gene, delete the gene's token
from the rank-value encoding (everything below moves up one rank, which is a knockout in
Geneformer's input space), and re-run the classifier head. The response is the change in
P(CD_inflamed). Nothing is scored here; rank_deletion.py turns the per-cell table into
rankings against an expression-matched null.

Why a null: the shift from deleting a token scales with how high the token sits in the
cell's ranking (docs/reading_pack.md, Kendiukhov 2026), so a raw ranking is mostly an
expression ranking. Alongside the candidates, n_null random genes are deleted in the same
cells, sampled evenly across detection-rate bins so every candidate has comparable nulls.

Steps on Modal:
1. prepare: tokenise CD_inflamed validation cells once, score them, keep those with
   P(CD_inflamed) >= min_p, record each gene's detection rate and mean rank position, pick
   null genes, and save to the volume.
2. perturb: genes are split into chunks and mapped across GPU containers.

Writes outputs/modal/geneformer_deletion[_smoke].parquet, one row per (gene, cell):
gene_id, cell, individual_id, label, pos (rank position / length), logodds_orig, logodds_del,
and outputs/modal/geneformer_deletion_genes[_smoke].parquet with per-gene covariates.
"""
from __future__ import annotations
import io
import pathlib
import modal

R = pathlib.Path(__file__).resolve().parent.parent.parent
MODEL = "gf-12L-40M-i2048"
CLASSES = ["Healthy", "CD_inflamed"]
CKPT = "/cache/finetuned/geneformer_condition{}.pt"  # written by modal_geneformer_condition.py
WORK = "/cache/isp/geneformer{}"
MIN_CELLS = 20  # a gene must be expressed in this many eligible cells to be screened
NULL_BINS = 10

image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install("helical==3.1.9")
    .env({"CACHE_DIR_HELICAL_PREFIX": "/cache", "HF_HOME": "/cache/hf"})
    .add_local_dir(R / "data/helical", "/data", ignore=["*.npy", "*train*"])
)
app = modal.App("ibd-geneformer-deletion", image=image)
cache = modal.Volume.from_name("helical-model-cache", create_if_missing=True)


def load_model(smoke: bool, batch_size: int):
    import torch
    from helical.models.geneformer import GeneformerConfig, GeneformerFineTuningModel
    path = pathlib.Path(CKPT.format("_smoke" if smoke else ""))
    if not path.exists():
        raise FileNotFoundError(f"{path} missing: run modal_geneformer_condition.py{' --smoke' if smoke else ''} first")
    ft = GeneformerFineTuningModel(GeneformerConfig(model_name=MODEL, batch_size=batch_size, device="cuda"),
                                   fine_tuning_head="classification", output_size=len(CLASSES))
    ft.load_state_dict(torch.load(path, map_location="cuda"))
    ft.to("cuda")
    ft.model.eval()  # helical overrides nn.Module.train, so ft.eval() would start training
    ft.fine_tuning_head.eval()
    return ft


def logodds(ft, seqs: list, batch_size: int, amp: bool):
    """log P(CD_inflamed)/P(Healthy) per sequence; sorted by length to keep padding low."""
    import numpy as np
    import torch
    out = np.empty(len(seqs), np.float32)
    order = np.argsort([len(s) for s in seqs], kind="stable")
    for i in range(0, len(order), batch_size):
        ix = order[i:i + batch_size]
        lens = torch.tensor([len(seqs[j]) for j in ix])
        ids = torch.full((len(ix), int(lens.max())), ft.pad_token_id, dtype=torch.long)
        for r, j in enumerate(ix):
            ids[r, :len(seqs[j])] = torch.as_tensor(seqs[j], dtype=torch.long)
        mask = (torch.arange(ids.shape[1])[None] < lens[:, None]).long()
        with torch.no_grad(), torch.autocast("cuda", dtype=torch.float16, enabled=amp):
            z = ft._forward(ids.cuda(), mask.cuda(), lens.cuda()).float()  # _forward edits lens in place
        out[ix] = (z[:, 1] - z[:, 0]).cpu().numpy()
    return out


@app.function(gpu="H100", timeout=2 * 3600, volumes={"/cache": cache})
def prepare(smoke: bool, candidates: list[str], n_null: int, min_p: float, batch_size: int, amp: bool) -> dict:
    import numpy as np
    import pandas as pd
    import anndata as ad
    ft = load_model(smoke, batch_size)
    va = ad.read_h5ad("/data/ibdverse_focus_val.h5ad")
    if smoke:
        va = va[:: va.n_obs // 400][:400]
    va = va[va.obs["condition"] == "CD_inflamed"].copy()
    va.obs.index = pd.Index(va.obs_names.tolist(), dtype=object)
    va.var.index = pd.Index(va.var_names.tolist(), dtype=object)
    ds = ft.process_data(va, gene_names="ensembl_id")
    assert len(ds) == va.n_obs, "tokenizer dropped cells; row order would break"
    seqs = [np.asarray(s, dtype=np.int32) for s in ds["input_ids"]]
    lo = logodds(ft, seqs, batch_size, amp)
    keep = np.flatnonzero(1 / (1 + np.exp(-lo)) >= min_p)
    print(f"{len(keep)}/{len(seqs)} CD_inflamed cells called inflamed at p >= {min_p}")
    seqs, lo, obs = [seqs[i] for i in keep], lo[keep], va.obs.iloc[keep]

    tok = np.concatenate(seqs)
    pos = np.concatenate([np.arange(len(s)) / len(s) for s in seqs])
    n_tok = len(ft.tk.gene_token_dict)
    det = np.bincount(tok, minlength=n_tok)  # a token appears at most once per cell
    mean_pos = np.bincount(tok, weights=pos, minlength=n_tok) / np.maximum(det, 1)
    g2t = ft.tk.gene_token_dict
    sym = dict(zip(va.var["ensembl_id"], va.var["gene_symbol"]))
    special = {v for k, v in g2t.items() if k.startswith("<")}
    ok = lambda g: g in g2t and g2t[g] not in special and det[g2t[g]] >= MIN_CELLS
    cand = [g for g in dict.fromkeys(candidates) if ok(g)]
    print(f"{len(cand)}/{len(set(candidates))} candidates are in the vocabulary and expressed in >= {MIN_CELLS} cells")

    taken = set(cand)
    pool = np.array([g for g in g2t if ok(g) and g not in taken])
    rng = np.random.default_rng(0)
    bins = pd.qcut(det[[g2t[g] for g in pool]], NULL_BINS, labels=False, duplicates="drop")
    null = [str(g) for b in np.unique(bins) for g in rng.choice(pool[bins == b], min((bins == b).sum(), -(-n_null // NULL_BINS)), replace=False)]

    genes = pd.DataFrame({"gene_id": cand + null, "kind": ["candidate"] * len(cand) + ["null"] * len(null)})
    genes["symbol"] = genes["gene_id"].map(sym)
    genes["token"] = genes["gene_id"].map(g2t)
    genes["n_cells_expr"] = det[genes["token"]]
    genes["detection"] = genes["n_cells_expr"] / len(seqs)
    genes["mean_pos"] = mean_pos[genes["token"]]

    w = pathlib.Path(WORK.format("_smoke" if smoke else ""))
    w.mkdir(parents=True, exist_ok=True)
    np.savez(w / "cells.npz", tok=tok, offsets=np.cumsum([0] + [len(s) for s in seqs]), logodds=lo,
             cell=np.asarray(obs.index, dtype=str), donor=obs["individual_id"].astype(str).to_numpy(),
             label=obs["label"].astype(str).to_numpy())
    genes.to_parquet(w / "genes.parquet")
    cache.commit()
    return {"n_cells": len(seqs), "genes": genes.to_dict("list")}


@app.function(gpu="H100", timeout=3 * 3600, volumes={"/cache": cache})
def perturb(smoke: bool, genes: list[tuple[str, int]], cells_per_label: int, batch_size: int, amp: bool) -> bytes:
    import numpy as np
    import pandas as pd
    cache.reload()
    z = np.load(pathlib.Path(WORK.format("_smoke" if smoke else "")) / "cells.npz")
    tok, off, lo0, cell, donor, label = (z[k] for k in ["tok", "offsets", "logodds", "cell", "donor", "label"])
    ft = load_model(smoke, batch_size)
    rng = np.random.default_rng(0)
    jobs, seqs = [], []
    for gene_id, t in genes:
        hit = np.flatnonzero(tok == t)
        ci = np.searchsorted(off, hit, side="right") - 1
        sel = [rng.permutation(np.flatnonzero(label[ci] == lab))[:cells_per_label] for lab in np.unique(label[ci])]
        for k in np.concatenate(sel):
            c, j = ci[k], hit[k] - off[ci[k]]
            s = tok[off[c]:off[c + 1]]
            seqs.append(np.delete(s, j))
            jobs.append((gene_id, c, j / len(s)))
    lo1 = logodds(ft, seqs, batch_size, amp)
    gid, c, p = zip(*jobs)
    c = np.asarray(c)
    df = pd.DataFrame({"gene_id": gid, "cell": cell[c], "individual_id": donor[c], "label": label[c],
                       "pos": np.asarray(p, np.float32), "logodds_orig": lo0[c], "logodds_del": lo1})
    buf = io.BytesIO()
    df.to_parquet(buf)
    return buf.getvalue()


def default_candidates(smoke: bool) -> list[str]:
    """v1 top 100, then the composite_v0 ranking, as Ensembl IDs."""
    import pandas as pd
    ev = pd.read_csv(R / "results/gene_evidence.csv", usecols=["gene_id", "excluded", "composite_v0"])
    v1 = pd.read_csv(R / "results/v1/ranking_v1_top100.csv", usecols=["gene_id"])["gene_id"].tolist()
    v0 = ev[~ev["excluded"].fillna(False).astype(bool)].sort_values("composite_v0", ascending=False)["gene_id"].tolist()
    return list(dict.fromkeys(v1 + v0))[: 20 if smoke else 1000]


def read_genes(path: str) -> list[str]:
    """One gene per line, Ensembl IDs or HGNC symbols (mapped via results/gene_evidence.csv)."""
    import pandas as pd
    names = [l.split(",")[0].strip() for l in pathlib.Path(path).read_text().splitlines() if l.strip()]
    ev = pd.read_csv(R / "results/gene_evidence.csv", usecols=["gene_id", "symbol"])
    s2e = dict(zip(ev["symbol"], ev["gene_id"]))
    out = [n if n.startswith("ENSG") else s2e.get(n) for n in names]
    if missing := [n for n, o in zip(names, out) if o is None]:
        print(f"no Ensembl ID for {len(missing)} symbols: {missing[:10]}")
    return [o for o in out if o]


@app.local_entrypoint()
def main(smoke: bool = False, genes: str = "", n_candidates: int = 0, n_null: int = 300,
         cells_per_label: int = 50, min_p: float = 0.5, chunk: int = 100, batch_size: int = 128, fp32: bool = False) -> None:
    import pandas as pd
    cand = read_genes(genes) if genes else default_candidates(smoke)
    cand = cand[:n_candidates] if n_candidates else cand
    n_null = 20 if smoke else n_null
    info = prepare.remote(smoke, cand, n_null, min_p, batch_size, not fp32)
    g = pd.DataFrame(info["genes"])
    todo = list(zip(g["gene_id"], g["token"].astype(int)))
    chunks = [todo[i:i + chunk] for i in range(0, len(todo), chunk)]
    print(f"{info['n_cells']} eligible cells; deleting {len(todo)} genes "
          f"({(g['kind'] == 'null').sum()} null) in {len(chunks)} chunks")
    parts = perturb.starmap([(smoke, c, cells_per_label, batch_size, not fp32) for c in chunks])
    df = pd.concat([pd.read_parquet(io.BytesIO(b)) for b in parts], ignore_index=True)
    sfx = "_smoke" if smoke else ""
    out = R / "outputs/modal" / f"geneformer_deletion{sfx}.parquet"
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out)
    g.drop(columns="token").to_parquet(out.with_name(f"geneformer_deletion_genes{sfx}.parquet"))
    print(f"wrote {out} ({len(df)} perturbed cells)\nnext: python src/models/rank_deletion.py{' --smoke' if smoke else ''}")
