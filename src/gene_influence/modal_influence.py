"""Gene -> gene influence in Geneformer's contextual embeddings, by token deletion, on Modal.

    python src/gene_influence/build_cells.py && python src/gene_influence/sets.py      # inputs
    modal run src/gene_influence/modal_influence.py --smoke                           # 40 genes, plumbing + noise floor
    modal run --detach src/gene_influence/modal_influence.py                          # full screen
    modal volume get helical-model-cache influence/influence.npz outputs/gene_influence/influence.npz
    modal volume get helical-model-cache influence/baseline.npz outputs/gene_influence/baseline.npz

Cells: data/helical/influence/ibdverse_influence_cells.h5ad (CD_inflamed, Replication donors,
4 resident focus types, <= 150 cells per donor x type).

Models: the fine-tuned Healthy-vs-CD_inflamed Geneformer (modal_geneformer_condition.py: top 2
layers and the embeddings were trainable) and the zero-shot base model it started from
(gf-12L-40M-i2048). Layers: final (hidden_states[12]) and middle (hidden_states[6]).

What is measured: for a deleted gene X and every other gene Y in the same cell,
1 - cos(h_Y with X present, h_Y with X's token removed). Removing the token moves every gene
below X up one rank, which is a knockout in Geneformer's input space (the same perturbation as
modal_geneformer_deletion.py). Per X, up to K cells per donor x cell type that contain X are
used. Influence is averaged over cells within donor x cell type, then over donors, separately
per cell type and pooled over the 4 types (cells within donor, then donors).

Deleted (and tracked) genes: every gene in results/gene_influence/gene_sets.json that is
tokenised in >= MIN_CELLS cells from >= MIN_DONORS donors, plus N_CTRL control genes drawn from
the remaining tokenised genes, stratified on detection x mean rank position.

Baselines: one unperturbed pass per cell is cached in prepare() as per-cell mean embeddings and
per gene x cell type mean contextual embeddings (baseline.npz). The token-level baseline that each
deletion is compared with is recomputed in the same batch as that cell's deletions (it would be
~70 GB to store for all cells, and one extra pass per cell per chunk is cheaper than reading it).

Writes influence/influence.npz on the volume:
  gene_id, kind, det, n_donors_expr, mean_pos         per deleted/tracked gene (X and Y share the index)
  layers                                              ["ft_final", "ft_mid", "zs_final", "zs_mid"]
  I_ct    float16 (X, 4 types, Y, 4 layers)           donor-averaged influence (NaN = never co-occurred)
  I_pool  float16 (X, Y, 4 layers)
  nd_ct   uint8 (X, 4, Y), nd_pool uint8 (X, Y)        donors contributing
  below   float16 (X, Y)                              share of (X, Y) cell pairs with Y ranked below X
  ncell   int16 (X, donors, 4)                        cells deleted per donor x type
"""
from __future__ import annotations
import io
import json
import pathlib
import modal

R = pathlib.Path(__file__).resolve().parent.parent.parent
MODEL = "gf-12L-40M-i2048"
CKPT = "/cache/finetuned/geneformer_condition.pt"
WORK = "/cache/influence{}"
TYPES = ["Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+"]
LAYERS = ["ft_final", "ft_mid", "zs_final", "zs_mid"]
HID = {"final": 12, "mid": 6}
MIN_CELLS, MIN_DONORS = 50, 5
N_CTRL = 600

image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install("helical==3.1.9")
    .env({"CACHE_DIR_HELICAL_PREFIX": "/cache", "HF_HOME": "/cache/hf"})
    .add_local_file(R / "data/helical/influence/ibdverse_influence_cells.h5ad", "/data/cells.h5ad")
)
app = modal.App("ibd-gene-influence", image=image)
cache = modal.Volume.from_name("helical-model-cache", create_if_missing=True)


def load_models():
    """(fine-tuned BertModel, zero-shot BertModel, tokenizer gene dict, pad id)."""
    import torch
    from helical.models.geneformer import Geneformer, GeneformerConfig, GeneformerFineTuningModel
    cfg = GeneformerConfig(model_name=MODEL, batch_size=16, device="cuda")
    ft = GeneformerFineTuningModel(cfg, fine_tuning_head="classification", output_size=2)
    ft.load_state_dict(torch.load(CKPT, map_location="cuda"))
    zs = Geneformer(cfg)
    m_ft, m_zs = ft.model.bert.to("cuda").eval(), zs.model.bert.to("cuda").eval()
    return m_ft, m_zs, zs, ft.pad_token_id


def param_diff(m_ft, m_zs) -> dict:
    """Which parameter groups the fine-tune changed (max abs difference per top-level block)."""
    import collections
    zs = dict(m_zs.named_parameters())
    out = collections.defaultdict(float)
    for n, p in m_ft.named_parameters():
        key = ".".join(n.split(".")[:3]) if n.startswith("encoder") else n.split(".")[0]
        out[key] = max(out[key], (p.detach() - zs[n].detach()).abs().max().item())
    return dict(out)


def hidden(model, ids, mask, amp: bool):
    """{final, mid} hidden states, (B, L, D) each."""
    import torch
    with torch.no_grad(), torch.autocast("cuda", dtype=torch.float16, enabled=amp):
        hs = model(input_ids=ids, attention_mask=mask, output_hidden_states=True).hidden_states
    return {k: hs[i] for k, i in HID.items()}


def pad_batch(seqs, pad):
    import torch
    lens = torch.tensor([len(s) for s in seqs])
    ids = torch.full((len(seqs), int(lens.max())), pad, dtype=torch.long)
    for r, s in enumerate(seqs):
        ids[r, :len(s)] = torch.as_tensor(s, dtype=torch.long)
    mask = (torch.arange(ids.shape[1])[None] < lens[:, None]).long()
    return ids.cuda(), mask.cuda(), lens.cuda()


@app.function(gpu="H100", timeout=2 * 3600, volumes={"/cache": cache})
def prepare(smoke: bool, sets: dict, k_cells: int, n_ctrl: int, amp: bool) -> dict:
    import numpy as np
    import pandas as pd
    import torch
    import anndata as ad
    a = ad.read_h5ad("/data/cells.h5ad")
    a.obs.index = pd.Index(a.obs_names.tolist(), dtype=object)
    a.var.index = pd.Index(a.var_names.tolist(), dtype=object)
    m_ft, m_zs, gf, pad = load_models()
    diff = param_diff(m_ft, m_zs)
    print("max |fine-tuned - zero-shot| per block:", {k: f"{v:.2e}" for k, v in diff.items()})
    ds = gf.process_data(a, gene_names="ensembl_id")
    assert len(ds) == a.n_obs, "tokenizer dropped cells"
    seqs = [np.asarray(s, dtype=np.int32) for s in ds["input_ids"]]
    donors = sorted(a.obs["individual_id"].astype(str).unique())
    donor = a.obs["individual_id"].astype(str).map({d: i for i, d in enumerate(donors)}).to_numpy()
    ct = a.obs["label"].astype(str).map({t: i for i, t in enumerate(TYPES)}).to_numpy()
    assert not np.isnan(ct.astype(float)).any()

    tok = np.concatenate(seqs)
    off = np.cumsum([0] + [len(s) for s in seqs])
    cell_of = np.repeat(np.arange(len(seqs)), np.diff(off))
    pos = np.concatenate([np.arange(len(s)) / len(s) for s in seqs])
    g2t = gf.tk.gene_token_dict
    t2g = {v: k for k, v in g2t.items()}
    n_tok = len(g2t)
    det = np.bincount(tok, minlength=n_tok)
    mean_pos = np.bincount(tok, weights=pos, minlength=n_tok) / np.maximum(det, 1)
    ndon = np.zeros(n_tok, int)
    for d in range(len(donors)):
        ndon += np.bincount(np.unique(tok[donor[cell_of] == d]), minlength=n_tok) > 0
    special = {v for k, v in g2t.items() if k.startswith("<")}
    ok = lambda g: g in g2t and g2t[g] not in special and det[g2t[g]] >= MIN_CELLS and ndon[g2t[g]] >= MIN_DONORS

    listed = list(dict.fromkeys(g for v in sets.values() for g in v))
    tfs = [k[3:] for k in sets if k.startswith("tf/")]
    sel = [g for g in listed if ok(g)]
    if smoke:  # a handful of known regulators, programme genes and nulls
        keep = {"ENSG00000115415", "ENSG00000173039", "ENSG00000232810", "ENSG00000125538", "ENSG00000099985"}
        prog = [g for k, v in sets.items() if k.startswith("program/") for g in v if ok(g)][:20]
        sel = list(dict.fromkeys([g for g in sel if g in keep] + prog + [g for g in sets["tf/ENSG00000115415"] if ok(g)][:10]))
    taken = set(listed)
    pool = np.array([t2g[t] for t in np.flatnonzero(det >= MIN_CELLS) if t not in special and ok(t2g[t]) and t2g[t] not in taken])
    n_ctrl = 10 if smoke else n_ctrl
    pt = np.array([g2t[g] for g in pool])
    sel_t = np.array([g2t[g] for g in sel])
    edges = np.quantile(np.log10(det[sel_t]), np.linspace(0, 1, 11)[1:-1])
    pedges = np.quantile(mean_pos[sel_t], [1 / 3, 2 / 3])
    b_pool = np.digitize(np.log10(det[pt]), edges) * 3 + np.digitize(mean_pos[pt], pedges)
    rng = np.random.default_rng(0)
    ctrl = [str(g) for b in np.unique(b_pool) for g in rng.choice(pool[b_pool == b], min((b_pool == b).sum(), -(-n_ctrl // 30)), replace=False)]
    genes = pd.DataFrame({"gene_id": sel + ctrl, "is_control": [False] * len(sel) + [True] * len(ctrl)})
    for k, v in sets.items():
        if not k.startswith(("tf/", "ligand/", "program/")):
            genes[f"in_{k}"] = genes.gene_id.isin(set(v))
    genes["in_program"] = genes.gene_id.isin({g for k, v in sets.items() if k.startswith("program/") for g in v})
    genes["is_tf"] = genes.gene_id.isin(tfs)
    genes["token"] = genes.gene_id.map(g2t).astype(int)
    genes["det"], genes["n_donors_expr"], genes["mean_pos"] = det[genes.token], ndon[genes.token], mean_pos[genes.token]

    # jobs: (x index, cell, position); <= k_cells cells per donor x type containing X
    xi_of_tok = np.full(n_tok, -1)
    xi_of_tok[genes.token.to_numpy()] = np.arange(len(genes))
    hit = np.flatnonzero(xi_of_tok[tok] >= 0)
    xi, ci = xi_of_tok[tok[hit]], cell_of[hit]
    key = (xi * len(donors) + donor[ci]) * len(TYPES) + ct[ci]
    order = np.lexsort((rng.random(len(hit)), key))
    k_sorted = key[order]
    first = np.r_[0, np.flatnonzero(np.diff(k_sorted)) + 1]
    rank_in = np.arange(len(order)) - np.repeat(first, np.diff(np.r_[first, len(order)]))
    jsel = order[rank_in < k_cells]
    jobs = np.stack([xi[jsel], ci[jsel], hit[jsel] - off[ci[jsel]]], 1).astype(np.int32)
    jobs = jobs[np.lexsort((jobs[:, 1], jobs[:, 0]))]
    print(f"{len(seqs)} cells, mean length {np.mean([len(s) for s in seqs]):.0f}; {len(genes)} genes deleted "
          f"({len(ctrl)} controls, {genes.is_tf.sum()} TFs, {genes.in_program.sum()} programme); {len(jobs)} deletions per model")

    # baseline cache: per-cell mean embedding and per gene x type mean contextual embedding
    D = m_zs.config.hidden_size
    nG = len(genes)
    cell_emb = {l: np.zeros((len(seqs), D), np.float32) for l in LAYERS}
    gsum = {l: torch.zeros(len(TYPES) * nG, D, device="cuda", dtype=torch.float64) for l in LAYERS}
    gn = torch.zeros(len(TYPES) * nG, device="cuda", dtype=torch.float64)
    xi_t = torch.as_tensor(xi_of_tok, device="cuda")
    o = np.argsort([len(s) for s in seqs])
    for i in range(0, len(o), 64):
        ix = o[i:i + 64]
        ids, mask, lens = pad_batch([seqs[j] for j in ix], pad)
        m = mask.bool()
        grp = torch.as_tensor(ct[ix], device="cuda")[:, None].expand_as(ids)
        x = xi_t[ids]
        sel_m = m & (x >= 0)
        flat = grp[sel_m] * nG + x[sel_m]
        gn.index_add_(0, flat, torch.ones_like(flat, dtype=torch.float64))
        for mn, model in (("ft", m_ft), ("zs", m_zs)):
            h = hidden(model, ids, mask, amp)
            for ln, hl in h.items():
                hl = hl.float()
                cell_emb[f"{mn}_{ln}"][ix] = ((hl * m[..., None]).sum(1) / lens[:, None]).cpu().numpy()
                gsum[f"{mn}_{ln}"].index_add_(0, flat, hl[sel_m].double())
    w = pathlib.Path(WORK.format("_smoke" if smoke else ""))
    w.mkdir(parents=True, exist_ok=True)
    gmean = {f"gene_{l}": (gsum[l] / gn.clamp(min=1)[:, None]).float().view(len(TYPES), nG, D).cpu().numpy().astype(np.float16) for l in LAYERS}
    np.savez(w / "baseline.npz", cell=np.asarray(a.obs_names, dtype=str), donor=np.asarray(donors)[donor], cell_type=np.asarray(TYPES)[ct],
             gene_id=genes.gene_id.to_numpy(dtype=str), gene_n=gn.view(len(TYPES), nG).cpu().numpy(), types=np.asarray(TYPES),
             **{f"cell_{l}": v for l, v in cell_emb.items()}, **gmean)
    np.savez(w / "cells.npz", tok=tok, offsets=off, donor=donor, ct=ct, donors=np.asarray(donors))
    np.save(w / "jobs.npy", jobs)
    genes.to_parquet(w / "genes.parquet")
    cache.commit()
    return {"n_genes": len(genes), "n_jobs": len(jobs), "jobs_per_x": np.bincount(jobs[:, 0], minlength=nG).tolist(),
            "param_diff": diff}


@app.function(gpu="H100", timeout=4 * 3600, volumes={"/cache": cache})
def perturb(smoke: bool, x0: int, x1: int, rows_per_batch: int, amp: bool, noise_check: bool = False) -> str:
    """Delete genes x0..x1-1 in their sampled cells; write the chunk's donor-averaged influence to the volume."""
    import time
    import numpy as np
    import pandas as pd
    import torch
    cache.reload()
    w = pathlib.Path(WORK.format("_smoke" if smoke else ""))
    with np.load(w / "cells.npz") as z:
        tok, off, donor, ct, donors = (z[k] for k in ["tok", "offsets", "donor", "ct", "donors"])
    jobs = np.load(w / "jobs.npy")
    genes = pd.read_parquet(w / "genes.parquet")
    jobs = jobs[(jobs[:, 0] >= x0) & (jobs[:, 0] < x1)]
    m_ft, m_zs, gf, pad = load_models()
    n_tok = len(gf.tk.gene_token_dict)
    nx, nY, nD, nC, nL = x1 - x0, len(genes), len(donors), len(TYPES), len(LAYERS)
    y_of_tok = torch.full((n_tok,), -1, dtype=torch.long, device="cuda")
    y_of_tok[torch.as_tensor(genes.token.to_numpy(), device="cuda")] = torch.arange(nY, device="cuda")
    S = torch.zeros(nL, nx * nD * nC * nY, device="cuda", dtype=torch.float32)
    N = torch.zeros(nx * nD * nC * nY, device="cuda", dtype=torch.float32)
    B = torch.zeros(nx * nY, device="cuda", dtype=torch.float32)
    donor_t, ct_t = torch.as_tensor(donor, device="cuda"), torch.as_tensor(ct, device="cuda")
    noise = []

    by_cell = pd.Series(np.arange(len(jobs))).groupby(jobs[:, 1]).apply(list)  # cell -> job rows
    cells = by_cell.index.to_numpy()
    cells = cells[np.argsort(np.diff(off)[cells], kind="stable")]
    t0, done = time.time(), 0
    batch: list[int] = []

    def run(batch_cells):
        nonlocal done
        seqs, brow, drow, xl, cel, jpos = [], [], [], [], [], []
        for c in batch_cells:
            s = tok[off[c]:off[c + 1]]
            b = len(seqs)
            seqs.append(s)
            if noise_check:
                seqs.append(s)  # second baseline copy in a different row: numerical noise floor
            for r in by_cell[c]:
                x, _, j = jobs[r]
                drow.append(len(seqs))
                seqs.append(np.delete(s, j))
                brow.append(b), xl.append(x - x0), cel.append(c), jpos.append(j)
        ids, mask, lens = pad_batch(seqs, pad)
        brow_t = torch.as_tensor(brow, device="cuda")
        drow = torch.as_tensor(drow, device="cuda")
        j_t = torch.as_tensor(jpos, device="cuda")[:, None]
        Ld = lens[drow]
        q = torch.arange(ids.shape[1], device="cuda")[None].expand(len(drow), -1)
        valid = q < Ld[:, None]
        bp = (q + (q >= j_t).long()).clamp(max=ids.shape[1] - 1)
        ytok = ids[drow[:, None], q]
        y = y_of_tok[ytok]
        valid &= y >= 0
        xl_t = torch.as_tensor(xl, device="cuda")[:, None].expand_as(q)
        cel_t = torch.as_tensor(cel, device="cuda")
        d_t, c_t = donor_t[cel_t][:, None].expand_as(q), ct_t[cel_t][:, None].expand_as(q)
        flat = (((xl_t * nD + d_t) * nC + c_t) * nY + y)[valid]
        N.index_add_(0, flat, torch.ones_like(flat, dtype=torch.float32))
        B.index_add_(0, (xl_t * nY + y)[valid], (q >= j_t).float()[valid])
        for mn, model in (("ft", m_ft), ("zs", m_zs)):
            h = hidden(model, ids, mask, amp)
            for ln in ("final", "mid"):
                hl = h[ln]
                hb = torch.nn.functional.normalize(hl[brow_t[:, None], bp].float(), dim=-1)
                hd = torch.nn.functional.normalize(hl[drow].float(), dim=-1)
                val = 1 - (hb * hd).sum(-1)
                S[LAYERS.index(f"{mn}_{ln}")].index_add_(0, flat, val[valid])
                if noise_check:
                    b2 = torch.as_tensor([b + 1 for b in sorted(set(brow))], device="cuda")
                    b1 = torch.as_tensor(sorted(set(brow)), device="cuda")
                    mb = mask[b1].bool()
                    nz = 1 - torch.nn.functional.cosine_similarity(hl[b1].float(), hl[b2].float(), dim=-1)
                    noise.append((f"{mn}_{ln}", nz[mb].mean().item(), val[valid].mean().item()))
        done += len(drow)

    rows = 0
    for c in cells:
        n = 1 + len(by_cell[c]) + int(noise_check)
        if batch and rows + n > rows_per_batch:
            run(batch)
            batch, rows = [], 0
        batch.append(c)
        rows += n
    if batch:
        run(batch)
    el = time.time() - t0
    print(f"chunk {x0}-{x1}: {done} deletions x 2 models in {el:.0f}s ({done / max(el, 1e-9):.0f}/s)")

    S, N = S.view(nL, nx, nD, nC, nY), N.view(nx, nD, nC, nY)
    has = N > 0
    mean_dc = torch.where(has, S / N.clamp(min=1), torch.zeros_like(S))
    nd_ct = has.sum(1)                                                            # (nx, nC, nY)
    I_ct = mean_dc.sum(2) / nd_ct.clamp(min=1)                                    # (nL, nx, nC, nY)
    I_ct = torch.where(nd_ct > 0, I_ct, torch.full_like(I_ct, float("nan")))
    Sd, Nd = S.sum(3), N.sum(2)                                                   # (nL, nx, nD, nY), (nx, nD, nY)
    hd_ = Nd > 0
    nd_pool = hd_.sum(1)
    I_pool = torch.where(hd_, Sd / Nd.clamp(min=1), torch.zeros_like(Sd)).sum(2) / nd_pool.clamp(min=1)
    I_pool = torch.where(nd_pool > 0, I_pool, torch.full_like(I_pool, float("nan")))
    pairs = N.sum((1, 2))
    below = torch.where(pairs > 0, B.view(nx, nY) / pairs.clamp(min=1), torch.full_like(pairs, float("nan")))
    ncell = np.zeros((nx, nD, nC), np.int16)
    np.add.at(ncell, (jobs[:, 0] - x0, donor[jobs[:, 1]], ct[jobs[:, 1]]), 1)
    f16 = lambda t: t.cpu().numpy().astype(np.float16)
    path = w / "chunks" / f"chunk_{x0:05d}.npz"
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, x0=x0, x1=x1, I_ct=f16(I_ct.permute(1, 2, 3, 0)), I_pool=f16(I_pool.permute(1, 2, 0)),
             nd_ct=nd_ct.cpu().numpy().astype(np.uint8), nd_pool=nd_pool.cpu().numpy().astype(np.uint8),
             below=f16(below), ncell=ncell, seconds=el, n_del=done,
             noise=np.array([(a, b, c) for a, b, c in noise], dtype=object) if noise else np.array([]))
    cache.commit()
    if noise:
        import collections
        agg = collections.defaultdict(list)
        for l, nz, v in noise:
            agg[l].append((nz, v))
        for l, v in agg.items():
            print(f"  {l}: noise floor 1-cos {np.mean([a for a, _ in v]):.2e}  vs mean deletion effect {np.mean([b for _, b in v]):.2e}")
    return str(path)


@app.function(timeout=24 * 3600, volumes={"/cache": cache}, memory=32768)
def screen(smoke: bool, sets: dict, k_cells: int, n_ctrl: int, jobs_per_chunk: int, max_x_per_chunk: int,
           rows_per_batch: int, amp: bool) -> dict:
    import numpy as np
    import pandas as pd
    info = prepare.remote(smoke, sets, k_cells, n_ctrl, amp)
    jpx = np.asarray(info["jobs_per_x"])
    bounds, start, acc = [], 0, 0
    for i, n in enumerate(jpx):
        acc += n
        if acc >= jobs_per_chunk or i + 1 - start >= max_x_per_chunk:
            bounds.append((start, i + 1))
            start, acc = i + 1, 0
    if start < len(jpx):
        bounds.append((start, len(jpx)))
    print(f"{info['n_genes']} genes, {info['n_jobs']} deletions per model, {len(bounds)} chunks")
    paths = list(perturb.starmap([(smoke, a, b, rows_per_batch, amp, smoke) for a, b in bounds]))
    cache.reload()
    w = pathlib.Path(WORK.format("_smoke" if smoke else ""))
    genes = pd.read_parquet(w / "genes.parquet")
    nG = len(genes)
    nD = int(np.load(w / "cells.npz")["donors"].shape[0])
    out = {"I_ct": np.full((nG, len(TYPES), nG, len(LAYERS)), np.nan, np.float16),
           "I_pool": np.full((nG, nG, len(LAYERS)), np.nan, np.float16),
           "nd_ct": np.zeros((nG, len(TYPES), nG), np.uint8), "nd_pool": np.zeros((nG, nG), np.uint8),
           "below": np.full((nG, nG), np.nan, np.float16), "ncell": np.zeros((nG, nD, len(TYPES)), np.int16)}
    secs = 0.0
    for p in paths:
        with np.load(p, allow_pickle=True) as z:
            a, b = int(z["x0"]), int(z["x1"])
            for k in out:
                out[k][a:b] = z[k]
            secs += float(z["seconds"])
    np.savez(w / "influence.npz", gene_id=genes.gene_id.to_numpy(dtype=str), layers=np.asarray(LAYERS), types=np.asarray(TYPES), **out)
    cache.commit()
    print(f"wrote {w / 'influence.npz'}; GPU seconds in perturb loops {secs:.0f}")
    return {"n_genes": nG, "n_jobs": info["n_jobs"], "gpu_seconds": secs, "param_diff": info["param_diff"]}


@app.local_entrypoint()
def main(smoke: bool = False, k_cells: int = 8, n_ctrl: int = N_CTRL, jobs_per_chunk: int = 60000,
         max_x_per_chunk: int = 64, rows_per_batch: int = 96, fp32: bool = False) -> None:
    sets = json.loads((R / "results/gene_influence/gene_sets.json").read_text())["sets"]
    res = screen.remote(smoke, sets, k_cells, n_ctrl, jobs_per_chunk, max_x_per_chunk, rows_per_batch, not fp32)
    print(json.dumps(res, indent=1))
    print("next: modal volume get helical-model-cache influence{}/influence.npz outputs/gene_influence/".format("_smoke" if smoke else ""))
