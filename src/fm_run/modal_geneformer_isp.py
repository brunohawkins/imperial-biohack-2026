"""Geneformer's own in-silico perturbation, on a Modal GPU.

This is the published method, not our reimplementation:
  * the gene's TOKEN is deleted from the rank-value encoding (not its counts),
    so every lower-ranked gene shifts up one place
  * the score is cos(perturbed, goal_centroid) - cos(original, goal_centroid),
    i.e. did the cell move TOWARD healthy
  * `alt_states` reports movement toward CD_uninflamed as well, so a gene that
    moves cells just anywhere is distinguishable from one that moves them home
  * InSilicoPerturberStats compares each gene against random-gene perturbations
    and applies Wilcoxon + Benjamini-Hochberg

Because there is no per-cell charge here, this runs over the FULL candidate set
rather than the 400 the Helical screen was capped at.

    modal run src/fm_run/modal_geneformer_isp.py --max-cells 1500
    modal volume get biohack-data /isp_stats.csv outputs/perturb/
"""
import modal

app = modal.App("biohack-isp")
vol = modal.Volume.from_name("biohack-data", create_if_missing=True)

image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("git", "git-lfs", "build-essential")
    .pip_install("torch", "anndata", "scanpy", "pandas", "numpy<2.3",
                 "datasets<3", "transformers==4.44.2", "accelerate", "loompy", "tdigest", "peft")
    .run_commands(
        "git lfs install",
        "git clone --depth 1 https://huggingface.co/ctheodoris/Geneformer /opt/Geneformer",
        "pip install -e /opt/Geneformer",
    )
)

GPU = "A10G"


@app.function(image=image, gpu=GPU, volumes={"/data": vol}, timeout=60 * 150,
              memory=32768)
def run_isp(max_cells: int = 1500, model_version: str = "V2") -> dict:
    """Tokenise, extract state centroids, perturb, and write ranked stats."""
    import json, time, pathlib, numpy as np, anndata as ad, torch

    t0 = time.time()
    print("CUDA:", torch.cuda.get_device_name(0))
    out = pathlib.Path("/data/isp"); out.mkdir(exist_ok=True)

    # ---- 1. prepare: focus cells only, Geneformer's required fields ---------
    a = ad.read_h5ad("/data/fm_input_focus.h5ad")
    a.var["ensembl_id"] = a.var["gene_ids"].astype(str)
    a.obs["n_counts"] = np.asarray(a.X.sum(axis=1)).ravel()
    # one cell type at a time is the authors' pattern; start with the atlas's
    # most replicable focus type (ITGA4+ macrophages, R=0.88)
    keep = a.obs["label"].astype(str) == "Macrophages ITGA4+"
    a = a[keep].copy()
    if a.n_obs > max_cells:
        rng = np.random.default_rng(0)
        a = a[np.sort(rng.choice(a.n_obs, max_cells, replace=False))].copy()
    a.obs["disease"] = a.obs["condition"].astype(str)
    # anndata>=0.11 refuses Arrow-backed string columns unless opted in, and
    # pandas 3 hands them back by default. Write plain object dtype instead.
    try:
        ad.settings.allow_write_nullable_strings = True
    except Exception:
        pass
    a.obs = a.obs.reset_index(drop=True)
    for c in a.obs.columns:
        if a.obs[c].dtype.kind in "OU" or str(a.obs[c].dtype).startswith(("string", "category")):
            a.obs[c] = a.obs[c].astype(str).to_numpy(dtype=object)
    a.var = a.var.copy()
    for c in a.var.columns:
        a.var[c] = a.var[c].astype(str).to_numpy(dtype=object)
    print(f"cells {a.n_obs}, states {a.obs.disease.value_counts().to_dict()}")

    in_dir = pathlib.Path("/tmp/in"); in_dir.mkdir(exist_ok=True)
    tok_dir = pathlib.Path("/tmp/tok"); tok_dir.mkdir(exist_ok=True)
    a.write_h5ad(in_dir / "cells.h5ad")

    from geneformer import (TranscriptomeTokenizer, EmbExtractor,
                            InSilicoPerturber, InSilicoPerturberStats)

    TranscriptomeTokenizer(
        custom_attr_name_dict={"disease": "disease", "label": "cell_type",
                               "individual_id": "donor"},
        nproc=8, model_version=model_version,
    ).tokenize_data(in_dir, tok_dir, "cells", file_format="h5ad")
    ds = str(tok_dir / "cells.dataset")

    # ---- 2. state centroids ------------------------------------------------
    states = {"state_key": "disease", "start_state": "CD_inflamed",
              "goal_state": "Healthy", "alt_states": ["CD_uninflamed"]}
    emb = EmbExtractor(model_type="Pretrained", num_classes=0,
                       max_ncells=None, emb_layer=-1,
                       summary_stat="exact_mean", forward_batch_size=16, nproc=8)
    state_embs = emb.get_state_embs(states, "/opt/Geneformer/gf-12L-95M-i4096",
                                    ds, str(out), "states")
    print("state centroids:", {k: tuple(v.shape) for k, v in state_embs.items()})

    # ---- 3. perturb every detected gene -----------------------------------
    isp = InSilicoPerturber(
        perturb_type="delete", genes_to_perturb="all", combos=0,
        model_type="Pretrained", num_classes=0,
        emb_mode="cls" if model_version == "V2" else "cell",
        cell_states_to_model=states, state_embs_dict=state_embs,
        max_ncells=a.n_obs, emb_layer=-1,
        forward_batch_size=16, nproc=8, model_version=model_version,
    )
    isp.perturb_data("/opt/Geneformer/gf-12L-95M-i4096", ds, str(out), "isp")

    # ---- 4. significance vs random-gene perturbations ----------------------
    InSilicoPerturberStats(
        mode="goal_state_shift", genes_perturbed="all", combos=0,
        cell_states_to_model=states,
    ).get_stats(str(out), None, str(out), "isp_stats")

    import pandas as pd
    f = next(out.glob("isp_stats*.csv"))
    df = pd.read_csv(f)
    df.to_csv("/data/isp_stats.csv", index=False)
    vol.commit()
    res = {"rows": len(df), "cols": list(df.columns)[:12],
           "minutes": round((time.time() - t0) / 60, 1)}
    print(json.dumps(res, indent=1))
    print(df.head(15).to_string())
    return res


@app.local_entrypoint()
def main(max_cells: int = 1500, model_version: str = "V2"):
    print(run_isp.remote(max_cells, model_version))
