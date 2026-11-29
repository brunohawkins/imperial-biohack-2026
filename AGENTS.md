# Agent notes

- Python env: `source .venv/bin/activate` (no system `python`/`pip`; `modal` lives in `.venv/bin`). `rg` is not installed.
- Modal profile `kingl0ui5`; shared volume `helical-model-cache` holds the fine-tuned Geneformer checkpoint (`finetuned/geneformer_condition.pt`) and screen outputs. Use `modal run --detach ...` for long jobs and `modal volume get` to fetch results.
- helical 3.1.9: `freeze_layers` freezes encoder layers only; the fine-tuned Geneformer differs from the base model in its embeddings and layers 11-12.
- Large arrays (`outputs/gene_influence/*.npz`, ~1 GB) are not gitignored by pattern; never stage them.
- Amass client `src/amass_client.py` caches every response in `outputs/amass_cache/`; verify PMIDs with NCBI E-utilities esummary.
