#!/usr/bin/env bash
# Bootstrap a Nebius GPU VM for Geneformer in-silico perturbation.
# Run ON the instance, not locally:  bash bootstrap.sh
set -euo pipefail

echo "=== GPU check ==="
nvidia-smi || { echo "No GPU visible. Stop here."; exit 1; }

echo "=== system packages ==="
sudo apt-get update -qq
sudo apt-get install -y -qq git curl build-essential

echo "=== uv + Python 3.12 (helical and geneformer need 3.12) ==="
curl -LsSf https://astral.sh/uv/install.sh -o /tmp/uv-install.sh
# Read before running if you did not fetch this yourself.
sh /tmp/uv-install.sh
export PATH="$HOME/.local/bin:$PATH"
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc

cd "$HOME"
uv venv --python 3.12 .venv
source .venv/bin/activate

echo "=== torch (CUDA 12.4 build) ==="
uv pip install torch --index-url https://download.pytorch.org/whl/cu124

echo "=== single-cell + geneformer stack ==="
uv pip install scanpy anndata pandas pyarrow matplotlib seaborn ipykernel tqdm \
               datasets transformers accelerate peft loompy
# Geneformer ships model weights via git-lfs from HuggingFace.
sudo apt-get install -y -qq git-lfs && git lfs install
if [ ! -d "$HOME/Geneformer" ]; then
  git clone https://huggingface.co/ctheodoris/Geneformer "$HOME/Geneformer"
fi
uv pip install -e "$HOME/Geneformer"

echo "=== smoke test ==="
python - <<'PY'
import torch
print("torch", torch.__version__, "| cuda available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("device:", torch.cuda.get_device_name(0),
          f"| {torch.cuda.get_device_properties(0).total_memory/1e9:.0f} GB")
import geneformer, scanpy
print("geneformer imported OK")
PY

echo
echo "Bootstrap done. Activate with: source ~/.venv/bin/activate"
echo "Next: upload the atlas, then run tokenise_smoke.py"
