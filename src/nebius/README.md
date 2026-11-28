# Nebius GPU setup

What runs where:

| Where | What |
|---|---|
| **Nebius GPU VM** | `geneformer` package directly — tokenise, fine-tune the classifier, `InSilicoPerturber` with goal states |
| **Helical hosted (MCP)** | Their own recipe: edit counts locally, upload one combined file, embed with several models |
| **Modal** | Bursty parallel jobs. Serverless, no idle billing |

Helical's hosted platform ships **no Geneformer perturbation API**, so the published
method has to run on a GPU you control. That is what this directory is for.

## 1. Authenticate (you, once)

```sh
nebius init          # opens a browser
nebius profile list
```

## 2. See what's available

```sh
nebius compute platform list                    # GPU platforms in your region
nebius vpc subnet list                          # you need a subnet id
nebius iam project list                         # confirm the project id
```

## 3. Provision — Saturday morning, not before

A VM bills while it is running. An **L40S or A100 40GB** is enough: Geneformer V2 is
104M parameters and the authors' own example trained for less than one epoch.

`provision.sh` is a template — fill in the ids from step 2 and read it before running.

## 4. Bootstrap the instance

```sh
scp src/nebius/bootstrap.sh <user>@<ip>:~
ssh <user>@<ip> 'bash bootstrap.sh'
```

Installs Python 3.12, CUDA torch, the single-cell stack and `geneformer` from
HuggingFace, then prints a GPU check.

## 5. Upload the atlas — do this Friday

2.0 GB. Do not be waiting on this at noon Saturday.

```sh
scp data/atlas/IBDverse_TI_atlas_300k_cells.h5ad <user>@<ip>:~/data/
```

## 6. Smoke test before you depend on it

```sh
ssh <user>@<ip>
source ~/.venv/bin/activate
python tokenise_smoke.py ~/data/IBDverse_TI_atlas_300k_cells.h5ad
```

Checks the three things Geneformer requires and that most people get wrong:
raw integer counts in `X`, `ensembl_id` in `.var` (the file ships them as `gene_ids`,
so the script maps them), and `n_counts` in `.obs`.

## 7. Stop the VM when you are not using it

```sh
nebius compute instance stop --id <instance-id>
```

Overnight idle on a GPU box is the easiest way to lose your credits.
