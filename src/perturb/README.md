# perturb — in-silico perturbation pipeline

Turns foundation-model embeddings into a per-gene target score. A perturbation
is an edit to the **expression matrix** (the gene's counts set to 0); the model
embeds the edited cells and we measure whether they moved toward healthy,
always as a margin over expression-matched null genes.

Reuses `src/pipeline/` for ID mapping, the gene filter, the evidence loaders and
the channel writer. Nothing here needs a GPU; the embedding step is yours.

## The command sequence

```sh
# 1. shortlist: evidence union -> expressed, not excluded, not pan-essential -> cap 400
uv run python -m perturb.shortlist                      # outputs/perturb/shortlist.tsv (+ shortlist_dropped.tsv)

# 2. combined file: prints the projected size first; refuses above --max-cells (150,000)
uv run python -m perturb.build_file --dry-run
uv run python -m perturb.build_file                     # data/atlas/perturb_combined.h5ad + outputs/perturb/design.tsv

# 3. upload
modal volume put biohack-data data/atlas/perturb_combined.h5ad /perturb_combined.h5ad

# 4. embed, one job per model (smoke-test with --n-cells 200 first)
modal run src/fm_run/modal_embed.py --model geneformer --input-name perturb_combined.h5ad
modal volume get biohack-data /emb_perturb_combined_geneformer.npy     outputs/perturb/
modal volume get biohack-data /emb_perturb_combined_geneformer_obs.csv outputs/perturb/
#    Helical hosted instead: upload the same .h5ad, and save the embedding as .npy with
#    the file's .obs as CSV beside it, rows in the file's order.

# 5. score each model
uv run python -m perturb.score --model geneformer \
    --emb outputs/perturb/emb_perturb_combined_geneformer.npy \
    --obs outputs/perturb/emb_perturb_combined_geneformer_obs.csv
#    -> outputs/scores/perturbation_geneformer.parquet + outputs/perturb/geneformer_detail.tsv

# 6. agree: a gene is a hit only if it beats its null in at least two models
uv run python -m perturb.agree                          # outputs/scores/perturbation_consensus.parquet
```

`make perturb-smoke` runs all six steps on a synthetic fixture with two toy
models (no GPU) into `outputs/smoke/perturb/` and asserts the planted-gene checks.

`--input-name` is new in `src/fm_run/modal_embed.py` (default unchanged). It has
not been run against Modal from here. A `--n-cells` smoke run embeds a random
subset, which is fine for testing the path but cannot be scored.

## On the real `fm_input_focus.h5ad`

| | |
|---|---|
| Evidence union | 2,484 genes: genetics 419, clinical 67, PINNACLE 136, curated 45, DE in the four cell types 1,974 |
| Dropped | 166 not expressed, 135 excluded category, 110 pan-essential, 1,673 over the cap |
| Shortlist | 400 genes: all 361 survivors with prior evidence, plus the 39 strongest DE-only genes |
| Combined file | 88,480 cells projected: 800 reference + 160 control x (1 + 399 genes + 148 nulls). A full build at 80,800 cells measured 558 MB, 41 s and 3.9 GB of RAM |

Worth knowing before you spend GPU time:

- **Pan-essential removes 49 genes that have prior evidence**, among them PPAT (clinical tier 1), RBX1 and NCBP1 (tier 2), HDAC3, HMGCR, MYC, MCL1, RAC1 and SOD2.
- **Not expressed in these four cell types**: IL23A, IL12B, IFNG, IL17A, MADCAM1, IL36R and 160 others. They cannot be perturbed here; that says nothing about them as targets.
- Open Targets annotates essentiality for 840 of the 2,484 union genes. The rest are kept with `is_essential` empty.
- The combined file is 5x the cells of the baseline input; check the 90-minute timeout in `modal_embed.py`.

## What each step does

**Shortlist.** `reason` says why each gene is in; `shortlist_dropped.tsv` names the
rule that removed every other union gene. Over the cap, genes are ranked by
number of prior sources, then DE strength, colocalisation posterior and clinical
tier. `--include GENE ...` forces genes in. `--max-genes`, `--cell-types` and
`--min-detection` are parameters.

**Combined file.** Blocks in `.obs['perturbation']`: `reference` (healthy,
unedited), `control` (inflamed, unedited), one block per candidate named by its
symbol in the file, and `null_<n>`. Copies are named `<cell>__<perturbation>`.
Only counts change and one column is added; `.var`, every other `.obs` column
(including `n_counts`) and the unedited cells are identical to the source, and
the build verifies that. Cells are sampled round-robin across donors.

Nulls are drawn from genes with no evidence at all (not in the shortlist, not in
the dropped list), in strata of mean expression x detection rate measured in the
control cells, 5 per stratum, then topped up so that every candidate has 5 nulls
within 0.5 SD of its own expression. That second pass matters for the most and
least expressed candidates.

**Score.** Within each cell type: `shift = (d(control, H) - d(perturbed, H)) / d(control, H)`
with cosine distance to the reference centroid `H`, averaged over control cells.
Then, against the gene's matched nulls *in that cell type* (all within 0.5 SD of
its expression, never fewer than 5): `z` and an empirical `p`. The null SD is
never taken below the spread of all null shifts in that cell type, so a
negligible shift cannot earn a large z. The channel score is the largest z over
cell types.

Two guards:

- **Row order.** A perturbed copy should be nearest its own source cell. If fewer than half are, scoring stops: the embedding does not line up with the obs table. `--min-alignment 0` disables this for a model whose embeddings are too noisy for it.
- **Identity.** A cell's identity is the cell type of its nearest centroid. If a knockout makes cells leave their type more than the matched nulls do (by over 10 points), that gene and cell type are flagged and the z is capped at 0.

`<model>_detail.tsv` has every gene x cell type (and every null) with shift, null
mean and SD, z, p, identity loss, flag and status. The score also prints the
correlation between null shift and expression per cell type: that is the
expression bias the nulls are there to remove.

**Agree.** `agreed_z` is the second-largest z across models. A gene is a hit when
that is at least `--min-z` (2.0); the consensus score is `agreed_z` for hits and
0 otherwise. Genes scored by a single model are left out and logged.

## Choices that were mine

- `--min-z 2.0` as "beats its null", and the 0.5 SD matching radius.
- Reference block of 200 healthy cells per type (parameter).
- Unknown essentiality keeps the gene.
- DE source is the Full cohort, either direction. A knockout models inhibition, so a gene that is *down* in inflamed tissue is an odd inhibition target; the `reason` column says which way each one moves.
- The toy models and the fixture exist only to test the plumbing. `CHRM3`, `XDH`, `ACHE` and `CNR1` are arbitrary real symbols given planted roles.
