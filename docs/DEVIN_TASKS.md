# Devin task briefs (paste one per Devin session)

Repo: `imperial-biohack-2026`. Data is **not in git**. Upload it to a Modal Volume first (task 0), or Devin reads it from there.
Context for every task: we rank the top 100 IBD drug targets from the IBDverse terminal-ileum scRNA-seq atlas (300k cells, raw counts; `var['gene_ids']` = Ensembl). The focus cells are fibroblasts plus 6 macrophage/monocyte labels. The deadline is Sun 29 Nov 12:00, so keep everything simple and runnable.

### Rules for every Devin session (also in `AGENTS.md`)
- One task per session, on its own branch (`devin/<task>`), one small PR. Don't touch `src/rank_targets.py` (Claude owns it).
- Key all joins on Ensembl IDs (`var['gene_ids']`), never on symbols.
- Never treat cells as replicates; donor = `individual_id`.
- Never commit data. Test locally on `tests/fixtures/focus_2k.h5ad`; real runs read the Modal Volume `ibdverse`.
- Modal credentials come from the Devin secrets `MODAL_TOKEN_ID` / `MODAL_TOKEN_SECRET`. Log the $ estimate of every run in the PR description.
- Stick exactly to the output schema in the brief. Put a run command and the smoke-test output in the PR description.

**Run order:** Wave 1 in parallel = T1, T3+T4, T5. Wave 2 = T6, T7 (optional). T2 only if a seat is idle.

---

## Task 0 (human, 5 min): put the data on Modal
```bash
pip install modal && modal setup
```
```bash
modal volume create ibdverse
```
```bash
modal volume put ibdverse data/raw/IBDverse_TI_atlas_300k_cells.h5ad /IBDverse_TI_atlas_300k_cells.h5ad
```
```bash
modal volume put ibdverse data/processed/pseudobulk_focus.h5ad /pseudobulk_focus.h5ad
```

---

## Task 1 — Modal Geneformer in-silico deletion screen (`src/modal_isp.py`)
**Goal:** for each candidate gene, measure how much deleting it in CD_inflamed focus cells moves their Geneformer embedding toward the Healthy centroid of the same cell type.

Spec:
1. Modal app with GPU (A10G for testing, then A100/H100 for the full run) and an image with `helical` (pip). The open-source Helical package wraps Geneformer. Pin versions.
2. Load the h5ad from the Volume in backed mode and subset to the 7 focus labels:
   `Fibroblasts, Macrophages CD163-lo, Macrophages CD163-hi, Macrophages ITGA4+, Macrophages CCL3/4+ CXCL9/10+, Monocytes S100A8/9+, Monocytes SOD2+`.
   Drop cells with fewer than 500 detected genes. Set `var_names` to Ensembl IDs.
3. Embed with Geneformer (`gf-12L-40M-i2048` or the closest helical model name). Compute per-label centroids for Healthy and CD_inflamed, then the disease axis `v = mu_inflamed - mu_healthy`.
4. Take a candidate gene list from `results/candidates.txt` (Ensembl IDs, about 1–3k). For each gene and each label, sample ≤300 CD_inflamed cells that express it, delete its token from the rank-value encoding, re-embed, and record:
   - `shift_toward_healthy = -mean(cos_sim(delta, v))` and `mean ||delta||`
   - also a random-gene null for the same cells, so we can compute a z-score.
5. Write `results/fm/isp_scores.parquet` with columns `gene_id, label, n_cells, shift_toward_healthy, delta_norm, z_vs_null`.
6. Include a `--smoke` flag (50 cells, 20 genes) that runs in under 5 minutes. Log the $ cost estimate.
Acceptance: the smoke run passes; in the full run, known positives (JAK2, STAT1, OSM, ITGA4, IL1B, TNF) rank above the null median in ITGA4+ macrophages or S100A8/9+ monocytes.

## Task 2 — Pseudobulk DE module hardening (`src/de_pseudobulk.py` exists)
- Add pytest tests on a synthetic 30-donor matrix with a planted DE gene.
- Add a `--within-chip-g` sensitivity mode (drop chip-b donors).
- Parallelise labels with joblib; keep output schema identical.

## Task 3 — Submission builder and validator (`src/make_submission.py`)
- Input: any `results/*_top100.csv`. Output: `submissions/<name>.csv` with exactly 100 rows, columns `rank,gene`, unique genes, ranks 1..100. Use HGNC symbols, with Ensembl in a side file.
- Fail loudly on duplicates, excluded genes (MT-/RP/IG/TR, lncRNA, IL17A/IL17RA), or fewer than 100 rows.
- Print pathway coverage: Reactome/GO enrichment of the list via `gseapy.enrichr` (offline fallback: skip).

## Task 4 — Pathway-diversity re-ranker (`src/diversify.py`)
- Input: `results/gene_evidence.csv` plus a score column. Map genes to Reactome top-level pathways.
- Greedy MMR re-rank: `score - λ·max_similarity_to_already_selected` (Jaccard on pathway membership), with λ tunable.
- Output the re-ranked top 100 and a coverage table.

## Task 5 — Ligand–receptor crosstalk on the full data (`src/modal_liana.py`, Modal high-memory CPU)
- Modal CPU function (≥32 GB RAM) that reads the full h5ad from the Volume and subsets to the 7 focus labels plus T cells, B cells, plasma cells and epithelium as partner types. Normalise (`normalize_total` + `log1p`).
- Run `liana` `rank_aggregate` separately for Healthy and CD_inflamed, with `groupby=label`, the consensus resource and `use_raw=False`.
- Output `results/lr/liana_{Healthy,CD_inflamed}.parquet` plus `results/lr/lr_disease_shift.csv` with columns `ligand, receptor, source, target, magnitude_healthy, magnitude_inflamed, delta, specificity_inflamed`.
- Acceptance: OSM→OSMR (monocytes → fibroblasts) and IL1B→IL1R1 appear with positive `delta`.

## Task 6 — Ranking robustness (`src/robustness.py`)
- Input: `results/gene_evidence.csv`, plus the scoring function imported from `src/rank_targets.py` (read-only).
- Donor bootstrap: resample donors with replacement 50×, recompute the DE-derived columns from the pseudobulk, and re-rank. Output `results/robustness/stability.csv` with columns `gene_id, symbol, frac_in_top100, median_rank`.
- Also re-run the DE excluding chip-b donors (chip-g only) and report rank correlation with the full run.

## Task 7 (optional) — Second foundation model: scGPT embedding shift (`src/modal_scgpt.py`)
- Same contract as T1, but with scGPT through `helical` and only the top 500 candidate genes. Output `results/fm/scgpt_isp_scores.parquet` with the same columns as T1.
- Run only if T1 succeeded and Modal spend is below $150.
