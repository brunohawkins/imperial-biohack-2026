# Task: audit, fix and integrate the IBDverse v0 pipeline (branch `wip/v0-pipeline`)

## Where to work
- Repo: `github.com/brunohawkins/imperial-biohack-2026` (private).
- **Base branch: `wip/v0-pipeline`** (commit `d2ca9b6`). It sits on top of the current `main` (`32e819f`).
- Create **`devin/audit-v0`** from `wip/v0-pipeline`. Push it and open a **PR into `wip/v0-pipeline`, not `main`**.
- Do not push to `main` or `wip/v0-pipeline` directly. Do not force-push.
- Use Python 3.12 with `uv venv --python 3.12 .venv && uv pip install -r requirements.txt`. The code was written on 3.11 with pandas 2.3.3, numpy 2.4.6, anndata 0.12.19, scipy 1.17.1, h5py 3.16 and pydeseq2 0.5.4; confirm it runs on 3.12.
- **Timebox: about 2.5 hours.** Open the PR early as a draft and push small commits.

## Why this matters (context)
We're in a hackathon: Imperial BioHack x Anthropic, Helical track. It ends **Sun 29 Nov 2026 12:00 London**.
- **Deliverable:** a top-100 ranked list of IBD (Crohn's) drug targets as a CSV with columns `rank,gene`, plus a half-page rationale. Two submissions are allowed and the best one counts.
- **Scoring:**
  - hit recovery vs a hidden list built from genetic, clinical and experimental evidence: 35;
  - ranking quality, including "do you filter for the right targets": 15;
  - biology/pathway coverage: 25;
  - rationale (data use, model use, ranking logic, genes avoided, one worked example): 25.
- **The method must beat a simple DE baseline.** The focus cells are fibroblasts and macrophages.
- Submission 1 is built tonight on top of this code, so **correctness bugs here propagate into everything**. That's the point of this audit.

## Two parallel lines of work on the repo (both must coexist)
1. **`main` (teammate).** See `docs/DEVIN_SPEC.md` (tickets: `scaffold`, `evidence-api`, FM harness), `src/rank_v0.py`, `outputs/submission_v0.csv`, and the reference tables in `data/reference/`.
   - **Its contract:** every scoring channel writes `outputs/scores/<channel>.parquet` with exactly `ensembl_id` (str), `gene_symbol` (str), `score` (float64, higher is better).
   - **Do not edit any file that exists on `main`**, except where this prompt says so.
2. **`wip/v0-pipeline` (this branch).** It runs on the real IBDverse data, at donor-pseudobulk level:

| File | What it does |
|---|---|
| `src/explore_dataset.py` | Streams the 7.3 GB-in-RAM h5ad in 20k-cell chunks with h5py. Computes per-cell QC and per-gene stats, then donor × focus-label pseudobulk (raw count sums, via an indicator-matrix product) → `data/processed/pseudobulk_focus.h5ad` (1,728 rows × 33,538 genes; obs includes all donor metadata + `n_cells`). Keys rows as `"<individual_id>\|\|<label>"`. |
| `src/de_pseudobulk.py` | PyDESeq2 per focus label. Keeps samples with `n_cells ≥ 10`. Gene filter: count ≥5 in ≥max(3, 10%) of samples. Design `~ age + sex + condition (+ chip_b if it varies)`; `age` = z-scored `age_binned_10`; `chip_b` = `chip_version == "chip-b"`. Jobs: CD_inflamed vs Healthy (full, Discovery, Replication), CD_uninflamed vs Healthy (full). Skips a fit if either group has fewer than 3 samples. Output `results/de/*.csv` + `results/de/de_long.csv.gz` (index `gene_id`; columns `symbol, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, label, contrast, cohort, n_case, n_ctrl`). |
| `src/fetch_opentargets.py` | Open Targets Platform GraphQL (release 26.09), paged `associatedTargets` for MONDO_0005011 (Crohn), MONDO_0005265 (IBD), MONDO_0005101 (UC) → `data/priors/opentargets_*.csv`. |
| `src/rank_targets.py` | Joins DE + expression + priors → `results/gene_evidence.csv` and three top-100s: `baseline_de_top100.csv` (DE only), `priors_only_top100.csv`, `composite_v0_top100.csv`. **Findings only; do not edit** (see rules). |
| `data/priors/` | Open Targets tables; `ibd_clinical_targets_curated.csv` (34 approved/pipeline IBD targets from Amass TrialCore/DrugCore + curation; a `source=curated` row is unverified); `ibdverse_paper_effector_genes.txt` (45 genes, paper Fig. 4). |
| `docs/DATASET_REPORT.md`, `WORKFLOW_PLAN.md`, `RESULTS_LOG.md`, `LITERATURE.md`, `DEVIN_TASKS.md` | Dataset facts, plan, v0 results. **Read `DATASET_REPORT.md` first.** |

## Data facts you need (verified on the real file)
- `IBDverse_TI_atlas_300k_cells.h5ad` holds 300,000 cells × 33,538 genes of raw integer UMI counts. It's 2.2 GB and **you don't have it**.
- `.var` index = symbols. The `-1` de-duplication suffix collides with real genes (`NKX6-1` and `IGKV4-1` are real; `RGS5-1` and `SOD2-1` are duplicates). **`var['gene_ids']` = Ensembl is the only safe key.**
- **Key `.obs` columns:**
  - `individual_id` (343 donors, one biopsy each) and `condition` (`Healthy` 232 / `CD_uninflamed` 47 / `CD_inflamed` 64 donors);
  - `label` (57 fine types) and `category`;
  - `cohort` (`Discovery` / `Replication`);
  - `sex`, `age_binned_10`, `chip_version` (`chip-b` vs `chip-g`), `bead_version`, and the lots `bead_lot`, `chip_lot`, `gem_lot`, `enzyme_lot_BLP`.
- **The 7 focus labels, exactly:** `Fibroblasts`, `Macrophages CD163-lo`, `Macrophages CD163-hi`, `Macrophages ITGA4+`, `Macrophages CCL3/4+ CXCL9/10+`, `Monocytes S100A8/9+`, `Monocytes SOD2+`. h5ad names differ from the paper's supplementary tables; use `data/reference/label_map_h5ad_to_suppl.csv`.
- **Confounders:**
  - CD donors have about 4× more cells (median 1,600–1,900 vs 423), so **cells are never replicates**.
  - CD is younger.
  - `chip-b` holds 13 inflamed, 3 uninflamed and 2 healthy donors (p = 3e-8).
  - Enzyme and GEM lots are imbalanced.
- **The disease myeloid states barely exist in healthy donors.** Donors with ≥10 cells, H/U/I: CXCL9/10+ macrophages 6/5/26, S100A8/9+ monocytes 9/13/43, SOD2+ monocytes 4/5/19. Fibroblasts have a median of 8 cells per healthy donor.
- **Ambient RNA** from Paneth/plasma cells (DEFA5/6, REG1A/3A, IGKC, IGHA1) contaminates every cell type.
- **v0 results:**
  - Significant genes (padj < 0.05, inflamed, full cohort): CD163-hi 3,128; ITGA4+ 1,412; fibroblasts 941; CD163-lo 651; CXCL9/10+ 86; S100A8/9+ 30; SOD2+ 9.
  - 931 genes are significant and replicated in at least one type.
  - Expected positives seen in the data: STAT1 +1.5 and JAK2 +0.5 log2 in ITGA4+ macrophages; OSM 0→136 CPM only in inflamed S100A8/9+ monocytes; OSMR up in fibroblasts.

## Data access
The user will attach two files to this session. Put them at:
- `data/processed/pseudobulk_focus.h5ad` (43 MB): input to the DE and the ranker;
- `results/de/de_long.csv.gz` (15 MB): the DE output, so you don't have to refit everything.

Both paths are gitignored. **Never commit them, the h5ad, or any PDF.** If they're missing, run what you can on a synthetic pseudobulk and say so in the PR.

## Audit checklist (report every item as OK / ISSUE with severity: blocker, major, minor)
**A. Pseudobulk (`explore_dataset.py`)**
1. Rows are raw count **sums** per (donor, label), not means. No cell is lost or double-counted across chunk boundaries.
2. The `"||"` key split can't mis-parse labels containing `/`, `+` or spaces.
3. Donor metadata is constant within a donor. `n_cells` is right: spot-check 3 donors against `data/processed/obs_summary/donor_x_label_cells.csv` if it's present, otherwise against the metadata `n_cells`.

**B. DE (`de_pseudobulk.py`)**
1. Contrast direction is case vs Healthy, so positive LFC = up in CD.
2. PyDESeq2 0.5.4 API use is right: formula `design`, `DefaultInference`, `DeseqStats` contrast. Check whether LFC shrinkage is needed.
3. Covariates: is z-scoring `age_binned_10` sensible? `chip_b` is dropped when constant; does that bias the Discovery/Replication splits?
4. The gene filter is applied per fit; the min-cells and min-group checks are right.
5. NaN `padj` (independent filtering) is handled consistently downstream.
6. Use the label map to compare our CD_inflamed vs Healthy LFCs with the authors' own DE: `data/reference/krzak_natgenet2026_table4_DGE.xlsx`, sheet `no_CD_inflamed-disease`. Report the per-label Spearman correlation and the sign agreement for genes significant in both. This is the key external check.

**C. Open Targets fetch (`fetch_opentargets.py`)**
1. Paging is complete (row count = API `count`). Retries and timeouts exist. The release is recorded.

**D. Ranker (`rank_targets.py`): findings and proposed patches only, as PR comments or in `docs/AUDIT_v0.md`. Do not edit the file.**
1. `replicated` and `sig` logic. `stat_signed` uses `padj`; is that right?
2. **Joins on symbol** (clinical CSV, paper genes) vs on Ensembl. Any duplicated or lost genes after the `outer`/`left` merges? Assert one row per `gene_id`.
3. Does the exclusion regex wrongly drop real targets, or let junk through? Check the top-300 of each ranking.
4. Is `baseline_de` a fair "simple DE baseline" as the organisers likely define it?
5. **PTGS1/PTGS2:** our decision is to **exclude** them (NSAIDs can trigger IBD flares). The teammate's `outputs/submission_v0.csv` has them at ranks 12–13. Flag this.

**E. Benchmark (new script `src/benchmark_v0.py`, read-only on everything else)**
- Score each ranking against these gold sets: `data/reference/pinnacle_ibd_positives_136_raw.tsv` (use the 136 version), Open Targets precedence tiers 1–2 from `data/reference/opentargets_ibd_clinical_precedence.csv`, and `data/reference/krzak_45_ibd_effector_genes.csv`.
- Rankings to score: our `results/baseline_de_top100.csv`, `results/priors_only_top100.csv`, `results/composite_v0_top100.csv`, and the teammate's `outputs/submission_v0.csv`.
- Metrics: recall@25, recall@100, overlap with `data/reference/pinnacle_ibd_negatives_1377.tsv` (bad), and the overlap between the two teams' top-100s.
- Output `results/benchmark_v0.csv` and a table in the audit report.

**F. Integration with `main`'s contract (new file `src/export_channels.py`)**
- From `results/gene_evidence.csv`, write `outputs/scores/ibdverse_pseudobulk_de.parquet` (score = `de_best`) and `outputs/scores/ibdverse_focus_expression.parquet` (score = `focus_max_cpm`).
- Columns: exactly `ensembl_id, gene_symbol, score` (float64), one row per Ensembl ID, no excluded genes.
- Add a pytest test that checks the schema and uniqueness.

**G. Repo hygiene**
- No secrets, data or PDFs are staged.
- `.gitignore` keeps `data/priors/` and `data/reference/` tracked and `data/processed/` and `results/de/` ignored.
- `requirements.txt` is enough for a fresh 3.12 env.
- Commit sizes: `results/gene_evidence.csv` is 5.6 MB and `results/de_focus_annotated.csv.gz` 8.3 MB. Recommend whether to keep or ignore them, but don't delete them.

## Rules
- **Allowed to edit:** `src/explore_dataset.py`, `src/de_pseudobulk.py`, `src/fetch_opentargets.py`, `.gitignore`, `requirements.txt`. **Allowed to add:** `src/benchmark_v0.py`, `src/export_channels.py`, `tests/`, `docs/AUDIT_v0.md`.
- **Don't edit:** `src/rank_targets.py` (Claude is rewriting it for v1 right now; patches go as suggestions), any file on `main`, or the `data/priors/` contents. **Never touch `main`.**
- Don't change output schemas or file paths. Don't refit all DE unless a blocker requires it. If you do, run it in the background and note the runtime.
- Key every gene join on Ensembl. Never treat cells as replicates.
- Don't download the atlases or any external data except the Open Targets API.

## Deliverables (acceptance)
1. A PR `devin/audit-v0` → `wip/v0-pipeline`, with small commits and a description containing a summary, commands run and their outputs.
2. `docs/AUDIT_v0.md`: the A–G checklist with OK/ISSUE + severity + evidence, a "patches proposed for `rank_targets.py`" section with diffs, and the benchmark table.
3. `src/benchmark_v0.py` runs with `python src/benchmark_v0.py` and writes `results/benchmark_v0.csv`.
4. `src/export_channels.py` writes the two channel parquets. `pytest` passes.
5. Any blocker is reported **in the first 45 minutes** as a PR comment, so we can fix it before submission 1 (about 21:00).
