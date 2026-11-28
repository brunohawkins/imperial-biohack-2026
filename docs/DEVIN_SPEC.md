# Devin spec — pipeline scaffold

Paste the block under **THE PROMPT** into Devin. Grant it access to
`github.com/brunohawkins/imperial-biohack-2026` (private) first.

**Scope:** the deterministic half — nothing needing a GPU, a foundation model, or
the 4.8 GB of atlases. Devin builds against synthetic fixtures it generates.

---

## THE PROMPT

> **Task: build a working scaffold for a multi-dataset drug-target ranking pipeline.**
>
> Repo: `github.com/brunohawkins/imperial-biohack-2026`. Branch off `main` as
> `scaffold`. Python 3.12, `uv` for dependencies. Open a PR when done.
>
> ### Context
>
> We are ranking the top 100 drug targets for inflammatory bowel disease. We have
> three single-cell atlases and a set of published evidence tables. We need a
> scaffold that harmonises the datasets, scores signatures, merges evidence
> channels, benchmarks a ranked list, and validates the submission CSV.
>
> **You do not have the atlases.** `data/atlas/` is 4.8 GB and gitignored.
> Everything that would touch them must work against synthetic fixtures you
> generate (task 2). Do not attempt to download them.
>
> ### The three datasets you are writing code for
>
> Their structures differ in ways that will break naive code. Honour each exactly.
>
> **A. IBDverse** — `IBDverse_TI_atlas_300k_cells.h5ad` · our primary
> - 300,000 cells × 33,538 genes, **terminal ileum, Crohn's only**
> - `.var` index = **gene symbols** including 24 duplicated with a `-1` suffix
>   (`RGS5`, `RGS5-1`); `.var['gene_ids']` = **Ensembl**
> - `.obs`: `individual_id` (343 donors), `condition`
>   (`Healthy`/`CD_uninflamed`/`CD_inflamed`), `label` (57 types), `category`,
>   `cohort` (`Discovery`/`Replication`), `sex`, `age_binned_10`,
>   plus batch columns `bead_lot`, `chip_lot`, `gem_lot`, `enzyme_lot_BLP`
> - `.X` raw integer counts
>
> **B. Smillie 2019** — `smillie_2019_colon_UC_atlas_365k.h5ad` · UC reference
> - 365,492 cells × 21,784 genes, **colon, ulcerative colitis**
> - `.var` index = **gene symbols, with NO Ensembl column anywhere**
> - `.obs`: `Cluster` (51 subsets), `Subject` (30: 18 UC + 12 healthy), `Health`
>   (`Inflamed` / `Non-inflamed` / `Healthy`), `Sample` (133), `Location`,
>   `lineage`, `compartment`, `disease`, `nGene`, `nUMI`
> - `.X` raw integer counts
> - **Use `Health`, not `disease`.** Patients gave paired inflamed/non-inflamed
>   biopsies; the 2-level `disease` column discards that control
> - Key subsets: `Inflammatory Fibroblasts` (20 healthy / 1,319 inflamed),
>   `Inflammatory Monocytes`, `Macrophages`, `Myofibroblasts`, `WNT2B+ Fos-lo 1`,
>   `WNT5B+ 1`, `RSPO3+`
>
> **C. Garrido-Trigo 2023** — `garrido_trigo_2023/..._fine_annotated.h5ad`
> - 46,700 cells × 32,354 genes, colon, **6 healthy / 6 Crohn's / 6 UC**
> - `.var` index = **Ensembl IDs**
> - `.obs`: `cell_type` (5 coarse), `annotation_fine` (91 labels incl.
>   `IDA macrophage`, `M1 ACOD1`, `M2`, `Inflammatory fibroblasts`, `S1`, `S2a`),
>   `disease`, `treatment`
> - `.X` raw integer counts
>
> ### Non-negotiable conventions
>
> 1. **Ensembl IDs are the canonical key.** Smillie has none — mapping symbols to
>    Ensembl is a first-class task (task 3), not an afterthought.
> 2. **Every scoring channel writes `outputs/scores/<channel>.parquet`** with
>    exactly `ensembl_id` (str), `gene_symbol` (str), `score` (float64, higher is
>    better). Nothing else. Five people depend on this contract.
> 3. **Cell labels differ between the IBDverse atlas and its own supplementary
>    tables** — nine of them (`CD163-lo` → `CD163+`, etc). Route every such join
>    through `data/reference/label_map_h5ad_to_suppl.csv`, and **add a test that
>    fails if a join silently loses rows.** A naive merge drops our two largest
>    macrophage populations.
> 4. **Never integrate the three atlases into one matrix.** They are different
>    tissues, chemistries and annotations. They are used as reference and
>    validation only. If you find yourself writing batch correction, stop.
>
> ### Evidence tables already in `data/reference/` (committed, read them)
>
> | File | Notes |
> |---|---|
> | `krzak_natgenet2026_table4_DGE.xlsx` | 8 sheets; use `no_CD_uninflamed-disease`. Cols: `cohort, manual_annotation, category, gene_symbol, log2fc, qvalue_bh_allcelltypes, test_statistic, mean_counts, n_cells, significant` |
> | `krzak_natgenet2026_tables_1-2-5-6.xlsx` | Sheet `TableS5`: `R, manual_annotation, category` |
> | `alegbe_nature2026_table2_419_effector_genes.tsv` | **One row per locus**; `symbol` and `max_PPH4` are comma-separated parallel lists |
> | `alegbe_nature2026_table3_celltype_variance.tsv` | Same parallel-list shape |
> | `krzak_45_ibd_effector_genes.csv` | 45 curated genes |
> | `opentargets_ibd_clinical_precedence.csv` | `tier, gene_symbol, clinical_precedence_score, note` |
> | `pinnacle_ibd_positives_136_raw.tsv` | **Use this, not the 114 version** |
> | `pinnacle_ibd_negatives_1377.tsv` | Druggable, non-IBD-associated |
> | `label_map_h5ad_to_suppl.csv` | The nine-label mapping |
>
> ---
>
> ### Tasks
>
> **1. Project structure**
>
> `src/pipeline/` as an installable package, `pyproject.toml` (Python 3.12, uv).
> Deps: pandas, pyarrow, numpy, scipy, scanpy, anndata, openpyxl, pytest.
> `Makefile` with `make test`, `make lint`, `make all`.
>
> **2. Synthetic fixtures — `src/pipeline/fixtures.py`**
>
> Three functions, each producing an AnnData structurally identical to the real
> dataset described above, written to `tests/fixtures/`:
>
> - `make_fake_ibdverse(n_cells=2000, seed=0)` — symbols as index *including
>   `-1` duplicates*, `gene_ids` column, all the `.obs` columns, the seven focus
>   labels by exact name
> - `make_fake_smillie(n_cells=2000, seed=1)` — **symbols only, no Ensembl**,
>   `Health` 3-level, `Cluster` using the real subset names above
> - `make_fake_garrido(n_cells=1000, seed=2)` — **Ensembl index**,
>   `annotation_fine`, `disease` 3-level
>
> Raw integer counts (sparse CSR, ~3,500 median per cell). Overlap the gene sets
> only partially between fixtures — the mapping code must be exercised by genes
> that exist in one dataset and not another.
>
> **3. Gene identifier harmonisation — `src/pipeline/geneids.py`**
>
> This is the task most likely to silently corrupt results. Treat it seriously.
>
> - Build and **commit** a static symbol↔Ensembl mapping table. Generate it from
>   a versioned offline source (e.g. a pinned HGNC or Ensembl release file you
>   download once during development and commit). **No network calls at runtime.**
> - `to_ensembl(symbols) -> (ensembl_ids, report)` handling: current symbols,
>   withdrawn/alias symbols, one-to-many ambiguity, and our `-1` suffixed
>   duplicates.
> - Report must give: mapped count, unmapped list, ambiguous list.
>   **Fail loudly below 90% mapping.**
> - `harmonise(adatas: dict[str, AnnData]) -> dict[str, AnnData]` putting every
>   dataset on Ensembl IDs, and returning the intersection size for each pair.
> - Test: round-tripping Smillie's symbol space must not silently drop genes that
>   are present under an alias.
>
> **4. Gene filter — `src/pipeline/genefilter.py`**
>
> `is_excluded(symbol) -> bool` plus `filter_genes(df, ...) -> (df, report)`.
>
> Exclude: `MT-`, ribosomal (`RPL`, `RPS`, `MRPL`, `MRPS`), `MALAT1`, `NEAT1`,
> `XIST`, heat-shock (`HSP`), histones (`H1-`, `H2A`, `H2B`, `H3-`, `H4-`),
> immunoglobulin and TCR segments (`IGH`, `IGK`, `IGL`, `TRBV`, `TRAV`, `TRGV`,
> `TRDV`), Ensembl-only `AC`/`AL`/`AP` loci, and any `-1` symbol whose base twin
> is present. Report counts per category. Unit-test every rule.
>
> **5. Signature scoring — `src/pipeline/signatures.py`**
>
> Our ileal atlas has one undifferentiated fibroblast label. Rather than
> clustering, we score cells against published marker sets.
>
> `score_signature(adata, genes, *, method="mean_zscore", control_size=50)`
> returning a per-cell score, with a background-matched control set (scanpy's
> `score_genes` approach is acceptable; implement the control matching explicitly
> and test it).
>
> Ship these as a committed YAML, `data/reference/signatures.yaml`:
> - `inflammatory_fibroblast`: PDPN, FAP, THY1, IL11, IL13RA2, IL24, CXCL5,
>   CXCL6, MMP1, MMP3, OSMR, IL1R1, TWIST1
> - `niche_fibroblast`: F3, SOX6, GREM1, RSPO3, WNT2B, PDGFRA
> - `inflammatory_monocyte`: S100A8, S100A9, FCN1, CD14, IL1B
> - `resident_macrophage`: CD163, MAF, CSF1R, SELENOP, C1QA, C1QB, C1QC
>
> **Validation test, and this one matters:** score the Smillie fixture's
> `Inflammatory Fibroblasts` cluster against all other fibroblast clusters. The
> inflammatory signature must separate them. If it doesn't, the scoring is wrong.
>
> **6. Pseudobulk — `src/pipeline/pseudobulk.py`**
>
> `pseudobulk(adata, group_keys, min_cells=10)` summing raw counts per group,
> returning counts plus a sample table. Default keys differ per dataset:
> IBDverse `("individual_id","label","condition")`,
> Smillie `("Subject","Cluster","Health")`,
> Garrido `("donor","annotation_fine","disease")`.
> Library-size normalisation as a separate optional step. Test that output shape
> is driven by donor count, not cell count.
>
> **7. Evidence loaders — `src/pipeline/evidence.py`**
>
> One function per source, each returning a tidy frame and emitting a channel
> parquet: `load_dge`, `load_replicability`, `load_genetics` (**explode the
> comma-separated parallel lists and assert 419 unique symbols**),
> `load_clinical_precedence`, `load_pinnacle`. All output Ensembl-keyed via task 3.
>
> **8. Cross-dataset replication — `src/pipeline/replication.py`**
>
> `check_replication(ranking, reference_pseudobulk, contrast)` — given our ranked
> genes and a second dataset's pseudobulk, report for each gene whether it is
> differentially expressed in the same direction in the reference, and summarise
> what fraction of the top 100 replicates.
>
> Intended use: does a target found in Crohn's ileum also move in UC colon.
> Must handle genes absent from the reference's gene space explicitly — report
> them as `not_testable`, never as `not_replicated`.
>
> **9. Score fusion — `src/pipeline/fuse.py`**
>
> `fuse(channels, weights, method="weighted_rank")` supporting `weighted_rank`
> and `borda`. Missing-gene policy is an explicit parameter, never a silent zero.
>
> **10. Benchmark harness — `src/pipeline/benchmark.py`**
>
> `evaluate(ranking, gold, nulls=...)` → `recall@100`, `precision@25`, `hits@20`,
> `AUPRC`, with bootstrap 95% CIs.
>
> Gold standards: PINNACLE 136, and Open Targets precedence tiers 1–2.
>
> Three nulls, all required:
> - uniformly random genes
> - **expression-matched** random genes, binned on mean expression and detection
>   rate — this is the one that matters
> - label-shuffled (re-rank with condition labels permuted)
>
> **Hard-code `TNFSF15` as a positive in every gold standard.** It is absent from
> clinical-precedence databases despite two phase-3 IBD trials. Add a test
> asserting its presence; without it our strongest candidate grades as a false
> positive.
>
> **11. Submission validator — `src/pipeline/validate.py`**
>
> CLI `python -m pipeline.validate submission.csv`. Checks: exactly 100 rows;
> `rank` 1–100 with no gaps or duplicates; no duplicate genes; every gene resolves
> to a current Ensembl ID; no excluded-category genes; warn if any pathway exceeds
> 10 genes (pathway lookup committed alongside). Non-zero exit on failure.
>
> **12. End-to-end smoke test**
>
> `make all` builds all three fixtures, harmonises their gene spaces, runs every
> loader, scores signatures, produces ≥3 channel parquets, fuses them, benchmarks
> against both gold standards with all three nulls, runs the cross-dataset
> replication check, emits a top-100 CSV and validates it — **offline, no real
> atlas, passing in CI**.
>
> ### Definition of done
>
> - `make test` passes, ≥80% coverage on `src/pipeline/`
> - `make all` runs end-to-end offline
> - Every public function type-annotated with a docstring
> - `src/pipeline/README.md` showing how to swap each fixture for the real file
>   (one path change per dataset)
> - PR description lists every assumption and every place you guessed
>
> ### Out of scope
>
> Foundation models, Geneformer, GPU code, in-silico perturbation, batch
> correction or atlas integration, runtime network calls, and the actual ranking.
> Build the frame; we fill it.

---

# TICKET 2 — run in parallel, separate branch

Independent of ticket 1: different files, different branch (`evidence-api`).
No shared modules, so the two can run at once without conflicts.

## THE PROMPT

> **Task: build an Open Targets evidence client and a pathway annotation table.**
>
> Repo: `github.com/brunohawkins/imperial-biohack-2026`. Branch off `main` as
> `evidence-api`. Python 3.12, `uv`. Open a PR when done.
>
> **Do not touch `src/pipeline/`** — another agent is working there. Everything
> here goes in `src/evidence/`.
>
> ### Context
>
> We rank drug targets for inflammatory bowel disease. We need the druggability,
> safety and essentiality layer: for any gene, is it a plausible drug target at
> all, and would hitting it be dangerous.
>
> ### Part A — Open Targets client, `src/evidence/opentargets.py`
>
> Endpoint `https://api.platform.opentargets.org/api/v4/graphql`, data version
> 26.09. The published docs are several releases stale; the notes below are from
> a live API session and supersede them.
>
> **Four things the docs get wrong:**
> 1. **EFO disease IDs are dead — the platform moved to MONDO.** Use
>    `MONDO_0005265` (IBD), `MONDO_0005011` (Crohn's), `MONDO_0005101` (UC).
>    A legacy EFO id returns `disease: null` with **HTTP 200** — silent failure.
>    Assert non-null on every disease query.
> 2. **`knownDrugs` and `knownDrugsAggregated` no longer exist.** Use
>    `drugAndClinicalCandidates`.
> 3. Removed fields: `isApproved`, `hasBeenWithdrawn`,
>    `maximumClinicalTrialPhase` → now `maximumClinicalStage`, an **enum string,
>    not a number**.
> 4. The known-drug datasource id is **`clinical_precedence`**, not `chembl`.
>    Querying `{id:"chembl"}` returns zero rows without erroring.
>
> **The query that does most of the work** — `targets(ensemblIds: [...])`, plural,
> accepts **100 Ensembl IDs per request** (measured: 290 KB, ~1.0 s). It carries
> `isEssential`, `depMapEssentiality`, `tractability`, `prioritisation`,
> `subcellularLocations`, `drugAndClinicalCandidates`, `safetyLiabilities`.
>
> Implement:
> - `get_targets(ensembl_ids: list[str]) -> DataFrame` — chunks into 100s, retries
>   with backoff, caches responses to disk under `data/cache/opentargets/` keyed
>   by a hash of the request. **Cached results must be reusable offline.**
> - `get_disease_associations(mondo_id, datasources=None, size=3000) -> DataFrame`
> - `build_druggability_channel(ensembl_ids) -> parquet` emitting
>   `outputs/scores/druggability.parquet` with the standard columns
>   (`ensembl_id`, `gene_symbol`, `score`) — score composed from tractability
>   bucket, membrane/secreted status, and clinical stage. Document the weighting
>   in the docstring; keep it a single readable function so we can tune it.
> - `build_safety_flags(ensembl_ids) -> DataFrame` — a separate non-score table
>   with `is_pan_essential`, `depmap_score`, `has_safety_event`,
>   `safety_liabilities`. **Safety is a flag, not a score** — we want to see it,
>   not silently fold it into a ranking.
>
> Ship a **committed snapshot** of the results for the ~2,000 genes in
> `data/reference/` so the pipeline runs offline. Include the query date and
> data version in the file.
>
> ### Part B — pathway annotation, `src/evidence/pathways.py`
>
> We must cap any single pathway at ~10 genes in the final 100, so we need gene →
> pathway membership.
>
> - Build a committed lookup `data/reference/gene_pathways.tsv`
>   (`ensembl_id`, `gene_symbol`, `pathway_id`, `pathway_name`, `source`) from
>   **Reactome** and **GO biological process**, restricted to immune, inflammatory,
>   cytokine-signalling, extracellular-matrix and chemotaxis terms.
> - Also hand-curate a small `data/reference/ibd_axes.tsv` assigning genes to the
>   coarse axes we actually reason about, since Reactome is too granular for a
>   diversity quota: `IL1`, `TNF`, `IL23_Th17`, `JAK_STAT`, `gp130_IL6_OSM`,
>   `integrin_trafficking`, `chemokine_recruitment`, `innate_sensing_autophagy`,
>   `fibrosis_TGFb`, `S1P`, `epithelial_barrier`, `epigenetic_regulator`.
>   Seed it from the gene lists in `docs/BIOLOGY_PRIMER.md` §4 and extend.
> - `assign_axes(genes) -> DataFrame` and
>   `check_diversity(ranked_genes, max_per_axis=10) -> report`.
>
> ### Part C — results report, `src/evidence/report.py`
>
> `make_report(ranking, benchmark_results, out_path)` producing a single
> self-contained HTML file: the top 100 with scores per channel, benchmark
> metrics against both gold standards with their null comparisons, axis-diversity
> breakdown, and flags for anything excluded or safety-flagged.
>
> No JS frameworks, no CDN links — inline CSS, works offline, prints sensibly.
>
> ### Definition of done
>
> - `pytest` passes; network-dependent tests marked and skippable
> - Every API call cached; the full flow runs offline from committed snapshots
> - `data/reference/gene_pathways.tsv` and `ibd_axes.tsv` committed
> - PR lists the exact Open Targets data version used and the date queried
>
> ### Out of scope
>
> Anything in `src/pipeline/`. The atlases. GPU work. The ranking itself.

---

# TICKET 3 — foundation model harness

Branch `model-harness`, directory `src/models/`. Independent of tickets 1 and 2.

**Devin cannot run these models** (no GPU, no Helical credentials). It builds the
harness so that whoever has the GPU can run every model with one command.

## THE PROMPT

> **Task: build a harness for running and comparing single-cell foundation models.**
>
> Repo: `github.com/brunohawkins/imperial-biohack-2026`. Branch off `main` as
> `model-harness`. Python 3.12, `uv`. Everything in `src/models/`.
> **Do not touch `src/pipeline/` or `src/evidence/`** — other agents own those.
>
> ### Context
>
> We rank drug targets for inflammatory bowel disease from a single-cell atlas of
> Crohn's terminal ileum. We want to try several foundation models and compare
> them honestly. You will not run them — you are building the frame so someone
> with a GPU can.
>
> **The core problem you are solving: every model wants its input in a different
> shape, and feeding the wrong shape produces plausible garbage rather than an
> error.** Getting the adapters right is the whole job.
>
> ### Per-model input requirements — verified, honour exactly
>
> | Model | Counts | Gene IDs | Hard requirements |
> |---|---|---|---|
> | **Geneformer** | **raw, no normalisation** | **Ensembl** in `.var['ensembl_id']` | also needs `n_counts` in `.obs`. Never pre-select HVGs — the tokenizer normalises against its own corpus median. `emb_mode="cls"` for V2, `"cell"` for V1; mixing them silently yields garbage |
> | **scGPT** | raw accepted | **gene symbols** | must pass `data_is_raw=True`. Symbol matching loses genes — log how many. Helical's `scGPTConfig` defaults to `device="cpu"` and to the continual-pretrained checkpoint, not whole-human |
> | **UCE** | raw | **gene symbols, not Ensembl** | `--species` required. **Do not subset to HVGs** — it samples genes with probability proportional to expression, so subsetting breaks the design. Helical's `UCEConfig` defaults to the **4-layer** model; 4-layer and 33-layer embeddings are **not compatible** |
> | **TranscriptFormer** | raw | `ensembl_id` in `.var` | counts clipped at 30. Needs Python 3.11 and torch ≤2.5.1 — isolate it in its own environment |
> | **Tahoe-x1** | raw | — | Tx1-70M runs on a modest GPU; Tx1-3B needs Ampere+ |
> | **Cell2Sentence** | **normalised, not raw** | gene symbols | the odd one out. Autoregressive text generation, ~4k tokens per cell — infeasible over 300k cells. Cap the cell count hard |
>
> ### Tasks
>
> **1. Input adapters — `src/models/adapters.py`**
>
> `prepare_for(model_name, adata) -> AnnData` returning a copy shaped for that
> model, plus a report of what it changed and what it lost.
>
> Each adapter **must assert its own preconditions and fail loudly**: raw counts
> where raw is required, the right ID space, required `.obs`/`.var` fields
> present. Write one test per model asserting that the wrong input raises.
>
> A `validate_input(model_name, adata) -> list[Problem]` that checks without
> mutating, so we can dry-run before spending GPU time or credits.
>
> **2. Uniform runner — `src/models/runner.py`**
>
> ```python
> run_model(name, adata, *, backend="local"|"helical", out_dir, dry_run=False)
>     -> EmbeddingResult
> ```
> Writes embeddings to `outputs/embeddings/<model>.npy` with a sidecar JSON
> recording model version, backend, cell count, input hash, runtime and settings.
> `dry_run=True` validates and prints a cost/time estimate without executing.
>
> Backends behind one interface: `local` (the open-source package) and `helical`
> (hosted; stub the call out with a clear `NotImplementedError` naming the MCP
> tool to use — we wire that up ourselves).
>
> **3. Baselines — `src/models/baselines.py`, and these are not optional**
>
> Published benchmarks repeatedly find simple methods matching or beating
> foundation models on single-cell tasks. Without baselines we cannot claim the
> model contributed anything.
>
> Implement with the identical interface to `run_model`: **HVG + PCA** (2,000
> HVGs, 50 PCs), **scVI**, and **a random-projection control**. These run on CPU
> in minutes and are the yardstick.
>
> **4. Embedding evaluation — `src/models/evaluate.py`**
>
> Given an embedding and `.obs`, report:
> - **Disease separation:** can a logistic regression predict `condition` from
>   the embedding? **Split by donor, never by cell.** Report macro F1, not
>   accuracy — our classes are imbalanced
> - **Donor leakage:** can it predict `individual_id`? **High donor
>   predictability is a failure, not a success** — it means the embedding encodes
>   batch. Report both numbers side by side
> - **Batch leakage:** same against `bead_lot`, `chip_lot`, `gem_lot`
> - **Cell-type structure:** silhouette and ARI against `label`
> - **Seed variance:** run ≥3 seeds, report spread. A single run is not a result
>
> **5. Comparison report — `src/models/compare.py`**
>
> `compare(results: list[EmbeddingResult]) -> DataFrame + HTML`, one row per
> model and baseline, columns as above, **baselines included in the same table**
> rather than relegated to a footnote. Flag any model that fails to beat HVG+PCA.
>
> **6. Goal-state scoring scaffold — `src/models/goalstate.py`**
>
> Independent of any model: given an embedding matrix and `.obs`, compute
> per-cell-type state centroids and the shift metric
> `cos(perturbed, goal) - cos(original, goal)`. Plus an **expression-matched null
> sampler**: given a candidate gene, draw N random genes matched on mean
> expression and detection rate.
>
> The null sampler is the most important function in this ticket. Published work
> shows the perturbation shift correlates with how highly expressed a gene is, so
> a ranking without an expression-matched null is substantially an expression
> ranking. Test it: the matched sample's expression distribution must be
> statistically indistinguishable from the candidates'.
>
> **7. Config — `src/models/configs.yaml`**
>
> One block per model: package, version, ID space, counts requirement, device
> hints, memory estimate, known gotchas as free text. This doubles as our
> documentation; be thorough.
>
> ### Definition of done
>
> - `pytest` passes; all model-execution tests mocked
> - `python -m models.runner --dry-run --model geneformer --input <fixture>`
>   validates and prints an estimate without a GPU
> - Baselines run for real on a synthetic fixture in CI
> - README table of each model's requirements and failure modes
> - PR lists every assumption
>
> ### Out of scope
>
> Running the models, GPU code paths you cannot test, the Helical MCP calls
> themselves, and the ranking.

---

# TICKET 4 — in-silico perturbation pipeline (critical path)

Branch `perturb`, directory `src/perturb/`. Builds on what is already in `main`.

## THE PROMPT

> **Task: build the in-silico perturbation pipeline that turns foundation-model
> embeddings into a per-gene target score.**
>
> Repo `github.com/brunohawkins/imperial-biohack-2026`, branch off `main` as
> `perturb`. Python 3.12. Use `uv sync --inexact` (a plain `uv sync` strips
> jupyterlab, matplotlib and modal from our environment). Everything new goes in
> `src/perturb/`. Do not modify `src/pipeline/` beyond importing from it.
>
> ### What already exists — read these first
>
> - `src/pipeline/` — your PR #1, merged. Reuse its gene filter, ID mapping,
>   channel writer and benchmark harness.
> - `src/fm_run/build_fm_input.py` — builds `data/atlas/fm_input_focus.h5ad`:
>   17,433 focus cells, raw counts, `.var['ensembl_id']`, `.var['gene_symbol']`,
>   `.obs['n_counts']`, `condition`, `label`, `individual_id`. **Gitignored — you
>   will not have it. Generate a structurally identical fixture.**
> - `src/fm_run/modal_embed.py` — runs Helical models on a Modal GPU and writes
>   `emb_<model>.npy` plus `emb_<model>_obs.csv` (row-aligned to the input).
> - `src/fm_run/evaluate_embeddings.py` — current baseline result: HVG+PCA
>   separates inflamed from healthy at median macro-F1 **0.734** (donor-split CV).
> - `data/reference/` — evidence, gold standards, `ibd_mechanisms.tsv`,
>   `opentargets_target_annotation.csv` (tractability, essentiality, safety).
>
> ### The method — follow Helical's published recipe exactly
>
> A perturbation is an edit to the **expression matrix**, not to an embedding.
> The model must see the perturbed counts; editing embeddings measures nothing.
>
> **1. Candidate shortlist — `src/perturb/shortlist.py`**
>
> Do **not** perturb the genome. Published work using foundation models for
> target ranking re-ranks a short evidence-backed list; genome-wide scans drown in
> expression bias.
>
> Build the union of: genetics (419 colocalising genes), clinical precedence,
> PINNACLE 136 positives, the 45 curated genes, and genes significant in the
> atlas authors' DE for our focus cell types (`krzak_natgenet2026_table4_DGE.xlsx`,
> **sheet `no_CD_uninflamed-disease`** — that is inflamed vs healthy; the
> similarly-named `no_CD_inflamed-disease` is the wrong contrast). Then filter:
> - expressed: detected in ≥5% of control cells of at least one focus cell type
> - not excluded by `pipeline.genefilter`
> - not pan-essential (`opentargets_target_annotation.csv`, `is_essential`)
>
> Target **150–400 genes**. Make the cap a parameter. Write
> `outputs/perturb/shortlist.tsv` with the reason each gene is included.
>
> **2. Combined perturbation file — `src/perturb/build_file.py`**
>
> One `.h5ad` so each model needs exactly one embedding job (per-gene jobs each
> pay a fixed fee). Add `.obs['perturbation']`:
>
> | Block | Cells | `perturbation` |
> |---|---|---|
> | Reference | healthy cells per focus type, unedited | `reference` |
> | Control | inflamed cells per focus type, unedited | `control` |
> | One per candidate | a copy of the control cells with that gene **set to 0** | gene symbol |
> | Null | a copy of the control cells with a **random expression-matched gene** set to 0 | `null_<n>` |
>
> - **Knockout = set to 0.** Do not scale counts down: Geneformer reads gene
>   *rank*, so a partial knockdown can produce an identical input.
> - **Nulls are mandatory and matched.** Draw ≥5 per expression bin, matched on
>   mean expression and detection rate in the control cells. Without them a raw
>   shift is substantially an expression ranking — published work found no gene
>   survives correction against expression-matched nulls when they are omitted.
> - Copied cells get unique `obs_names`: `<cell>__<perturbation>`.
> - Change only count values and add the column; keep `.var` and every existing
>   `.obs` column untouched.
>
> **File size is the constraint.** Total cells = reference + control ×
> (1 + n_genes + n_nulls). Parameterise control cells per type (default 40) and
> which focus types to include (default the four with replicability R ≥ 0.5 and
> enough healthy cells: `Fibroblasts`, `Macrophages CD163-lo`,
> `Macrophages CD163-hi`, `Macrophages ITGA4+`). **Print the projected cell count
> before writing, and refuse above a `--max-cells` limit (default 150,000).**
>
> **3. Scorer — `src/perturb/score.py`**
>
> Input: the embedding `.npy` + its row-aligned obs CSV for the combined file.
> Within each cell type, in the model's own embedding space:
> - `H` = centroid of `reference` cells of that type
> - per control cell *i* and condition *g*:
>   `shift = (d(control_i, H) − d(g_i, H)) / d(control_i, H)`, cosine distance.
>   Positive = moved toward healthy
> - gene score = mean shift; **report it as a margin over the null distribution**
>   (z-score and empirical p against the matched nulls), never as raw shift
> - **identity check**: a perturbed cell must still be nearest its own cell-type
>   centroid. A gene that "heals" cells by making them stop looking like their cell
>   type is a red flag — flag it, do not reward it
> - combine across cell types by taking the max z with the cell type recorded
>
> Output `outputs/scores/perturbation_<model>.parquet` in the channel contract
> (`ensembl_id`, `gene_symbol`, `score`) plus `outputs/perturb/<model>_detail.tsv`
> with per-cell-type shifts, null z, p, identity-check result.
>
> **4. Multi-model agreement — `src/perturb/agree.py`**
>
> Given several `perturbation_<model>.parquet`, emit `perturbation_consensus.parquet`.
> **A gene counts as a hit only if it beats its null in at least two models.**
> That is Helical's own criterion; implement it as the default.
>
> **5. Sanity checks the PR must show passing on the fixture**
> - a planted gene whose knockout moves the fixture's control cells toward
>   reference must rank first
> - a planted highly-expressed but irrelevant gene must **not** rank highly once
>   the matched null is applied
> - the identity check must catch a planted gene that collapses cell identity
>
> ### Definition of done
> `pytest` green; `python -m perturb.build_file --dry-run` prints the projected
> size; README with the exact command sequence: shortlist → build → upload →
> embed (`src/fm_run/modal_embed.py` or Helical hosted) → score → agree.
>
> ### Out of scope
> Running the models, GPU code, the Helical MCP calls, and the final ranking.
