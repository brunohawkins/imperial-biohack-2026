# Devin spec — pipeline scaffold

Paste the block below into Devin. Grant it access to
`github.com/brunohawkins/imperial-biohack-2026` (private) first.

**Scope note:** this ticket deliberately excludes anything needing the 2 GB atlas
or a GPU. Devin builds the deterministic, testable half; we keep the model work.

---

## THE PROMPT

> **Task: build a working scaffold for a drug-target ranking pipeline.**
>
> Repo: `github.com/brunohawkins/imperial-biohack-2026`, branch off `main` as
> `scaffold`. Python 3.12. Use `uv` for dependency management. Open a PR when done.
>
> ### Context
>
> We are a hackathon team ranking the top 100 drug targets for inflammatory bowel
> disease. We have a single-cell RNA-seq atlas of Crohn's disease terminal ileum
> and a set of published evidence tables. We need a scaffold that loads the
> evidence, filters genes, merges scoring channels, benchmarks a ranked list, and
> validates the submission CSV.
>
> **You do not have the atlas.** `data/atlas/IBDverse_TI_atlas_300k_cells.h5ad` is
> 2 GB and gitignored. Anything that would need it must work against a small
> synthetic fixture you generate yourself (see task 2). Do not attempt to download
> the real atlas.
>
> ### What already exists in `data/reference/` (all committed, read them)
>
> | File | Contents |
> |---|---|
> | `krzak_natgenet2026_table4_DGE.xlsx` | Differential expression, 8 sheets. Use sheet `no_CD_inflamed-disease`. Columns: `cohort, manual_annotation, category, gene_symbol, log2fc, qvalue_bh_allcelltypes, test_statistic, mean_counts, n_cells, significant` |
> | `krzak_natgenet2026_tables_1-2-5-6.xlsx` | Sheet `TableS5`: columns `R, manual_annotation, category`. Per-cell-type reproducibility |
> | `alegbe_nature2026_table2_419_effector_genes.tsv` | IBD GWAS colocalisation. Columns `loci_ID, gwas_trait, gwas_lead, symbol, interaction, max_PPH4, monogenic_ibd_genes, OTG_ibd_coloc_genes` |
> | `alegbe_nature2026_table3_celltype_variance.tsv` | Columns `loci_ID, symbol, tissue, label_new, category_new, variance_explained, median_expression` |
> | `krzak_45_ibd_effector_genes.csv` | 45 curated IBD genes |
> | `opentargets_ibd_clinical_precedence.csv` | Columns `tier, gene_symbol, clinical_precedence_score, note` |
> | `pinnacle_ibd_positives_136_raw.tsv` | 136 phase-2+ IBD targets |
> | `pinnacle_ibd_negatives_1377.tsv` | 1,377 druggable non-IBD proteins |
> | `label_map_h5ad_to_suppl.csv` | Columns `h5ad_label, suppl_label, replicability_R, note` |
>
> ### Non-negotiable conventions
>
> 1. **Ensembl gene IDs are the join key everywhere.** Gene symbols are ambiguous:
>    24 symbols in our atlas are duplicated with a `-1` suffix (e.g. `RGS5`,
>    `RGS5-1`). Carry `gene_symbol` alongside for humans, but never join on it.
> 2. **Every scoring channel writes `outputs/scores/<channel>.parquet`** with
>    exactly these columns: `ensembl_id` (str), `gene_symbol` (str), `score`
>    (float64, higher is better). Nothing else. This contract is how five people
>    work in parallel — do not change it.
> 3. **Cell-type labels differ between the atlas and the supplementary tables** —
>    nine of them. `CD163-lo` in the atlas is `CD163+` in the tables, and so on.
>    Any code joining the two **must** go through `label_map_h5ad_to_suppl.csv`.
>    A naive merge silently drops our two largest macrophage populations; add a
>    test that fails if a join loses rows.
>
> ### Tasks
>
> **1. Project structure and dependencies**
>
> Create `src/pipeline/` as an installable package with `pyproject.toml`
> (Python 3.12, `uv`). Dependencies: pandas, pyarrow, numpy, scanpy, anndata,
> openpyxl, pytest. Add a `Makefile` with `make test`, `make lint`, `make all`.
>
> **2. Synthetic atlas fixture — `src/pipeline/fixtures.py`**
>
> A function `make_fake_atlas(n_cells=2000, seed=0) -> AnnData` producing a file
> structurally identical to the real one so downstream code is testable:
> - raw integer counts in `.X` (sparse CSR, Poisson-ish, ~3,500 counts/cell median)
> - `.var` with `gene_ids` (fake but well-formed `ENSG...`), `feature_types`; index
>   is gene symbols including a few deliberate `-1` duplicates
> - `.obs` with `individual_id` (~40 donors), `condition`
>   (`Healthy`/`CD_uninflamed`/`CD_inflamed`), `label` (use the real 57 label names
>   from `label_map_h5ad_to_suppl.csv` plus the focus types listed below),
>   `category`, `cohort` (`Discovery`/`Replication`), `sex`, `age_binned_10`
>
> Focus cell types to include by name: `Fibroblasts`, `Macrophages CD163-lo`,
> `Macrophages CD163-hi`, `Macrophages ITGA4+`, `Macrophages CCL3/4+ CXCL9/10+`,
> `Monocytes S100A8/9+`, `Monocytes SOD2+`.
>
> Write it to disk under `tests/fixtures/` so tests are fast and deterministic.
>
> **3. Gene filter — `src/pipeline/genefilter.py`**
>
> `filter_genes(df, *, drop_categories=True, protein_coding_only=True) -> df`
> plus a pure predicate `is_excluded(symbol) -> bool`.
>
> Exclude: mitochondrial (`MT-`), ribosomal (`RPL`, `RPS`, `MRPL`, `MRPS`),
> `MALAT1`, `NEAT1`, `XIST`, heat-shock (`HSP`), histones (`H1-`, `H2A`, `H2B`,
> `H3-`, `H4-`), immunoglobulin and TCR segments (`IGH`, `IGK`, `IGL`, `TRBV`,
> `TRAV`, `TRGV`, `TRDV`), Ensembl-only `AC`/`AL`/`AP`-prefixed loci, and any
> symbol ending in `-1` that has a base-symbol twin in the same frame.
>
> Return a report: how many genes dropped per category. Unit-test every rule.
>
> **4. Evidence loaders — `src/pipeline/evidence.py`**
>
> One function per source, each returning a tidy DataFrame, each emitting a
> channel parquet:
> - `load_dge(path, sheet="no_CD_inflamed-disease", cell_types=None)`
> - `load_replicability(path) -> {suppl_label: R}`
> - `load_genetics(path)` — **important:** the 419-gene file is one row per
>   *locus*, with `symbol` and `max_PPH4` as comma-separated parallel lists.
>   Explode and zip them. Assert the result has 419 unique symbols
> - `load_clinical_precedence(path)`
> - `load_pinnacle(pos_path, neg_path) -> (positives, negatives)`
>
> Map all gene symbols to Ensembl IDs. Use `pyensembl` or a static mapping file you
> generate and commit — do not call a network API at runtime. Report the mapping
> rate; fail loudly if under 90%.
>
> **5. Pseudobulk — `src/pipeline/pseudobulk.py`**
>
> `pseudobulk(adata, group_keys=("individual_id","label","condition"), min_cells=10)`
> summing raw counts per group, returning a counts matrix plus a sample table.
> Drop groups under `min_cells`. Library-size normalise as a separate, optional
> step. Test against the synthetic fixture: assert column sums are preserved and
> that donor count, not cell count, drives the output shape.
>
> **6. Score fusion — `src/pipeline/fuse.py`**
>
> `fuse(channels: list[Path], weights: dict[str,float], method="weighted_rank")`.
> Support `weighted_rank` (rank-normalise each channel, then weighted sum) and
> `borda`. Handle genes missing from some channels explicitly — do not silently
> treat absent as zero; make the policy a parameter.
>
> **7. Benchmark harness — `src/pipeline/benchmark.py`**
>
> `evaluate(ranking, gold, nulls=...)` returning `recall@100`, `precision@25`,
> `hits@20`, `AUPRC`, and bootstrap 95% CIs.
>
> Gold standards: PINNACLE (use the **136** file, not 114) and Open Targets
> clinical precedence tiers 1–2.
>
> Three null models, all required:
> - uniformly random genes
> - **expression-matched** random genes — match on mean expression and detection
>   rate, binned. This is the important one
> - label-shuffled — re-run the ranking with condition labels permuted
>
> **Hard-code `TNFSF15` as a positive** in every gold standard. It is absent from
> clinical-precedence databases despite two phase-3 IBD trials; without this, our
> strongest candidate scores as a false positive. Add a test asserting it is present.
>
> **8. Submission validator — `src/pipeline/validate.py`**
>
> CLI: `python -m pipeline.validate submission.csv`. Checks: exactly 100 rows;
> `rank` is 1–100 with no gaps or duplicates; no duplicate genes; every gene
> resolves to a current Ensembl ID; no excluded-category genes; warn if any single
> pathway exceeds 10 genes (take pathway membership from a committed lookup).
> Exit non-zero on failure. Print a readable report.
>
> **9. End-to-end smoke test**
>
> `make all` should: build the fixture, run every loader, produce at least three
> channel parquets, fuse them, benchmark the fused ranking against both gold
> standards with all three nulls, emit a top-100 CSV, and validate it — with no
> network access and no real atlas. This must pass in CI.
>
> ### Definition of done
>
> - `make test` passes, ≥80% coverage on `src/pipeline/`
> - `make all` runs end-to-end offline on the synthetic fixture
> - Every public function has a type-annotated signature and a docstring
> - A `README.md` in `src/pipeline/` showing how to swap the fixture for the real
>   atlas (one path change)
> - PR description lists every assumption you made and every place you guessed
>
> ### Explicitly out of scope
>
> Foundation models, Geneformer, GPU code, in-silico perturbation, any network
> calls at runtime, and the actual target ranking. Build the frame; we fill it.
