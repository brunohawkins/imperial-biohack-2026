# pipeline — scaffold for the IBD target ranking

The deterministic half of the project: no GPU, no foundation model, no network at
run time. It runs end to end on synthetic fixtures and is built so that each real
atlas drops in with one path change.

```sh
make test          # 250+ tests, coverage on src/pipeline (fails under 80%)
make lint          # ruff check + format check
make all           # end-to-end smoke run on fixtures -> outputs/smoke/
```

The targets go through `uv run`, which installs what is missing into `.venv` and
leaves everything else alone. If you sync by hand, use `uv sync --inexact`: a plain
`uv sync` removes every package that is not in `uv.lock`, which includes the
notebook stack from `requirements.txt` (jupyterlab, matplotlib, modal).

## The three things the rubric scores

Any candidate top-100 (`rank` plus `gene` or `gene_symbol`) can be described with
one command:

```sh
uv run python -m pipeline.evidence                           # once: write the evidence channels to outputs/scores/
uv run python -m pipeline.provenance outputs/submission_v0.csv
uv run python -m pipeline.validate   outputs/submission_v0.csv
```

| Rubric item | What you get | Where |
|---|---|---|
| Functional score: mechanisms recovered | `mechanisms N/24 (core M/17); missed: [...]` and `outputs/mechanism_coverage.tsv` | `mechanisms.coverage(ranked_genes)` |
| | `mechanisms@100` beside `recall@100`, against the same three nulls | `benchmark.evaluate(...)` |
| Ranking quality: the gene filter | `outputs/filter_report.tsv` (one row per rule: what it removes, how many, examples) and `outputs/filter_dropped.tsv` (every dropped gene and its rule) | `genefilter.filter_genes`, `filter_report` |
| Rationale: per-gene provenance | `outputs/provenance.tsv`: rank, symbol, Ensembl ID, one `score_<channel>` per channel, `n_channels_supporting`, `mechanism`, `cell_type_expressed`, `direction`, `clinical_stage`, `why` | `provenance.provenance(...)` |
| Rationale: worked example | a paragraph for one gene across every channel | `provenance.explain("ITGA4")` |

`direction` is `activate` for the loss-of-function genes in
`provenance.NEEDS_ACTIVATION` (IL10, IL10RA, IL10RB, NOD2, XIAP, TNFAIP3, ...) and
`inhibit` otherwise. `inhibit` is the working assumption, not evidence.

The mechanism table is `data/reference/ibd_mechanisms.tsv` (24 mechanisms; the 17
established ones are `mechanisms.CORE_MECHANISMS` and loading fails if any is
missing). The validator uses the same table for its "more than 10 genes in one
mechanism" warning.

## Swapping a fixture for the real atlas

One line per dataset in [`paths.py`](paths.py):

```python
ATLAS_PATHS = {
    "ibdverse": REPO_ROOT / "data/atlas/IBDverse_TI_atlas_300k_cells.h5ad",
    "smillie": REPO_ROOT / "data/atlas/smillie_2019_colon_UC_atlas_365k.h5ad",
    "garrido": REPO_ROOT / "data/atlas/garrido_trigo_2023/garrido_trigo_2023_ibd_colon.fine_annotated.h5ad",
}
```

Everything downstream reads `ATLAS_PATHS`. While any entry is still a fixture,
`make all` writes to `outputs/smoke/`; once all three are real it writes to
`outputs/`. Fixture-derived numbers never land in `outputs/scores/`.

What to expect on the real files (the fixtures reproduce each of these):

| Dataset | Gene axis | Notes |
|---|---|---|
| IBDverse | symbols, Ensembl in `var['gene_ids']` | IDs are used as given; 24 `-1` twins keep their own IDs. IDs retired since the 2018 annotation are refreshed to the current ID of the same symbol (SOD2: `ENSG00000112096` -> `ENSG00000291237`) and the original is kept in `var['source_id']`. Loading the full matrix needs roughly 8 GB of RAM; this was not run here. |
| Smillie | symbols only | 17,637 of 21,784 names map (81.0%). 4,006 of the rest are clone names (`RP11-...`, `AC000003.2`) that never had a symbol; of real symbols 99.2% map, 1,606 of them through a previous symbol or alias (`SEPP1` -> SELENOP). 8 are ambiguous and dropped; 46 pairs collapse onto one ID and are summed. |
| Garrido | Ensembl index | The donor column is `donor_id` (not `donor`), so that is the pseudobulk key. |

The 90% mapping rule is applied to gene symbols; unmapped clone names are counted
and listed separately (`MappingReport.unnamed_loci`) instead of failing the run.
`MappingReport.raw_rate` is the plain mapped/total figure.

## The channel contract

Every scoring channel is `outputs/scores/<channel>.parquet` with exactly
`ensembl_id` (string), `gene_symbol` (string), `score` (float64, higher is better),
one row per gene. `channels.write_channel` validates before writing and refuses to
overwrite a parquet that is not in this shape; `channels.read_channel` rejects
anything else.

## Modules

| Module | Purpose |
|---|---|
| `paths` | file layout, `ATLAS_PATHS` |
| `fixtures` | `make_fake_ibdverse / _smillie / _garrido`: synthetic AnnData with the real files' columns, labels and ID conventions, and planted signal |
| `geneids` | `to_ensembl` (current > previous > alias, ambiguity, `-1` twins, report, fails under 90%), `harmonise`, `to_symbol` |
| `genefilter` | `is_excluded`, `filter_genes`, `filter_report` |
| `labels` | the nine renamed cell labels; `join_on_label` raises rather than lose rows |
| `signatures` | `score_signature` with explicit expression-matched controls; `signatures.yaml` |
| `pseudobulk` | `pseudobulk(adata, group_keys, min_cells=10)`, `normalise`, `DEFAULT_GROUP_KEYS` |
| `evidence` | `load_dge`, `load_replicability`, `load_genetics`, `load_celltype_variance`, `load_clinical_precedence`, `load_pinnacle` |
| `channels` | the parquet contract |
| `fuse` | `weighted_rank` and `borda`; `missing=` must be chosen (`error` by default) |
| `mechanisms` | `coverage`, `coverage_table`, `coverage_summary` |
| `benchmark` | `evaluate`: recall@100, precision@25, hits@20, AUPRC, mechanisms@100; bootstrap CIs; random, expression-matched and label-shuffled nulls; TNFSF15 forced into every gold standard |
| `provenance` | `provenance`, `explain`, `describe_candidate` |
| `replication` | `check_replication` against a second dataset's pseudobulk; absent genes are `not_testable` |
| `validate` | `python -m pipeline.validate submission.csv` |
| `run_all` | the smoke run behind `make all` |

Every join, map and filter logs `n_in -> n_out` (WARNING when something is lost),
and every assumption about a reference table is asserted with the file and field
in the message.

## Regenerating the gene map

`data/reference/hgnc_gene_map.tsv` is a slimmed copy of the HGNC complete set of
2026-10-06 (sha256 pinned in `scripts/build_gene_map.py`). `make gene-map`
rebuilds it and is the only thing that touches the network.
