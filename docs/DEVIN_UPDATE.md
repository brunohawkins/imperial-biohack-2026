# Devin briefing — status as of Sat 28 Nov 2026, evening

Paste this whole file into the Devin session. Task specs live in `docs/DEVIN_TASKS.md`; this file is the context and current state.

## 1. The goal
Imperial BioHack x Anthropic, Helical track. Submit a **ranked top-100 IBD (Crohn's) drug-target CSV** plus a half-page rationale. Hacking ends **Sun 29 Nov 12:00**. We get two submissions and the best one counts.
Scoring: hit recovery vs a hidden list 35, ranking quality 15, pathway/functional coverage 25, rationale 25. We must beat a plain DE baseline.
The hidden list comes from **genetic, clinical and experimental evidence**, not from this dataset. Many true targets (IL23A, IL12B, IL6, TNF) are flat or undetected here, so our ranking fuses data signals with external priors.

**Decision:** we are **not adding external single-cell datasets** (no Kong/Martin/Smillie harmonisation). The atlas plus Helical/Geneformer is the engine. Open Targets and Amass priors are a weight and a filter.

## 2. The data (IBDverse terminal ileum, Krzak et al. Nat Genet 2026)
- `IBDverse_TI_atlas_300k_cells.h5ad`: 300,000 cells × 33,538 genes of **raw UMI counts** (10x 3′), CSR float32 with integer values. **Not in git.** It's on the Modal Volume `ibdverse` (see DEVIN_TASKS task 0).
- Loading X densely needs about 7 GB, so stream or use backed mode, or use a Modal box with ≥32 GB RAM.
- **Key every gene join on `var['gene_ids']` (Ensembl).** Symbols carry a `-1` de-dup suffix that collides with real genes such as `NKX6-1`.
- 343 donors with one biopsy each: 232 Healthy, 47 CD_uninflamed, 64 CD_inflamed. **The unit of replication is the donor (`individual_id`); cells are never replicates.**
- CD donors have about 4× more cells than healthy donors.
- Confounders: age (CD is younger) and chip-b (concentrated in CD_inflamed). Use covariates `age_binned_10`, `sex`, `chip_b`.
- `cohort` splits donors into Discovery and Replication, which we use for replication filtering.
- Focus labels are kept in full (69k cells): `Fibroblasts, Macrophages CD163-lo, Macrophages CD163-hi, Macrophages ITGA4+, Macrophages CCL3/4+ CXCL9/10+, Monocytes S100A8/9+, Monocytes SOD2+`. **Other labels are subsampled, so their proportions are not biological.**
- Data quality:
  - The data is not QC-filtered.
  - CD163-lo macrophages and the monocytes are low-UMI (~1k). Drop cells with fewer than 500 detected genes before Geneformer.
  - Ambient epithelial genes (DEFA5/6, REG1A/3A, IGKC) contaminate the myeloid cells; exclude them.

## 3. What exists now (on the laptop; see the git note below)
| Path | What |
|---|---|
| `src/explore_dataset.py` | Streams the h5ad and writes `data/processed/pseudobulk_focus.h5ad` (1,728 donor×label rows, raw counts plus metadata plus `n_cells`), cell QC and gene stats |
| `src/de_pseudobulk.py` | PyDESeq2 `~age+sex+chip_b+condition`, min 10 cells; **finished**, writing `results/de/*.csv` and `de_long.csv.gz` |
| `src/fetch_opentargets.py` | Open Targets 26.09 associations for Crohn's, IBD and UC, written to `data/priors/opentargets_*.csv` |
| `data/priors/ibd_clinical_targets_curated.csv` | Approved and pipeline IBD targets, partly from Amass TrialCore |
| `data/priors/ibdverse_paper_effector_genes.txt` | The paper's 45 GWAS effector genes |
| `src/rank_targets.py` | **Claude owns this; don't edit it.** Builds `results/gene_evidence.csv` (one row per gene: DE, expression, OT, clinical and paper-GWAS columns, `excluded`, sub-scores) and three rankings |
| `results/baseline_de_top100.csv`, `priors_only_top100.csv`, `composite_v0_top100.csv` | Columns `rank,gene,ensembl_id,score` |

**DE results:** significant genes at padj < 0.05 (inflamed vs healthy) are CD163-hi 3,128, ITGA4+ 1,412, fibroblasts 941, CD163-lo 651, CXCL9/10+ 86, S100A8/9+ monocytes 30, SOD2+ 9. 931 genes replicate across cohorts. Uninflamed vs healthy is almost null.

**Internal recall:**
| Ranking | Curated drug targets (of 34) | Paper GWAS genes (of 45) |
|---|---|---|
| DE baseline | 2 | 1 |
| Priors only | 14 | 43 (circular) |
| Composite v0 | 11 | 18 |

**Known gaps (driving v1):**
- OSM, IL1B and TREM1 are missed because the disease-expanded monocytes have almost no healthy counterparts. v1 adds a disease-state marker score.
- TNF sits at #125 and JAK1 at #311, so the clinical weight needs raising.
- Whether to exclude PTGS1/2 (NSAIDs cause flares) is pending.
- We need foundation-model (Geneformer) and ligand–receptor signals; that's your job.

## 4. Your priorities (specs in `docs/DEVIN_TASKS.md`)
1. **T1 — Geneformer in-silico deletion on Modal** (`src/modal_isp.py`). The highest value, because it's the "model use" story in the rationale. Output: `results/fm/isp_scores.parquet` with columns `gene_id, label, n_cells, shift_toward_healthy, delta_norm, z_vs_null`. Candidate list: `results/candidates.txt`; Claude will generate it from `gene_evidence.csv`. Until then, use the top 1,500 by `composite_v0` plus the curated targets.
2. **T5 — LIANA ligand–receptor shift** (`src/modal_liana.py`). The expected positives are OSM→OSMR and IL1B→IL1R1.
3. **T3 + T4 — submission validator plus pathway-diversity re-ranker.**
4. T6 robustness and T7 scGPT only if time and budget allow.

**Hand-back deadlines:** T1 smoke test by about 20:00 Sat. The full T1 and T5 outputs by about 07:00 Sun, so they make submission 2.

## 5. Rules
- One task per branch (`devin/<task>`) and a small PR. Include the run command, smoke output and **Modal $ estimate** in the PR description.
- **Modal budget: $350 total.** Aim for about $100 on the T1 full sweep. Ask before any single run over $40.
- Never commit data or results parquet over 50 MB. No fixtures exist yet, so create `tests/fixtures/focus_2k.h5ad` (2k focus cells, about 2k genes) yourself from the Volume, and gitignore anything large.
- Keep output schemas exact; Claude's `rank_targets.py` will read them.
- If the Helical *platform* (hosted API) is needed, ask; we only have 5 credits. Use the **open-source `helical` pip package on Modal GPUs** instead.

## 6. Git note
As of this writing, **all work above is uncommitted on the laptop**; the remote `brunohawkins/imperial-biohack-2026` only has the scaffold. The user will commit and push before you start. If `src/de_pseudobulk.py` or `results/gene_evidence.csv` are missing in your checkout, ask.
