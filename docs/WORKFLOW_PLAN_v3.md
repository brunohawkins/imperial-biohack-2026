# Workflow plan v3: auditable target ranking (Sat 28 Nov evening → Sun 29 Nov 12:00)

This extends `WORKFLOW_PLAN.md`. The new principle is that **every step leaves a structured record**: what we did, why, the evidence and sources, the alternatives, and the pros and cons. The record is written by code, not by memory, so the rationale and the final ranking can be traced back to files.

Status key: ✅ done · 🟡 partly done · ⬜ to do. Priority: **P0** tonight (before submission 1 is final), **P1** overnight, **P2** Sunday morning.

---

## 1. Bookkeeping system (the "lab notebook")

### 1.1 Files (all in `ledger/`, committed)
| File | One row per | Columns | Written by |
|---|---|---|---|
| `decisions.csv` | decision (the **decision tree**: each row has a parent) | `decision_id, parent_id, stage, question, options, chosen, rationale, evidence_refs, source_ids, pros, cons, why_not_others, reversible, owner(Claude/Devin/human), timestamp, status(open/decided/revisited)` | `ledger.log_decision()` + human edits |
| `runs.jsonl` | script run | `run_id, stage, script, git_sha, params, inputs[{path, sha256}], outputs[], metrics{}, host(laptop/Modal/Helical), cost_usd, started, ended` | `ledger.log_run()`, called at the end of every script |
| `evidence_registry.csv` | claim about a gene or a fact | `claim_id, gene, claim, evidence_type(genetic/clinical/experimental/data/FM/literature), source_type(DOI/PMID/NCT/ChEMBL/OT/Amass/our_file), source_id, retrieved_via, retrieved_at, snippet, verified(yes/no/failed/pending), verifier` | fetch scripts, agents (closed-book), verifiers |
| `pruned/<stage>.csv` | pruned item | `item_type(cell/gene/donor/sample/pair), item_id, rule, threshold, observed_value, condition, why, source_id` | each filtering step |
| `queries/amass.jsonl`, `queries/web.jsonl`, `queries/api.jsonl` | external query | `query, tool, params, n_results, record_ids[], timestamp, agent` | every agent/API call |

### 1.2 Per-stage documents (`docs/stages/NN_<stage>.md`, generated from the ledger, then annotated)
Each stage document has the same sections:
- Goal.
- Inputs (with hashes).
- Method in plain language.
- Parameters table.
- **Pruned table.**
- Outputs.
- Key numbers.
- Decisions (linked to `decisions.csv`).
- Pros/cons.
- Open issues.
- Sources.

The stages are:
`00_intake` · `01_qc` · `02_pseudobulk` · `03_de` · `04_abundance` · `05_state_markers` · `06_ligand_receptor` · `07_fm_embeddings` · `08_fm_perturbation` · `09_prior_genetic` · `10_prior_clinical` · `11_prior_experimental` · `12_tractability_safety` · `13_filters` · `14_composite` · `15_tiers_diversity` · `16_evaluation` · `17_council` · `18_submission_rationale`

`src/ledger/build_docs.py` renders the tables. Claude then writes a short "interpretation" paragraph per stage, and **every number in it must come from a table** (see §8).

### 1.3 Retrofit what is already done (P0, about 45 min)
Honest record of what we pruned so far:

| Stage | What was pruned or filtered | Rule | Count | Why |
|---|---|---|---|---|
| QC | **No cells removed** for the pseudobulk | Decision D-01-01 | 0 | Pseudobulk sums are robust to a few bad cells. Removing low-UMI cells would disproportionately drop the low-UMI monocyte states. **Planned sensitivity run with standard QC** (n_genes ≥200, pct_mt ≤50%) |
| QC | Low-quality cells, *flagged only* | <500 UMI / <200 genes / >50% MT | 7,951 / 4,438 / 6,354 | Reported, not removed |
| Pseudobulk | Donor × label samples | n_cells < 10 | per label (see the dataset report) | Noise |
| DE | Genes per fit | count ≥5 in ≥max(3, 10%) of samples | per fit (in log) | Power, FDR |
| DE | Contrasts skipped | fewer than 3 samples per group | CXCL9/10+ Discovery; SOD2+ both cohorts | Can't estimate dispersion |
| Ambient | Genes denied data credit | ≥50 CPM in epithelium/plasma and ≥3× focus | 748 | Ambient RNA |
| Filters | Gene classes excluded | MT/RP/Ig/TCR/lncRNA/histone/HLA/housekeeping regex | in `evidence_v1.csv` | Not drug targets |
| Filters | Clinical avoid list | IL17A/IL17RA/IL17F excluded; IFNG/CTLA4 ×0.6 | 5 | Worsened or ineffective in CD |
| Filters | PTGS1/PTGS2 | **open decision D-13-02** | 2 | Mesalamine mechanism vs NSAID flares |

---

## 2. Data signals: what, why, source (citations marked *verify* until §8.2 passes)
| ID | Signal | What it measures | Why it matters for target ID | Source backing | Status |
|---|---|---|---|---|---|
| S1 | Donor-pseudobulk DE (PyDESeq2) | Gene change in CD_inflamed vs Healthy per focus cell type, covariates age/sex/chip, replicated in Discovery and Replication | Cell-level tests inflate false positives; donor pseudobulk is the recommended practice | Squair 2021 *Nat Commun* 10.1038/s41467-021-25960-2; Love 2014 *Genome Biol* 10.1186/s13059-014-0550-8; Muzellec 2023 *Bioinformatics* 10.1093/bioinformatics/btad547 (*verify*) | ✅ |
| S2 | Disease-state marker score | Specificity of a gene to a disease-expanded state (S100A8/9+, SOD2+, CXCL9/10+, ITGA4+) × expression × expansion | Those states carry the IBD heritability enrichment in the organiser paper; within-type DE is underpowered there | Krzak 2026 *Nat Genet* 10.1038/s41588-026-02634-7 (organiser); scDRS: Zhang 2022 *Nat Genet* 10.1038/s41588-022-01167-z (*verify*) | ✅ |
| S3 | Differential abundance | Donor-level share of each focus state, inflamed vs healthy (Mann-Whitney) | Expansion is the signal when a state barely exists in health; it weights S2 | Milo: Dann 2022 *Nat Biotechnol* 10.1038/s41587-021-01033-z (*verify*); our method is a simpler donor-level test | ✅ (Milo is optional P2) |
| S4 | Ligand–receptor crosstalk | OmniPath pairs (≥2 resources) whose interaction strength rises in inflamed tissue, at least one partner in a focus cell | Secreted ligands and receptors are druggable (OSM→OSMR, TL1A→DR3) | OmniPath: Türei 2021 *Mol Syst Biol* 10.15252/msb.20209923; LIANA: Dimitrov 2022 *Nat Commun* 10.1038/s41467-022-30755-0; OSM: West 2017 *Nat Med* 10.1038/nm.4307 (*verify*) | ✅ (LIANA full run = Devin T5) |
| S5 | Expression gate | Max CPM in focus cells (inflamed) | A target should be present in the relevant cells | Standard practice | ✅ |
| S6 | Ambient guard | Epithelial/plasma CPM ≫ focus CPM → no data credit | Ambient RNA creates false DE in immune cells | SoupX: Young & Behjati 2020 *GigaScience* 10.1093/gigascience/giaa151 (*verify*) | ✅ |
| S7 | FM in-silico deletion | Embedding shift toward healthy when a gene is deleted, vs a random-gene null | Model-based, captures network context beyond fold change | Geneformer: Theodoris 2023 *Nature* 10.1038/s41586-023-06139-9; protocol Nat Protoc 2026 10.1038/s41596-026-01364-8 (*verify*) | ⬜ P1 |
| S8 | FM gene-embedding proximity | Similarity of a gene's embedding to known IBD targets | Guilt by association for novel genes | Theodoris 2023; scGPT: Cui 2024 *Nat Methods* 10.1038/s41592-024-02201-0 (*verify*) | ⬜ P1 |
| S9 | Cell-type specificity / safety window | Expression in disease states vs everywhere (focus + partners) | A target restricted to disease cells means fewer on-target side effects | Razuvayevskaya 2024 *Nat Genet* (DOI to fetch) | ⬜ P0 (cheap) |
| S10 | Stability | Fraction of donor bootstraps in which the gene stays in the top 100 | Robustness; penalise fragile genes | Standard resampling | ⬜ P1 (Devin T6) |

Prior channels (knowledge, not data): genetic (Open Targets genetics, Alegbe 2026 coloc, Krzak 45, monogenic), clinical (Open Targets known drugs/ChEMBL, curated, Open Targets precedence tiers, trial table), experimental (Open Targets animal models; literature sweep §4), tractability (Open Targets), safety (Open Targets constraint/safety; §9). Genetic support doubles success rates: Minikel 2024 *Nature* 10.1038/s41586-024-07316-0; Nelson 2015 *Nat Genet* 10.1038/ng.3314 (*verify*).

---

## 3. Foundation models: try several, compare fairly
### 3.1 Candidates (via the `helical` package on Modal; the Helical platform for one run)
| Model | Input view | Why try it | Access |
|---|---|---|---|
| Geneformer (12L and 18L variants) | Rank-ordered genes | The canonical in-silico deletion method; has a target-ID protocol | helical / Helical MCP |
| scGPT (whole-human) | Binned expression | Different tokenisation, so an independent view | helical / Helical MCP |
| TranscriptFormer | Cross-species | Different pretraining corpus | Helical MCP (`tf_*`) |
| Nicheformer | Spatial-aware | Niche context (stroma–myeloid) | Helical MCP |
| C2S (Cell2Sentence, 2B) | Text sentences of genes | LLM-style model; perturbation by editing the sentence | Helical MCP (`c2s_2b`); heavier |
| PerturbGen | Generative perturbation | Built for perturbation prediction | Helical MCP |
| **PCA / linear baseline (mandatory control)** | Log-normalised expression | If an FM can't beat this, it doesn't enter the score | ours |

### 3.2 One evaluation harness, same cells, same splits (Devin T1 generalised → `src/fm_harness/`)
| Test | Question | Metric | Pass rule |
|---|---|---|---|
| E1 Embedding sanity | Does it know the cell types? | kNN label accuracy, donors held out | > PCA baseline |
| E2 Disease separability | Inflamed vs healthy within each label? | Donor-level AUROC | > PCA baseline in ≥4 of 7 labels |
| E3 Positive-control recovery | Do known targets shift cells toward healthy more than random genes? | AUROC of the **held-out half** of known positives vs matched random genes (matched on expression) | > PCA-deletion baseline and > 0.6 |
| E4 Agreement | Do models agree? | Spearman between models' gene scores | Reported |
| E5 Cost | $ and minutes per 1k cells × genes | From Modal logs | Fits budget |

**Inclusion rule (pre-registered):** an FM signal enters the composite only if it passes E3 on the held-out positives. With more than one passing model, the score is the mean of their rank-normalised scores. Everything is logged to `decisions.csv`. Literature warns that FMs often fail to beat simple baselines on perturbation tasks; this harness tests that rather than assuming it.

### 3.3 Budget
Geneformer + scGPT + PCA on about 2k genes × 7 labels × ≤300 cells is roughly $60–120 on Modal (estimate; Devin logs the actual cost per run). TranscriptFormer and Nicheformer get a smaller gene panel (top 300 candidates). C2S only if budget remains. Helical platform credits (5) go on one Geneformer embedding, as a cross-check that the platform and Modal agree.

---

## 4. External knowledge: record everything, data vs facts, deeper search
### 4.1 What external inputs are, and whether anything "trains"
| Input | Kind | Used as | Trains anything? |
|---|---|---|---|
| IBDverse atlas | **Data** | All S-signals | No; FMs are pretrained and used for inference only |
| Open Targets, Alegbe coloc, Krzak 45, monogenic | Knowledge (genetic) | Prior channel | No |
| ChEMBL/OT known drugs, curated list, trial table | Knowledge (clinical) | Prior channel + **tier 1/2a** | No |
| OT animal models, literature sweep | Knowledge (experimental) | Prior channel | No |
| PINNACLE positives/negatives (+ its train/test split files) | **Labels** | **Evaluation**, and optionally **learning combiner weights on the train split only** | Optional: a small non-negative logistic regression over the channels (§5.4) |
| Krzak supplementary DE table | Published results | Validation of our DE (Devin audit B6) | No |
| Other scRNA atlases (Kong 2023, Smillie 2019, Garrido-Trigo 2023) | Data | Optional replication of direction only; the team decision is **not to harmonise** | No |

So the answer to "do we have data that needs training?": **no**. Our only data is IBDverse. Everything else is knowledge used as priors, labels for evaluation, or published results for validation. The one optional learned component is the score weights, and it must use held-out splits.

### 4.2 Recording rule
Every Amass/web/API call is appended to `ledger/queries/*.jsonl`, raw record IDs included. Every fact extracted from it becomes a row in `evidence_registry.csv` with its source ID. Rows the model supplied from its own knowledge (e.g. the trial-table drug→gene mappings) carry `verified=pending` until a verifier confirms them.

### 4.3 Deeper search: Amass quota is out until 3 Dec, so use free authoritative APIs
| Need | Source (free API) | Output | Priority |
|---|---|---|---|
| Verify drug→target for the 159 trial rows | **ChEMBL** mechanism API | `verified` flag per row; fix wrong mappings | **P0** |
| Verify trial phase and status | **ClinicalTrials.gov API v2** | phase/status per NCT | P0 |
| Experimental evidence (knockout/blockade colitis) for the top ~200 genes | **Europe PMC** REST (query counts + top PMIDs) | `s_exp_lit`, PMIDs in the registry | P1 |
| Safety: LoF constraint, tissue breadth, known safety liabilities | Open Targets (gnomAD constraint, baseline expression, safety) | `safety_penalty` | P0 |
| Landscape review: new IBD targets 2024–2026, failed mechanisms | Deep-research subagents (web) with citations, verified by DOI/NCT checks | `docs/stages/10_prior_clinical.md` appendix | P1 |
| Amass (when available) | Upgrade is the user's decision; otherwise after 3 Dec | — | — |

---

## 5. Composite score, tiers, diversity pass (exact current logic in `src/rank_v1.py`)
### 5.1 Channel scores (each 0–1)
- `s_gen` = max(OT genetic association, 0.7 × Alegbe coloc PPH4 if ≥0.8, 1.0 if in Krzak 45 / paper genes, 0.8 if a monogenic IBD gene).
- `s_clin` = max(OT known-drug score, curated stage: approved 1 / ph3 0.8 / ph2 0.6 / ph1 0.4, OT precedence tier 1/0.7/0.4, trial-table phase capped 0.5 if failed / 0.4 if adjunct or repurposing).
- `s_exp` = OT animal model.
- `s_data` = max(rank-normalised replicated DE, disease-state score, 0.8 × ligand–receptor), set to 0 if ambient.
- `s_expr` = log10 CPM / 3. `s_tract` = Open Targets tractability bucket. `ot_overall`, `ot_literature`.

### 5.2 Score
`evidence = 0.22·gen + 0.25·clin + 0.08·exp + 0.20·data + 0.10·OT_overall + 0.05·expr + 0.05·tract + 0.05·lit`, multiplied by penalties (ineffective-in-CD ×0.6; not expressed and weak priors ×0.5).

### 5.3 Tiers (strict order; within a tier, sort by score)
| Tier | Rule | Slots | Meaning |
|---|---|---|---|
| 1 | `s_clin ≥ 0.8` (approved / ph3 / OT tier 1) | all (≈26) | Validated targets |
| 2a | `0.4 ≤ s_clin < 0.8` **and** support in this tissue (data signal, ≥10 CPM, or genetics ≥0.3) | ≤40 | Clinical-stage, biologically present here |
| 2b | genetics ≥0.5 with a data signal, or OT genetics ≥0.6 and expressed; sorted by `0.35·s_gen + 0.25·OT_genetic + 0.15·data + 0.25·OT_overall` | fill to 85 | Genetic + data agreement |
| 3 | No strong prior; data signal must **rise in disease**; tractability ≥0.4; ≥10 CPM; sorted by data + state + L-R + exp + OT overall + tract | 15 | Data-driven discovery |

### 5.4 Diversity pass
Greedy selection that skips a gene once its pathway axis already holds 10 genes. The axes are the teammate's 14 axes: IL1, TNF, IL23/Th17, JAK-STAT, gp130/OSM, integrin, chemokine, innate, fibrosis, S1P, barrier, Treg/T cell, eicosanoid, epigenetic. **Planned (P1):** replace this with Reactome-based MMR (Devin T4), and report coverage as the number of Reactome top-level pathways plus a Gini coefficient.

### 5.5 Planned upgrades (P1/P2)
1. **Weight sensitivity:** perturb each weight ±50% (Monte Carlo, 500 draws); report rank stability per gene and Jaccard of the top 100. Genes that are unstable near the cut get flagged for the council.
2. **Learned weights (optional):** non-negative logistic regression on PINNACLE **train** split labels, evaluated on the **test** split, compared with the hand weights. Adopt only if it wins on test **and** on the non-PINNACLE gold sets.
3. **Leave-one-channel-out ablations**, reported in the rationale.

---

## 6. Council of opposing agents (qualitative review)
**Where it runs:** Claude Code subagents can use different models (Opus, Sonnet, Haiku) per role. That is the simplest way to get model diversity. Devin sessions can also play roles, but whether Devin lets you choose the underlying model is unverified (check Devin's settings). Use Devin for engineering, and Claude subagents for the council.

**Roles (each closed-book: it sees only the gene's evidence card from `evidence_registry.csv` + our tables, and must cite claim IDs):**
| Role | Model | Argues |
|---|---|---|
| Advocate | Sonnet | Why this gene is a good IBD target in these cells |
| Skeptic | Opus | Confounding, ambient RNA, weak or indirect evidence, failed trials, safety, wrong direction (needs activation) |
| Pharmacologist | Haiku | Tractability, modality, existing chemistry, delivery to gut |
| Judge | Opus (separate instance) | Weighs both, outputs `keep / move up one tier / move down one tier / flag-exclude` + reason + cited claim IDs |

**Scope:** the top 100 plus the 30 borderline genes just below the cut, in batches of about 25 genes per agent call. **Limits:** the council can move a gene at most one tier, or flag it. Exclusions need a human yes. Every verdict goes to `ledger/council.csv` and `decisions.csv`. A checker rejects any verdict citing a claim ID that doesn't exist (§8).

---

## 7. Evaluation framework (pre-registered before tuning; written to `decisions.csv` now)
### 7.1 Quantitative
| Axis | Metric | Gold / reference | Leakage control |
|---|---|---|---|
| Hit recovery | recall@25, recall@100, nDCG@100, average precision | PINNACLE 136 (test split where possible), OT tiers 1–2, curated 34, Krzak 45, coloc set | Report **data-only** and **priors-only** separately; never tune on a gold set that is also a feature |
| Prospective proxy | recall of 2024–26 trial targets **missing from** OT known drugs | Trial table (verified rows only) | Not used as a feature for this test (ablation run) |
| Negative control | Hits in PINNACLE negatives; IL17A/IL17RA must be absent | PINNACLE 1,377 negatives | — |
| Coverage | Number of pathway axes, number of Reactome top-level pathways, Gini | Reactome / axes | — |
| Beat the baseline | Δ recall vs DE baseline, permutation p (shuffle gene labels) | — | — |
| Robustness | Top-100 Jaccard under donor bootstrap and weight perturbation | — | — |
| Ablation | Δ metrics when each channel is removed | — | — |

### 7.2 Qualitative
- An evidence card per top-100 gene: tier, channel scores, best cell type, ligand–receptor pair, trials, citations.
- Council verdicts.
- A known-biology checklist: TNF, IL23, integrin, JAK, S1P, TL1A, OSM, IL1 and NOD2 axes present; failed mechanisms absent or justified.
- Direction of effect labelled (inhibit vs activate).

### 7.3 Final-ranking decision rule
Among candidate rankings (v1, v1 + FM, v1 + council, learned weights), choose the one with:
- **the highest mean rank across the hit-recovery metrics on non-feature gold sets**,
- subject to: coverage ≥12 axes; no avoid-list genes; top-100 Jaccard stability ≥0.7; all rationale claims verified.

Ties go to the simpler model.

---

## 8. Anti-hallucination controls
1. **No free-text facts.** Every biological or clinical claim used anywhere is a row in `evidence_registry.csv` with a source ID.
2. **Automatic verifiers (`src/verify/`):**
   - DOIs → Crossref (the title must match);
   - NCT → ClinicalTrials.gov (phase/status must match);
   - drug→target → ChEMBL mechanism;
   - symbols → HGNC/Ensembl via Open Targets.
   - Failures go to `verified=failed` and can't be cited.
3. **Closed-book agents:** council and rationale agents get only registry rows and our tables, and must cite claim IDs. A checker script rejects unknown IDs or numbers not found in our outputs.
4. **The rationale is generated from tables.** Numbers are templated from `results/`, never typed. A final script cross-checks every number in the rationale against files.
5. **Model-knowledge rows are second-class.** Rows with `source=knowledge` (e.g. the trial-table mappings) get no tier-1/2a power until ChEMBL-verified.
6. **A human gate** before each submission: Claude produces a diff of the ranking vs the previous submission with reasons; you approve.

---

## 9. What else the workflow needs
| Item | Why | Priority |
|---|---|---|
| **Safety penalty** (gnomAD LoF constraint + broad expression + OT safety liabilities) | Rationale "genes avoided"; trial-failure risk | P0 |
| **Direction of effect** (inhibit vs activate: NOD2, IL10, IL10RA, TNFAIP3…) | Correct target logic; rationale | ✅ flagged; describe in rationale |
| **QC sensitivity run** (standard cell QC → re-run pseudobulk and DE) | Shows results don't depend on unfiltered cells | P1 (Devin, Modal CPU) |
| **One team pipeline** (export our channels to `outputs/scores/*.parquet`; merge with the teammate's v0) | Avoid two competing rankings | P0 (Devin audit task F) |
| **Reproducibility** (`make all`, pinned env, seeds, run manifest) | Judges and teammates can rerun it | P1 |
| **Submission ops** (validator, freeze times, a diff report per submission) | Two shots only | P0 |
| **Rationale generator** from the ledger (half page + example target OSM→OSMR + genes avoided) | 25 points | P2 |
| **Time-box and cut list** | About 17 hours left | Below |

## 10. Time plan
| When | Claude (here) | Devin | You |
|---|---|---|---|
| Sat 18:30–20:30 (P0) | `ledger/` + retrofit stages 00–15; ChEMBL + ClinicalTrials.gov verification of the trial table; safety penalty; Crossref check of every DOI above | Audit PR (running); FM harness skeleton + PCA baseline + Geneformer smoke | Decide PTGS1/2; Modal upload + secrets; Helical credits |
| 20:30–21:00 | **Submission 1** (v1 + verified priors + safety), with diff and decision log | — | Approve and submit |
| Overnight (P1) | Europe PMC experimental sweep; council on 130 genes; weight-sensitivity Monte Carlo | FM harness: Geneformer + scGPT + PCA full; TranscriptFormer/Nicheformer on 300 genes; QC sensitivity; bootstrap stability; Reactome MMR | Sleep |
| Sun 08:00–10:30 (P2) | Apply the FM inclusion rule; learned-weights test; final decision rule; stage docs; rationale from tables | Fixes only | Review evidence cards |
| 10:30–11:30 | **Submission 2** + rationale + ledger frozen at a git tag | — | Submit |

**Cut list if time runs short (in order):** C2S/PerturbGen → learned weights → Milo → Nicheformer → the Europe PMC sweep (fall back to OT animal models) → council limited to the 30 borderline genes.
