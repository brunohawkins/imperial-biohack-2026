# Helical track: master plan (v2, Sat 28 Nov 15:45 → Sun 29 Nov 12:00)

Deliverable: **top-100 IBD targets** (`rank,gene`) plus a **half-page rationale**. Two submissions; the best counts.
Scoring: hit recovery 35 · ranking quality and filtering 15 · biology coverage 25 · rationale 25. We **must beat a simple DE baseline**.

---

## 0. Strategy in one paragraph
The hidden answer list is built from **genetic, clinical and experimental** evidence. Our dataset alone cannot see most drug targets: IL23A, IL12B and IL6 are about 0 CPM and TNF is flat. So we build a **multi-evidence ranker**:
- **Priors** (genetics, drugs, animal models) say *which genes matter in IBD*.
- The **IBDverse data** says *which of them act in fibroblasts and macrophages, and how*.
- **Geneformer** says *which genes the disease cell state depends on*.

We then filter out bad targets, spread the list across IBD pathways, and order it in three tiers so the most certain hits sit at the top.

---

## 1. External data: what we pull and how we choose it

### Selection criteria (a source must pass all four)
1. **It matches an evidence type in the hidden list**: genetic, clinical or experimental.
2. **It is gene-level and fetchable by API in minutes.** No new 100 GB atlases this weekend.
3. **It is independent of our own DE**, so it adds information instead of double-counting.
4. **It is citable** in the rationale (PMID, NCT or ChEMBL ID).

### Sources
| # | Source | Tool | What we extract | Becomes | Status |
|---|---|---|---|---|---|
| E1 | Open Targets 26.09 (Crohn, IBD, UC) | GraphQL API | genetic_association, known-drug, literature, animal_model scores | `s_gen`, `s_clin`, `s_lit`, `s_animal` | ✅ done |
| E2 | Organiser paper Fig. 4 | PDF | 45 GWAS/eQTL effector genes | `s_gen` boost | ✅ done |
| E3 | **Amass TrialCore**: all interventional CD/UC/IBD trials, phase 1–4, all years | MCP search, paged | intervention names, phase, status, why stopped | **expanded clinical prior** (beyond our 34 curated) | to do |
| E4 | **Amass DrugCore**: each trial intervention | MCP get | mechanism of action → target genes (ChEMBL) | maps E3 drugs → genes; `max_phase_ibd`, `n_trials` | to do |
| E5 | **Amass DrugCore/RegulatoryCore**: approved IBD drugs | MCP | confirms approvals; label safety warnings (e.g. natalizumab PML) | verifies tier-1 genes; rationale | to do |
| E6 | **Trial failures** (from E3 status and literature) | TrialCore + BiomedCore | targets whose blockade worsened or failed CD (IL17A/RA, IFNG, CTLA4…) | **avoid list** (penalty) | partly done |
| E7 | **Tractability and safety**: Open Targets target API (bulk) + Amass GeneCore (spot checks) | GraphQL + MCP | small-molecule/antibody tractability buckets, safety liabilities, LoF constraint | `s_tract` boost, `safety` penalty | to do |
| E8 | **Experimental evidence**: Amass BiomedCore, for about the top 300 candidates | MCP search: `"<gene>" AND (colitis OR Crohn) AND (knockout OR deficient OR blockade)` | hit counts + best PMID | `s_exp` (the hidden list's "experimental" leg) | to do |
| E9 | Orthogonal human scRNA (Kong 2023 *Immunity*, Martin 2019 *Cell* GIMATS) | BiomedCore abstracts / supplements | published inflammatory signatures | validation and rationale only, **not scored** | optional |

Amass runs as **parallel Claude subagents**: E3+E4 in one, E7 in one, E8 in one. Each writes a CSV to `data/priors/` with source IDs, so every number is traceable.

### Anti-overfitting rule
Clinical and genetic priors are already strong. We do **not** tune weights to maximise recall against the same lists that feed the priors. We evaluate each data component on its **data-only recall** (section 5).

---

## 2. The given data: how we select and use it

### Selection
| Choice | Rule | Why |
|---|---|---|
| Cell types | The 7 focus labels: fibroblasts + CD163-lo, CD163-hi, ITGA4+, CXCL9/10+ macrophages + S100A8/9+, SOD2+ monocytes | The brief's focus; kept unsubsampled in the file |
| Unit of analysis | **Donor × cell-type pseudobulk** (sum counts per donor per label) | One biopsy per donor; cells are not independent |
| Minimum cells | Pseudobulk sample kept if ≥10 cells | Noise control (fibroblast median is 8 per healthy donor) |
| Contrasts | CD_inflamed vs Healthy (main); CD_uninflamed vs Healthy (early/"pre-inflammation" signal) | Inflamed carries most signal; uninflamed adds robustness |
| Covariates | age bin, sex, chip version | Age and chip-b are confounded with disease |
| Replication | Same direction and p < 0.05 in **both** the Discovery and Replication cohorts | The paper's own standard; kills batch artefacts |
| Genes | Ensembl IDs; protein-coding; exclude MT-/RP/Ig/TCR/lncRNA/histone + ambient (DEFA5/6, REG*, IGKC…) | "Do you filter for the right targets" (15 points) |
| FM input | Cells with ≥500 detected genes | Geneformer's rank encoding fails on very sparse cells |

### Signals we compute from it
| Signal | Plain explanation | Catches | Where it runs |
|---|---|---|---|
| **S1 Pseudobulk DE** ✅ | "Is this gene higher or lower in inflamed patients' macrophages than in healthy people's, after adjusting for age and batch, in both cohorts?" | STAT1, JAK2, CXCL9, OSMR, IL1B in ITGA4+ macrophages | laptop |
| **S2 Disease-state markers** | "Is this gene specifically switched on in the cell states that only appear in disease (S100A8/9+ and SOD2+ monocytes, CXCL9/10+ macrophages)?" = specificity vs other focus cells × how much that state expands in CD | OSM, TREM1, IL1B, S100A8/9-state genes that DE misses | laptop |
| **S3 Differential abundance** | "Which focus cell states are more frequent per donor in inflamed tissue?" (donor counts, negative-binomial test) | Weights S2 by how disease-relevant each state is | laptop |
| **S4 Ligand–receptor crosstalk** | "Is this a signal one focus cell sends (ligand up in disease myeloid cells) that another receives (receptor expressed or up in fibroblasts), or the reverse?" Uses the OmniPath/LIANA resource | OSM→OSMR, IL1B→IL1R1, TNFSF15→TNFRSF25, TNF→TNFRSF1A: druggable pairs | laptop (pseudobulk version); Devin LIANA full on Modal |
| **S5 Expression gate** | "Is the gene actually present in focus cells, or in their partner cells?" | Stops ranking genes nobody expresses here | laptop |
| **S6 Geneformer in-silico deletion** | "If we deleted this gene from an inflamed macrophage, would the model think the cell looks healthier?" Compared with deleting random genes | Upstream regulators/hubs with modest expression change | **Modal GPU (Devin)** |
| **S7 Geneformer gene-embedding similarity** | "In the model's learned gene space, is this gene a neighbour of known IBD drug targets?" | Guilt by association for novel genes | Modal (same run) |

---

## 3. Ranking: how the pieces combine

### Score
```
evidence = 0.30·genetic + 0.25·clinical + 0.10·experimental(animal+E8)
         + 0.15·data(max of S1, S2, S4) + 0.10·FM(S6, S7) + 0.05·expression + 0.05·tractability
final    = evidence − penalties(avoid list, safety, not expressed anywhere relevant)
```
These weights are a starting point. They are tuned only on the internal benchmark (section 5) and kept simple so the rationale can state them.

### Three-tier ordering (for the 15-point ranking-quality score)
- **Tier 1 (≈ranks 1–25): validated.** Approved or phase 2–3 IBD targets that are **also** expressed or dysregulated in focus cells or their receptors (TNF, ITGA4, ITGB7, IL23A/IL12B, JAK1/2, TYK2, S1PR1, TNFSF15, OSM, IL1B…). Nearly certain hits.
- **Tier 2 (≈26–70): genetics + data agree.** GWAS/eQTL effector genes with replicated DE, disease-state, ligand–receptor or FM support (STAT1, OSMR, NOD2, IL23R, CARD9…).
- **Tier 3 (≈71–100): data-driven discovery.** Strong IBDverse/FM signal plus tractability, but little prior. This is the "beat the baseline" and novelty story.

Within each tier, sort by `final`. Then apply a **pathway-diversity pass**: if a pathway already has more than about 8 genes, the next gene from it is down-ranked. The pathways are IL-23/Th17, TNF/TL1A, JAK–STAT/IFN, integrin trafficking, OSM/IL-6 family, IL-1/inflammasome, NOD2/autophagy, fibrosis/TGF-β, chemokines, antigen presentation.

### Exclusions (we write these into the rationale as "genes avoided")
Housekeeping/ribosomal/mitochondrial, Ig/TCR segments, ambient epithelial/plasma RNA, sex-chromosome genes, non-coding genes, targets that worsened CD (IL17A, IL17RA, IL17F), and NSAID targets PTGS1/PTGS2 (they can trigger flares; **decision: exclude**, and we say why).

---

## 4. Method cheat-sheet (plain language)
- **Pseudobulk:** add up all of one donor's macrophage counts into one "mini bulk RNA-seq" sample, so each person counts once.
- **DESeq2 (PyDESeq2):** a count model that asks whether a gene differs between groups beyond normal person-to-person variation, while adjusting for covariates.
- **Replication filter:** a finding must appear independently in two halves of the cohort.
- **Specificity score:** a gene's average expression in cell type A divided by its average everywhere else in the focus set.
- **Differential abundance:** compare how many cells of each state each donor has, not gene levels.
- **Ligand–receptor analysis:** cells talk by secreting ligands that bind receptors. If both halves of a known pair are present and disease-shifted in our cells, that pair is a drug opportunity.
- **Geneformer:** a transformer pretrained on about 30M+ human cells. It reads a cell as its genes ranked by expression and outputs an embedding (a coordinate for the cell's state).
  - **In-silico deletion** removes one gene from that ranked list and measures how the coordinate moves. Moving toward the healthy centroid suggests the gene sustains the disease state.
  - A **random-gene null** tells us what "no effect" looks like.
- **Rank normalisation:** convert each evidence type to a 0–1 percentile so different scales can be added.
- **MMR diversity:** greedy pick of the best gene, then penalise later genes that share pathways with ones already picked.

---

## 5. How we know we are improving (internal benchmark)
Reference sets, kept separate from the features where possible:
- **R-clin:** curated + TrialCore-expanded IBD targets (phase ≥2).
- **R-gen:** Open Targets genetic association ≥0.5 + the paper's 45 genes.
- **R-exp:** genes with knockout/blockade colitis evidence (E8).

Metrics: recall@100, recall@25 (top-heavy) and pathway count, for each of these rankings:
1. DE baseline (`baseline_de_top100.csv`), which we must beat.
2. Data-only (S1–S5).
3. Data + FM.
4. Priors-only.
5. Full composite.

Ablations go in the rationale ("adding the disease-state score recovered OSM/TREM1/IL1B; FM added X").
v0 reference point: DE baseline 2/34 clinical, 1/45 GWAS; composite_v0 11/34, 18/45.

---

## 6. Compute and plugins
| Tool | Role | Cost / limit |
|---|---|---|
| **Claude (this session)** | Orchestration, scoring logic, biology decisions, rationale, PR review/merge | — |
| **Claude subagents** | Parallel Amass sweeps (E3/E4, E7, E8) | — |
| **Amass MCP** | TrialCore, DrugCore, GeneCore, BiomedCore, RegulatoryCore (section 1) | free via MCP |
| **Open Targets GraphQL** | Bulk genetics, drugs, tractability | free |
| **Modal** ($350) | GPU: Geneformer ISP (S6/S7). High-memory CPU: cell-level jobs on the full 300k h5ad (LIANA, chip-g sensitivity) | smoke <$5 · full ISP ≈$50–100 · CPU jobs ≈$5–10 · optional scGPT second model ≈$30 · **keep ≥$150 reserve** (estimates; check the Modal dashboard) |
| **Helical MCP** | One small embedding run of the focus subset on the platform (shows platform use; cross-checks the Modal embeddings). Needs re-auth via `/mcp`; ask organisers for credits | 5 credits ≈ one 69k-cell embedding |
| **Devin** | Parallel engineering (section 7) | your seats/ACUs |
| **Built-in browser** | Submission portal / leaderboard checks | — |
| Artifacts / Docs | Rationale page and slides if we reach the final | — |

---

## 7. Getting the most out of Devin

**Principles**
1. **Devin builds, Claude decides.** Devin gets pure engineering with a clear spec. Weights, gene choices and biology stay here.
2. **One task per session, 3–4 sessions in parallel**, each on its own branch and PR.
3. **Every brief has a file contract** (exact input paths, output path, column schema) so outputs drop straight into `src/rank_targets.py` without rework.
4. **Every brief has an acceptance test** Devin can run itself (smoke mode, known positives, row counts).
5. **Give it data access**: the Modal Volume for real data, plus a small committed fixture `tests/fixtures/focus_2k.h5ad` (about 2k focus cells) for fast local tests.
6. **Give it the rules once**: `AGENTS.md` in the repo (key on Ensembl, never treat cells as replicates, never commit data, output schemas). Also add it as Devin Knowledge.
7. **Use overnight time**: Devin launches the long Modal sweep and robustness runs on Saturday night; we merge results Sunday 08:00.
8. **Small PRs that Claude reviews.** Merge fast; no long-lived branches.

**Devin queue** (briefs in `docs/DEVIN_TASKS.md`)
| Wave | Session | Task | Needed by |
|---|---|---|---|
| 1 (now) | D1 | **T1 Geneformer ISP on Modal**: smoke run, then full sweep overnight | Sun 08:00 |
| 1 | D2 | **T3 submission builder/validator** + **T4 pathway-diversity re-ranker** | Sat 20:00 |
| 1 | D3 | **T5 LIANA ligand–receptor on full data (Modal CPU)** | Sat 21:00 (feeds submission 2 if late) |
| 2 (after merges) | D2 | **T6 robustness**: donor bootstrap of the full ranking (stability per gene), chip-g-only rerun | Sun 08:00 |
| 2 | D3 | **T7 optional second FM (scGPT) embedding shift**, only if T1 is healthy and budget remains | Sun 08:00 |
| — | — | T2 DE hardening (tests), only if a seat is idle | — |

---

## 8. Timeline
| When | Claude (here) | Devin | You |
|---|---|---|---|
| **Sat 16:00–16:30** | Commit and push; write `AGENTS.md` and the fixture; launch Amass subagents (E3/E4, E7, E8) | — | `modal setup`, upload the h5ad to the Volume, add Modal secrets to Devin, re-auth Helical via `/mcp` |
| 16:30–19:00 | S2 disease-state, S3 abundance, S4 ligand–receptor (pseudobulk), merge Amass priors, filters | D1 smoke → full; D2 validator + diversity; D3 LIANA | Paste briefs, unblock Devin, talk to Helical team about credits |
| 19:00–20:30 | v1 composite, tiers, internal benchmark and ablations; review/merge Devin PRs | D1 full sweep running | Sanity-read the top 100 |
| **20:30–21:00** | **Submission 1** (no FM dependency) + rationale draft | — | Submit |
| Overnight | — | D1 finishes; D2 robustness; D3 optional scGPT | Sleep |
| **Sun 08:00–10:30** | Integrate S6/S7 + LIANA + stability; reweight on the benchmark; final diversity pass | Fixes only | Review |
| **10:30–11:30** | **Submission 2** + final rationale (example target: OSM→OSMR) | — | Submit by 11:30; buffer to 12:00 |

**Fallbacks:** if the FM run fails, submission 2 = v1 + LIANA + Amass refinements, and FM is described as exploratory. If Amass is slow, Open Targets covers E7 and the curated list covers E3.
