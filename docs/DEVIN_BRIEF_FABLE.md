# Devin / Fable brief: final push on the IBD target list (Sat 28 Nov, ~21:00)

Read this whole file before doing anything. It supersedes `docs/DEVIN_UPDATE.md` where they disagree; that
file still says "no external single-cell datasets", which is out of date.

## 0. Rules (non-negotiable)
- **Branch:** work on `devin/fable-targets` (created from `main` @ 274c839). Push only to this branch, open
  **one PR into `main`**, and never force-push. Never push to `main`, `integrated-workflow` or anyone's
  feature branch.
- **Don't overwrite other people's files:** `outputs/submission_v0..v4*.csv`, `outputs/submission_isaac_v1*.csv`,
  `src/rank_v*.py`. Write new files: `src/rank_v5_fable.py`, `outputs/submission_v5_fable.csv`,
  `outputs/submission_v5_fable_annotated.csv`, `outputs/fable/*`.
- **Validate** every submission file: `PYTHONPATH=src python -m pipeline.validate <file>` must report 0 errors.
  The format is `rank,gene` (or `rank,gene_symbol,ensembl_id` as in v3/v4), 100 rows, current HGNC symbols.
- **No invented facts.** Every biological or clinical claim you write (in code comments, cards or the
  rationale) must cite either a row in a tracked file (path + key) or an API record you fetched
  (ChEMBL ID, NCT ID, PMID/DOI, Open Targets ID). Save raw API responses under `outputs/fable/api/`.
  Anything you "know" but couldn't verify is marked `UNVERIFIED` and gets no weight.
- **Gene keys:** Ensembl IDs. Symbols carry a `-1` de-dup suffix in the atlas that collides with real genes.
- **Submissions:** we have **one submission left** (v3 was submission 1); the best counts. Deadline
  **Sun 29 Nov 12:00**. Nothing is submitted without a human (Isaac or Bruno) approving a diff.
- Commit messages end with the co-author line your setup uses. Small, reviewable commits.

## 1. The competition
Imperial BioHack × Anthropic, Helical track. Deliverable: a ranked top-100 list of **IBD** drug targets
(Crohn's *and* ulcerative colitis) plus a half-page rationale. Dataset: IBDverse terminal-ileum single-cell
atlas (Crohn's only: 343 donors, 300k cells). Focus cell types: fibroblasts, macrophages and monocytes.

Score, out of 100:
- **Hit recovery 50:**
  - overlap 35 = 35 × hits/100 against a hidden 100-gene list built from genetic, clinical and
    experimental evidence;
  - ranking quality 15.
- **Functional coverage 25** = 25 × n/7 mechanisms covered.
- **Rationale 25.** Sub-parts seen on the board: data use 5, model use 5, ranking logic 4,
  expression filter 4, worked example 4, plus about 3 more.

### 1a. Official scoring text (from the organisers' brief; this is authoritative)
- **Hit recovery (50):** overlap between your top 100 and our hidden list of IBD targets, drawing on genetic,
  clinical and experimental evidence (35), plus ranking quality (15): "top targets placed high score best,
  and **do you filter for the right targets?**"
- **Functional score (25):** "how well does your list cover the biology behind IBD?" The brief does not name
  the 7 mechanisms; the 7 comes from the leaderboard (every score is 25 × n/7).
- **Biological rationale (25):** "does your reasoning make sense for your approach? Judged on **data use,
  model use, ranking logic, avoiding certain genes, and one example target**". That is five parts, likely
  5 points each. What Bruno's leaderboard notes call "expr filter" is this "avoiding certain genes" part.
- **Format:** CSV with a rank and a gene (symbol **or** Ensembl ID) per row; a rationale of about half a page.
- **Models:** the Helical MCP gives single-cell transcriptomics foundation models (Helical and Nebius credits).
  Model use is judged explicitly, so the rationale must say which Helical models we ran, how they were
  tested, and what they did or did not add.

## 2. What the leaderboard has taught us (read `outputs/leaderboard/ANALYSIS_2026-11-28_2045.md`)
- **We are Nodal:** v3, 48 hits, RQ 10.27 (2nd best), 5/7 mechanisms, 44.93 before rationale. Isaac reports
  we are 2nd overall after rationale marks. Leader before rationale: Base Coders, 51.22 (56 hits, 6/7).
- **Working model of the hidden list:** ≈ **Open Targets Crohn's disease top 100 by overall association**
  (`data/priors/opentargets_crohn.csv`, sort by `ot_overall`). On our v3 it predicts 49 hits (real 48).
- **Working model of ranking quality:** RQ = 15 × Σ_hits (101 − rank) / 5050. It is the only tested formula
  that fits every team and reproduces our 10.27 (predicts 10.00). A hit is worth 0.35 + 0.297 × (101 − rank)/100.
- **Under this model, v4 (`outputs/submission_v4.csv`) ≈ 66 hits, about +7 points of hit recovery over v3.**
  The proposed hedge (put IL6, MADCAM1, PDE4B, SMAD7, CCR9 and OSM back in) would *cost* points: none of
  those six is in the OT-Crohn top 100.
- **Mechanisms:**
  - 11 of 14 teams sit at exactly 5/7, so five are easy and two are hard.
  - **EEEcon has the most hits (60) but only 4/7**, so an overlap-optimised list can lose an easy mechanism.
    That is v4's main risk.
  - Coverage counts the list's genes, not only hits: the DE baseline has 2 hits and 3/7.
  - v3 covered all 7 of Bruno's coarse axes (≥4 genes each) and still got 5/7, so the judges' 7 are
    something else.

- **v4 rescued the wrong proxy's genes.** Its rescue pass used the Open Targets **IBD** ranking, but the
  calibrated proxy is the **Crohn's** ranking. 34 of v4's genes are outside the OT-Crohn top 100. Several
  are far outside:
  - IL10RA Crohn #1827, EGFR #2566, TET2 #5919, ADAM17 #2833, RIPK1 #2244, CARD8 #2406, CR1 #2622,
    XDH #2374, IL10RB #530.
  Meanwhile 34 OT-Crohn top-100 genes are missing from v4:
  - TAGAP #35, RUNX3 #36, IL27 #42, SP140 #44, IMPDH1 #51, CCL2 #52, IL12RB2 #53, TNFSF8 #55, KSR1 #57,
    BANK1 #60, BCL2L11 #61, KLF3 #64, CCDC122 #66, SNX20 #67, RSPO3 #68, ELMO1 #69, PPP5C #71, SLC7A10 #72,
    PUS10 #73, GCKR #74, SETBP1 #75, BIRC3 #77, CELA3B #78, SBNO2 #79, ELF1 #83, C1orf141 #84, IRF1 #85,
    TNRC18 #86, TNFSF4 #87, CYLD #90, PTPRC #92, SPRED2 #93, TSPAN14 #94, ADCY3 #98.

  Swapping v4's farthest-out genes for these is T2's biggest lever. Caveats:
  - The proxy is calibrated on one real list, so don't swap all 34 blindly. Prefer swaps where the outgoing
    gene ranks beyond about #300 for Crohn's **and** for IBD.
  - "Filter for the right targets" is scored. Weigh non-target-like GWAS genes (CCDC122, C1orf141, GCKR,
    tractability 0) against plausible targets (IMPDH1, CCL2, IL12RB2, IL27, BIRC3, TNFSF4, PTPRC, RSPO3).
  - Don't drop a gene that carries a mechanism v3 covers (T1).

## 3. What exists (all on `main`)
| Area | Files | Notes |
|---|---|---|
| Atlas DE | `src/de_pseudobulk.py`, `results/de_focus_annotated.csv.gz`, `results/gene_evidence.csv` | PyDESeq2 donor pseudobulk `~age+sex+chip_b+condition`, Discovery/Replication replication |
| Atlas signals (v1) | `src/features_v1.py`, `results/v1/*` | disease-state markers, abundance, OmniPath ligand–receptor (`lr_pairs.csv.gz`), ambient guard |
| UC single-cell | `src/features_uc.py` (Smillie 2019 via UCSC Cell Browser) | inflammatory fibroblasts 0.2% → 9.8% (p=0.002); 242 fibroblast + 98 myeloid genes replicated within patients |
| UC/CD bulk | `src/data_build/tamma_uc.py`, `src/tamma_cd.py` (IBD TaMMA) | within-study rank tests: 7 CD-ileum, 4 CD-colon, 6 UC studies |
| Direction check | `results/uc/v4_ibd_direction_check.csv` | PPARG (ACTIVATE) falls in all 3 bulk contrasts. 7 'inhibit' genes fall in ≥2: INAVA, SLC26A3, NR5A2, SATB2, GPR35, ABO, IL1R2 |
| Bruno's UC check | `src/uc_validation.py`, `outputs/uc_validation.csv` | caught PPARG direction |
| Priors | `data/priors/opentargets_{crohn,ibd,uc}.csv`, `data/reference/opentargets_*`, `data/reference/pinnacle_*`, `data/reference/krzak_*`, `data/reference/alegbe_*` (coloc), `data/priors/ibd_clinical_targets_curated.csv`, `data/priors/amass_ibd_trial_targets.csv` | **Amass drug→gene mappings are model knowledge, not verified.** Amass quota is exhausted until 3 Dec |
| Druggability / safety | `data/priors/opentargets_tractability.csv`, `data/reference/opentargets_target_annotation.csv` | safety data is fetched but **not used** in any ranking yet |
| Mechanisms | `data/reference/ibd_mechanisms.tsv` (24 fine), `src/rank_v3.py` AXES (7 coarse), `data/reference/opentargets_pathways.csv`, `src/build_mechanisms.py` | candidate schemes for the judges' 7 |
| Rankings | `src/rank_v1.py` (Isaac; `--ibd`), `src/rank_evidence_v1.py`, `src/rank_v2.py` … `src/rank_v4.py` (Bruno) | v3 submitted; v4 is the current candidate |
| AI models | `src/fm_run/*`, `src/perturb/*`, `outputs/integrated/perturb_test3.tsv` | 4 models (Geneformer, scGPT, TranscriptFormer, Nicheformer). **None beat HVG+PCA** (0.734 macro-F1). Knockout screen **failed** test 3 (AUROC 0.44–0.56, p ≥ 0.19); its top hits are interferon genes, a marker effect. Consensus hits NAMPT, TYMP |
| Fine-tuning | branch `feat/model_trials` (Louis, `src/models/modal_geneformer_deletion.py`, `rank_deletion.py`) | smoke outputs only |
| Benchmarks | `src/fm_run/local_benchmark.py`, `scripts/eval_integrated.py`, `outputs/LEADERBOARD_ANALYSIS.md` | non-circular local benchmarks |
| Explainer | `docs/IBD_Target_Workflow_Explained.pdf`, `docs/WORKFLOW_PLAN_v3.md` | plan and plain-language workflow |

**Not available to you:** the 300k-cell h5ad and pseudobulk files are not in git. Modal now works on Isaac's
account, but Devin needs its own `MODAL_TOKEN_ID`/`MODAL_TOKEN_SECRET` in Devin Secrets (not set yet), and no
volume holds the atlas. **Work from the tracked tables**; they are enough for every task below.

## 4. Tasks, in priority order (expected points)

### T1. Mechanism audit of v4 vs v3 (protect 3.6–7 points), about 1 h
1. Build gene→category maps for several candidate 7-ish schemes: Reactome top-level (`opentargets_pathways.csv`),
   MSigDB hallmark (fetch; cite the release), Bruno's 7 axes, the 24 fine mechanisms grouped to 7, GO-slim
   immune/epithelial/fibrosis/metabolic.
2. For each scheme, score: v3 (must come out ≈5/7), our DE baseline `results/baseline_de_top100.csv`
   (should be ≈3/7), the OT-Crohn top 100 and v4. Keep schemes consistent with v3=5 and DE≈3, and report
   the minimum genes per category they imply.
3. Output `outputs/fable/mechanism_audit.csv`: which categories v4 loses or gains relative to v3 under each
   consistent scheme, and which OT-Crohn top-100 genes would restore them at zero hit cost.

### T2. Fable's own full pass at the targets → `submission_v5_fable.csv` (the main task), 2–3 h
Goal: maximise expected (overlap + RQ) under the working model **while holding ≥5/7, ideally 6–7/7**, with
every gene defensible.
1. **Candidate pool:** union of the OT-Crohn top 150, OT-IBD top 150, v3, v4, PINNACLE positives, the curated
   clinical list, Krzak 45, coloc PPH4 ≥ 0.8 genes and `results/v1/ranking_v1_top100.csv`.
2. **Evidence card for every candidate** (`outputs/fable/cards.csv` + `cards.md` for the top 130):
   - OT Crohn/IBD/UC overall, genetic, clinical and animal-model scores;
   - clinical stage, with the drug name and ChEMBL ID verified (T3);
   - genetics (coloc, Krzak, monogenic);
   - atlas signals (DE, state, L-R pair, ambient flag);
   - UC and bulk support (TaMMA z-scores, Smillie);
   - druggability, safety liabilities;
   - **direction (inhibit/activate)**;
   - the mechanism category under each T1 scheme.
3. **Ranking:** order primarily by probability of being in the hidden list (OT-Crohn overall is the
   calibrated predictor; break ties with OT-IBD overall and clinical stage), so likely hits sit high.
   Then make the minimum swaps (lowest-probability genes out) to secure mechanism coverage from T1.
4. Report the expected score under all three proxies (OT Crohn, OT IBD, OT genetic) for v3, v4 and v5, the
   worst case of each, and a diff of v5 vs v4 with a reason per swapped gene.

### T3. Verification (protects credibility and the rationale), about 1 h
- ChEMBL mechanism API: verify every drug→target claim behind tier-1/2 genes and every row of
  `data/priors/amass_ibd_trial_targets.csv`. Add `verified=yes/no/mismatch`.
- ClinicalTrials.gov API v2: verify phase and status for each NCT you cite.
- Crossref: verify every DOI in `docs/WORKFLOW_PLAN_v3.md` §2 and in the rationale (titles must match).
- Output `outputs/fable/verification.csv`. Anything failing cannot be cited.

### T4. Rationale draft, about 1 h
Write `outputs/fable/RATIONALE_DRAFT.md`, half a page. Every number must be templated from a file (keep the
script that fills it in). Use **exactly the five judged headings**: Data use · Model use · Ranking logic ·
Genes we avoided · Example target. Content for each:
- **Data use:** donor-pseudobulk DE with replication, disease-state markers, L-R crosstalk, ambient guard;
  UC cross-disease replication (Smillie + TaMMA).
- **Model use:** 4 foundation models benchmarked against HVG+PCA, none beat it; the knockout screen failed a
  pre-registered test. Say so honestly: we checked rather than assumed, and models only add evidence, never
  subtract it.
- **Ranking logic:** evidence head, and the hit-probability ordering from T2.
- **Expression filter:** the focus-cell expression gate, ambient guard, and why undetected cytokines
  (IL23A, IL12B) are still ranked on external evidence.
- **Worked example:** OSM (inflammatory monocytes) → OSMR (inflammatory fibroblasts). Rises in CD single-cell,
  UC single-cell and all 3 bulk contrasts; OSM is a known anti-TNF non-response marker. Verify the citation.
- **Genes avoided:** IL17A/IL17RA/IL17F (worsened Crohn's), IFNG/CTLA4 (no efficacy), PTGS1/2 (NSAID flares),
  ambient epithelial genes.
- **Direction flags:** PPARG corrected to activate; the 11 ACTIVATE genes.

### T5. Only if Modal secrets appear and Louis's real data lands: his fine-tuned deletion run
Run it with expression- and disease-matched nulls plus test 3 (`scripts/eval_integrated.py`). It may only
**add** evidence. If test 3 fails, report it in the rationale and do not use it in the ranking.

## 5. Open decisions for humans (don't decide these yourself; flag them in the PR)
- v4 or v5 as the final submission.
- PTGS1/PTGS2: on reference lists via mesalamine, but NSAIDs can trigger flares. Currently excluded in
  Isaac's rankings.
- The 7 'inhibit' genes that fall in disease (direction review).

## 6. Deliverables in your PR
`src/rank_v5_fable.py`, `outputs/submission_v5_fable.csv` (+ `_annotated`), `outputs/fable/{mechanism_audit.csv,
cards.csv, cards.md, verification.csv, RATIONALE_DRAFT.md, expected_scores.csv, api/}`, and a PR description
with the expected-score table, the v5-vs-v4 diff, and every assumption you made.
