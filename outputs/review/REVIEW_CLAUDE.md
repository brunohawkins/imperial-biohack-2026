# Review of `docs/REVIEW_REQUEST_CLAUDE.md` (Claude, Sun 29 Nov ~03:45)

Tags: **[V]** verified in a file or by running code · **[I]** inferred from evidence · **[O]** opinion.

## 1. Verdict

- **Submit v5-final, not v6, unless the organisers say in writing that judges, not the leaderboard, pick the winners.** The brief says "the top three teams on the leaderboard win" [V]. v6's expected hits are overstated: both lists it is anchored on are built from Open Targets scores. A list with no Open Targets input gets 34–37 stand-in hits, not 45–52 [V].
- **Most important job for the next 3 hours:** rewrite the rationale and video so they show what our method adds beyond Open Targets: the severity-controlled loop, ranking by ligand coupling, direction of effect, and the measured circularity. Don't spend the time building v6 as a list.

## 2. Answers

### Q1. Strategic call
- "Best score counts" is in the official brief: *Helical_Participant_Brief.pdf*, "your best score counts" [V]. So v3 is a floor **for the leaderboard only**. It's no floor for the judges' impression.
- The same brief says the top 3 on the leaderboard win and then present live [V]. Getting into the top 3 is the gate to the presentation, which is where judgement matters most [I].
- The rationale already seems to be in the board's ordering. In `snapshot_2026-11-28_2045.tsv`, UMImaxxing (38.64) sits below vit angels (37.27), la presión (32.94) below 14 Blubbery Farmers (29.60), and AY AYE (33.41) below Construct Bio (32.72) [V]. Some hidden component, most likely rationale marks, reorders teams [I]. So the official's "rationale will be low" warning most likely means lost rationale points, not that the leaderboard will be ignored [I].
- Rough totals, with 5/7 coverage = 17.9 [I; the rationale ranges are O]:

| Option | Hit recovery | Rationale (guess) | Total |
|---|---|---|---|
| v3 (already in) | 27.1 (real) | 8–14 | ~53–59 |
| v5-final | 30–39 (39.1 under the stand-in; the stand-in is fixed by a single list) | 5–12 | ~53–69, centre ~61 |
| v6 | 18–24 (OT-free anchor below) | 15–22 | ~51–64, centre ~57 |

  v6 beats v5 only if judges give it ~10–15 more rationale marks (40–60% of the rationale's 25 points), and it only just beats v3. Other teams will resubmit too, so a v3-level score probably drops out of the top 3 [I].
- **Third option [O]:** submit the v5 list and tell the v6 story honestly. State in the rationale that the list is calibrated to Open Targets because the hit metric rewards that. Make the circularity measurement the centrepiece: an OT-free system recovers 34–37 of the stand-in's 100 genes against 75 for v5-final. Then show what is ours (below). Judges with pharma experience tend to reward benchmark awareness; hiding the calibration would be fatal.
- v5-final against the calibrated variant: +4.1 under the Crohn's stand-in, −0.9 in the worst case [V]. That's a wash, so keep v5-final, which fits fewer free parameters to a single data point.

### Q2. Is v6 free of tailored bias?
- **No, it isn't demonstrably free yet.**
  - Alegbe table 2 carries an `OTG_ibd_coloc_genes` column. The genetics overlap Open Targets' genetic channel by construction [V].
  - ChEMBL *is* Open Targets' clinical channel.
  - Lane D resolved 140 of 162 drug strings through the Open Targets GraphQL API (`D_verification/README.md`) [V].
  - A judge would read it as Open Targets rebuilt from parts [O].
- Failure-awareness doesn't set us apart either: Open Targets already ranks IL17A #504, IFNG #780 and CTLA4 #619. Only PTGS2 (#89) is a Crohn's top-100 gene that we avoid [V].
- What *is* distinct and can be shown [O]:
  - cell-type resolution: which focus cell carries the gene in disease (Alegbe table 3; atlas);
  - direction of effect (the 10 ACTIVATE flags, PPARG);
  - donor-level ligand coupling (Q4);
  - fixed weights with a Discovery/Replication split;
  - a table of where we disagree with Open Targets and why.
- Alegbe is defensible if disclosed. Use the continuous PPH4, not the curated effector picks. If the hidden list draws on the consortium's effector genes, say so before a judge does [O].

### Q3. What pharma checks
1. Human genetic support **with direction**. Genetic support roughly doubles approval odds (Nelson 2015; Minikel 2024; not checked here). In the repo: coloc plus direction flags. Doable by 10:00.
2. Cell-type and disease-state specificity, plus a safety window. Safety data is fetched but used nowhere (`DEVIN_BRIEF_FABLE.md` §3) [V]. A one-table filter is doable.
3. Tractability and modality. `opentargets_tractability.csv` exists [V].
4. Validation on held-out or prospective data. The Discovery→Replication split exists (E3) [V]. A time-split isn't realistic by 10:00 [O].
5. Negative controls and pre-registration. This is your strongest asset: matched nulls, the failed test 3 reported honestly [V].

### Q4. Atlas
- **The loop is real but a third of it is severity** [V, `outputs/review/loop_checks.csv`]:
  - inflamed CD, n = 48: rho 0.70;
  - 1,000 random 13-gene fibroblast sets matched on expression: median 0.02, 95th percentile 0.27, p < 0.001;
  - controlling for epithelial fraction (a severity proxy; rho −0.63 with myeloid fraction): **partial rho 0.46, p = 0.0009**.
  - Lead with 0.46 plus the null. The data are cross-sectional, so say "co-varies", not "drives".
- **Ranking use (new)**, `src/review/ligand_coupling.py`:
  - Within inflamed donors, correlate each myeloid ligand with the same donor's fibroblast score, receptors removed from the score, severity-adjusted, run per cohort.
  - In ITGA4+ macrophages, ligands replicate at 29.9% against 11.0% for all expressed genes [V].
  - Top hits: NAMPT (rho 0.62, p 4e-6, both cohorts), IL1B, EREG, THBS1, ICAM1, TNFSF10, CXCL9/10 [V].
  - Before use: filter out non-ligands (FPR1/2, MAPK1, CALR and HLA-C come in from OmniPath) and add a per-sender null [V/O].
  - This channel ranks genes with no Open Targets input.

### Q5. Foundation models
- Lead with the negative as rigour [O]. FMs carry signal (0.67–0.71 vs random 0.51) but don't beat HVG+PCA (0.734); donor leakage is about 3× for all of them [V].
- **Don't** re-slice the detail tables to rescue a failed pre-registered test. Pharma reviewers spot that [O].
- One honest bridge: NAMPT, the Geneformer∧scGPT consensus hit, independently comes top in the ligand-coupling channel. Present it as a hypothesis, not as validation [I].

### Q6. Rationale outline
- **Data use:** per-donor DE, replicated, with monocytes reported honestly. The loop at 0.46 after severity control, beside its null. UC as a cross-disease check.
- **Model use:** four FMs against HVG+PCA and a random control. The knockout screen failed its pre-registered test, so models carry zero ranking weight. The NAMPT convergence is labelled a hypothesis.
- **Ranking logic:** say plainly what orders the list and why. Report an OT-free version and its recovery as an external benchmark of circularity.
- **Avoiding certain genes:** trial failures, direction conflicts (IL10/IL10RA; see Q7), ambient genes, coverage fillers disclosed.
- **Example target:** TNFSF15, with the citations fixed. NAMPT could serve as a "what our data adds" example.

**Lines in `docs/RATIONALE.md` that read as "Open Targets with extra steps":**
- **22–27**, the whole of Ranking logic ("three Open Targets scenarios calibrated on the leaderboard… maximises expected hits"). This is the textbook case of tailored bias.
- **23** "so evidence leads", which frames the method as fitting the test.
- **36–37** "remain because every scenario contains them".
- **26** forced coverage.
- **48**, which defines the method relative to Open Targets.

### Q7. Errors
1. `docs/REVIEW_REQUEST_CLAUDE.md:89–91,121`: "primary priors only" and "Isaac's v1" are built from Open Targets channel scores (`src/rank_targets.py:101–103`; `src/rank_v1.py:60,84,152`) [V]. v6's 45–52 hits has no OT-free anchor. Mine gets 34/37 [V].
2. `docs/RATIONALE.md:11–12`: UC "rho 0.59" is the *cluster-fraction* analysis. The signature score in UC is 0.49 (`E1_loop_stats.csv`) [V].
3. `docs/RATIONALE.md:7–8`: "rho 0.72–0.84" leaves out the monocytes. S100A8/9+ is at 0.17 with 7.6% replicating, and SOD2+ has no testable genes (`E3_disc_rep.csv`) [V]. Monocytes are the loop's sender.
4. `docs/RATIONALE.md:46`: the tulisokibart PMID 39321363 is the *phase 2* UC trial (`example_target_TL1A.md:16`). "Phase 3" rests only on DrugCore's max stage [V].
5. v5-final #7 IL10 and #46 IL10RA are flagged ACTIVATE, but `amass_ibd_trial_targets.csv` records AMT-101 (IL-10 fusion) as "FAILED: UC Ph2". That's inconsistent with excluding IFNG and CTLA4 [V]. Recombinant IL-10 also failed in Crohn's (recalled, not checked here).
6. v5-final #99–100, GPX1 and CR1: coverage fillers with evidence 0.0, in no stand-in, and not disclosed [V].
7. `B_mechanisms/scheme_scores.csv`: the "consistent" Reactome scheme is 21/29 rescaled to 5.07, not a count of 7 categories, so it can't predict the judges' mechanisms [V]. Treat the −3.6 coverage risk as unknown.
8. `RATIONALE.md:17–18` names Nicheformer, but the consensus is Geneformer∧scGPT (`STATUS.md:22`), and test 3 has no Nicheformer row [V].
9. `amass_rule_cost.tsv` `expected_points` is overlap points (/35), not hit recovery (/50) [V].
10. A pharma red flag, not a bug: v5-final ranks NOD2 at #1 with direction "ACTIVATE", and there is no tractable route [O].

## 3. Actions to 11:30

| # | Action | Gain | Time | Parallel |
|---|---|---|---|---|
| 1 | Ask the organisers now: does the leaderboard total (with rationale) decide, or do judges re-rank from videos? | decides ±5–10 | 5 min | humans |
| 2 | Rewrite `RATIONALE.md`: remove the flagged lines, fix Q7 items 2–5 and 8, state the Open Targets calibration openly | rationale +2–5 [O] | 45 min | A |
| 3 | Circularity table for the video: v5 / v3 / OT-free / DE under the stand-in (numbers in `outputs/review/`) | impression [O] | 20 min | A |
| 4 | Harden ligand coupling: secreted ligands only, per-sender null, figure | data/model use +2–4 [O] | 60–90 min | Devin |
| 5 | Loop line → 0.46 partial plus null | credibility | 10 min | A |
| 6 | Decide on IL10/IL10RA and disclose GPX1/CR1 in "avoided" | filter credibility | 15 min | humans |
| 7 | 10:00 decision; run `PYTHONPATH=src python -m pipeline.validate` on the chosen file | — | 10 min | — |
| 8 | Only if the answer is "judges decide": build v6 from `src/review/ot_free_prototype.py` plus ligand coupling | — | 2–3 h | Devin |

## 4. Reproduction notes

- `proxy_score.py` on the six lists in the request: **reproduced exactly** (75/39.12 … 7/3.34).
- Variants reproduced: calibrated 82/43.19; v5b 95/48.21, worst 30.54.
- Lane D counts match the README: 75 yes + 1 alias = 76 verified, 1 mismatch, 81 not found.
- New scripts (fixed weights or settings, nothing tuned to a stand-in); each writes its CSVs to `outputs/review/`:
  - `src/review/ot_free_prototype.py`
  - `src/review/loop_checks.py`
  - `src/review/ligand_coupling.py`
- `loop_checks` z-scores within the inflamed donors, giving 0.696 against lane E's 0.678.
- Not checked: the "16 genetics-only genes" figure, and PMID content (that would need new Amass calls).
- No files outside `outputs/review/` and `src/review/` were touched. Nothing was committed.
