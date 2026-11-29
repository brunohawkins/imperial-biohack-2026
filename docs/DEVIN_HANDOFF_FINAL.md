# Final handoff to Devin (Sat 28 Nov, 23:00). Deadline Sun 29 Nov 12:00

This replaces the task list in `docs/DEVIN_BRIEF_FABLE.md`. Read that brief only for background (scoring, leaderboard
decoding, the proxy). Everything below is the current state.

## Rules (unchanged)
- Work on `devin/fable-targets`. Open **one PR into `main`**. Never force-push. Commit or submit nothing to the competition
  portal: the humans submit.
- Do not overwrite anything under `outputs/submission_v0..v4*`, `outputs/submission_v5_amass*`, `outputs/fable/`, or `src/rank_v*.py`.
- Every claim in the rationale carries an ID (NCT, PMID, Amass record ID, ChEMBL ID), or it is marked UNVERIFIED.
- **Amass is limited.** Before querying it, check `outputs/fable/api/amass*/`: about 300 responses are already saved there.
  Re-use them. Query only for something genuinely missing, and save each raw response next to the others.

## 1. Where things stand

| List | Branch / file | Proxy hits (OT-Crohn top 100) | Est. hit recovery /50 | Notes |
|---|---|---|---|---|
| v3 (submitted) | main `outputs/submission_v3.csv` | 49 (real 48) | 27.15 (real 27.07) | real: 44.93 pts before rationale, 3rd/14 |
| v4 | main `outputs/submission_v4.csv` | 66 | 34.02 | |
| **v5-amass** (Isaac) | `devin/fable-targets` `outputs/submission_v5_amass.csv`, `src/rank_v5.py` | 73 | 37.12 | v4 + Amass-checked swaps; PTGS1/2 dropped |
| **v5 rankopt** (Bruno, by Devin) | `rank-opt` `outputs/submission_v5.csv`, `src/rankopt/` | 77 | 40.10 | MILP over 3 scenarios; keeps PTGS1/2; includes 7 genes with no drug route |

The two v5s share 78 genes.
- **Only in rankopt:** ADAM17, BANK1, BCL2L11, EGFR, GPSM1, GPX1, IFIH1, IL10RA, KLF3, PTGS1, PTGS2, PUS10, RUNX3, SLC39A11, SLC7A10, SNX20,
  SP140, SPRED2, TAGAP, TNFSF8, TSPAN14, UBASH3A.
- **Only in v5-amass:** ABO, ALOX5, BIRC3, FOXO1, IL18R1, IL1R2, IL37, IMPDH1, IMPDH2, NCF4, OSMR, PDE4A, PPP5C, PTPRC, RSPO3,
  S1PR4, S1PR5, SATB2, SMURF1, TNFSF4, XDH, ZNF831.

## 2. Amass evidence already collected (all on `devin/fable-targets`, `outputs/fable/`)

| File | What it says |
|---|---|
| `avoid_list_amass.csv` | Trial IDs and PMIDs for the avoid list. IL17A (NCT00584740, PMID 22595313); IL17RA/IL17F (brodalumab worsened CD: NCT01150890, PMID 27481309); CTLA4 (abatacept: NCT00406653/NCT00410410, PMID 22504093); IFNG (fontolizumab: NCT00072943, PMID 19637334); **PTGS1** (non-selective NSAIDs cause relapse in about 20% of quiescent IBD, PMID 25314574); PTGS2 (COX-2-selective is safe, PMID 16469681, but has no evidence of efficacy) |
| `v5_swap_candidates_amass.csv` | The 34 OT-Crohn top-100 genes v4 lacked. **7 have a drug** against them: IMPDH1, TNFSF4, CCL2, BIRC3, PPP5C, PTPRC, RSPO3. **11 are predicted tractable.** **16 have no drug route**: TAGAP, RUNX3, SP140, BANK1, BCL2L11, KLF3, CCDC122, PUS10, GCKR, SETBP1, CELA3B, SBNO2, ELF1, C1orf141, IRF1, TNRC18 |
| `v5_safety_experimental_amass.csv` | GeneCore safety liabilities, LoF constraint (LOEUF) and essentiality for all 100 v5-amass genes, plus colitis/gut mouse-model PMIDs for the 70 genes without drug precedent (53 found) |
| `example_target_TL1A.md` | Fully cited worked example: TNFSF15/TL1A genetics, mouse models, our ligand–receptor pair, three anti-TL1A antibodies in phase 3 |
| `api/amass/`, `api/amass2/` | 300 raw responses. They include unsummarised IBD trial searches for every v5 gene with drug precedent (`api/amass2/trial_*.json`) |

The Amass client and batch scripts are on `feat/amass-api` (`src/amass_client.py`, `amass_batch_v5*.py`). The key lives in a
git-ignored `.env.amass` on Isaac's machine. **Never commit a key.**

## 3. Tasks, in priority order

### T1. Final v5: rankopt with the Amass filters (most points). Due Sun 08:00
Re-run `src/rankopt` with these extra rules (add them to `rules.py`), and write `outputs/submission_v5_final.csv`:
1. **Exclude** the avoid list: PTGS1, PTGS2, IL17A, IL17RA, IL17F, IFNG, CTLA4. Cite `avoid_list_amass.csv`.
2. **Penalise or exclude** genes in the "no drug route" group of `v5_swap_candidates_amass.csv`. Prefer a penalty, so the
   optimiser can keep one if it is needed for coverage. Report which ones survive and why.
3. **Prefer** the 7 drug-backed genes (bonus on hit probability, not a forced include).
4. Keep rankopt's existing constraints: ≥4 genes per v3 axis, ≥6/7 groups under the alternative partitions, all 24 mechanisms.

**Acceptance:**
- `PYTHONPATH=src python -m pipeline.validate outputs/submission_v5_final.csv` passes.
- No avoid-list gene appears in the list.
- Print proxy hits and estimated hit recovery for v4, v5-amass, v5-rankopt and v5-final, plus the cost in expected
  points of each Amass rule (rankopt's `constraint_cost.tsv` style).
- Put a short diff vs v5-rankopt in the PR body.

### T2. Rationale draft. Due Sun 10:00
Write `docs/RATIONALE.md`, about half a page, under exactly the five judged headings:
1. **Data use:** IBDverse donor pseudobulk DE, state markers, abundance, ligand–receptor; UC validation (Smillie); TaMMA bulk.
2. **Model use:** Helical runs (Geneformer, scGPT, Nicheformer, TF-Sapiens). None beat HVG+PCA (0.734). The perturbation
   consensus agreed only on NAMPT and TYMP, and test 3 failed. Say how this was used: an add-only bonus. Report it honestly.
3. **Ranking logic:** evidence fusion → coverage constraints → scenario-robust optimisation (rankopt).
4. **Avoiding certain genes:** the avoid list with IDs, the junk filter, the drug-direction checks
   (`results/uc/v4_ibd_direction_check.csv`), and why genes with no drug route were dropped.
5. **Example target:** TL1A, from `example_target_TL1A.md`.

Every sentence that states a fact needs an ID. **Acceptance:** no uncited claim, and every NCT/PMID appears in `outputs/fable/` or
was added there with its raw response.

### T3. Summarise the saved trial searches (only if T1 and T2 are done)
From `api/amass2/trial_*.json`, build `outputs/fable/v5_ibd_trials_amass.csv`: for each gene, its IBD trials (NCT, phase,
status, whyStopped). Use only the saved files: **no new Amass calls**.

### Not to do now
Modal/Geneformer runs, new foundation-model work, LIANA, learned weights. Too late to change the score.

## 4. What the humans decide
- Which list to submit (v5-final recommended if T1 passes), and submitting it before 12:00.
- Sharing the Target Slate page (`outputs/v4_explained.html` and the explainer tables, still local on Isaac's machine).
