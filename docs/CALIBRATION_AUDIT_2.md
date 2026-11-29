# Calibration audit, part 2

Follow-up to `docs/CALIBRATION_AUDIT.md`, at `ce962b0` (`final-v6`). It closes the gaps that audit left (other
Open Targets releases, DisGeNET, review-style lists), re-checks `docs/RATIONALE_FINAL.md`, and tests the
optimiser in `src/rank_final.py`. The submission, the rationale and the model runs are untouched. Tables are in
`outputs/calib_audit/`; `scripts/calibration_audit.py` and `scripts/optimiser_check.py` reproduce them.

A "surviving" list is a candidate hidden list that predicts 48 ± 2 hits for our first submission.

## Update: the submission changed while this audit ran

`final-v6` moved to a new design at `1728200`: a floor of 40, with the Crohn's-overall family sharing half the
weight. Everything below was measured on the earlier floor-60 list, which is what "the committed list" means
in this document. For the current `outputs/submission_final.csv`:

- it still scores at least 40 under all 25 surviving lists (40, 42 and 44 at the low end), and 92 under
  current Crohn's overall;
- re-running `src/rank_final.py` with the widened candidate table changes 6 genes at ranks 79 to 99 (out
  ADCY3, IL6R, LIPF, TNFRSF1A, TSPAN14, ZNF831; in CCDC122, OSMR, PRKCB, SI, TNRC18, TRIM22) and gains 0.8
  expected hits, 72.1 to 73.0;
- so the current list stands. Sections 2 and 3 describe a list that is no longer the submission; section 1
  and the limits still apply.

## Verdict

**The other Open Targets releases were the gap that mattered. The floor-60 guarantee no longer holds for the
committed list, and the solution moves by 14 genes.**

- **25 of 152 candidate lists now survive**, up from 14 of 108. All 11 new ones come from other Open Targets
  releases.
- **Crohn's overall survives in only 3 of 12 releases**: the current one (26.09), 25.09 and 25.03. The two
  releases just before the current one predict 45 and 52 hits.
- **The committed list scores below 60 under 9 of the 25**; its worst case is 49. Re-running
  `src/rank_final.py` restores 60 under all 25 by changing 14 genes, and costs 4 hits if the current Crohn's
  list is the answer.
- **A second measurement narrows the field.** The DE baseline's 2 hits are reproduced by 12 of the 25, nearly
  all of them Crohn's lists. Under those 12 the committed list is the better one.
- **The optimiser is sound.** The floor binds and the solution is optimal, but it is one of at least 500
  equally good lists. A floor of 65 is infeasible.
- **Two counts in the rationale are wrong**, and its "14 lists" and "at least 60" statements describe the old
  candidate set.

Which list to submit depends on how much weight the older releases deserve. Section 2 has the numbers for
both. My read: re-run. On the weights the design uses, the re-run is 1 expected hit ahead; if the DE-baseline
check is trusted, the committed list is 2 ahead. The re-run's worst case is 11 hits better.

## 1. The gaps

| Family | What was tried | Lists | Survive |
|---|---|---|---|
| Other Open Targets releases | Overall top 100 for Crohn's, IBD and UC from 11 releases, 22.06 to 26.06 | 33 | 11 |
| Review-style lists | Curated tables (clinical precedence, trial targets, PINNACLE, the 45 effector genes) ranked or padded to 100 with Open Targets scores | 11 | 0 |
| DisGeNET | Scores need a licence key; the public copy (Enrichr) has gene sets without scores | 0 | not testable |

**Hits predicted for our first submission, by release** (bold survives):

| Release | Crohn's | IBD | UC | Crohn's genes shared with the current list |
|---|---|---|---|---|
| 22.06 | 39 | 43 | 39 | 54 |
| 23.06 | 40 | 43 | 40 | 56 |
| 23.12 | 40 | 45 | 40 | 56 |
| 24.06 | 39 | **47** | 42 | 55 |
| 24.09 | 38 | **47** | 42 | 55 |
| 25.03 | **46** | **49** | **50** | 72 |
| 25.06 | 39 | **50** | 45 | 70 |
| 25.09 | **50** | **49** | 51 | 76 |
| 25.12 | 43 | 52 | **50** | 78 |
| 26.03 | 45 | 56 | **50** | 82 |
| 26.06 | 52 | 59 | **50** | 86 |
| 26.09 (current) | **49** | 61 | 55 | 100 |

- **The route is sound.** Release 26.09 pulled the same way reproduces the committed tables exactly (100 of
  100 genes for each disease). The live API serves 26.09.
- **Crohn's overall is unstable.** The list one release back shares 86 genes with the current one; four
  releases back, 76. Its prediction swings between 38 and 52.
- **IBD overall survives in five consecutive releases** (24.06 to 25.09), and UC overall in four.
- **Review-style lists miss on both sides.** Lists led by clinical precedence or trial targets predict 53 to
  65, because the first submission was heavy in drug targets; PINNACLE-ranked lists predict 31. A hidden list
  led by drug targets is therefore unlikely.
- **DisGeNET cannot be tested without scores.** The first submission has 59 of the 912 genes in its Crohn's
  set and 65 of 911 for IBD, so a top 100 could hold anywhere from 0 to 59 of them.

**The DE baseline as a second measurement.** The leaderboard's DE baseline scored 2 hits. Our reconstruction
of that list (`outputs/calib_audit/de_baseline_by_survivor.tsv`) scores:

- exactly 2 under 12 survivors: the eight variants of current Crohn's overall, Crohn's small-molecule
  tractable, Crohn's 25.03 and 25.09, and IBD 25.06;
- 3 or 4 under the other older IBD lists and all four UC lists;
- 1 or 3 under three filtered or re-weighted lists, and 6 under IBD clinical-stage tractable.

This is soft evidence. It depends on which DE list the organisers used, and the team's own pseudobulk list
gives 4 to 8 hits under every survivor.

The ranking-quality score does not separate the survivors: no new list reproduces 10.27 under any formula.

## 2. Does the floor-60 solution move?

Yes.

| | Committed list | Re-run with 25 lists |
|---|---|---|
| Expected hits, all 25 survivors | 63.6 | 64.6 |
| Worst case, all 25 | 49 (UC, 25.03) | 60 |
| Survivors under which it scores below 60 | 9 | 0 |
| Expected hits, the 12 that also fit the DE baseline | 68.8 | 66.6 |
| Worst case, those 12 | 57 (Crohn's, 25.03) | 60 |
| Expected hits, the other 13 | 58.1 | 62.6 |
| Hits under current Crohn's overall | 72 | 68 |
| Reactome categories covered | 29 | 29 |

- **14 genes change.** Out, with rank in the committed list: FUT2 (35), IL27 (48), NDFIP1 (49), IL12A (53),
  RUNX3 (65), SH2B3 (66), ELMO1 (67), TNFSF4 (72), IL6R (76), PLAU (85), MUC1 (88), SYK (91), KCNH8 (93),
  NCBP2 (97). In: CCL20, FCGR2A, FOSL2, IL18R1, INAVA, NCBP1, NR5A2, PDE4A, PDE4B, PDGFRA, S1PR4, TAGAP,
  TNRC18, VDR.
- **The order changes too**, because the membership weights change. The committed top 25 all stay in the
  list. TNFSF15 moves from rank 22 to 13 and PPARG from 43 to 22. Genes in every surviving list fall from 9 to
  5 (IL10, IL12B, ITGA4, JAK2, TYK2).
- **Break-even.** The re-run is better in expectation if the 13 survivors that miss the DE baseline deserve
  more than about a third of the weight between them.
- **60 is now the highest feasible floor.** A floor of 61 has no solution with 25 survivors.

The re-run list is `outputs/calib_audit/list_floor_60_25_survivors.csv`. `outputs/submission_final.csv` is
unchanged on this branch. Once the branch is merged, `python src/rank_final.py` writes the re-run list,
because it reads the widened candidate table.

## 3. The optimiser

| | Committed state (14 survivors) | Widened state (25 survivors) |
|---|---|---|
| Solution optimal (zero-gap solve gives the same genes) | yes | yes |
| Survivors exactly at the floor | 3 | 5 |
| What the floor costs in expected hits | 79.9 to 69.0 | 69.0 to 64.6 |
| What it buys in the worst case | 36 to 60 | 43 to 60 |
| Highest feasible floor | 63 | 60 |
| Equally good lists | at least 500 | 5 |
| Genes common to all of them | 87 | 99 |
| Floor 55: fewest genes changed | 6 | 10 |
| Floor 65 | infeasible | infeasible |

- **The floor binds.** It is the reason the list scores 72 under current Crohn's overall and not 96.
- **The solution is not unique.** In the committed state 13 slots are filled from a pool of 18 genes:
  BCL2L11, ELMO1, FOSL2, IL18R1, INAVA, IRF5, JAZF1, LACC1, MADCAM1, MST1, NCBP1, NCBP2, NKX2-3, PRDM1,
  RUNX3, SH2B3, SP140, SYK. Which of them the solver returns is arbitrary. If one matters to the rationale,
  it can be chosen at no cost.
- **Other floors do not change the biology materially.** In the committed state, floor 55 swaps six genes at
  ranks 91 to 98 (out CAMK2G, DHFR, KCNH8, PRKAB1, SYK, TLR4; in BCL2L11, CALM1, FOSL2, INAVA, SLC39A8,
  TNFSF8). Floor 63, the highest feasible, swaps six at ranks 48 to 89. The top 47 genes are the same at both.
- **Four of the 24 curated mechanisms have no gene at floor 60**, in either state: antigen presentation,
  complement, metabolic / bile acid, oxidative stress. They are not scored, but v3 covered all 24.

Frontiers and swaps are in `outputs/calib_audit/optimiser_frontier_*.tsv` and `optimiser_swaps_*.tsv`.

## 4. `docs/RATIONALE_FINAL.md`

| Claim | Status |
|---|---|
| "of 100 candidate ways ... 14 are consistent" | **Wrong count.** 108 candidates when the list was built; 152 now, with 25 consistent |
| "three of them tractability-filtered" | **Wrong.** Four: Crohn's small-molecule or antibody, Crohn's small-molecule, IBD antibody, IBD clinical-stage |
| "at least 60 of 100 under every one" | True of the 14 (minimum 60, maximum 73). Not true of the 25: minimum 49 |
| "the 9 carried by all 14 rank first" | Verified: CSF2RB, IFNGR2, IL10, IL12B, ITGA4, JAK2, NOD2, PTGER4, TYK2 at ranks 1 to 9 |
| 228 of 6,497 genes removed by category | Reconciles to `outputs/filter_report.tsv`. That is the evidence pipeline's universe; the final build's own filter removes 47 of 1,846 |
| 957 ambient | Verified |
| 17,433 cells | Verified (`outputs/embeddings/emb_*_obs.csv`) |
| TNFSF15: +0.46 in fibroblasts (padj 0.14), +0.50 in CD163-hi macrophages but unreplicated, down in two other macrophage states | Verified against `results/de_focus_annotated.csv.gz` |
| TNFSF15 at rank 22, PPARG at rank 43 | Verified |

If the re-run list is adopted, four numbers change: 25 of 152 lists, 5 genes in every list, TNFSF15 at rank
13, PPARG at rank 22. PMIDs and NCT numbers were not re-checked; they are unchanged since the last audit.

## 5. Limits

- Five releases since 22.06 were not pulled (22.09, 22.11, 23.02, 23.09, 24.03). Every release from 24.06 on
  was.
- Only the overall score was taken from each release. Datatype and tractability variants of the older
  releases were not built, so 25 is a lower bound on the survivors.
- DisGeNET scores and the published review tables themselves remain unchecked.
- The DE-baseline check rests on our reconstruction of the organisers' list.
