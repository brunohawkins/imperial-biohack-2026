# Verification of `docs/RATIONALE_v5_revised.md`

Checked at `b7620b3` (`origin/devin/fable-targets`). Citations were resolved in Amass (BiomedCore for PMIDs,
TrialCore for NCT numbers) and read against the claim. Numbers were recomputed from the cited files by
`scripts/verify_rationale.py`. Nothing in the rationale, the ranking or the submission was changed.

All 11 PMIDs and both NCT numbers resolve to the paper or trial intended. Five claims are wrong or unsupported.

## Fix before submitting

| # | Claim | Problem | Suggested wording |
|---|---|---|---|
| 1 | "celecoxib showed no benefit (PMID 16469681)" | **The paper did not test benefit.** It is a 14-day safety trial in UC patients in remission: 3% flared on celecoxib, 4% on placebo (P = 0.72). Its result is that celecoxib was safe. The NSAID review cited beside it (PMID 25314574) also says COX-2-selective drugs "appear to be safe". `outputs/fable/avoid_list_amass.csv` already records this correctly ("safety only, no evidence it treats IBD"). | "celecoxib was no worse than placebo in a short safety trial (PMID 16469681), but no trial shows that blocking COX treats IBD" |
| 2 | "NAMPT leads, in both cohorts" and "the top data-only ligand" | **Not what the cited file shows.** In ITGA4+ macrophages FPR2 ranks first (rho 0.68); NAMPT is 2nd pooled (0.62), 3rd in Discovery and 21st of 177 in Replication. It does replicate (p = 0.012). FPR2, CD14 and FPR1 are receptors that sit in the ligand column; among secreted ligands NAMPT has the top pooled rho. | "NAMPT is the strongest secreted ligand and replicates in both cohorts" |
| 3 | "931 genes replicate in both cohorts" | **Does not reconcile.** `docs/RESULTS_LOG.md` says 931, but `results/de_focus_annotated.csv.gz` gives 1,047 by the log's own definition (significant, same sign, p < 0.05 in both cohorts, in at least one focus type), and 926 after the junk filter. No definition I tried gives 931. | Use 1,047, or regenerate the log |
| 4 | "748 ambient-RNA genes" | **Does not reconcile.** The log says 748; `results/v1/evidence_v1.csv` flags 957, and `results/v1/rank_v1.log` prints 957. | Use 957, or regenerate the log |
| 5 | "calibrated on our first leaderboard score [src/rankopt/]" | **Wrong file, and "calibrated" overstates it.** The check against our first score (v3 predicted 49 hits under the Crohn's list and scored 48) is in `src/fable/proxy_score.py` and `outputs/leaderboard/ANALYSIS_2026-11-28_2045.md`. `src/rankopt/` uses the DE baseline's row, and `src/fable/build_v5_final.py` weights the three scenarios equally. | Cite `outputs/leaderboard/` and say "checked against" (see the alternative sentence below) |

## Accurate, but worded more strongly than the source

| Claim | What the source says |
|---|---|
| IFNG "no efficacy" (PMID 19637334) | Fontolizumab missed its primary endpoint (day-29 response). One dose group did better than placebo later and CRP fell; the authors called for further study. "Missed its primary endpoint" is safer. |
| Phase 3 trials "recruiting" (NCT07184996, NCT07846683) | Both exist, are phase 3 and are recruiting. **Both are ulcerative colitis trials**, as is the phase 2 result. For a Crohn's trial, afimkibart has NCT06819878 and NCT06819891 (phase 3, Crohn's, recruiting; checked). |
| UC colon "0.49, n = 47" | Correct, but n is 47 samples, healthy and non-inflamed included. The like-for-like figure (inflamed only) is 0.55, n = 17, p = 0.02. |
| CTLA4 (PMID 22504093) | Abatacept is CTLA4-Ig; the molecules it binds are CD80 and CD86. Neither is in the list, so nothing is inconsistent. "CTLA4-Ig (abatacept)" is exact. |
| IL17F | No IL-17F-specific trial exists. It is covered only through the receptor (brodalumab). |
| "Sustained TL1A causes intestinal inflammation" (PMID 23638306) | The title says "mild spontaneous intestinal inflammation and fibrosis". |
| "recovers 34–37" | 34 is the list described (with our DE); 37 is the same list without DE. |
| "the Geneformer–scGPT consensus hit" | NAMPT is one of two; TYMP is the other. |
| "donor-split macro-F1" | Each figure is the median across cell types. |

## Every claim

Status: **V** verified, **N** not verified, **C** verified with a caveat above.

| # | Claim | Source | Found | Status |
|---|---|---|---|---|
| 1 | PyDESeq2, donor pseudobulks, seven focus types, ~ age + sex + chip + condition | `docs/RESULTS_LOG.md` | Line 6 says so; DE table has 7 labels | V |
| 2 | 931 genes replicate in both cohorts | `docs/RESULTS_LOG.md` | Log says 931; DE table gives 1,047 | **N** |
| 3 | Replication rho 0.72–0.84, fibroblasts and macrophages | `E3_disc_rep.csv` | 0.716 to 0.837 (fibroblasts and three macrophage types; CXCL9/10+ macrophages untestable) | V |
| 4 | 0.17 in S100A8/9+ monocytes | `E3_disc_rep.csv` | 0.169 | V |
| 5 | S100A8/9+ monocytes 2.4% → 19.9% | `results/v1/abundance.csv` | 2.43% → 19.94% | V |
| 6 | 48 inflamed donors; rho 0.70 vs median 0.02 for random sets | `outputs/review/loop_checks.csv` | n 48; 0.696; 0.018 | V |
| 7 | 0.46 (p = 0.0009) after controlling for epithelial loss | `outputs/review/loop_checks.csv` | 0.463; p = 0.00091 | V |
| 8 | UC colon 0.49, n = 47 | `E1_loop_stats.csv` | 0.488, 47 samples | C |
| 9 | ITGA4+ macrophage ligands replicate at 30% vs 11% of all genes | `outputs/review/ligand_coupling*.csv` | 53 of 177 (29.9%); 11.0% of 16,169 | V |
| 10 | NAMPT leads, in both cohorts | `outputs/review/ligand_coupling.csv` | FPR2 first; NAMPT 2nd, 3rd and 21st | **N** |
| 11 | Macro-F1: TranscriptFormer 0.708, Geneformer 0.697, scGPT 0.668, PCA 0.734, random 0.509 | `outputs/embeddings/` | All five match | V |
| 12 | 396-gene screen; AUROC 0.46 Geneformer, 0.47 scGPT | `perturb_test3.tsv` | 396 genes; 0.462 and 0.470 (permutation p 0.86, 0.80) | V |
| 13 | NAMPT is the Geneformer–scGPT consensus hit | `outputs/STATUS.md` | "consensus (z>=2 in both): NAMPT, TYMP" | C |
| 14 | NAMPT is also the top data-only ligand | `outputs/review/ligand_coupling.csv` | As row 10 | **N** |
| 15 | Three Open Targets scenarios, calibrated on our first leaderboard score | `src/rankopt/` | The check exists elsewhere; equal prior used | **N** |
| 16 | 98 of the 100 genes come from those lists | `submission_v5_final_annotated.csv` | 98 | V |
| 17 | Open Targets-free list recovers 34–37 of the Crohn's top 100; this list 75 | `outputs/review/otfree_scores.csv` | 34 and 37; 75 confirmed from the final CSV | C |
| 18 | Genetics-only genes with no drug route cut from 7 to 3 | `amass_rule_cost.tsv` | 7 → 3 (BANK1, RUNX3, TAGAP remain) | V |
| 19 | GPX1 and CR1 at ranks 99–100, for coverage only | `submission_v5_final_annotated.csv` | Ranks 99 and 100, role "coverage" | V |
| 20 | 748 ambient-RNA genes get no data credit | `docs/RESULTS_LOG.md` | Log says 748; tables flag 957 | **N** |
| 21 | IL-17 blockade ineffective or worsened Crohn's | PMID 22595313 | Hueber, Gut 2012, secukinumab: "ineffective and higher rates of adverse events" | V |
| 22 | (same) | PMID 27481309 | Targan, Am J Gastroenterol 2016, brodalumab: stopped early for worsening Crohn's | V |
| 23 | CTLA4: no efficacy | PMID 22504093 | Sandborn, Gastroenterology 2012: abatacept "not efficacious" in CD or UC | C |
| 24 | IFNG: no efficacy | PMID 19637334 | Reinisch, Inflamm Bowel Dis 2010, fontolizumab: primary endpoint missed | C |
| 25 | Non-selective NSAIDs trigger relapse in about 20% of quiescent IBD | PMID 25314574 | Kvasnovsky, Scand J Gastroenterol 2014 (review): "about 20%", from one trial | V |
| 26 | Celecoxib showed no benefit | PMID 16469681 | Sandborn, Clin Gastroenterol Hepatol 2006: safety trial; no excess relapse | **N** |
| 27 | PTGS2 dropped; the Crohn's scenario ranks it #89 | Open Targets table; final CSV | Rank 89; absent from the list | V |
| 28 | Trial-failure genes removed | `avoid_list_amass.csv`; final CSV | IL17A, IL17RA, IL17F, CTLA4, IFNG, PTGS1, PTGS2 all absent | V |
| 29 | 10 genes need activation, including NOD2, IL10, IL10RA, PPARG | `submission_v5_final_annotated.csv` | 10 flagged, those four among them | V |
| 30 | PPARG falls in 4 of 5 disease measures | `E4_direction.csv` | 4 falls, 0 rises; the fifth is our own Crohn's atlas DE | V |
| 31 | TNFSF15 is rank 9 | `submission_v5_final.csv` | Rank 9 | V |
| 32 | Crohn's association across ancestries | PMID 18338776 | Tremelling, Inflamm Bowel Dis 2008: UK cohort | V |
| 33 | (same) | PMID 25501099 | Baskaran, PLoS One 2014: Indian cohort | V |
| 34 | On the IBDverse coloc list | Alegbe table 2 | Present | V |
| 35 | Sustained TL1A causes intestinal inflammation (mouse) | PMID 23638306 | Zheng, Eur J Microbiol Immunol 2013: mild spontaneous ileitis and fibrosis | C |
| 36 | Drives fibroblast fibrosis via DR3 (mouse) | PMID 33097818 | Jacob, Sci Rep 2020: direct TL1A-DR3 signalling on fibroblasts | V |
| 37 | TNFSF15→TNFRSF25 from SOD2+ monocytes to T cells | `results/v1/lr_pairs.csv.gz` | Top-scoring pair for this ligand and receptor | V |
| 38 | SOD2+ monocytes expand 0.3% → 2.4% | `results/v1/abundance.csv` | 0.33% → 2.45% | V |
| 39 | Phase 3 recruiting, duvakitug | NCT07184996 | SUNSCAPE-1, Sanofi and Teva, phase 3, recruiting; ulcerative colitis | C |
| 40 | Phase 3 recruiting, afimkibart | NCT07846683 | AMETRINE-SC, Roche, phase 3, recruiting; ulcerative colitis | C |
| 41 | Tulisokibart beat placebo in a phase 2 UC trial | PMID 39321363 | Sands, NEJM 2024: remission 26% vs 1% | V |

Not checked: the further trial and PMID numbers in `outputs/fable/example_target_TL1A.md` and
`outputs/fable/avoid_list_amass.csv` that the rationale does not quote.

## Model numbers: macro-F1 or donor AUROC

Donor AUROC cannot replace the model figures. `outputs/condition_probe.tsv` holds only two embeddings, HVG+PCA
and a random projection; TranscriptFormer, Geneformer and scGPT were never run through that probe.

| Embedding | Donor AUROC | Cell AUROC | Cell macro-F1 |
|---|---|---|---|
| HVG+PCA | 0.899 | 0.831 | 0.757 |
| Random projection | 0.454 | 0.501 | 0.412 |

Pooled over cell types; 153 Replication donors, 20,441 cells. Per cell type the PCA donor AUROC is 0.81 to 0.89.

The macro-F1 figures are the only like-for-like comparison of the three models with PCA, so they should stay.
The donor AUROC could be added as a second baseline line. It uses a different split (the authors' Discovery
to Replication, not donor-split cross-validation), so the two sets of numbers should not be mixed in one
sentence.

## The leaderboard sentence: an alternative

Current: "We used Open Targets associations (Crohn's, IBD, IBD genetics) as three scenarios, calibrated on our
first leaderboard score [src/rankopt/]. 98 of the 100 genes come from those lists."

Alternative, same facts with the biology first:

> The list is ordered by how well established each gene is as a Crohn's or IBD target (Open Targets genetic,
> clinical and experimental evidence, taken three ways), which supplies 98 of the 100 genes; we tested that
> choice once against our first leaderboard score, where it predicted 49 hits and we scored 48
> [outputs/leaderboard/ANALYSIS_2026-11-28_2045.md].

It keeps the disclosure, gives the one number a judge can check, and cites the file that holds it.
