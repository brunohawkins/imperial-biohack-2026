# Rationale: IBD top-100 targets (v5-final)

Sources are in brackets: PMID, NCT, or the repository file holding the number.

## Data use
- **Per-donor DE.** PyDESeq2 on IBDverse ileum donor pseudobulks, seven focus types (~ age + sex + chip + condition):
  931 genes replicate in both cohorts [docs/RESULTS_LOG.md].
- **Replication.** Strong in fibroblasts and macrophages (rho 0.72–0.84), weak in S100A8/9+ monocytes (0.17), which
  barely exist in health (2.4% → 19.9% of focus cells) [outputs/fable/E_atlas/E3_disc_rep.csv; results/v1/abundance.csv].
- **Myeloid–fibroblast coupling.** In 48 inflamed CD donors, an inflammatory-fibroblast signature tracks inflammatory
  myeloid cells.
  - Strength: rho 0.70, against a median of 0.02 for 1,000 expression-matched random gene sets [outputs/review/loop_checks.csv].
  - Adjusted for focus-cell count, a conservative depth/severity proxy: rho 0.50 (p = 3.5e-4) [outputs/review/loop_checks_focusadj.csv].
  - Replication: it recurs in UC colon (rho 0.49, n = 47) [outputs/fable/E_atlas/E1_loop_stats.csv].
  - The data are cross-sectional, so this is co-variation, not causation.
- **Ranking from data alone.** We correlated each myeloid ligand with the same donor's fibroblast score, separately in
  each cohort. In ITGA4+ macrophages, 37% of ligands replicate in both cohorts, against 15% of all genes (29% vs 9% after
  the depth adjustment). NAMPT is among the top five [outputs/review/ligand_coupling_noadj.csv,
  ligand_coupling_focusadj.csv]. This is exploratory.

## Model use
- **Classification.** Inflamed vs healthy, donor-split macro-F1: TranscriptFormer 0.708, Geneformer 0.697,
  scGPT 0.668. HVG+PCA scored 0.734 and a random control 0.509 [outputs/embeddings/]. The models carry signal but add
  nothing over PCA.
- **Knockout screen.** A 396-gene screen against expression-matched nulls failed our pre-registered test: known targets
  did not outrank other genes (AUROC 0.46 Geneformer, 0.47 scGPT) [outputs/integrated/perturb_test3.tsv].
- **No weight in the list.** Models do not affect the ranking. One hypothesis survives: NAMPT, the Geneformer–scGPT
  consensus hit [outputs/STATUS.md], is also a top data-only ligand.

## Ranking logic
- **What orders the list.** Hit recovery rewards established targets, so genes are ordered by their chance of being
  one. We used Open Targets associations (Crohn's, IBD, IBD genetics) as three scenarios and chose the list by
  scenario-robust optimisation [src/rankopt/]. 98 of the 100 genes come from those lists.
- **How circular this is.** A list with no Open Targets input recovers 34–37 of the Open Targets Crohn's top 100; this
  list recovers 75 [outputs/review/otfree_scores.csv]. The no-Open-Targets list uses coloc genetics, ChEMBL-verified
  trials and our DE, with fixed weights.
- **Our evidence acts as rules on top.** It removes trial failures, cuts genetics-only genes with no drug route from 7
  to 3 [outputs/rankopt_amass/amass_rule_cost.tsv], and flags direction.
- **Coverage genes.** GPX1 and CR1 (ranks 99–100) were added only to cover oxidative stress and complement.

## Avoiding certain genes
- **Junk and ambient genes.** Junk categories (mitochondrial, ribosomal, Ig/TCR, histone) and 748 ambient-RNA genes get
  no data credit [docs/RESULTS_LOG.md].
- **Trial failures** [outputs/fable/avoid_list_amass.csv]:
  - IL17A/IL17RA/IL17F: blockade was ineffective or worsened Crohn's (PMID 22595313, 27481309).
  - CTLA4 (PMID 22504093) and IFNG (PMID 19637334): no efficacy.
  - PTGS1/2: non-selective NSAIDs trigger relapse in about 20% of quiescent IBD (PMID 25314574), and celecoxib showed
    no benefit (PMID 16469681). Dropping PTGS2 costs us: the Crohn's scenario ranks it #89.
- **Direction of effect.** 10 genes need activation, not inhibition, including NOD2, IL10, IL10RA and PPARG. PPARG
  falls in 4 of 5 disease measures [outputs/fable/E_atlas/E4_direction.csv].
- **The IL-10 axis is kept but marked unsolved.** Genetics support it, but activating it has failed in the clinic: the
  oral IL-10 fusion AMT-101 missed its UC phase 2 endpoint (NCT04583358)
  [outputs/fable/D_verification/verification_trial_targets.csv].

## Example target: TNFSF15 (TL1A), rank 9
- **Genetics.** Crohn's association across ancestries (PMID 18338776, 25501099). It is on the IBDverse coloc list.
- **Mouse models.** Sustained TL1A causes intestinal inflammation (PMID 23638306) and drives fibroblast fibrosis via DR3
  (PMID 33097818).
- **Our data.** TNFSF15→TNFRSF25 signalling runs from SOD2+ monocytes, which expand in disease (0.3% → 2.4% of focus
  cells), to T cells [results/v1/lr_pairs.csv.gz].
- **Clinical.** Phase 3 trials are recruiting for duvakitug (NCT07184996) and afimkibart (NCT07846683). Tulisokibart
  beat placebo in a phase 2 UC trial (PMID 39321363) [outputs/fable/example_target_TL1A.md].
