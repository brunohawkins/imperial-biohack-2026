# Rationale: IBD top-100 targets (v5-final)

Sources are in brackets: PMID, NCT, or the repository file holding the number.

## Data use
IBDverse ileum, analysed per donor. PyDESeq2 on donor pseudobulks in the seven focus fibroblast, macrophage and monocyte
types (~ age + sex + chip + condition) found 931 genes significant in both cohorts [docs/RESULTS_LOG.md]. Discovery and
Replication fold changes correlate at rho 0.72–0.84 [outputs/fable/E_atlas/E3_disc_rep.csv]. S100A8/9+ monocytes
barely exist in health (2.4% to 19.9% of focus cells [results/v1/abundance.csv]), so disease states were scored by marker
specificity and ligand–receptor shifts. The monocyte→fibroblast loop appears in our data. An inflammatory-fibroblast
signature tracks inflammatory myeloid cells in inflamed CD (rho 0.68, n = 48, p = 1e-7) and in UC colon (Smillie atlas:
rho 0.59, n = 47) [outputs/fable/E_atlas/E1_loop_stats.csv]. UC single-cell data and TaMMA bulk data check direction
across both diseases [outputs/fable/E_atlas/E4_direction.csv].

## Model use
Helical models told inflamed from healthy cells, with folds split by donor (macro-F1): Geneformer 0.697, scGPT 0.668,
TranscriptFormer 0.708. None beat HVG+PCA at 0.734 [outputs/embeddings/]. A knockout screen of 396 genes against
expression-matched nulls (Geneformer, scGPT, Nicheformer) agreed only on NAMPT and TYMP [outputs/STATUS.md]. It failed our
pre-registered test: known targets did not outrank other tested genes (AUROC 0.46/0.47)
[outputs/integrated/perturb_test3.tsv]. So models could only add a bonus, never remove a gene.

## Ranking logic
The hidden list is built from genetic, clinical and experimental evidence, so evidence leads. We modelled it with three
Open Targets scenarios (IBD, Crohn's, IBD genetics) calibrated on the leaderboard
[outputs/leaderboard/ANALYSIS_2026-11-28_2045.md]. A mixed-integer program maximises expected hits (79) with at least 75 in
every scenario. It keeps ≥4 genes on each of 7 biology axes and all 24 curated mechanisms, and orders genes by hit
probability [src/rankopt/].

## Avoiding certain genes
- Junk categories (mitochondrial, ribosomal, Ig/TCR, histone) and 748 ambient-RNA genes are removed or get no data
  credit [src/pipeline/genefilter.py, docs/RESULTS_LOG.md].
- Clinical failures are excluded [outputs/fable/avoid_list_amass.csv]:
  - IL17A/IL17RA/IL17F: blockade ineffective or worsened Crohn's (NCT00584740, PMID 22595313; NCT01150890, PMID 27481309);
  - CTLA4 (PMID 22504093) and IFNG (PMID 19637334): no efficacy;
  - PTGS1/2: NSAIDs trigger relapse in about 20% of quiescent IBD (PMID 25314574).
- 16 genetics-only genes with no drug route were down-weighted. TAGAP, RUNX3 and BANK1 remain because every scenario
  contains them [outputs/rankopt_amass/amass_rule_cost.tsv].
- 10 genes are flagged for activation, not inhibition, including NOD2, IL10, IL10RA and PPARG. PPARG falls in 4 of 5
  disease measures in our data [outputs/submission_v5_final_annotated.csv].

## Example target: TNFSF15 (TL1A), rank 9
- **Genetics:** Crohn's association across ancestries (PMID 18338776, 25501099).
- **Mouse models:** sustained TL1A causes intestinal inflammation (PMID 23638306), and TL1A–DR3 drives fibroblast
  fibrosis (PMID 33097818).
- **Our data:** we found TNFSF15→TNFRSF25 signalling from disease-expanded SOD2+ monocytes.
- **Clinical:** three antibodies have reached phase 3, including tulisokibart (PMID 39321363), duvakitug (NCT07184996)
  and afimkibart (NCT07846683) [outputs/fable/example_target_TL1A.md].
- **Why it matters for method:** Open Targets' clinical score under-calls TL1A, which is why we fuse several sources.
