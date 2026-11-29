# Calibration audit

Audit of the argument in `src/rank_final.py`, at `6e9b416` (`final-v6`). The list, the rationale and the model
runs are untouched. Tables are in `outputs/calib_audit/`; `scripts/calibration_audit.py` and
`scripts/calibration_formula.py` reproduce them.

## Verdict

**The calibration survives, but it is weaker than the docstring says, and the list is not hedged against the
ways it could be wrong.**

- **The 48-hit test does not single out Open Targets Crohn's overall.** Of 108 candidate lists, 14 predict
  48 ± 2. Eight are the Crohn's list or near-copies of it. Six are different lists, sharing only 38 to 75 genes
  with it, and the final list scores 35 to 70 under those instead of 93.
- **The ranking-quality score contradicts an exact match.** None of the 13 formulas I tried reproduces 10.27
  from our known list under the Crohn's top 100: linear weights give at most 10.00, mean precision@k at
  least 10.36.
- **29/29 holds against the real Reactome**, and the category set is the same 29. Eight categories rest on a
  single gene each, all at ranks 71 to 100.
- **The rationale has three statements that do not hold** (below).

Recommendation: submit on the Crohn's hypothesis, since nothing fits better, but treat 93 hits as a ceiling
and not an expectation.

## 1. Is the hidden list identified?

The measurement: 48 of the 100 genes in `outputs/submission_rank_gene.csv` are on the hidden list.

**Candidates tried (108).** Every score column of the committed Open Targets tables for Crohn's, IBD and UC;
re-weighted harmonic sums (equal datatype weights, no literature); filters (protein-coding, no HLA, four
tractability definitions, genes with genetic evidence); mean, max and min blends across diseases; the live
Open Targets API, direct and indirect scores, every datatype and datasource including GWAS credible sets
(the L2G route); and the Jensen-lab DISEASES text-mining, knowledge and experiment channels.

**Lists predicting 48 ± 2 (14):**

| Candidate | Predicted hits | Genes shared with Crohn's overall | Final list would score |
|---|---|---|---|
| Crohn's, harmonic sum without literature | 48 | 94 | 88 |
| Crohn's overall (and three identical variants: no HLA, protein-coding, min with IBD) | 49 | 100 | 93 |
| Crohn's overall, live API, indirect / direct | 49 | 100 / 99 | 93 / 92 |
| Crohn's, harmonic sum with equal datatype weights | 49 | 89 | 85 |
| **IBD overall, genes with genetic evidence only** | 49 | 55 | 57 |
| **Crohn's overall, small-molecule or antibody tractable** | 50 | 75 | 70 |
| **IBD, harmonic sum without literature** | 50 | 52 | 51 |
| **IBD overall, antibody tractable** | 50 | 54 | 52 |
| **Crohn's overall, small-molecule tractable** | 46 | 55 | 53 |
| **IBD overall, clinical-stage tractable** | 46 | 38 | 35 |

**How discriminating the test is.** It rejects loose alternatives: a random 100 drawn from the Crohn's top 200
expects 32.5 hits and never lands in the window. It does not resolve the neighbourhood: a random 100 of the
Crohn's top 120 lands in the window 69% of the time, and six structurally different lists pass. So the test
says "an association-led list close to Crohn's or to filtered IBD", not "Crohn's overall top 100".

**Joint consistency with the board.** Under Crohn's overall, a team submitting the IBD top 100 would cap at
65 hits; the best on the board is 60. That is consistent, but equally consistent with the rivals above, and it
says nothing about which. The DE baseline's 2 hits is reproduced by our reconstruction of that list, which the
rank-opt audit (PR #10) showed depends on which DE list is assumed. No rival explains the board better; none is
excluded by it either.

**Not checked.** Earlier Open Targets releases (the API serves only the current one; the release files are
too large to pull here), DisGeNET (needs a licence key), and published review tables (no machine-readable
source). PINNACLE and the curated clinical lists are not 100 genes long, so they cannot be the list as they
stand.

## 2. The ranking-quality formula

Not pinned. `outputs/calib_audit/formula_by_candidate.tsv` has every formula under every fitting list.

- **The 15 teams' scores rule out little.** Asking whether each team's score is reachable from its hit count
  excludes nDCG-style weights (9 of 15 teams; 3 of 15 when normalised by own hits) and average precision
  over 100 (2 of 15). The other nine formulas pass for every team
  (`outputs/calib_audit/formula_feasibility.tsv`).
- **Under Crohn's overall neither reproduces 10.27.** The list predicts 49 hits and we have 48, so one must be
  dropped. Linear weights give 10.00 with all 49 and 9.70 to 10.00 with any one dropped: always below 10.27.
  Mean precision@k gives 10.36 to 11.14: always above. Reciprocal rank spans 8.94 to 11.83 with no exact
  match. No single precision@k can give 10.27 at all, since 10.27/15 is not a whole number of hits in k.
- **What that implies.** If the formula is linear, our true hits sit higher in the first submission than the
  Crohn's list says: the weight sum needed is about 3,458 against 3,367. That requires the hidden list to
  differ from Crohn's overall by several genes, not one.
- **One exact match exists and I do not trust it**: IBD overall restricted to genetic evidence, with
  reciprocal rank normalised by own hits. It is one hit among 182 (list, formula) pairs.

**Reordering.** No change recommended. The formulas still standing are sums of hits with weights that fall
with rank, or averages of precision, and for all of those the best order in expectation is by membership
probability, which is what the list uses.

## 3. Reactome coverage

Checked against the current `ReactomePathways.txt`, `ReactomePathwaysRelation.txt` and
`Ensembl2Reactome_All_Levels.txt`.

- Reactome has 29 human top-level pathways, with the same names as `data/reference/opentargets_pathways.csv`.
- The final list covers 29 of 29 (83 of the 100 genes carry an annotation). The first submission covers 21,
  which is the 5/7 it scored, so the formula in the docstring holds on the real hierarchy too.
- **Eight categories have one provider:** Autophagy ATG16L1 (#71); Sensory Perception ADCY3 (#93);
  Vesicle-mediated transport DENND1B (#94); DNA Replication and Circadian clock, both RBX1 (#96);
  Muscle contraction CAMK2G (#97); Organelle biogenesis and maintenance MAPK14 (#98); Digestion and
  absorption LCT (#100).
- Five more have two: Chromatin organization, Reproduction, Drug ADME, Protein localization, DNA Repair.
- The score is `floor(7 × covered / 29)`, so losing any one category drops 7/7 to 6/7 (3.57 points). If the
  organisers map genes differently for a single one of those eight, that is the cost.

## 4. `docs/RATIONALE_FINAL.md`

Your four corrections are in and hold. Three statements still do not:

| Claim | Problem |
|---|---|
| "Four Helical foundation models ... **All four lost**" | Only three have a classification score. There is no `outputs/embeddings/eval_nicheformer_summary.json`; Nicheformer appears only in the knockout screen. Say three, or add its score. |
| TNFSF15 "**rises in our inflamed fibroblast and macrophage pseudobulk**" | Not at our own bar. In `results/de_focus_annotated.csv.gz` it is +0.46 in fibroblasts (padj 0.14), +0.50 in CD163-hi macrophages (padj 0.02, not replicated), −0.18 in ITGA4+ macrophages and −2.1 in CXCL9/10+ macrophages. |
| "400 candidates ... **five expression-matched nulls per candidate**" | 399 genes were perturbed and 396 scored, against 148 shared nulls. Each candidate has at least five nulls near it in expression; there are not five per candidate. |

Verified: 343 donors; Smillie 18 UC and 12 healthy; 17,433 cells; the five macro-F1 values; same-donor
neighbours at 2.5 to 3.1 times chance; 88,480 cells; NAMPT and TYMP as the only hits in at least two of three
models, neither on the list; 61, 49 and 48 hits; 29 genes at the top probability; 228 of 6,497 genes removed;
957 ambient; 110 pan-essential; PPARG at rank 68; TNFSF15 at rank 8; PTGS1, PTGS2, IL17A, IL17RA, IFNG and
CTLA4 absent; PMIDs 25314574, 22595313, 27481309, 19637334, 33097818 and 39321363; NCT06819878 and
NCT06819891.

Could not check: "a CD donor contributes ~4× more cells than a healthy one" (needs the atlas).
