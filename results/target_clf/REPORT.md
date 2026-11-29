# Gene-level IBD drug-target classifier: overnight run (Sun 29 Nov 2026)

## Verdict

| Success criterion | Result |
|---|---|
| (a) honest classifier beats the null, p < 0.05 | **Pass, but only because of druggability.** (a) AUROC 0.660 (grouped CV, 5 seeds) vs label-permutation null 0.499 (p = 0.005) and expression-matched null 0.500 (p = 0.005). Against a stricter null matched on focus *and* epithelial/plasma expression: null 0.547, p = 0.010. Without the druggability features, (a) does **not** beat that null (AUROC 0.590, p = 0.18). |
| v3 + add-only bonus keeps or raises proxy hits | **Fails at the pre-registered weight (w = 0.5): 45 vs 49 hits.** Smaller weights, chosen after seeing the results, give 52 (w = 0.1) and 51 (w = 0.25). |

**Compared with what we submitted:** the classifier is not a better ranking than v3 or v5_final.

| List | Proxy hits (OT-Crohn top 100) | Hit recovery (proxy, /50) | PINNACLE positives in list |
|---|---|---|---|
| v3 (submitted, real 48 hits) | 49 | 27.15 | 36 |
| v5_final | 75 | 39.12 | 17 |
| knockout list (PCA deletion) | 6 | 2.84 | 4 |
| classifier (a), honest | 7 | 3.85 | 10 |
| classifier (b), everything | 26 | 14.62 | 69 |
| v3 + (a) bonus, w = 0.5 (pre-registered) | 45 | 25.19 | 25 |
| v3 + (a) bonus, w = 0.1 | 52 | 28.21 | 33 |
| v5_final + (a) bonus, w = 0.1 | 69 | 36.92 | 17 |

On top of v5_final, the bonus loses hits at every weight tested.

## What was built (all in `src/target_clf/`)

1. **Labels** (`common.py`): 137 positives (PINNACLE's 136 plus TNFSF15) and 1,377 negatives, all mapped to Ensembl IDs. IL1RL2 was renamed IL36R and is mapped through its previous symbol.
2. **Scoring universe:** 2,390 genes. It is the labelled genes plus v3, v5_final, the OT-Crohn top 100 and the 1,000 knockout candidates.
3. **Knockout screens:**
   - PCA baseline: deletion of every expressed universe gene (2,109 genes, CPU, `pca_deletion.py --genes`).
   - Fine-tuned Geneformer: token deletion on Modal (`modal_gf_deletion.py`, 1,908 genes plus 300 matched control genes, 7,345 held-out inflamed cells).
   - Both are scored as the margin over expression-matched control genes (`rank_gf_deletion.py`).
   - The "attributions" are the gene's weight in the linear PCA model.
4. **Contextual Geneformer gene embeddings** (`modal_gf_gene_emb.py`):
   - Second-to-last-layer hidden states, averaged over all 37,953 focus cells, separately for healthy and inflamed cells. The pretrained model is used, so the embeddings carry no labels.
   - Features: similarity to the *training-fold* positives (max and top-5 mean), recomputed inside every fold and every permutation, plus the healthy-to-inflamed context shift.
5. **Atlas features:**
   - DE: donor pseudobulk, max/min statistic, replication, padj.
   - Cell specificity: v1 state-marker score and tau across the 7 focus types.
   - Expression: focus-cell level, detection rate, rank position, epithelial/plasma ambient level.
6. **Druggability:** non-clinical tractability buckets only (small-molecule discovery evidence, antibody-accessible) and membrane/secreted location.
7. **(b) only:**
   - Clinical-stage tractability.
   - Open Targets associations for IBD, CD and UC (overall and per evidence type).
   - Clinical score and maximum clinical stage.
   - GWAS/colocalisation and clinical precedence.
   - Amass trial targets and ligand–receptor scores.
8. **Grouped CV** (`train.py`):
   - Genes that share a small HGNC family (≤ 40 members) or one of the 24 curated IBD mechanisms are kept in the same fold, using union-find over labelled genes.
   - This gives 650 groups (the largest has 80 genes). The 137 positives fall into only 40 groups, the largest holding 21.
   - Splitting is StratifiedGroupKFold(5), repeated over 5 seeds, with a gradient-boosted tree model and a logistic-regression check.
9. **Nulls:** 200 permutations each. `train.py` runs the label permutation and the null matched on focus-cell expression deciles. `null_extra.py` adds the two-way (focus × epithelial/plasma) expression null and label nulls for every ablation.

## CV results (AUROC, grouped CV, mean ± SD over 5 seeds)

| Variant | AUROC | Average precision (prevalence 0.09) | p vs label null | p vs 2-way expression null |
|---|---|---|---|---|
| **(a) honest** | 0.660 ± 0.015 (logistic regression 0.703) | 0.159 | 0.005 | 0.010 |
| **(b) everything** | 0.975 ± 0.003 | 0.844 | 0.005 | n/a |
| druggability only (4 features) | **0.680** | 0.150 | 0.005 | n/a |
| expression only | 0.599 | 0.141 | 0.010 | n/a |
| (a) without druggability | 0.590 | 0.129 | 0.025 | **0.18** |
| knockout only (PCA + Geneformer) | 0.566 | 0.110 | 0.015 | n/a |
| PCA knockout only | 0.518 | n/a | 0.23 | n/a |
| Geneformer knockout only | 0.529 | n/a | 0.17 | n/a |
| Geneformer knockout + context | 0.545 | n/a | 0.14 | n/a |
| Geneformer context + similarity only | 0.548 | n/a | 0.12 | n/a |
| (a) without knockout | 0.661 | 0.161 | n/a | n/a |
| (a) + clinical-stage tractability | 0.837 | 0.260 | n/a | n/a |
| druggability + expression | 0.682 | 0.160 | n/a | n/a |
| druggability + expression + knockout | 0.675 | 0.151 | n/a | n/a |
| druggability + expression + Geneformer | 0.672 | 0.161 | n/a | n/a |
| druggability + expression + DE + specificity | 0.668 | 0.159 | n/a | n/a |

How to read this:
- **Druggability alone gives AUROC 0.68.** None of the atlas or model features adds anything on top of it. Removing the knockout features from (a) leaves it unchanged (0.661).
- **The knockout and Geneformer features are individually indistinguishable from chance.** Together the two knockout screens just pass the label null (p = 0.015).
- **What (a) actually learns** is "druggable receptor, low in epithelium". Its top genes include GPCRs and ion channels (GLP1R, HTR6, HTR1B, NPY2R, OPRM1, LHCGR, CHRNA1, SCN10A). That mirrors PINNACLE's positives, which include symptomatic drug targets (opioid, serotonin, adenosine and acetylcholine receptors).
- **(b) mostly recovers the labels:** permutation importance puts Open Targets clinical evidence first by a factor of about 300. PINNACLE positives are, by construction, targets with clinical evidence.
- **Clinical-stage tractability alone lifts (a) from 0.66 to 0.84,** which is why it was kept out of (a).

## Blend: v3 / v5_final + add-only bonus (`blend_v3.csv`, `blend_all.csv`)

How the bonus works:
- A gene's v3 score is (101 − rank)/100.
- Genes in the classifier's top 10% of the universe earn a bonus of up to w, scaled linearly within that 10%.
- No gene loses points. The top 100 is then re-taken.

Results:
- **Pre-registered w = 0.5, (a):** 45 proxy hits (−4). It swaps in 35 genes and drops genes such as OSM, IL6, MADCAM1 and CCR9.
- **w = 0.1, (a):** 52 hits (+3). The gain comes from GPR65, NFKB1 and IL27, which are in the OT-Crohn top 100, entering in place of OSM, IL6, EGLN1, TNFRSF4 and others. These are genetics genes; the classifier's atlas features did not pick them.
- **(b) blends:** 51/51/49 hits at w = 0.1/0.25/0.5. The proxy is itself Open Targets, so (b) is partly circular here.
- **On v5_final:** every blend loses hits. The best is (b) at w = 0.1 with 73 vs 75.

## Literature check (Amass; `lit_check.csv`, `lit_check_evidence.json`, `lit_check_summary.csv`)

**Scope:** 135 genes from the top 100s and the pre-registered blend additions that are outside v3 and the OT-Crohn top 100. The control is 50 random universe genes outside every list (`lit_control.py`).

**Rule-based classes:**
- **Validated:** a drug that hits the gene, and at most 3 genes in total, reached phase ≥ 2 in an IBD trial. Trials of less selective drugs are only flagged; examples are thalidomide (RBX1), pentoxifylline (PDE6G, PDE7B), metformin (NDUFA7) and apremilast (PDE4C).
- **Strong biology:** ≥ 3 IBD papers name the gene, with ≥ 2 functional papers, or functional plus human-genetics papers.
- **Plausible:** ≥ 1 IBD paper names the gene.
- **Bystander:** none does.

**Trial-matching check:** ITGA4 (vedolizumab), IL23A (risankizumab) and S1PR1 (ponesimod) come out validated. JAK1 is missed, so "validated" is conservative.

| Group | Validated | Strong biology | Plausible | Bystander | Validated or strong |
|---|---|---|---|---|---|
| classifier (a) genes, n = 88 | 2 | 29 | 25 | 32 | **35%** |
| classifier (b)-only genes, n = 47 | 14 | 12 | 9 | 12 | 55% |
| random universe control, n = 50 | 0 | 8 | 14 | 28 | 16% |

- (a) vs control: odds ratio 2.9, Fisher p = 0.018. (b) vs control: odds ratio 6.5, p = 0.0001.
- **Literature-supported (a) picks:** CXCL9, IL1R2, S100A9, LRRK2, MEFV, IL1R1, TIMP1, NCF1, TREM1, SUCNR1, CD274, TNFRSF1B, CD28, CSF1R. Their PMIDs are in `lit_check.csv`.
- **Validated (a) picks:** IL1A (lutikizumab, phase 2; NCT06257875) and CSF2RA (sargramostim, phase 2; NCT00329537).
- **Bystanders near the top of (a):** RNF144B, CALHM6, HTR6, B4GALT5, HTR1B, LHCGR, BMPR1B, EPHX1.
- **"Validated" means trialled in IBD, not effective.** Examples: tralokinumab (IL13), interferon alfa (IFNAR1/2) and abatacept (CD86).

**PMID integrity:**
- Every PMID comes from a returned Amass record; none was typed in.
- 10 were checked independently against NCBI E-utilities, and all 10 exist with matching titles.
- The classes come from keyword matching and don't read a paper's conclusion. For example, CNR2's PMID 25599774 reports *no* association.

## Caveats

- **The proxy is a model of the hidden list,** not the hidden list itself (it predicted 49 hits for v3; the real count was 48).
- **The universe is biased:** the OT-Crohn top 100 and v3 genes were added by construction, so top-100 overlaps are relative to 2,390 genes, not the genome.
- **Mixed scoring:** labelled genes are ranked by out-of-fold scores and unlabelled genes by a model fitted on all labels.
- **p = 0.005 is the floor** with 200 permutations.
- **Knockout coverage:** 82% of labelled genes have PCA knockout scores and 70% have Geneformer ones. Genes not expressed in at least 20 cells can't be knocked out, and are handled as missing values.

## Cost

- **Modal:** about $1.70. Geneformer deletion: about $1.25 including smoke tests; gene embeddings: about $0.45. Budget $60.
- **Amass:** about 4,700 credits (20,285 left). Budget 10,000.

## Reproduce

```
python src/target_clf/common.py                      # reference tables from other branches + gene universe
python src/models/pca_deletion.py --genes results/target_clf/screen_genes.txt --tag _target_clf
modal run src/target_clf/modal_gf_deletion.py --genes results/target_clf/screen_genes.txt
modal run src/target_clf/modal_gf_gene_emb.py
python src/target_clf/rank_gf_deletion.py
python src/target_clf/features.py
python src/target_clf/train.py --n-null 200 --repeats 5
python src/target_clf/null_extra.py --n-null 200
python src/target_clf/compare_extra.py
python src/target_clf/lit_check.py --budget 10000     # Amass; cached in outputs/amass_cache/
python src/target_clf/lit_control.py --n 50
```
