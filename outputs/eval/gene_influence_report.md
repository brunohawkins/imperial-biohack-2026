# Gene influence in Geneformer embeddings: upstream vs downstream (Sun 29 Nov 2026)

## Verdict

**The upstream score doesn't recover known regulatory direction, so it can't be used to separate upstream genes from downstream markers.** Every pre-specified check fails or is null:

| Check | Result |
|---|---|
| CollecTRI high-confidence TF → target pairs: AUROC of U(TF) − U(target) vs random pairs (primary layer, fine-tuned final) | **0.437**, 95% CI 0.393–0.479 (bootstrap over TFs). This is *below* chance: on average targets score as more upstream than their TFs. All four layer/model combinations give 0.44–0.45. |
| Does deleting a TF move its own targets more than its other genes? (control-adjusted pair influence) | **0.505** (CI 0.500–0.512); median per-TF AUROC 0.506 across 246 TFs. Deleting a TF does not move its targets specifically. |
| TNF, IL1B, OSM, STAT1 and RELA rank high | **Only STAT1 does** (99.97th percentile). OSM is at the 80th. TNF (12th), IL1B (18th) and RELA (14th) score as *downstream*. |
| PINNACLE AUPRC beats the expression-matched null | No: 0.103 vs null 0.088 (p = 0.09). Recall@100 is 1/81 (p = 0.92). Both earlier scores do better on the same genes (table below). |
| v3 add-only blend keeps proxy hits | Fails at the pre-registered weight w = 0.5: **42 vs 49**. w = 0.1 is neutral (49). |
| Moves the ranking away from interferon (IFN) markers | Only partly. The top 100 holds 5 IFN hallmark genes, against 14 in the deletion-screen top 100, but the freed places go to ambient epithelial/plasma and mitochondrial tokens, not regulators. Across all genes, IFN genes score slightly *upstream* (AUROC 0.60 vs the rest). |

**What the influence matrix measures instead:** how strongly a token reshapes the model's view of the whole cell. That is highest for:
- abundant, central tokens (STAT1, B2M, VIM, FTH1, TMSB4X, mitochondrial transcripts);
- *out-of-lineage* tokens in myeloid and fibroblast cells, i.e. ambient epithelial/plasma RNA. 32 of the top 100 carry the v1 ambient flag, including JCHAIN (#1), PIGR, OLFM4, RBP2, DEFA5, DMBT1, AGR2 and CFTR.

The model reads this as co-expression context, not regulation. Removing a surprising token changes everyone's embedding; that tells us nothing about what the gene controls.

## Setup

**Cells:**
- CD_inflamed, Replication donors only. These donors were held out of the fine-tune, so the fine-tuned model has not seen them.
- Four well-powered resident types: Macrophages CD163-lo, CD163-hi and ITGA4+, plus fibroblasts.
- ≤ 150 cells per donor × type (seed 0): 8,858 cells from 35 donors (`src/gene_influence/build_cells.py`).
- Mean Geneformer input length: 1,528 tokens.

**Models:**
- Fine-tuned Healthy-vs-CD_inflamed Geneformer (`gf-12L-40M-i2048`; checkpoint from `modal_geneformer_condition.py`).
- The zero-shot base model it started from.
- Checked on load: the fine-tune changed the token/position embeddings and encoder layers 11–12, and left layers 1–10 identical (helical's `freeze_layers` does not freeze embeddings). The two models therefore differ at both the middle layer (hidden state 6) and the final layer (hidden state 12).

**Genes deleted:** 4,618 genes, each tokenised in ≥ 50 cells from ≥ 5 donors. All deleted genes are also the tracked Y genes.

| Group | Genes |
|---|---|
| Earlier screen universe: PINNACLE labels, v3, v5_final, OT-Crohn top 100, 1,000 knockout candidates (2,155 expressed here) | 2,155 |
| v3 | 97 |
| Inflamed programme genes | 1,162 |
| CollecTRI TFs | 284 |
| CollecTRI high-confidence targets and the three hallmark target sets | rest of the set |
| Controls: 600 new controls stratified on detection × rank position, plus the earlier screen's 300 nulls | 886 total |

**Perturbation** (`src/gene_influence/modal_influence.py`):
- X's token is removed from the rank-value encoding. For every other gene Y in the cell, influence = 1 − cos(h_Y before, h_Y after).
- Up to 8 cells per donor × type that contain X: 2.44 M deletions per model, run batched on H100s (73 chunks).
- Each deletion is compared with a baseline pass of the same cell, computed in the same batch.
- Numerical noise floor (the same cell placed in two batch rows): 1 − cos ≈ 9e-9, against a mean deletion effect of 5e-3.
- Averaging: over cells within donor × type, then over donors. This is done per type and pooled. A pair (X, Y) needs ≥ 3 donors.

**Inflamed programme:** replicated (same sign, p < 0.05 in Discovery and Replication) up-regulated donor-pseudobulk DE genes per type. Tracked here: fibroblasts 292, CD163-lo 224, CD163-hi 785, ITGA4+ 296.

**Scores** (`src/gene_influence/score.py`):
- Outgoing = mean influence of g on its type's programme. Incoming = mean influence of the programme on g.
- Each is z-scored against g's 50 nearest controls on (log detection in that type, mean rank position), then averaged over the types where g is expressed.
- **Upstream = z_out − z_in.**
- Matching matters: raw outgoing influence correlates ρ = −0.86 with rank position, z_out −0.25 and upstream −0.20; upstream vs log detection is 0.00.

## TF → target validation (`results/gene_influence/tf_validation.csv`)

Reference set: CollecTRI via OmniPath. High confidence = directed, ≥ 2 distinct PMIDs and curation effort ≥ 3; TFs need ≥ 5 such targets. That gives 18,181 pairs, of which **10,184 pairs from 282 TFs** have both genes in the screen.

| Layer | U(TF) − U(target) vs random pairs | vs same TF, random partner | Antisymmetric I(a→b) − I(b→a), random pairs matched on rank order | Pair Z: target vs non-target of same TF | Median per-TF AUROC (246 TFs) |
|---|---|---|---|---|---|
| **ft_final** | **0.437** (0.393–0.479) | 0.449 | 0.479 | **0.505** (0.500–0.512) | 0.506 |
| ft_mid | 0.441 | 0.446 | 0.475 | 0.504 | 0.508 |
| zs_final | 0.452 | 0.462 | 0.498 | 0.503 | 0.503 |
| zs_mid | 0.443 | 0.448 | 0.476 | 0.502 | 0.505 |

The four layers agree with one another (Spearman 0.78–0.94 between upstream scores), so the failure is not specific to one layer.

## Named regulators (`results/gene_influence/regulator_checks.csv`, fine-tuned final layer)

**Target sets:**
- STAT1 and RELA: CollecTRI high-confidence targets.
- TNF and IL1B: Hallmark TNF-α signalling via NF-κB. OSM: Hallmark IL-6/JAK/STAT3. These are ligands, which CollecTRI doesn't cover.
- STAT1 also gets Hallmark IFN-γ response as a secondary set.

The permutation p tests whether the target set receives more control-adjusted influence than random sets of the same size from the same deletion row.

| Regulator | Detected in (cells) | Upstream (percentile) | z_out | z_in | Target AUROC | p (perm) |
|---|---|---|---|---|---|---|
| STAT1 → CollecTRI | 5,865 | 19.3 (99.97%) | 17.9 | −1.5 | 0.506 | 0.35 |
| STAT1 → IFN-γ hallmark | | | | | **0.603** | **0.001** |
| TNF → NF-κB hallmark | 195 | −0.95 (12%) | 1.5 | 2.5 | 0.486 | 0.015 |
| IL1B → NF-κB hallmark | 1,085 | −0.59 (18%) | 0.47 | 1.05 | 0.578 | 0.027 |
| OSM → IL-6/STAT3 hallmark | 62 | 1.17 (80%) | 0.70 | −0.47 | 0.546 | 0.25 |
| RELA → CollecTRI | 729 | −0.83 (14%) | −1.0 | −0.17 | 0.499 | 0.62 |

**Reading it:**
- STAT1 is the strongest outgoing gene in the screen, and it does push the IFN-γ programme specifically (it does so in all four layers, AUROC 0.60–0.65, p = 0.001). Its curated CollecTRI targets are not pushed specifically.
- IL1B's NF-κB targets are moved specifically in all four layers (AUROC 0.58–0.61).
- TNF and IL1B still come out *downstream*: they are mostly expressed in only a few cells and are themselves moved by the inflamed programme (z_in > 0).
- RELA shows nothing.

## PINNACLE benchmark (`results/gene_influence/benchmark_pinnacle.csv`)

Labels are PINNACLE positives (+TNFSF15) vs negatives. 3,726 non-control genes are scored, of which 81 are positives and 923 negatives. The null shuffles scores within detection deciles 1,000 times.

| Score | Genes | AUROC | AUPRC | Null AUPRC | p | Recall@100 | p |
|---|---|---|---|---|---|---|---|
| **Upstream (ft_final)**, pre-specified | 3,726 | 0.562 | 0.103 | 0.088 | 0.09 | 0.012 (1/81) | 0.92 |
| Upstream ft_mid / zs_final / zs_mid | 3,726 | 0.593 / 0.541 / 0.586 | 0.109 / 0.094 / 0.105 | 0.088 | 0.05 / 0.26 / 0.08 | 0.02–0.04 | ≥ 0.45 |
| Outgoing z only (ft_final) | 3,726 | 0.604 | 0.119 | 0.089 | 0.016 | 0.049 | 0.23 |
| −Incoming z only | 3,726 | 0.466 | 0.075 | 0.089 | 0.93 | 0 | 1 |
| Upstream without ambient/mito genes (post hoc) | 3,501 | 0.580 | 0.122 | 0.092 | 0.012 | 0.051 | 0.26 |
| *Same 1,827 genes:* upstream | 1,827 | 0.562 | 0.103 | 0.088 | 0.10 | 0.074 | 0.38 |
| *Same 1,827 genes:* original Geneformer deletion classifier margin | 1,827 | 0.603 | **0.139** | 0.087 | 0.001 | 0.086 | 0.21 |
| *Same 1,827 genes:* target classifier (a) | 1,827 | 0.684 | **0.186** | 0.087 | 0.001 | 0.099 | 0.06 |

- What weak signal there is comes from outgoing influence; incoming influence carries none.
- Taking incoming away from outgoing makes the score worse (0.119 → 0.103).
- Upstream correlates ρ = 0.06 with the original deletion margin, so it really is a different ranking. It is just a worse one for drug targets.

## Overlaps (`results/gene_influence/list_overlap.csv`)

| Top 100 | Proxy hits (OT-Crohn) | PINNACLE positives | IFN hallmark | Shared with v3 | v5_final | OT-Crohn top 100 | Knockout list | Classifier (a) top 100 | Deletion-classifier top 100 |
|---|---|---|---|---|---|---|---|---|---|
| **Upstream (ft_final)** | 3 | 1 | 5 | 3 | 3 | 3 | 6 | 3 | 19 |
| Upstream, filtered (post hoc) | 5 | 4 | 12 | 4 | 5 | 5 | 8 | 4 | 19 |
| Upstream ft_mid / zs_final / zs_mid | 0 | 2–3 | 5–6 | 2–3 | 0 | 0 | 3–7 | 2 | 5–9 |
| Deletion-classifier top 100 (earlier) | 4 | 5 | 14 | 6 | 5 | 4 | 20 | 5 | 100 |

**Blend** (v3 + add-only bonus for the top 10% by upstream, same rule as Prompt 1; `results/gene_influence/blend_v3.csv`):

| Weight | Proxy hits | Hit recovery | PINNACLE in list | Genes changed |
|---|---|---|---|---|
| 0.10 | 49 (v3: 49) | 27.15 (27.15) | 35 (36) | 7 |
| 0.25 | 48 | 26.77 | 29 | 21 |
| **0.50 (pre-registered)** | **42** | 23.85 | 22 | 42 |

- At w = 0.5 the blend swaps in JCHAIN, the mitochondrial genes and PIGR, and drops OSM, IL6, IL1B, CXCL8, IL6R and MADCAM1.
- The filtered score behaves the same way (49 / 48 / 42).

## Literature check of new top genes (`results/gene_influence/lit_check.csv`)

**Method:**
- The first 50 genes of the upstream top 100 that are outside v3 and the OT-Crohn top 100 were checked with the same Amass rules as Prompt 1 (`src/target_clf/lit_check.py`).
- Comparison group: the same 50 random universe genes used in Prompt 1.
- Cost: 850 Amass credits.

| Group | Strong biology | Plausible | Bystander | Validated or strong |
|---|---|---|---|---|
| New upstream genes (n = 50) | 23 | 12 | 15 | **46%** |
| Random control (n = 50) | 8 | 14 | 28 | 16% |

Odds ratio 4.5, Fisher p = 0.002. This is weaker evidence than it looks:
- **10 of the 23 "strong biology" genes are ambient epithelial transcripts** that are well studied in IBD as *epithelial* genes: PIGR, OLFM4, GPX2, DMBT1, MEP1A, HNF4A, MUC1, SLC15A1, KRT18 and KLF5. None is a myeloid or fibroblast regulator.
- The control is not expression-matched, and abundant genes are better studied.

**Picks with real literature, in plausible cell context** (PMIDs from returned Amass records):
- STAT1: 12171960, 34141714
- CXCR4: 18716065 (CXCL12/CXCR4 blockade, colitis)
- VIM: 23304436 (vimentin mediates murine colitis)
- S100A9: 39073916
- CXCL9: 30393811
- CX3CR1: 22045567
- CCL4: 42134318
- FCGR3A: 41243474
- CP: 41073059

**Bystanders** (no IBD paper names them): JCHAIN, MT-CO1/2/3, MT-ATP6, RBP2, TSPAN8, S100A6, SLC16A10, KIT, CACNA1A, RBPMS, HSD17B2, MT1X, PTMA.

**PMID integrity:** every PMID comes from a returned Amass record. 12 were checked independently against NCBI E-utilities: 12171960, 23304436, 16911679, 42107777, 43082721, 42993374, 29740203, 18716065, 30393811, 17983803, 42606759 and 42222980. All exist, with titles matching the gene and IBD context.

## Figure

![Gene influence heatmap](gene_influence_heatmap.png)

`outputs/eval/gene_influence_heatmap.png`:
- **Left:** control-adjusted influence Z(X → Y) at the fine-tuned final layer, pooled over types. Rows: the top 25 upstream genes, then TNF/IL1B/OSM/STAT1/RELA, then the 10 most downstream genes. Columns: the 45 most strongly up-regulated replicated programme genes. * marks IFN hallmark genes.
- **Right:** outgoing vs incoming z for every scored gene, coloured by IFN hallmark and CollecTRI TF status.

The top rows (JCHAIN, STAT1, B2M, the mitochondrial genes, VIM, PIGR) move almost the whole programme. That pattern is broad cell-state salience, not target-specific control.

## Caveats

- **Deletion confounds rank position with context.** Removing X moves every lower-ranked gene up one position, and Geneformer has absolute position embeddings. Control matching on detection and rank position, plus rank-matched random pairs, are meant to absorb this. The cleanest test (target vs non-target within the same TF row) doesn't depend on it and is null too.
  - A follow-up could accumulate influence only for genes ranked *above* X (no shift), or mask X instead of deleting it. That would cost another run of about $11.
- **Ambient and off-lineage tokens are real inputs to the model.** The filtered score (ambient-flagged and mitochondrial genes removed) is post hoc and changes none of the conclusions.
- **The fine-tuned model was trained to call Healthy vs CD_inflamed,** so its embeddings may emphasise the IFN axis. The zero-shot model gives the same picture, though.
- **CollecTRI targets are curated from many cell types and stimuli;** many pairs need not be active in resting tissue macrophages. Even so, an upstream score built from programme influence should not rank targets above their TFs.
- **The ligand target sets are hallmark pathways,** not ligand-specific targets.
- **Cell sampling:** cells are capped at 8 per donor × type per deleted gene, so lowly detected genes (TNF in 195 cells, OSM in 62) rest on fewer cells.

## Outputs

- `outputs/scores/gene_influence.parquet`. One row per deleted gene (4,618). Columns:
  - flags (control, TF, programme, candidate, v3, ambient, mito), detection and rank position;
  - for each of the 4 layers: raw and z-scored outgoing and incoming influence, and the upstream score;
  - per-type z-scores for the primary layer, `upstream_filtered`, rank and percentile.
- `outputs/gene_influence/influence.npz` (1 GB, not committed). The full influence matrices: per type and pooled, 4 layers, donor counts, rank-order shares and cells used.
- `outputs/gene_influence/baseline.npz`. Cached baseline embeddings: per-cell mean embeddings and per gene × type mean contextual embeddings, for both models and both layers.
- `results/gene_influence/`: tf_validation, regulator_checks, benchmark_pinnacle, list_overlap, blend_v3, top100_upstream, bottom30_downstream, lit_check (+ evidence JSON), collectri_high_confidence, gene_sets.json, summary.json, plus logs.

## Cost

- **Modal:** about 2.6 H100-hours (8,517 s of deletion loops logged for 70 of 73 chunks, plus prepare and the smoke test), about $11.
- **Amass:** 850 credits (about 19,400 left).

## Reproduce

```
python src/gene_influence/build_cells.py
python src/gene_influence/sets.py
modal run src/gene_influence/modal_influence.py --smoke
modal run --detach src/gene_influence/modal_influence.py
modal volume get helical-model-cache influence/influence.npz outputs/gene_influence/   # and genes.parquet, baseline.npz
python src/gene_influence/score.py
python src/gene_influence/lit.py --n 50
```
