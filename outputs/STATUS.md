# Status — Sat 28 Nov, ~18:30

## Submittable right now
`outputs/submission_v2.csv` — validator passes, 100 rows, 24/24 mechanisms.
Proxy scorecard (vs leaderboard leader at 9.10/35 overlap):
  v2 61 OT-top-100 hits -> est. overlap ~21/35 · clinical 43 · PINNACLE 33

## Foundation models — all four benchmarked, none beat PCA
Disease separation within cell type, donor-split CV, median macro-F1:
  HVG+PCA 0.734 | TranscriptFormer 0.708 | Geneformer 0.697 | scGPT 0.668
  random control 0.509
TranscriptFormer hits 0.809 on CCL3/4+ CXCL9/10+ macrophages, the best single
number on any cell type — models do better on the rare inflammatory state.

## Perturbation screen — 2 of 3 models scored
88,480 cells: 160 inflamed controls x (399 candidate genes + 148 matched nulls)
+ 800 healthy reference. Knockout = counts set to 0; score = movement toward the
healthy centroid as a margin over expression-matched nulls.

  Geneformer top: NAMPT ENO1 RAB20 STAT1 FCGR3A CXCL10 TYMP PARP9 GBP1
  scGPT top:      GNA12 PTPN22 RIT1 CSF2RB GBP2 PRKD3 ASXL1 JAK1 SAMSN1 TYMP
  consensus (z>=2 in both): NAMPT, TYMP

Controls pass: 0 identity-collapse flags, own_source_rate 1.0, and the matched
nulls show no positive expression-vs-shift correlation (-0.01 to -0.51).

## Next when you're back
1. Nicheformer perturbation run — was still going; score it, re-run agree.
   Three models makes the 2-of-3 rule meaningful (2-of-2 is weak).
2. Decide whether 2 consensus hits is too strict. z>=2.0 in BOTH models is a
   high bar; the per-model detail tables have the full ranking.
3. Rationale — the only unstarted scored component (25 points).

## Credits
~23.6 of 33 left. Each 88k-cell perturbation run costs ~1.1.

## Commands
  PYTHONPATH=src python -m perturb.score --model nicheformer \
      --emb outputs/perturb/emb_perturb_combined_nicheformer.npy \
      --obs outputs/perturb/emb_perturb_combined_nicheformer_obs.csv
  PYTHONPATH=src python -m perturb.agree
  PYTHONPATH=src python src/rank_v2.py --head 70 --ot-weight 12
  PYTHONPATH=src python -m pipeline.validate outputs/submission_v2.csv
