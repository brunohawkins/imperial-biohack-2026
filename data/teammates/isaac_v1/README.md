# Isaac's v1 outputs (copied, not merged)

Source: branch `devin/audit-v0`, commit `3424590` ("Add v1 pipeline: features,
tractability, ranking and submission_v1"), by Isaac Lai.

Copied as data so `src/rank_v2.py` can combine them with the evidence ranking
without merging his branch. If he updates his pipeline, re-copy from his newest
commit rather than editing these.

- `evidence_v1.csv`       per-gene features: donor-pseudobulk DE, Open Targets,
                          state specificity, ligand-receptor score, ambient flag,
                          tractability, tier, final score, direction
- `ranking_v1_top100.csv` his top 100
- `abundance.csv`         donor-level abundance shifts of the 7 focus cell types
- `lr_pairs.csv.gz`       ligand-receptor pairs between focus cells, inflamed vs healthy
