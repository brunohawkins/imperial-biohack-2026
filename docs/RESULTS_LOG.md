# Results log

## Sat 28 Nov ~15:30 — DE baseline + priors v0
Scripts: `src/de_pseudobulk.py` → `results/de/`; `src/fetch_opentargets.py` → `data/priors/`; `src/rank_targets.py` → `results/`.

**DE:** PyDESeq2, donor pseudobulk with ≥10 cells, `~ age + sex + chip_b + condition`. Contrasts are CD_inflamed vs Healthy (full, Discovery, Replication) and CD_uninflamed vs Healthy (full).
- Significant at padj < 0.05 (full cohort, inflamed): CD163-hi macrophages 3,128; ITGA4+ macrophages 1,412; fibroblasts 941; CD163-lo macrophages 651; CXCL9/10+ macrophages 86; S100A8/9+ monocytes 30; SOD2+ monocytes 9.
- CD_uninflamed vs Healthy is nearly null (0–19 genes), except CD163-hi macrophages (224).
- Discovery/Replication splits were skipped for CXCL9/10+ macrophages (Discovery) and SOD2+ monocytes (both), because they have fewer than 3 healthy donors.
- 931 genes are significant and replicated (same sign, p < 0.05 in both cohorts) in at least one focus type.

**Rankings (top 100; recall against our own reference sets, not the hidden list):**
| Ranking | Curated IBD drug targets (34) | Paper GWAS effector genes (45) |
|---|---|---|
| `baseline_de_top100.csv` (DE only) | 2 | 1 |
| `priors_only_top100.csv` | 14 | 43 (circular: the paper list is in the prior) |
| `composite_v0_top100.csv` | 11 | 18 |

**Diagnosis for v1:**
- DE cannot see TNF, IL23A, JAK1, ITGB7 or S1PR1, which are flat or low in these cells. Priors must carry them.
- **OSM, IL1B and TREM1 are missed by DE** because they are expressed mainly in S100A8/9+ and SOD2+ monocytes, which barely exist in healthy tissue, so replication fails. Fix: add a **disease-state marker score**, i.e. genes specific to the disease-expanded myeloid states (specificity vs other focus types × abundance increase). This is where the paper's S-LDSC heritability signal sits.
- v0 weights push TNF to #125 and JAK1 to #311. Approved targets need a stronger clinical weight.
- PTGS1/PTGS2 enter via the Open Targets "clinical" score (NSAID/mesalamine). NSAIDs can trigger IBD flares, so **decision pending** on whether to exclude them.
