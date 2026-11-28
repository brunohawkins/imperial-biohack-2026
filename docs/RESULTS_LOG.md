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

## Sat 28 Nov ~17:45: v1 (submission 1 candidate)
Scripts: `src/fetch_tractability.py` → `data/priors/opentargets_tractability.csv`; `src/features_v1.py` → `results/v1/{abundance,state_markers,lr_pairs,features_v1}`; `src/rank_v1.py` → `results/v1/*`, `outputs/submission_v1.csv` (+ `_annotated`).

**New signals (donor pseudobulk):**
- **Abundance.** Share of focus cells, inflamed vs healthy: S100A8/9+ monocytes 2.4%→19.9% (log2FC 3.0), SOD2+ monocytes 2.6, CXCL9/10+ macrophages 2.0, ITGA4+ macrophages 0.7; all p < 1e-4. Fibroblasts and CD163 macrophages fall.
- **Disease-state marker score.** Specificity to the expanded states × expression × expansion. It recovers OSM, TREM1, IL1B, CXCL9 and TNF, which v0 DE missed.
- **Ligand–receptor.** OmniPath pairs with ≥2 sources; strength rises in inflamed tissue; at least one side is a focus cell. It recovers OSM→OSMR (SOD2+ monocytes → fibroblasts), TNFSF15→TNFRSF25 (monocytes → T cells) and IL23A→IL12RB2.
- **Ambient guard.** 748 genes that are ≥3× higher in epithelium or plasma cells get no data credit; this removed CFTR, AGR2 and DMBT1.

**New priors:**
- Alegbe 2026 coloc (PPH4 ≥ 0.8, scaled to 0.7) plus monogenic IBD genes.
- Open Targets clinical-precedence tiers.
- Amass recent-trial targets: 159 rows, 86 genes. The trial facts come from TrialCore; **the drug→gene mappings are from model knowledge because the Amass quota ran out (resets 3 Dec)**. Status-aware: failed trials capped at 0.5, adjunct/repurposing trials at 0.4.
- Open Targets tractability.
- PINNACLE is **evaluation only**. The teammate's v0 uses it as a feature, so their PINNACLE recall is circular.

**Ranking:**
- `evidence = 0.22 gen + 0.25 clin + 0.08 animal + 0.20 data + 0.10 OT overall + 0.05 expr + 0.05 tract + 0.05 lit`.
- Strict tiers:
  - **1**: approved / phase 3 / OT tier 1 (26 genes);
  - **2a**: clinical-stage with support in this tissue (40);
  - **2b**: genetics + data, sorted genetics-first (19);
  - **3**: data-driven discovery that must rise in disease and be tractable (15).
- At most 10 genes per pathway axis.
- Excluded: IL17A, IL17RA, IL17F (worsened CD); PTGS1/PTGS2 (NSAID flares; flag `--keep-nsaid`); housekeeping and HLA genes; ambient genes.

**Benchmark (top-100 hits; @25 in brackets):**
| Ranking | PINNACLE 136 | OT tier 1–2 (47) | Curated 34 | Krzak 45 | PINNACLE negatives |
|---|---|---|---|---|---|
| DE baseline | 3 (2) | 2 (1) | 2 (1) | 1 | 15 |
| composite_v0 | 15 (6) | 15 (5) | 11 (4) | 18 | 3 |
| teammate_v0 (PINNACLE used as input) | 37 (19) | 35 (19) | 19 (14) | 14 | 0 |
| **v1** | **34 (21)** | **32 (24)** | **28 (19)** | 17 | 4 |
| v1 `--keep-nsaid` | 36 (21) | 34 (24) | 28 (18) | 17 | 4 |

The data-only v1 ranking is no better than the DE baseline on these clinical/genetic gold sets (3 vs 3 PINNACLE). The data signal's value is in **ordering and filtering**: it promotes OSM, TREM1, IL1B and IL6, and drives the discovery tier. It does not recover drug targets on its own.

**Open items:** the PTGS1/2 decision; STAT1 sits just outside the discovery cut; Geneformer ISP (Devin/Modal) still to add; experimental-evidence sweep blocked by the Amass quota.
