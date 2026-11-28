# Data handover

**For whoever is doing the data engineering.** You don't need the biology to do this well — where it matters, it's explained inline. Everything here is in the repo unless marked otherwise.

Repo: `github.com/brunohawkins/imperial-biohack-2026` (private)

---

## 1. The deliverable, so you know what you're feeding

One CSV. 100 rows. `rank`, `gene`. Plus half a page of prose someone else writes.

Scoring is 100 points: 50 for overlapping a hidden list of real IBD drug targets, 25 for covering a spread of biology, 25 for the written reasoning. **Your job is the first 50 and the evidence that makes the last 25 credible.**

---

## 2. The main dataset

`data/atlas/IBDverse_TI_atlas_300k_cells.h5ad` — 2.0 GB, **gitignored**. Get it from the Helical link, not from git.

- **300,000 cells × 33,538 genes**, raw integer UMI counts in `.X`
- **343 donors**, one biopsy each, terminal ileum, Crohn's disease and healthy controls
- SHA-256 `cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a`

### The `.obs` columns that matter

| Column | Use |
|---|---|
| `condition` | `Healthy` (104,694) / `CD_uninflamed` (87,463) / `CD_inflamed` (107,843). **Use this**, not `disease_status` or `ti_ses_inflamed` |
| `individual_id` | 343 donors. **This is your unit of replication, not cells** |
| `cohort` | `Discovery` / `Replication` — the original authors' own split. Free held-out validation |
| `label` | 57 fine cell types |
| `category` | 8 coarse lineages |
| `bead_lot`, `chip_lot`, `gem_lot`, `enzyme_lot_BLP` | Batch covariates. Use them to check you're not predicting reagent lot |

### Four things that will silently break your analysis

**1. Cells are not independent samples.** 343 donors, not 300,000 replicates. Aggregate counts per `(donor × cell type × condition)` before any statistics. Per-cell tests produce hundreds of false positives from nothing — this is well documented, not a stylistic preference.

**2. Composition is partly synthetic.** Non-focus cell types were capped at 1,915 cells per condition. Only these seven kept their true abundances:

```
Fibroblasts, Macrophages CD163-lo, Macrophages CD163-hi,
Macrophages ITGA4+, Macrophages CCL3/4+ CXCL9/10+,
Monocytes S100A8/9+, Monocytes SOD2+
```

Don't report abundance shifts in anything else — they're an artefact of how the file was built.

**3. Nine cell labels are named differently in the supplementary tables.** `CD163-lo` here is `CD163+` there, and so on. A naive merge **silently drops both large macrophage populations**. Mapping: `data/reference/label_map_h5ad_to_suppl.csv`.

**4. 24 gene symbols are duplicated with a `-1` suffix** (`RGS5`, `RGS5-1`). Use `var['gene_ids']` (Ensembl) as the key everywhere, including in the final CSV.

### Where you have statistical power, and where you don't

Donors with ≥10 cells of each focus type:

| Cell type | Healthy | CD uninfl | CD infl | Replicability R |
|---|---|---|---|---|
| Macrophages CD163-lo | 177 | 45 | 60 | 0.70 |
| Macrophages CD163-hi | 148 | 41 | 57 | 0.83 |
| Macrophages ITGA4+ | 93 | 42 | 60 | **0.88** |
| Fibroblasts | 104 | 35 | 48 | 0.64 |
| Monocytes S100A8/9+ | 9 | 13 | 43 | 0.64 |
| Macrophages CCL3/4+ CXCL9/10+ | **6** | 5 | 26 | **0.44** ✗ |
| Monocytes SOD2+ | **4** | 5 | 19 | **0.50** ✗ |

The R column is the original authors' own discovery-vs-replication agreement. They discarded anything below 0.5. **Two of our seven focus types fail their own bar**, and independently they're the two that barely exist in healthy tissue.

So: run condition-level differential expression on the **top four only**. For the bottom three, the fact that they *appear* in disease is the signal — comparing them against their own near-absence in healthy tissue is meaningless.

---

## 3. Evidence files — what each one is for

All in `data/reference/`, all in git.

| File | Contents | What you do with it |
|---|---|---|
| `krzak_natgenet2026_table4_DGE.xlsx` | The original authors' full differential expression. 8 sheets; you want `no_CD_uninflamed-disease`. 57,972 rows with log2FC, BH q-values, cell type, cohort | **This is your DE baseline.** Already replication-split. Don't recompute it from scratch |
| `krzak_natgenet2026_tables_1-2-5-6.xlsx` | Sheet `TableS5` = the replicability table above | A filter, applied before ranking |
| `alegbe_nature2026_table2_419_effector_genes.tsv` | 419 genes from 180 IBD GWAS loci that colocalise, with posterior probabilities | **Genetics layer.** ⚠️ One row per *locus* — `symbol` and `max_PPH4` are comma-separated parallel lists. Explode and zip, don't read row-wise |
| `alegbe_nature2026_table3_celltype_variance.tsv` | Cell type + variance explained, for 338 of those genes | Genetics *per cell type* |

> ⚠️ **Correction — if you read an earlier version of this document, it named the
> wrong DGE sheet.** The `no_` prefix means *excluding*:
>
> | Sheet | Actually compares | Rows |
> |---|---|---|
> | `no_CD_uninflamed-disease` | **CD inflamed vs healthy** — use this | 57,972 |
> | `no_CD_inflamed-disease` | CD uninflamed vs healthy | 9,377 |
>
> The 9,377-row sheet contains **no IL1B, S100A8, OSM or OSMR** — the core of the
> circuit. Anything built on it will miss the IL-1 and monocyte-recruitment
> mechanisms entirely. Caught by Devin's mechanism-coverage check.
| `krzak_45_ibd_effector_genes.csv` | 45 hand-curated high-confidence IBD genes | Positive controls. ⚠️ Transcribed from a figure — spot-check it |
| `opentargets_ibd_clinical_precedence.csv` | Approved + trial-stage IBD targets, tiered by confidence | Gold standard A |
| `pinnacle_ibd_positives_136_raw.tsv` | 136 targets that completed phase 2+ | Gold standard B — **use the 136, not the 114** |
| `pinnacle_ibd_negatives_1377.tsv` | 1,377 druggable proteins with no IBD association | **The important one** — see below |

### Why the PINNACLE negatives matter more than the positives

A benchmark with random genes as negatives can be passed by a model that's only learned "is this protein druggable at all". These negatives are *already druggable* — they just have nothing to do with IBD. So beating them means something.

Use `pinnacle_ibd_positives_136_raw.tsv`, not the 114-gene version. The 22 genes PINNACLE drops include **IL12B**, which is the target of an approved IBD drug. Using 114 would mark a correct answer wrong.

### A hole in both gold standards

`TNFSF15` (TL1A) is absent from clinical-precedence data entirely, despite having **two phase 3 IBD trials running**. Hard-code it as a positive before you measure anything, or you'll grade one of our strongest candidates as a false positive.

---

## 4. File contract — agree this before anyone writes code

Every scoring channel writes one parquet to `outputs/scores/<channel>.parquet`:

```
ensembl_id   str    ENSG..., from var['gene_ids']
gene_symbol  str    for humans
score        float  higher = better
```

Then any of us can build a channel independently and the merge is trivial. Suggested channels: `de`, `genetics`, `perturbation`, `druggability`, `network`.

---

## 5. First tasks, in order

**1. Pseudobulk.** Sum raw counts per `(individual_id × label × condition)`. Keep it as a matrix plus a sample table. Everything downstream uses this.

**2. Gene filter.** Drop mitochondrial (`MT-`), ribosomal (`RPL`/`RPS`/`MRPL`/`MRPS`), `MALAT1`/`NEAT1`/`XIST`, heat-shock, histones, immunoglobulin and T-cell-receptor segments, pseudogenes, and the 24 duplicated `-1` symbols. Then restrict to protein-coding.

This is explicitly scored ("avoiding certain genes") and it's also how we beat the naive baseline — a raw DE ranking returns exactly this junk.

**3. DE baseline.** Load the authors' table rather than recomputing. If you do recompute: edgeR-LRT or QLF on pseudobulk, filter to ≥10 cells in ≥2 samples per group, include `sex` and `age_binned_10` as covariates (Crohn's patients here are ~8 years younger than controls, so age is a real confounder). **Not** Seurat's default Wilcoxon.

**4. Benchmark harness.** Given a ranked gene list, return recall@100, precision@25, hits@20 and AUPRC against both gold standards. Plus three null models: random genes, **expression-matched** random genes, and label-shuffled.

The expression-matched null is the one that matters. Highly expressed genes are better studied and more often drug targets, and single-cell methods are biased toward them — so without it you can't tell signal from popularity.

**5. CSV validator.** Exactly 100 rows, ranks 1–100 with no gaps or duplicates, every gene resolvable, no excluded-category genes, no pathway over ~10 genes.

---

## 6. Compute

| Where | What runs there |
|---|---|
| **Nebius GPU VM** | Geneformer: tokenise, fine-tune, in-silico perturbation. Setup in `src/nebius/` |
| **Helical hosted** | Their own perturbation recipe via MCP. Credits, quoted before each run |
| **Modal** | Spare parallel jobs. Serverless |
| **Laptops** | Everything above in §5. None of it needs a GPU |

**Note:** Helical's hosted platform ships no Geneformer perturbation API, so that step has to run on our own GPU. `src/nebius/bootstrap.sh` installs the stack; `src/nebius/tokenise_smoke.py` proves the input path works before you depend on it.

Don't provision the VM until Saturday — it bills while running.

---

## 7. What's not here and why

**No second expression atlas by default.** Integrating atlases costs the better part of a day in batch correction and earns no points directly. We have 300,000 cells and 343 donors; we're limited by time, not data.

The exception is ulcerative colitis — see §8 — because the hidden target list is IBD-wide and our expression data is Crohn's-only.

**Fibroblast substructure:** our atlas has one undifferentiated fibroblast label (7,738 cells). The fix is to score cells on published marker signatures, not to cluster and hope:

- inflammatory: `PDPN`, `FAP`, `THY1`, `IL11`, `IL13RA2`, `IL24`, `CXCL5`, `CXCL6`, `MMP1`, `MMP3`, `OSMR`, `IL1R1`, `TWIST1`
- niche: `F3`, `SOX6`, `GREM1`, `RSPO3`, `WNT2B`, `PDGFRA`

Ten minutes, no download. Try it before reaching for another dataset.

---

## 8. Ulcerative colitis data

We added UC because the hidden target list is IBD-wide while our main atlas is
Crohn's-only. Two datasets, both in `data/atlas/`, both **gitignored** — copy them
between machines directly.

### Smillie 2019 — the UC colon atlas

`smillie_2019_colon_UC_atlas_365k.h5ad` · 864 MB · **365,492 cells × 21,784 genes**
sha256 `e19be5820c0dc801a9400602b602ebe4faf3e029faa836572e7e8efc7db5ffff`

*Cell* 2019;178:714-730, doi:10.1016/j.cell.2019.06.029.

- **Raw integer counts** in `.X`, verified
- **30 donors: 18 UC + 12 healthy.** 133 samples, 51 author-defined cell subsets
- **`Health` is 3-level — use this, not `disease`:** `Inflamed` 125,119 ·
  `Non-inflamed` 130,263 · `Healthy` 110,110

**That third column is the point.** UC patients gave *paired* inflamed and
non-inflamed biopsies, so the design mirrors our own `CD_inflamed` /
`CD_uninflamed` / `Healthy` split. Within-patient contrast, genetics held constant.

**It contains the fibroblast population our atlas cannot resolve:**

| Subset | Healthy | Inflamed | Non-inflamed |
|---|---|---|---|
| **Inflammatory Fibroblasts (IAF)** | **20** | **1,319** | 929 |
| WNT2B+ Fos-lo 1 | 1,871 | 1,393 | 3,086 |
| WNT5B+ 2 | 1,170 | 870 | 1,460 |
| Myofibroblasts | 339 | 746 | 903 |
| RSPO3+ | 159 | 59 | 144 |
| **Inflammatory Monocytes** | **123** | **906** | 623 |
| Macrophages | 3,585 | 7,162 | 5,945 |

A 66-fold disease-restricted population. That is the cell our own data has
collapsed into one undifferentiated fibroblast label.

**The circuit reproduces quantitatively.** `OSMR` is expressed in 25.3% of IAFs —
the highest of any stromal cluster — and **≤0.3% across all 23 immune clusters**.
`OSM` is myeloid-restricted. Marker separation is clean: IL11 26.3% in IAF vs
≤1.2% elsewhere, IL13RA2 20.6% vs ≤2.7%, FAP 33.9% vs ≤4.1%.

**Start here:** `smillie_2019_fibroblasts_raw_counts.h5ad` is only **86 MB** and
holds the entire fibroblast story. Load that before the full atlas.

### Garrido-Trigo 2023 — CD and UC in the same assay

`garrido_trigo_2023/garrido_trigo_2023_ibd_colon.fine_annotated.h5ad` · 183 MB
46,700 cells × 32,354 genes · *Nat Commun* 2023;14:4506

6 healthy / 6 Crohn's / 6 UC, colon, raw counts, **Ensembl IDs** (unlike Smillie).
Small, but it is the only dataset here with CD and UC processed identically.

The CELLxGENE release ships only 5 coarse cell types. The paper's real taxonomy —
91 labels including M0/M1/M2/IDA macrophages and S1/S2/S3 fibroblasts — was
recovered from GEO `GSE214695` and merged in as `annotation_fine`. Use the
`.fine_annotated.h5ad` file, not the plain one.

Independent replication worth noting: **inflammatory fibroblasts are 2 cells in
healthy tissue here, 20 in Smillie.** Two cohorts, same conclusion — the IAF is
created by disease, not expanded from a resting pool.

### IBD TaMMA 2021 — bulk UC biopsies, many cohorts

`tamma_2021/tamma_gut_bulk.h5ad` · 85 MB · **1,113 samples × 55,477 genes**
sha256 `9296aade634c01b3c029ce2ca03eb6d9235daeaccda89f7b16c2c6eb260b8e97`

Massimino et al., *Nat Comput Sci* 2021;1:511-515, doi:10.1038/s43588-021-00114-y.
Rebuild with `python src/data_build/tamma_uc.py` (fetches 1.6 GB, about 4 minutes).

**This is bulk RNA-seq, not single-cell.** Rows are biopsies. It has no cell
types, so it cannot say anything about fibroblasts or macrophages specifically.
What it adds is numbers: 652 UC and 461 control gut biopsies from 16 studies,
against 18 UC donors in Smillie.

- `group` `UC` / `Control`; `tissue` `Colon` / `Rectum` / `Ileum`; `study` is the GEO series
- `.var` index is gene symbols from an old annotation (`KIAA1462`, `RP11-…`).
  Join on `.var['ensembl_id']`, which is present for 55,259 genes
- Companion files: `tamma_gut_samples.tsv`, `tamma_uc_vs_control_meta.tsv`
- Score channel: `outputs/scores/uc_bulk_de.parquet`, 26,961 genes, signed
  (positive = higher in UC colon/rectum)

**Four things that will silently break your analysis**

1. **`.X` is not raw counts.** It is STAR counts after ComBat (batch = study,
   covariate = tissue), scaled per sample, with a floor near 1 and no zeros.
   ComBat was run on raw counts, so in UC-heavy studies many control values went
   negative and were clipped to the floor. Order within a study is preserved;
   fold changes are not. Use rank-based tests.
2. **Compare within a study only.** ComBat was run without disease as a
   covariate and three studies have UC but no controls. Only four colon/rectum
   strata have both arms: GSE109142 and GSE117993 (rectum), GSE165512 and
   GSE83687 (colon). `in_within_study_contrast` marks the 582 samples used.
3. **The same biopsies appear in several GEO series.** 109 ileal controls from
   the RISK cohort are duplicates across GSE57945, GSE62207, GSE93624 and
   GSE101794. Filter on `keep_dedup`.
4. **85 samples in the contrast strata are integer-valued and on a different
   scale** from their batch-mates, 74 of them in UC arms. They are flagged
   `integer_valued` and excluded from the contrast.

Ileum is kept but UC does not involve the ileum, so the ileal contrast is
reported as separate `ileum_*` columns and stays out of the score.

### How to use these — and how not to

**Do:**
1. **Fibroblast reference.** Train a CellTypist model on Smillie's fibroblast
   compartment, project onto our 7,738 fibroblasts. This is the main reason we
   fetched it.
2. **UC validation.** Once the ranking exists, check whether top targets are also
   differentially expressed in Smillie's UC contrast. One slide, real result.
3. **Sanity check the circuit.** Correlate IAF fraction against inflammatory
   monocyte fraction per donor. Smillie reported ρ≈0.52; reproducing it in two
   cohorts is a defensible figure.

**Don't integrate the atlases.** Different tissue (colon vs ileum), different
chemistry, different annotation. Batch correction across them will eat a day and
earn nothing. Reference and validation only.

### Three gotchas

1. **Smillie's gene axis is symbols, ours is Ensembl.** Map before any join.
   Smillie has 21,784 genes against our 33,538 — expect losses, and count them.
2. **Use `Health`, not `disease`.** The 2-level `disease` column collapses the
   paired non-inflamed biopsies into "ulcerative colitis" and throws away the
   within-patient control.
3. **`smillie_2019_cellxgene_subset/` is useless** — it is the CELLxGENE release,
   which despite being the obvious route contains **zero UC cells**: 34,772
   healthy epithelial cells only, 2 fibroblasts. Kept only to document the dead
   end. Delete it if you need the disk.

### Provenance, because this one was assembled

No complete `.h5ad` of this study exists anywhere. The Broad portal needs a Google
sign-in; there is no GEO accession; and the Human Cell Atlas mirror is **corrupt** —
its immune and epithelial matrices are truncated at 4.6% and 52.6%, confirmed
against HCA's own recorded checksums.

So the file was rebuilt from UCSC Cell Browser's dense matrices, then validated
two ways: per-compartment non-zero counts match the headers in Broad's own files
exactly, and the fibroblast compartment rebuilt from the one intact HCA matrix is
bit-identical to the UCSC build. Cell count matches the published 365,492.

Rebuild scripts are kept in `src/data_build/`.

---

## 9. Open questions for the team

- Are we ranking **IBD** targets or **Crohn's** targets? Decides how much weight the UC evidence carries
- Does external evidence enter the ranking, or only validate it?
- Who holds the Helical MCP session? Everything model-side funnels through one authenticated login
- What wall-clock time is submission 1? Pick a time, not a condition
