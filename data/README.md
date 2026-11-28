# IBDverse hackathon data pack — provenance and column guide

> Local layout: the h5ad lives at `data/raw/IBDverse_TI_atlas_300k_cells.h5ad` (gitignored, 2.2 GB).
> `provenance/atlas_source_row_indices_300k_focus.npy` was not in the files we received; put it in `data/provenance/` if the organisers share it.

This pack contains released single-cell RNA-seq data from IBDverse, Crohn's disease terminal ileum. Nothing in it has been analysed, filtered or re-annotated. The changes made were:

1. The released cell atlas was subsampled to 300,000 cells for size, keeping every fibroblast, macrophage and monocyte (the hackathon focus cell types).
2. Gene names are gene symbols, with Ensembl IDs kept alongside.
3. Two convenience columns were added to the cell table: `condition` (a relabelling of `disease_status` + `ti_ses_inflamed`) and `cohort` (copied from the sample-mapping table).
4. The released sample metadata (`sanger_sample_id`, `atlas`, biopsy type, 10x chip/bead/enzyme/GEM lot fields, `f2_f1_ratio`) was joined onto every cell by `individual_id`, so the h5ad is self-contained and no separate metadata tables are needed.

## Source study

- **Paper:** Single-cell RNA sequencing of terminal ileal biopsies identifies signatures of Crohn's disease pathogenesis. *Nature Genetics* (2026), doi:10.1038/s41588-026-02634-7.
- **Public processed data:** ArrayExpress E-MTAB-16999 (released 2026-04-28), file `Full_cohort.h5ad` (1,185,861 cells; 25,476,124,776 bytes), downloaded from EMBL-EBI BioStudies on 2026-11-20.
- **Controlled data (not in this pack):** raw reads, EGA EGAD00001015692.
- **Cohort:** 343 individuals, one terminal-ileum biopsy each: 232 healthy controls and 111 people with Crohn's disease (CD), of whom 64 had active inflammation at sampling and 47 did not. There are no ulcerative colitis patients.

## Files

### 1. `IBDverse_TI_atlas_300k_cells.h5ad` — single-cell RNA-seq (AnnData)
- **Contents:** 300,000 cells × 33,538 genes.
- **`X`:** raw UMI counts copied unchanged from the source `X`, which is identical to the source `layers['counts']`. Stored as float32, with all values whole numbers. 10x Genomics 3′ v3/v3.1; CellRanger 7.2.0, GRCh38 / Ensembl 93.
- **`var_names`:** gene symbols from the source `var['gene_symbols']`. 24 symbols are shared by two Ensembl genes each; the second occurrence gets a `-1` suffix (AnnData `var_names_make_unique`, e.g. `RGS5` and `RGS5-1`). `var['gene_ids']` holds the Ensembl ID for every gene, which tools such as Geneformer require; `var['feature_types']` is copied from the source.
- **`obs_names`:** original cell barcodes from the source file.
- **`obs` columns:**
  - `individual_id` — donor ID.
  - `disease_status` — `Healthy` or `CD`.
  - `ti_ses_inflamed` — `inflamed` or `uninflamed`: macroscopic (endoscopic) inflammation of the terminal ileum at sampling, by the SES-CD score according to the column name. All healthy donors are `uninflamed`, so `uninflamed` mixes healthy controls and Crohn's patients without active inflammation.
  - `condition` — added. `Healthy`, `CD_uninflamed` or `CD_inflamed`, derived directly from `disease_status` and `ti_ses_inflamed`. Use this column to compare the three clinical groups.
  - `sex` — `male` or `female`.
  - `age_binned_10` — age in 10-year bins, as released (values 20, 30, 40, 50, 60, 70).
  - `cohort` — added. `Discovery` or `Replication`: the atlas paper's split of donors into a discovery set and an independent replication set.
  - `category` — major lineage, 8 values.
  - `label` — fine cell type, 57 values, as released.
  - Sample metadata — added, copied unchanged from E-MTAB-16999 and joined by `individual_id` (one biopsy per donor):
    - `sanger_sample_id` — sample ID (from the sample-mapping table).
    - `atlas` — `atlas70` or `not_atlas70`, as released in the sample-mapping table.
    - `biopsy_type` — `terminal ileum` for all samples.
    - `bead_version`, `bead_lot`, `chip_version`, `chip_lot`, `enzyme_lot_BLP`, `gem_lot` — 10x reagent versions and lots; useful as technical/batch covariates. Missing values are the string `NA`, as released.
    - `f2_f1_ratio` — as released; the values appear time-formatted in the source (e.g. `04:01:00`) and are `NA` for 274 of 343 samples.
- **Subsampling:**
  - **Focus cell types kept in full:** all 69,005 cells labelled `Fibroblasts` (7,738), `Macrophages CD163-lo` (20,343), `Macrophages CD163-hi` (11,336), `Macrophages ITGA4+` (12,298), `Macrophages CCL3/4+ CXCL9/10+` (2,373), `Monocytes S100A8/9+` (12,496) and `Monocytes SOD2+` (2,421).
  - **Other 50 labels (230,995 cells):** within each condition, each label was capped at 1,915 cells, with rarer labels keeping all their cells. Within each condition × label, cells were spread as evenly as possible across individuals, then drawn at random (seed 20261112).
  - All 343 individuals and all 57 labels are present, with 128–4,496 (median 520) cells per donor.
  - Because focus cells were kept in full, donors and conditions contribute focus cells in their natural proportions; the other cell types are balanced.
  - The source row numbers are listed in `provenance/atlas_source_row_indices_300k_focus.npy` (0-based, in source order).
- **Cells and donors per condition and cohort:**

  | condition | Discovery donors | Replication donors | Cells (Discovery / Replication) |
  |---|---|---|---|
  | Healthy | 114 | 118 | 104,694 (51,969 / 52,725) |
  | CD_uninflamed | 28 | 19 | 87,463 (50,866 / 36,597) |
  | CD_inflamed | 29 | 35 | 107,843 (46,843 / 61,000) |

- **Unit of replication:** each donor contributed one biopsy, so there are 343 independent biological samples, not 300,000. Cells from the same donor are not independent. Some cell types are present in few donors in the CD groups.

### 2. Metadata
All public E-MTAB-16999 individual and sample metadata are in the h5ad `obs` columns above. Other clinical variables (e.g. smoking, treatment) are not in the public metadata.

## Checksums (SHA-256)
    cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a  IBDverse_TI_atlas_300k_cells.h5ad
    32aa6cf91e31aefa4bec55fec1a6715f22be7d61889d717fd0ddcaf2644c60e7  provenance/atlas_source_row_indices_300k_focus.npy
