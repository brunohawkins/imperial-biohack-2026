# Imperial BioHack — Helical Track Reading Pack

**Finding IBD drug targets with single-cell foundation models**
Imperial College London, 28–29 November 2026

---

## How to use this pack

You have five people and about twenty-four hours. Nobody should read all of this. The reading is split by role, and everything in **Part 1** is shared.

| Part | Who reads it | Time |
|---|---|---|
| 1. The task, the data, the one-paragraph story | Everyone | 15 min |
| 2. The biology: the circuit your targets live in | Both bioscientists, plus whoever writes the rationale | 45 min |
| 3. The target landscape: what's known, what's genetic | Whoever builds the evidence layer | 30 min |
| 4. Methods: foundation models and perturbation | Whoever runs the models | 40 min |
| 5. Methods: benchmarking honestly | Whoever builds the scoring | 30 min |
| 6. Practical plan and reference tables | Everyone, Saturday morning | 10 min |

**If you read only one thing**, read §2.1. It is the mechanism your entire submission should be organised around, and it is confirmed in your own dataset.

A note on citations: every DOI here was verified against primary full text unless marked otherwise. Where a number comes from a preprint rather than the published paper, it says so — check before quoting those in a presentation.

---

# PART 1 — THE TASK, THE DATA, THE STORY

## 1.1 What you are scored on

A hundred points, and only half of them come from your ranking being right.

| Component | Points | What actually moves it |
|---|---|---|
| Hit recovery — overlap with a hidden IBD target list | 35 | Include well-known targets. This is not a novelty contest. |
| Ranking quality — strong targets placed high | 15 | Put the genetically-supported, clinically-validated ones in your top 25. |
| Functional score — coverage of IBD biology | 25 | Spread across pathways. Cap any one axis at ~8–10 genes. |
| Biological rationale — does your reasoning hold up | 25 | Data use, model use, ranking logic, gene filtering, one worked example. |

The hidden list is built from "genetic, clinical and experimental evidence." That phrasing matters: it is approximately what Open Targets aggregates, and it means **approved and trial-stage targets belong in your list**. A submission full of novel genes and missing TNF, ITGA4 and the JAKs will score badly on the half of the rubric that is easiest to win.

Two submissions are allowed and the best counts, so there is no downside to submitting an evidence-only list early as insurance.

Note also what is scored that costs no compute: **"avoiding certain genes"** is called out explicitly. Your gene filter is worth points on its own.

## 1.2 Your data in one page

`IBDverse_TI_atlas_300k_cells.h5ad` — 300,000 cells × 33,538 genes, raw UMI counts.

**Source:** Krzak M, Alegbe T, Taylor DL, et al. (Anderson CA, corresponding). "Single-cell RNA sequencing of terminal ileal biopsies identifies signatures of Crohn's disease pathogenesis." *Nature Genetics* 2026;58:1610–1619. doi:10.1038/s41588-026-02634-7. PMC13364666. Open access. Portal: ibdverse.info

**Cohort:** 343 donors, one terminal-ileum pinch biopsy each. 232 healthy controls, 111 Crohn's — of whom 64 had active inflammation (TI-SES-CD ≥3) and 47 did not. **No ulcerative colitis. No colon. Terminal ileum only.**

**Three groups, and the middle one is the useful one:**

| `condition` | Cells | Donors |
|---|---|---|
| Healthy | 104,694 | 232 |
| CD_uninflamed | 87,463 | 47 |
| CD_inflamed | 107,843 | 64 |

CD_uninflamed is Crohn's tissue without active inflammation. Comparing it against CD_inflamed isolates the inflammation response with genetic background held constant; comparing it against Healthy isolates predisposition. Targets appearing in both contrasts are your strongest. The atlas authors found a persistent interferon-driven "molecular scar" in uninflamed CD tissue, so this arm is not empty.

**`cohort` is a free validation set.** It holds the authors' own Discovery/Replication donor split. Build on Discovery, show it holds on Replication. Few teams will do this, and it directly answers the "ranking logic" criterion.

**What was done to the file.** Subsampled from a 1,185,861-cell release. Your seven focus populations were kept whole; the other fifty labels were capped at 1,915 cells per condition. So **composition is real for fibroblasts, macrophages and monocytes, and synthetic for everything else.** Do not read abundance shifts in T cells or epithelium.

**Gene IDs.** `var_names` are symbols, `var['gene_ids']` are Ensembl. Twenty-four symbols are duplicated with a `-1` suffix (`RGS5`, `RGS5-1`). Submit Ensembl IDs and the problem disappears — Geneformer needs them anyway.

**Unit of replication is 343 donors, not 300,000 cells.** The data pack README says this explicitly. Pseudobulk by donor × cell type × condition, or your statistics are fiction.

## 1.3 Which of your focus cells you can trust

Two independent lines of evidence agree, and they disagree with the naive assumption that all seven focus populations are equally usable.

| Focus cell type | Cells | Replicability R | Healthy donors ≥10 cells |
|---|---|---|---|
| Macrophages CD163-lo | 20,343 | 0.701 | 177 |
| Macrophages ITGA4+ | 12,298 | **0.883** | 93 |
| Monocytes S100A8/9+ | 12,496 | 0.643 | 9 |
| Macrophages CD163-hi | 11,336 | 0.832 | 148 |
| Fibroblasts | 7,738 | 0.643 | 104 |
| Macrophages CCL3/4+ CXCL9/10+ | 2,373 | **0.439** ✗ | 6 |
| Monocytes SOD2+ | 2,421 | **0.496** ✗ | 4 |

The R column is the atlas authors' own discovery-vs-replication fold-change correlation (Supplementary Table 5, in `data/reference/`). They trusted cell types at R ≥ 0.5, which excludes two of your seven. Fewer than half of all their differentially expressed genes replicated between cohorts — about 44%.

The donor column is an independent check: those same two populations barely exist in healthy tissue, with a median of 1–2 cells per healthy donor.

**The consequence is that you need two analyses, not one.**

1. **Resident populations** — CD163-lo, CD163-hi, ITGA4+, fibroblasts. Well powered. Condition DE works. This is where your statistics live.
2. **Emergent inflammatory states** — CCL3/4+ CXCL9/10+, S100A8/9+, SOD2+. These are near-absent in health and appear with inflammation. Running "inflamed vs healthy" DE on them compares a population against its own absence. Treat their *emergence* as the phenotype; ask what defines them against the resident pool.

Saying this out loud in the rationale is exactly the sort of reasoning the 25 points reward. Running one naive DE across all seven would quietly produce noise for three of them.

**Label naming differs between your h5ad and the supplementary tables** — `CD163-lo`/`CD163-hi` versus `CD163+`/`CD163++`, across nine labels. The mapping is in `data/reference/label_map_h5ad_to_suppl.csv`. A naive merge silently drops both big macrophage populations.

## 1.4 Should you add more data?

**Default answer: no. Try the ten-minute version first.**

What your dataset structurally cannot contain:

| Gap | Why | Does it cost you points? |
|---|---|---|
| **No ulcerative colitis** | Cohort is Crohn's only | **Yes** — the hidden list is "IBD", which includes UC biology |
| **No colon** | Terminal ileum only | Some. Small and large intestine diverge, most at IBD risk genes |
| **No submucosa** | Pinch biopsies sample mucosa | Yes for fibroblasts — the precursor pool lives there |
| **One fibroblast label** | Stromal undersampling, see §2.9 | Yes — half your brief is fibroblasts |
| **No neutrophils or eosinophils** | Known 10x dissociation limitation | Minor |

**The ten-minute fix for the biggest gap.** You do not need another atlas to get fibroblast substructure. You need marker lists, and they are in §2.9. Score every fibroblast on an inflammatory signature (`PDPN`, `FAP`, `THY1`, `IL11`, `IL13RA2`, `CXCL5`, `OSMR`, `IL1R1`, `TWIST1`) and a niche signature (`F3`, `SOX6`, `GREM1`, `RSPO3`, `WNT2B`, `PDGFRA`). If those separate, you have substructure with no download, no QC and no batch correction. **Do this before considering anything else.**

**When adding data is justified — and what for:**

| Dataset type | Use it for | Do not use it for |
|---|---|---|
| Full-thickness IBD atlas | A **reference** for fibroblast label transfer via CellTypist | Merging into your data |
| Multi-centre IBD atlas with UC | **Validating** that your top targets replicate in UC | Primary discovery |
| Spatial transcriptomics | One figure, if you finish early | Anything on the critical path |

**The rule: reference or validation, never integration.** Harmonising annotations and correcting batch effects across cohorts routinely consumes a full day and earns zero points directly. You have 300,000 cells and 343 donors. **You are not data-limited, you are time-limited.**

**The scoring test for any new dataset.** Before downloading, ask which of the four components it moves:

- Hit recovery (35)? Only if it changes your ranking, which more transcriptomics rarely does
- Ranking quality (15)? Only via better evidence, not more cells
- Functional coverage (25)? Possibly, if it reveals biology your data cannot see
- Rationale (25)? **Yes** — "we validated in an independent cohort" is a real sentence

If the honest answer is only the last one, that is still worth something — but it is an hour-18 validation step, not an hour-2 data source.

**Budget check.** A full-thickness atlas may be 10–25 GB. Download, QC and label harmonisation is realistically 2–4 hours of one person's time, which is roughly a sixth of your hackathon for one of five people. Decide deliberately, not by drift.

## 1.5 The one-paragraph story

In Crohn's terminal ileum, **recruited monocyte-derived myeloid cells — not resident macrophages — are the tissue source of OSM, IL-1α and IL-1β. Fibroblasts carry the receptors, OSMR and IL1R1. The resulting inflammatory fibroblast state produces CXCL1/5/6/8 to pull in neutrophils, CCL2 and CCL7 to recruit more CCR2+ monocytes — a feed-forward loop — and IL-11 to drive fibrosis.** This circuit, not TNF itself, is what marks the patients who fail anti-TNF, anti-integrin and corticosteroid therapy.

Your dataset confirms both halves of it independently. That is your pitch, and §2.1 is the evidence.

---

# PART 2 — THE BIOLOGY

## 2.1 The macrophage–fibroblast circuit

Every independent line of evidence converges on the same wiring, and it runs myeloid → fibroblast with a return loop.

**Myeloid → fibroblast**

| Ligand | Myeloid source | Fibroblast receptor | Evidence |
|---|---|---|---|
| **OSM** | SOD2+ monocytes, S100A8/9+ monocytes, CXCL9/10+ macrophages — in your atlas the **sole** sources, specificity 0.9 | **OSMR** (fibroblast 0.74, endothelium 0.72, pericyte 0.67) | West 2017; Smillie 2019; IBDverse 2026 |
| **IL1B / IL1A** | Myeloid-restricted; IL1A marks your CCL3/4+ CXCL9/10+ cluster | **IL1R1**, selectively upregulated in treatment-refractory patients | Friedrich 2021; Koplev 2026 |
| **TGF-β + IL-1β** | CXCL9+ macrophages | induces fibroblast **TWIST1** | Zhang 2024 |
| **AREG** | IL-1β+ macrophages | **EGFR** on PI16+ fibroblasts | Xie 2026 |
| **CCL15** (mouse CCL6) | S100A8/A9-hi macrophages, STAT3-driven | **CCR1** | Wang 2026 |

**Fibroblast → myeloid, the return loop**

- **CCL2 and CCL7** from activated fibroblasts recruit **CCR2+** classical monocytes, with endothelial **ACKR1** transcytosing the chemokines. OSM itself induces fibroblast CCL2. So myeloid OSM drives fibroblast CCL2, which recruits more monocytes, which make more OSM. That is the feed-forward loop, and it is the cleanest mechanistic story available in IBD.
- **CXCL1/2/3/5/6/8** from IL-1-activated fibroblasts recruit neutrophils via CXCR1/CXCR2.
- **IL-11 and IL-6** from inflammatory fibroblasts drive fibrosis and further immune activation.

**Why this matters for ranking.** Every arrow is a target with a mechanism attached, and the circuit spans both your focus cell types. A top-100 organised around it reads as reasoning rather than a sorted list.

## 2.2 The anchor paper: OSM predicts anti-TNF failure

**West NR, Hegazy AN, Owens BMJ, et al.** "Oncostatin M drives intestinal inflammation and predicts response to tumor necrosis factor-neutralizing therapy in patients with inflammatory bowel disease." *Nature Medicine* 2017;23(5):579–589. doi:10.1038/nm.4307. PMC5420447.

Screening 64 cytokines across two cohorts, only four were enriched in inflamed tissue in both: IL6, IL1A, IL1B and **OSM**. In treatment-naive paediatric Crohn's, OSM was the single most consistently over-expressed cytokine, and was particularly enriched in patients with deep mucosal ulceration.

**The numbers to quote.** A 21-gene OSM-associated module stratified response to infliximab in refractory patients:

- **69–85%** of OSM-module-low patients achieved complete mucosal healing
- **10–15%** of OSM-module-high patients did

Confirmed in two phase 3 cohorts (ACT1/2 infliximab, PURSUIT golimumab), 227 patients across five datasets. Baseline disease activity and conventional biomarkers were *not* associated with response — so OSM adds information clinical assessment cannot.

**Cell biology.** OSMR is undetectable on epithelial and haematopoietic cells and strongly expressed by stromal cells. OSMR expression per cell is the same in health and disease — the tissue-level rise is **accumulation of OSMR+ stromal cells**, not upregulation. OSM blockade worked therapeutically in an anti-TNF-refractory colitis model that is IL-6-, IL-1α- and IL-1β-independent, so OSM is not redundant with those.

This is the strongest escape-pathway argument in IBD, and your atlas independently maps both halves of the axis.

## 2.3 The inflammatory fibroblast

**Smillie CS, Biton M, Ordovas-Montañes J, et al.** "Intra- and Inter-cellular Rewiring of the Human Colon during Ulcerative Colitis." *Cell* 2019;178(3):714–730.e22. doi:10.1016/j.cell.2019.06.029. PMC6662628.

366,650 cells, 18 UC patients, 12 controls, 51 subsets. Defines the **inflammation-associated fibroblast (IAF)**: markers **IL11, IL24, IL13RA2**, plus **FAP, TWIST1, CHI3L1, WNT2**.

The anti-TNF result is the one that matters: scoring subsets against resistance signatures from 55 responders versus 55 non-responders, resistance was enriched in IAFs, inflammatory monocytes and DC2s. **The three genes most strongly associated with resistance — IL13RA2, TNFRSF11B and IL11 — are all specific IAF markers rarely expressed elsewhere.**

Inflammatory monocytes and DC2s expressed the highest OSM; IAFs the highest OSMR. Across samples, **OSM in inflammatory monocytes correlated with IAF proportion (ρ = 0.52)**. The authors proposed combining TNF blockade with inhibition of IAF cytokines or receptors — IL11, IL13RA2, OSMR.

*Caveat: UC colon, not CD ileum. And the 189-fold IAF expansion and ρ = 0.52 come from the bioRxiv preprint (doi:10.1101/455451), which used a smaller cohort. Re-derive from the published supplement before quoting.*

## 2.4 IL-1β is ~100× more potent than TNF

**Friedrich M, Pohin M, Jackson MA, et al.** "IL-1-driven stromal–neutrophil interactions define a subset of patients with inflammatory bowel disease that does not respond to therapies." *Nature Medicine* 2021;27(11):1970–1981. doi:10.1038/s41591-021-01520-5. PMC8604730.

Three IBD cohorts, n = 376; response replication across four more, n = 343. Two modules — **M4 (activated fibroblasts)** and **M5 (inflammatory monocytes)** — were consistently the strongest predictors of non-response to anti-TNF, corticosteroids and anti-integrin therapy. Anti-TNF FDR-adjusted P values: M4 = 2.7×10⁻⁶, M5 = 4.7×10⁻⁷.

**The argument that should reorder your list.** In M4/M5-high patients, **IL1B was significantly elevated — but TNF, ITGA4/ITGB7 and NR3C1 were not.** In the patients who fail these drugs, the drug targets themselves are not over-expressed. IL-1β is.

Of a panel of disease cytokines, **only IL-1β and TNF induced CXCL5 in primary IBD fibroblast lines (n=33), and IL-1β was ~100-fold more potent.** In an ex vivo assay on nine IBD tissue digests, **anakinra reduced fibroblast activation; adalimumab did not.** IL1R1, not TNFR1/2, was selectively upregulated in refractory patients.

A separate pathotype, **M6**, was marked by **ITGA4, CCL19, CCL21, CXCL13** and not TNF — a lymphoid-aggregate phenotype. That is a concrete stratification hypothesis: ITGA4-high lesions may be the anti-integrin-responsive ones.

## 2.5 The newest and most mechanistic — and it is ileal

**Koplev S, Sharma O, Woelfel S, et al.** "Epigenetic modulation of stromal cell states underpins pathological tissue niches in Crohn's disease." *Nature Immunology* 2026;27:1954–1968. doi:10.1038/s41590-026-02617-0. PMC13506348.

Full-thickness ileal tissue, 8 Crohn's patients, 2,131,098 cells, spatial transcriptomics plus scRNA-seq plus scATAC-seq. Eighteen stromal states, fifteen spatial niches.

**Four findings that change the therapeutic question:**

1. **Inflammation and fibrosis are different fibroblasts in different places.** Inflammatory fibroblasts sit in immune-dense mucosal ulcers; contractile stroma predominate in immune-depleted submucosal fibrotic areas. Their open chromatin configurations are distinct.
2. **Inducing the inflammatory fibroblast state requires four cytokines together — IL-1β + TNF + IL-17A + OSM** — delivered in three repeated pulses. Each alone was insufficient.
3. **Once established, the state is stable for more than eight weeks and does not revert on cytokine withdrawal or blockade.** Single-cytokine blockade cannot undo it.
4. **But it is destabilised epigenetically.** Belinostat, a pan-HDAC inhibitor, markedly reduced inflammatory-fibroblast CXCL5 production and prevented the secretome from driving neutrophil activation.

The cytokine source map is directly usable: IL1A/IL1B and OSM highest in myeloid; IL17A and IFNG restricted to T/ILC; TNF broad; **IL11 and IL6 highest in fibroblasts**.

**For your ranking this argues for two tiers:** upstream myeloid-side targets (OSM/OSMR, IL1B/IL1R1, TREM1, TL1A) for *preventing* the state, and epigenetic or transcription-factor targets (HDACs, GLI3, TWIST1, ETV4, PRDM1) as the only credible route to *reversing* it.

## 2.6 Your six myeloid labels, interpreted

**CD163-hi and CD163-lo — resident and mature, not recruited.** CD163 is the haemoglobin–haptoglobin scavenger receptor and a canonical anti-inflammatory marker. Their co-markers in the atlas — MAF, CSF1R, SELENOP, C1QA/B/C — are the classic resident gut macrophage signature, and the paper itself calls them resident. The disease lesion is characterised by **failure to mature** into this state, so expect relative loss.

Note the nuance: CD163+/++ cells were nonetheless **enriched for Crohn's heritability**, which the authors read as a causal role for immune tolerance. That argues for *restoring* this compartment, not depleting it — and against CSF1R blockade.

**ITGA4+ macrophages — your highest-value cluster.** ITGA4 pairs with ITGB7 to form α4β7, the vedolizumab target. The atlas names these cells its key inflammatory driver: expanded from 10% to 16% of myeloid cells, **highest DE replicability in the whole atlas (R = 0.88)**, with **JAK2 and STAT1 the most over-expressed genes**. Supporting evidence that vedolizumab works partly through myeloid cells is real — Boden 2024 found vedolizumab's most striking effect was a reduction in CD1c+ dendritic cells, with no difference in any T cell subset.

**Direct evidence that an ITGA4+ macrophage state predicts vedolizumab response does not exist yet.** You have the cluster. That is your best original angle.

**CCL3/4+ CXCL9/10+ macrophages — IFN-γ-driven, and the nominated pro-fibrotic inducer.** From <2% of healthy myeloid cells to 7% in disease. Heritability-enriched, NOD2+, one of only three OSM sources. **CXCL9+ macrophages induce fibroblast TWIST1 via IL-1β and TGF-β** (Zhang 2024), making this your most defensible pro-fibrotic macrophage label. Trust its abundance and specificity results; treat its DE cautiously (R = 0.439).

**S100A8/9+ monocytes — calprotectin, and a validated pro-fibrotic axis.** S100A8/S100A9 is the heterodimer measured as faecal calprotectin, so this cluster is the cellular correlate of the standard clinical biomarker. From <2% to **25% of myeloid cells** — the largest compositional shift in the compartment. Wang 2026 (*Adv Sci* 13:e76353) showed S100A8/A9-hi macrophages activate fibroblasts via **CCL15–CCR1**, that adoptive transfer worsened fibrosis, and that antibody blockade alleviated *established* fibrosis.

**SOD2+ monocytes — thin evidence outside your atlas.** SOD2 is an NF-κB-inducible oxidative-stress gene, so this marks a freshly activated monocyte state. Heritability-enriched and an OSM source, but no independently named equivalent exists in the wider literature. Largely an IBDverse-specific annotation.

## 2.7 TL1A — the hottest clinical target, with a twist

**Genetics.** Open Targets gives TNFSF15 a Crohn's genetic association score of **0.911**, the highest of any target except ITGA4.

**But the direction of effect is contested.** Richard AC, et al. *PLoS Genetics* 2018;14:e1007458 (PMC6130856) found the **IBD-risk haplotype is associated with *decreased* TNFSF15 expression** in monocytes and macrophages, persisting across stimulation conditions and after differentiation. That runs against the simple "risk allele → more TL1A → block TL1A" model. Other work in Jewish cohorts reported the opposite. **A ranking that notes this gets credit; one that doesn't looks naive.**

**The receptor is on fibroblasts.** Jacob N, et al. *Sci Rep* 2020;10:18189 showed that deleting DR3 (TNFRSF25) **only in fibroblasts** gave similar inflammation but **reduced fibrosis** — so TL1A drives fibrosis directly through fibroblast DR3, independently of inflammation.

**Clinical status.** Tulisokibart reached 26% vs 1% clinical remission in phase 2 UC (*NEJM* 2024;391:1119–1129), 26% endoscopic response in phase 2a Crohn's (*Lancet Gastro Hepatol* 2025;10:715–725), and is in phase 3. Duvakitug and afimkibart are the other two programmes. Notably, tulisokibart used a **prospectively deployed genetic companion diagnostic** — a strong precedent for a genetics-driven ranking pitch.

*Honest caveat: TL1A is marketed as anti-fibrotic, but all human trials measured inflammatory endpoints only. The fibrosis rationale is entirely mouse-derived.*

## 2.8 TREM1 — the strongest myeloid biomarker after OSM

**Verstockt B, et al.** *EBioMedicine* 2019;40:733–742. PMC6413341. Baseline whole-blood **TREM1 was downregulated in future anti-TNF responders** — AUC 0.78; mucosal TREM1 AUC 0.77. High TREM1 means anti-TNF non-response.

Mechanism followed later: TREM1 drives two positive feedback loops amplifying neutrophil inflammation (*Nat Commun* 2026;17:8442), and TREM1 signalling promotes macrophage pyroptosis driving infliximab failure (*J Transl Med* 2025;23:1297).

Tractable — a high-quality small-molecule pocket plus the peptide antagonist nangibotide. **But no Crohn's genetic evidence in Open Targets (0.090, literature-driven).** Rank it as a mechanism and biomarker target, not a genetically validated one, and say so.

## 2.9 The fibroblast problem, stated honestly

Your atlas resolves **only three mesenchymal populations**: fibroblasts, endothelial cells, pericytes. No subsets. The authors explain why: *"The underrepresentation of stromal cells in our atlas due to a combination of using pinch biopsies and digestive enzymes that favor epithelial cell capture probably also reduces our power to detect enrichments."* They also detected no neutrophils or eosinophils.

So the single undifferentiated fibroblast label is a **technical limitation, not biology**, and the absence of mesenchymal heritability enrichment is most likely a power artefact. State this; don't let a judge find it first.

**What to expect if you subcluster 7,738 fibroblasts.** Pinch biopsies sample mucosa only, so the submucosal populations will be largely absent. Realistically expect to resolve 3–6 states, not 18. Inflammatory fibroblasts will be rare in uninflamed samples and concentrated in the 64 inflamed biopsies.

**Better approach: score rather than cluster.** Score the fibroblast blob with an inflammatory signature (**PDPN, FAP, IL11, IL13RA2, CXCL5, OSMR, IL1R1**) and a niche signature (**F3, SOX6, GREM1, RSPO3, WNT2B**), rather than relying on unsupervised clustering at n = 7,738.

**Then do this one plot.** Correlate the inflammatory-fibroblast score per donor against the S100A8/9+ monocyte and CXCL9/10+ macrophage fractions. That reproduces Smillie's ρ = 0.52 in terminal ileum, in your own data, and would be a genuinely novel headline figure.

---

# PART 3 — THE EVIDENCE LAYER

## 3.1 What's already in your repo

Four files in `data/reference/` are direct inputs to a ranking. You do not need to derive any of this on Saturday.

| File | What it is | Use |
|---|---|---|
| `krzak_natgenet2026_tables_1-2-5-6.xlsx` | Sheet `TableS5`: per-cell-type DE replicability (R) for all 57 labels | Filter: drop cell types below R = 0.5 before ranking on their DE |
| `krzak_natgenet2026_table4_DGE.xlsx` | The atlas authors' full differential expression — 57,972 rows for the CD-inflamed contrast alone, with log2FC, BH q-values, cell type, cohort | **Your DE baseline, pre-computed and replication-split.** Stronger than anything you'd build on the day |
| `alegbe_nature2026_table2_419_effector_genes.tsv` | 419 genes from 180 colocalising IBD GWAS loci, with posterior probabilities | The genetics layer |
| `alegbe_nature2026_table3_celltype_variance.tsv` | Cell type and variance explained for 338 of those genes | Genetics *by cell type* |
| `krzak_45_ibd_effector_genes.csv` | The 45 hand-curated high-confidence IBD effector genes | Positive-control set for your proxy benchmark |
| `label_map_h5ad_to_suppl.csv` | Joins your h5ad labels to the supplementary tables | Nine labels differ; a naive merge drops both big macrophage clusters |

**Two gotchas.** The 419-gene table is one row *per locus*, with `symbol` and `max_PPH4` as comma-separated parallel lists — explode and zip them, don't read row-wise. And the DGE workbook has eight sheets; the one you want for the main contrast is `no_CD_uninflamed-disease`.

## 3.2 The companion genetics paper

**Alegbe T, Harris BT, Fachal L, et al.** "Cell-type-resolved genetic variation shapes inflammatory bowel disease risk." *Nature* 2026;656(8126):129–139. doi:10.1038/s41586-026-10627-z. PMC13441992. Open access.

Same consortium, same cell labels, 2,196,874 cells from 421 individuals across blood, rectum and terminal ileum. This is the superset your 300k file was drawn from.

- **84,376 cis-eQTLs** across 251 cell-type annotations. About 31% of eGenes are only visible at cell-type resolution, and those are **>3.5× more likely to colocalise with IBD GWAS loci** than tissue-level eQTLs.
- **180 of 321 IBD loci colocalised**, nominating **419 effector genes**. 74 loci had no previously nominated gene.
- **Myeloid cells top the ranking** — most loci where the lead variant explains the most expression variance (47 loci, 26.4%), ahead of T/ILC (34) and colonocytes (32).
- Named myeloid effector genes: **MAML2, PSEN2, ZMIZ1** (reduced Notch signalling is the paper's headline), **PRKCB** (the authors note PRKCB inhibitors are in early IBD trials), **TNFSF15**, **ITGA4**.
- **Fibroblasts: one named hit, FUBP1** in ADGRL3+ myofibroblasts. The authors note **no stromal population had >25 cells per donor** — the same stromal weakness as the atlas paper.

**Why this is the strongest evidence you can bring.** A target supported by (a) replicable DE in a trustworthy cell type, (b) heritability enrichment in that cell type, and (c) a colocalising cell-type eQTL is about as well-evidenced as twenty-four hours allows — and it answers "why this gene, in this cell type," which is what a judge will ask.

## 3.3 Of 45 high-confidence IBD effector genes, exactly one is a fibroblast gene

This is worth looking at yourself — the figure is at `data/reference/krzak_fig4_45_effector_gene_specificity.png`.

The atlas authors scored 45 hand-curated IBD effector genes for specificity across all 57 cell types. The genes were chosen on coding mutations fine-mapped to single-variant resolution, convincing functional follow-up, or being in a pathway an existing IBD therapy targets — which is close to how the brief describes the hidden list's construction. Treat these 45 as a positive-control set.

Reading down the mesenchymal block of that heatmap — fibroblasts, endothelial cells, pericytes — almost every column is dark. **OSMR is the only gene with high specificity across all three**, with HGFAC showing in endothelium alone.

So: of 45 genes representing the best-established causal biology in IBD, **exactly one is a fibroblast gene, and it is the receptor for the ligand your monocyte clusters are the sole source of.** If you need a single defensible fibroblast target, the argument writes itself. If you need more than one, you must import evidence from outside this atlas, and you should say so.

The rest of the panel splits cleanly: **FUT2, RNF186, MST1, HNF4A, PDLIM5, NR5A2** are epithelial; **NOD2, PTAFR, LRRK2, CARD9, NCF4, SLAMF8, ADCY7, DOK2, IL10RA, ITGA4** are myeloid; **IL23R, IL2RA, IL18RAP, TAGAP, CARMIL2, CCR7, BACH2** are lymphoid.

## 3.4 Open Targets evidence for Crohn's disease

Queried live against the Open Targets API (`MONDO_0005011`). This table separates genetically validated targets from expression- and literature-driven ones, which is the distinction a ranking has to make explicit.

| Target | Overall | Genetic | Clinical | Literature | Best tractability |
|---|---|---|---|---|---|
| **ITGA4** | 0.723 | **0.816** | **0.984** | 0.096 | Approved — vedolizumab |
| **TNFSF15** | 0.561 | **0.911** | — | 0.213 | Antibody, phase 3 — tulisokibart |
| **OSMR** | 0.368 | **0.602** | — | 0.049 | Antibody, advanced clinical |
| IL1B | 0.094 | — | 0.122 | 0.324 | Antibody |
| TREM1 | 0.090 | — | — | 0.629 | Small molecule, high-quality pocket; nangibotide |
| OSM | 0.064 | — | — | 0.300 | Antibody, predicted only |
| IL11 | 0.055 | — | — | 0.177 | Antibody, predicted |
| IL13RA2 | 0.050 | — | — | 0.122 | Other modality, advanced clinical |
| TNFSF14 | 0.050 | — | 0.077 | 0.041 | Antibody, predicted |
| CSF1R | 0.033 | — | — | 0.263 | **Small molecule, approved** — pexidartinib |
| CCR2 | 0.012 | — | — | 0.085 | **Small molecule, advanced clinical** |

**Three things to take from this.**

1. **ITGA4, TNFSF15 and OSMR are the only three with Crohn's genetic evidence** — and all three are on-theme. ITGA4 is your macrophage cluster, OSMR the fibroblast receptor, TNFSF15 a myeloid ligand with a fibroblast receptor.
2. **OSM, IL11, IL13RA2 and TREM1 have no Crohn's genetic evidence at all.** That doesn't make them wrong — Open Targets lags, and cell-type-specific effects are invisible to bulk GWAS pipelines — but a ranking should be explicit about which pillar each target stands on. Note the tension: **OSMR has genetics while its own ligand OSM does not.**
3. **Tractability and biology are often anti-correlated here.** CCR2 and CSF1R are the most druggable and the least genetically supported — and CSF1R carries a real safety liability, since it marks the resident macrophage compartment that heritability analysis suggests is protective. TWIST1, GLI3 and PRDM1 have the best causal mouse data and the worst modality. **Score these axes separately rather than collapsing them into one number.**

## 3.5 Don't rank on the evidence you're scored against

If the hidden list is built from genetic, clinical and experimental evidence, and you rank primarily by an aggregate of genetic, clinical and experimental evidence, you will score reasonably on hit recovery and badly on rationale — and you'll have learned nothing from the data.

The defensible structure is: **foundation model and expression signal as the discovery engine; evidence as a prior and a filter; both reported separately** so you can show what the model contributed. Then demonstrate that the model-derived ranking recovers known targets *better than* the evidence prior alone would predict. That is the result worth presenting.

## 3.6 Direction of effect — the most common way a genetics-driven list goes wrong

A gene being "genetically associated with IBD" tells you **nothing about which way to push it**. This is where naive rankings fail, and it is cheap to get right.

**Loss of function causes disease** in most monogenic IBD genes, so the therapeutic direction is agonism, replacement or restoration — never blockade:

- **IL-10 axis:** `IL10`, `IL10RA`, `IL10RB` — biallelic loss of function causes severe infantile-onset IBD
- **`XIAP`** — X-linked loss of function, often fistulising Crohn's-like disease
- **`NOD2`** — loss-of-function variants *increase* Crohn's risk. The implied direction is agonism, which nobody has drugged
- **`TNFAIP3`** (A20 haploinsufficiency), **`NFKB1`**, **`CTLA4`**, **`LRBA`**, **`FOXP3`**, **`ADAM17`**
- **Phagocyte NADPH oxidase:** `CYBB`, `NCF1`, `NCF2`, **`NCF4`** — note `NCF4` is also a common-variant IBD locus and appears in the 45-gene panel, a neat allelic series

Proposing to inhibit `IL10RA` is wrong in a way a judge notices immediately. Yet `NOD2`, `IL10RA`, `IL10RB` and `IL10` are **four of Open Targets' top five IBD targets by overall association score** — so an uncritical genetics-weighted ranking walks straight into it.

**The contrast cases are the ones that produced drugs**, where a *protective* loss-of-function allele licensed an inhibitor:

- **`IL23R` R381Q (rs11209026)** — a protective hypomorphic coding variant. Humans with partial IL-23R loss are protected from IBD, and anti-IL-23 antibodies work. The textbook example.
- **`TYK2` P1104A** — protective partial loss of function, and TYK2 inhibitors followed.

**And one cautionary clinical case:** IL-17 pathway genetics looked supportive, but **anti-IL-17 antibodies made Crohn's disease worse** in trials. Pathway-level genetic signal is not a direction of effect.

**Practical rule:** score on association strength × direction-of-effect concordance × tractability *in the required direction*, not association alone. Even a crude three-way flag — inhibit / activate / unclear — on your top 25 is worth more than a more elaborate score that ignores it.

## 3.7 The clinical landscape, verified

Approval dates confirmed against FDA and EMA records: **infliximab** EMA 1999, **vedolizumab** FDA and EMA both May 2014, **ustekinumab** FDA IBD indication 2016, **mirikizumab** FDA October 2023.

**TL1A is the live frontier — four programmes, verified against trial registries:**

| Drug | Sponsor | Status |
|---|---|---|
| Tulisokibart (MK-7240, ex-PRA023) | Merck | **Phase 3** in CD (n=1,200) and UC (n=1,109), plus a 1,380-patient extension |
| Duvakitug | Sanofi | **Phase 3** STARSCAPE-2 in CD (n=751), started January 2026 |
| Afimkibart (RO7790121, ex-RVT-3101) | Roche | Phase 2 TAHOE in CD |
| BCD-261 | Biocad | Phase 2 in CD and UC |

The tulisokibart phase 2a trial lists a **companion diagnostic as a formal intervention** — confirming the genetic patient-selection precedent, which is a strong argument for genetics-driven target work.

**Two verified failures worth naming**, because "what doesn't work" strengthens a rationale:

- **Ontamalimab** (anti-MAdCAM, Takeda) — all three phase 3 CARMEN trials **terminated**, the registry citing a "sponsor decision to discontinue the … clinical trial development program for inflammatory bowel diseases early." Note `MADCAM1` still sits at 0.660 in the Open Targets clinical-precedence table, so a gold standard built from that file contains targets that failed.
- **Etrolizumab** (anti-β7) largely failed phase 3 in UC despite a plausible mechanism closely related to vedolizumab's.

**Where the field is going:** the newest trials are **combination** platform studies — AbbVie pairing risankizumab with two novel agents, Lilly running a mirikizumab-based master protocol. Consistent with Koplev's finding that the inflammatory fibroblast state needs four cytokines to induce and resists single-cytokine blockade.

---

# PART 4 — FOUNDATION MODELS AND PERTURBATION

## 4.1 The architecture to copy

Before any mechanics: **use the foundation model as a re-ranker over a genetics-derived shortlist, not as a genome-wide discovery engine.** That is the design that has actually published with wet-lab validation, and it is far cheaper and more defensible than perturbing 20,000 genes.

The closest published analogue to your task is **Meng F, et al.** "Multi-layered functional genomics prioritizes candidate effectors and regulatory mechanisms of ankylosing spondylitis." *Frontiers in Immunology* 2026;17:1859310. PMC13265330. Their pipeline: GWAS meta-analysis → transcriptome-wide association across four tissues **including terminal ileum** → 64 genes → colocalisation → **7 genes** → Geneformer in-silico perturbation to rank those seven → siRNA validation. Top hit TBKBP1 knockdown dropped IL-6 by 76%; XCL1 knockdown dropped CCL5 by 82%.

Seven genes. Not twenty thousand. **Their weaknesses are your opportunity** — they used no null model, no statistical threshold and no multiple-testing correction. Add an expression-matched null (§4.5) and you are methodologically better than the published work, in an afternoon.

**There is no published single-cell-FM target-discovery paper in IBD.** The existing IBD in-silico perturbation literature uses CellOracle and scTenifoldKnk with no foundation model and no validation. The niche is genuinely open, and that is a defensible pitch.

## 4.2 Geneformer's input, and why your raw counts matter

The encoding, verified against the paper's methods:

1. Divide each gene's count by **that cell's total transcript count**
2. Divide by that gene's **non-zero median across the 30M-cell pretraining corpus** — a constant that ships with the package
3. Rank genes descending by that value
4. Tokenise and truncate (V1: 2,048 tokens; V2: 4,096 with a `<cls>` token)

Step 2 is what deprioritises housekeeping genes and promotes genes distinctively high *in this cell relative to the corpus*. **No expression values are kept anywhere in the input — only rank order.**

So: **raw counts, no feature selection, no log1p, no HVG subsetting.** The tokenizer does its own normalisation; pre-normalised input corrupts the ranking. You also need **Ensembl IDs in `.var`** — which is why the data pack kept `var['gene_ids']` — and `n_counts` in `.obs`.

## 4.3 How a perturbation is actually applied

Because the model sees only rank order, a perturbation is an **edit to the token sequence**:

- **Deletion** (`perturb_type="delete"`) — the gene's token is removed; everything below shifts up one rank.
- **Overexpression** (`perturb_type="overexpress"`) — the token is moved to the **front** of the sequence.
- `"inhibit"` and `"activate"` appear in the API but are documented as **not implemented**.

**The consequence that catches people out: a partial knockdown is not representable.** Multiplying a gene's counts by 0.25 may not change its rank at all, producing a byte-identical input. Use `delete`.

## 4.4 The scoring formula

Verified from `perturber_utils.py`. With a goal state — this is what the authors call "in silico treatment":

> **shift = cos(perturbed_embedding, goal_centroid) − cos(original_embedding, goal_centroid)**

A difference of two cosine similarities, so it is signed and typically tiny — the published ankylosing spondylitis top hit was 2.73 × 10⁻². Positive means the perturbation moved that cell closer to the goal state.

The goal centroid is the **exact mean embedding** of cells in that state, from `EmbExtractor.get_state_embs()`. Critically, in the official example these come from a **fine-tuned classifier**, not the pretrained model — without a disease-aware embedding space there is no meaningful direction to move along.

You also declare `alt_states`, so the stats layer reports `Shift_to_alt_end` beside `Shift_to_goal_end`. **A good hit moves cells toward healthy and not toward the alternatives.** With three conditions you get this for free: perturb CD_inflamed cells, goal Healthy, alt CD_uninflamed.

**Three API traps worth knowing before you burn GPU hours:**

1. `genes_to_perturb=<list>` perturbs the whole list **as one combined perturbation**, not gene by gene. For a per-gene ranking use `'all'` and filter, or loop.
2. `emb_mode` must be `"cls"` for V2 models and `"cell"` for V1. Mixing them produces silent garbage.
3. The shipped example notebook has a syntax error — a missing closing parenthesis on the `InSilicoPerturberStats` call.

The package's own significance test is a **Wilcoxon of your gene's per-cell shifts against random genes', BH-corrected, flagged at FDR < 0.05**. That built-in null is not sufficient, for the reason below.

## 4.5 The critique you must pre-empt — and the fix

This is the highest-value item in this pack and it costs about two hours to act on.

- **Kendiukhov I.** *Comput Biol Chem* 2026;124:109079. Geneformer deletions in prefrontal cortex: **no individual gene survived correction against expression-matched nulls.** The cosine shift correlates with how highly expressed a gene is — so **a naked ranking by shift is substantially an expression ranking**.
- **Cupaioli FA, et al.** bioRxiv 2026, doi:10.64898/2026.11.03.763968. In-silico deletions met the predefined success criterion in **none of 81 tests**.
- **Qiu & Zhao**, openRxiv 2026. Apparent positives traced to library-size structure, universal gene responsiveness, tokenisation coverage and **circular state scoring**.
- **Boylan J, et al. (Novartis)**, bioRxiv 2025, doi:10.1101/2025.09.22.677811. Fine-tuning lifts Geneformer's success rate from 14.7% to 25%, and their best model reached 66% — but **specificity is poor: the median rank of the true gene is 6.** Unrelated genes often shift cells closer to the target than the real one. **Ribosomal genes are over-represented in Geneformer's hits.**

**Four fixes that turn your weakest section into your strongest:**

1. **Expression-matched null.** Sample random genes matched on mean expression *and* detection rate, and report each hit as a z-score or empirical p against that null — not the package's unmatched Wilcoxon. Most published applied papers skip this.
2. **Re-rank a shortlist**, per §4.1.
3. **Report where known negatives land.** IL17A should rank low, because anti-IL-17 made Crohn's worse. Showing that is more persuasive than showing TNF ranks high.
4. **Filter `MT-`, `RPL`/`RPS` and `IG` genes before ranking.** A published rheumatoid arthritis paper's top five were MT-ND6, IGHG1, IGHG3, IGHG4 and OGT — and OGT was chosen because it was the most threshold-sensitive. That is a cherry-pick dressed as a ranking, and the filter prevents it.

## 4.6 Fine-tuning

The Geneformer authors themselves split their application list, and the split is decisive. **Zero-shot:** perturbation to determine impact on cell state, transcription-factor targets, in-silico reprogramming. **Fine-tuning required:** disease classification, perturbation to determine disease-driving genes, and **"in silico treatment to determine candidate therapeutic targets"** — your exact task.

Their own cardiomyopathy example, which is structurally identical to yours:

- One cell type only (`filter_data`), three disease states, `freeze_layers=2`
- **Split by individual: 29 train / 5 eval / 5 test donors** → 115,367 training cells
- **`num_train_epochs = 0.9`** — less than a single pass. Long fine-tuning is not what makes this work.
- Validation accuracy 0.890, **macro F1 0.693** — report macro F1, not accuracy; that twenty-point gap is the class-imbalance tell.

**Fine-tuning is not your bottleneck. Tokenisation, data prep and donor-level validation are.**

**The pitfalls, in order of how likely they are to bite you:**

**Donor confounds disease, and foundation-model embeddings make it worse.** A 2025 benchmark across eight models found that **batch was predicted *more* accurately from FM embeddings than from Harmony, scVI or PCA embeddings.** "Geneformer will abstract away the batch effect" is empirically false.

**Split by donor — the API gives you this.** `prepare_data()` and `validate()` take `attr_to_split` and `attr_to_balance`, and search up to 100 splits until the balanced covariates aren't significantly different. The cardiomyopathy example used `attr_to_split="individual"` and balanced on disease, age, sex and **`length`** — token count, i.e. sequencing depth. **Copy that, including `length`.** It only works for CellClassifiers with `num_crossval_splits=1`.

**Your effective n is 343 donors, not 300,000 cells.** Per-cell confidence intervals will be roughly √(cells/donors) times too narrow. Report per-donor accuracy.

**One cell type per run.** Set `filter_data={"cell_type": [...]}` so the model cannot learn composition instead of cell-intrinsic state. One run for fibroblasts, one for macrophages.

**A single run is not a result.** There is real run-to-run seed variance. Since donor-splitting locks you to one cross-validation split, vary the seed instead.

## 4.7 Which model, and what Helical actually ships

**Default to Geneformer.** It has the only documented in-silico perturbation implementation, published target-discovery precedent, and the data pack's Ensembl IDs are a direct hint.

**One genuinely interesting alternative:** TranscriptFormer is the best published **zero-shot disease-state discriminator** of the set — on COVID-19 lung, macro-F1 0.859 against UCE 0.805, scGPT 0.798, Geneformer 0.797. That is the closest published task to "Crohn's versus healthy ileum". It does no perturbation, but it could validate that your disease axis is real.

**scGPT** is the strongest of the classic three at perturbation and has a published attention-based gene-ranking recipe. If you use it, quote **Pearson-Δ**, not raw Pearson — the headline 0.99 drops to 0.62 on the delta.

**Skip scFoundation** (≈50 GB inference memory, not in Helical) and **Cell2Sentence-27B** (autoregressive text generation at roughly 4,000 tokens per cell — infeasible over 300k cells in a day; the 2B variant fits a 16 GB GPU if you want it).

**What Helical actually ships, which is narrower than it looks:** the SDK wraps Geneformer, scGPT, UCE, TranscriptFormer, Tahoe-x1 and Cell2Sentence behind one API, with fine-tuning heads for Geneformer, scGPT and UCE. But **a search of the repository finds in-silico perturbation only in the Cell2Sentence module.** Geneformer's Helical model card lists perturbation as a use case but ships no API for it — **use the `geneformer` package directly for that step.**

Two configuration traps: Helical's `UCEConfig` defaults to the **4-layer** model and 4-layer and 33-layer embeddings are not compatible; `scGPTConfig` defaults to `device="cpu"` and downloads the continual-pretrained checkpoint rather than whole-human.

**The Helical MCP server is at `https://api.helical.bio/mcp`.** Every credit-spending run is two-step — queueing returns a confirmation ID and a price ceiling, and nothing executes until approved. Its plugin skills include one called `in-silico-perturbation` which is **a complete recipe for your exact task**: verify raw counts, drop unexpressed candidates, build one combined `.h5ad` with a `perturbation` column holding reference, control, one edited copy per candidate **and null blocks of 3–5 expression-matched random genes**, score within cell type as a **margin over the null** rather than raw shift, check each perturbed cell is still nearest its own cell-type centroid, and **count a gene as a hit only if it beats the null in at least two models.** Copy that wholesale.

Its stated critical warning is worth repeating: **the model must see the perturbed counts.** Embedding unperturbed data and then "knocking down" a gene in embedding space measures nothing.

---

# PART 5 — BENCHMARKING HONESTLY

The brief says your method must beat a simple differential expression baseline, and that baseline is on the leaderboard from the start. The literature says that is a harder bar than it sounds, and that the way you measure it matters more than the model you choose.

## 5.1 Foundation models do not beat trivial baselines on perturbation prediction

**Ahlmann-Eltze C, Huber W, Anders S.** "Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines." *Nature Methods* 2025;22:1657–1661. doi:10.1038/s41592-025-02772-6. PMID 40759747.

Seven models — scGPT, scFoundation, GEARS, CPA, plus scBERT, Geneformer and UCE with linear decoders — against deliberately trivial baselines: a **"no change"** model that always predicts the control state, an **additive** model for double perturbations, a **mean** predictor, and a small ridge-regularised linear model.

- On double perturbations, **every model had substantially higher error than the additive baseline**.
- On genetic-interaction detection, **none beat "no change."**
- On unseen single perturbations, no deep model consistently beat the mean or the linear model.
- The only approach that consistently won was a **linear** model with perturbation embeddings pretrained on another cell line.

A telling detail: models repeatedly top-predicted the same haemoglobin genes across unrelated perturbations — the signature of a model emitting a fixed average profile.

Supporting work agrees. **Kedzierska KZ, Crawford L, Amini AP, Lu AX.** "Zero-shot evaluation reveals limitations of single-cell foundation models." *Genome Biology* 2025;26:101. doi:10.1186/s13059-025-03574-x — on batch integration, **the best scores on all five datasets came from simply selecting 2,000 highly variable genes**, and Geneformer ranked last, with *more* batch variance than raw data. **PertEval-scFM** (Wenteler A, et al., ICML 2025; bioRxiv 10.1101/2024.10.02.616248) found every scFM sitting at the mean baseline on Norman single-gene perturbations, degrading faster than a plain MLP under distribution shift, with the spread between best and worst scFM only 4.8%.

Two findings worth having in your back pocket:

- **Wong DR, Hill AS, Moccia R.** *Bioinformatics* 2025;41:btaf317 (Pfizer) found that **scGPT with a randomly initialised transformer performed slightly better on average than the fully pretrained model**, and that stripping out self-attention entirely changed nothing significant. Their "CRISPR-informed mean" — the training mean with the target gene zeroed — beat GEARS and scGPT outright.
- **Csendes G, et al.** *BMC Genomics* 2025;26:393 exposed a common evaluation trick: scGPT appeared to beat a train-mean baseline on the top-20 differentially expressed genes, but **the CRISPR target gene is usually among those 20**, and scGPT's perturbation token is tied to the gene token. Remove target genes from the list and the advantage disappears.

## 5.2 The counter-evidence, which is serious

**Miller HE, Mejia GM, Leblanc FJA, et al.** "Deep learning perturbation models can outperform baselines on calibrated metrics." *Nature Biotechnology* 2026. doi:10.1038/s41587-026-03307-w. PMID 42823510.

A peer-reviewed rebuttal arguing the negative results are an artefact of **miscalibrated metrics**, not absent model skill. Across 14 datasets and 18 metrics, MSE and control-referenced delta correlation are frequently poorly calibrated — they lack the sensitivity to detect genuine skill. Under weighted and rank-based alternatives, deep models **do** outperform mean, control and linear baselines.

Both camps actually agree on the mechanism: **fit metrics on highly-variable-gene panels are passed by models that predict a fixed average profile.** They disagree only on whether the fix is better models or better metrics. The Arc Institute's Virtual Cell Challenge has since redesigned its metrics around exactly this, requiring that a metric be calibrated against an experimental repeat and resist shortcut solutions.

**The position to take in your rationale:** *"On the metrics the field has standardised on, single-cell foundation models do not beat mean, linear or additive baselines. A 2026 Nature Biotechnology paper shows calibrated metrics partially reverse that. We therefore report against more than one metric class and include a perturbation-blind control."* That sentence will read as more sophisticated than most submissions, and it is defensible from either side of the argument.

## 5.3 What foundation models are genuinely good at

**Liu T, Li K, Wang Y, Li H, Zhao H.** "Evaluating the Utilities of Foundation Models in Single-Cell Data Analysis." *Advanced Science* 2025. doi:10.1002/advs.202514490. Ten models across eight tasks:

| Task | Verdict |
|---|---|
| Cell-type annotation | **Fine-tuned scFMs perform well** |
| Gene function prediction | **Fine-tuned scFMs perform well; pretraining helps** |
| Cross-species / cross-dataset annotation | **Much better than smaller baselines** |
| Spatial imputation | **Better than Tangram** — genuine cross-modality transfer |
| Perturbation prediction | Comparable to task-specific methods; pretraining benefit not apparent |
| Batch correction | **Worse than Harmony.** Atlas-level correction was worse than raw data |
| Multi-omic integration | Worse than GLUE |
| **Gene network analysis** | **"Not good enough for modelling gene interaction networks"** |
| Simulation | Worse than scDesign3 |

**That last row matters for your design.** If you plan to derive gene–gene relationships or regulon structure from scFM *gene embeddings*, this peer-reviewed benchmark says don't — work from expression profiles instead.

The clearest positive result in the literature is about **low-data transfer**. Boiarsky R, et al. (bioRxiv 10.1101/2023.10.19.563100) found L1 logistic regression beat scBERT on standard PBMC annotation — but on a deliberately out-of-distribution task (train on healthy donors, test on multiple sclerosis patients) **scGPT beat logistic regression at every training-set size, with the advantage growing as training data shrank.** Their reading: pretraining acts as regularisation protecting against overfitting to the training distribution.

**This is your honest argument for using a foundation model at all.** You have 7,738 fibroblasts. Whatever the model learned about fibroblast regulatory structure across tens of millions of cells is knowledge you cannot derive from those cells. That is a defensible claim; "our model predicts perturbation effects accurately" is not.

## 5.4 Build a strong DE baseline, not a straw man

**Squair JW, Gautier M, Kathe C, et al.** "Confronting false discoveries in single-cell differential expression." *Nature Communications* 2021;12:5692. doi:10.1038/s41467-021-25960-2.

Fourteen methods against 18 ground-truth datasets with matched bulk RNA-seq on the same purified cells. **All six top performers were pseudobulk methods.** Three experiments pin down why:

1. Run pseudobulk engines on individual cells → performance collapses. So it isn't the statistics.
2. Shuffle replicate labels to make pseudo-replicates, then aggregate → also collapses. So it isn't aggregation.
3. What both destroy is **information about biological replicates**. Shuffling produced a systematic decrease in expression variance affecting **98.2% of genes**. Underestimated variance means small changes get called significant.

The failure mode is specific and relevant to you: **false positives from single-cell methods are biased toward highly expressed genes.** Confirmed with ERCC spike-ins present at identical concentration in every well — single-cell methods called many abundant spike-ins differentially expressed. And shuffling replicates at random produced **hundreds of DE genes in the complete absence of any biological difference**.

**Murphy AE, Skene NG.** *Nature Communications* 2022;13:7851 confirmed pseudobulk wins on Matthews Correlation Coefficient across every combination of donor and cell counts, and refuted the "pseudobulk is too conservative" charge: at equal type-1 error, pseudobulk has the lowest type-2 error of all methods tested.

**The baseline to build:**

1. Pseudobulk by **donor × cell type**, summing raw counts, with library-size normalisation.
2. **edgeR-LRT or edgeR-QLF.** Avoid DESeq2 — Squair found it the weakest pseudobulk engine.
3. Filter: **≥10 cells in ≥2 samples per group** per cell type (the muscat rule; Crowell HL, et al. *Nat Commun* 2020;11:6077).
4. Include `sex` and `age_binned_10` as covariates — the atlas authors note Crohn's patients were significantly younger than controls, 40.9 vs 49.3 years.
5. Decide **local versus global** FDR adjustment explicitly and say which.
6. **Never** use Seurat's default `FindMarkers` Wilcoxon for case-versus-control. If you have ten minutes, run it as a **negative control** and show it produces far more "hits" — a one-slide demonstration that you understand the statistics.

Beating a correct baseline is a result. Beating a Wilcoxon straw man is not, and the organisers' baseline is not yours to weaken.

## 5.5 How to evaluate a ranked target list

**Picart-Armada S, et al.** "Benchmarking network propagation methods for disease gene identification." *PLoS Computational Biology* 2019;15:e1007276 — the closest formal benchmark of your exact task, built on Open Targets, with **ulcerative colitis among its 22 diseases**. Four lessons:

1. **Use hits@k, not AUROC.** With ~50–300 positives among 20,000 genes, AUROC is dominated by the irrelevant bulk of the ranking and **gave a different method ranking** than top-k and AUPRC.
2. **Realistic performance is low.** Under strict cross-validation, random ranking gets ~0.1 hits in the top 20; basic guilt-by-association ~2; the best method ~4.4.
3. **Seeding from genetics instead of known targets collapses performance to under 1 hit in the top 20.**
4. Genetics and known drug targets are **nearly disjoint sets** — for ulcerative colitis, 136 genetically-associated genes and 51 drug targets overlap in just 7. Do not expect one to recover the other.

**Li MM, et al.** "Contextual AI models for single-cell protein biology." *Nature Methods* 2024;21:1546–1557 (PINNACLE) prioritised targets for **IBD specifically**, with a label design worth copying: positives are proteins targeted by drugs that completed **phase 2 or later** (114 for IBD); negatives are **druggable proteins with no IBD association** — which controls for druggability so you aren't just rediscovering "is this a kinase."

Their honest numbers, which the abstract doesn't foreground: at APR@20, only **26%** of cell-type contexts beat a context-free random walk. A published Nature Methods method on your exact task loses to a random walk in most contexts. **That's your framing device:** report against a random-walk and a degree-matched control, not just against random genes.

## 5.6 Three things that will bite you

**TNF is one of the most multifunctional genes in the genome.** Gillis J, Pavlidis P. *PLoS ONE* 2011;6:e17258 showed a single fixed ranking of genes by multifunctionality achieves **mean AUC 0.90 across 10,127 GO groups** — one list, no network, no data. Node degree alone matches sophisticated methods in several settings. Your pipeline will surface TNF near the top. TNF is a genuine IBD target, but you need to be able to say whether you found it for the right reason or because it's the most-annotated gene in the genome. **A degree-matched null is how you answer that.**

**Open Targets' overall score does not rank approved drug targets at the top.** Its top five for IBD are **NOD2, IL10RA, IL10RB, ADAM17, IL10** — all genetics-driven, **none an approved IBD drug target**. So "recover the Open Targets top 100" and "recover the approved targets" are different tasks with different answers. Decide which one you're doing and say so.

**Open Targets' own expression channel is near-useless for IBD drug targets.** For Tier 1 targets: TNF 0.026, ITGA4 0.008, PTGS1 0.009, NR3C1 0.012, JAK2 0.045. **A pure-expression ranking will have poor recall of known targets, and your DE-based ranking may score badly for reasons that are not your method's fault.** Anticipate this rather than letting a judge raise it.

## 5.7 Metrics and controls

**Report:** recall@100 and precision@100 against the gold standard in `data/reference/opentargets_ibd_clinical_precedence.csv`, plus **hits@20**. Secondary: APR@k or mean reciprocal rank. **Report AUPRC, not AUROC** — with roughly 0.1–1.5% positives, AUROC is inflated and misleading.

**Three nulls, not one:**
- uniformly random genes
- **expression-matched** random genes — controls for the fact that highly expressed genes are better studied and more often drug targets, and that single-cell DE is itself biased toward them
- **degree-matched** random genes, if you use any network step

**And one label-blind control.** Shuffle the case/control labels, re-run the whole pipeline, show recall@100 collapses. It is cheap and extremely convincing. PerturBench's lesson is that a model ignoring the biology entirely can still score well on fit metrics — their perturbation-blind baseline scored well on RMSE while performing at **exactly random** on rank metrics.

Report everything for three rankings side by side: **evidence only**, **DE only**, **full pipeline**. If the full pipeline doesn't beat both, say so and show it. An honest negative result presented clearly scores better on the rationale than an unsupported claim, and far better than being caught.

---


# PART 6 — PRACTICAL

## 6.1 Composing the hundred

The rubric rewards three different things, and a single sorted list serves none of them well. This structure serves all three.

| Ranks | Content | Serves |
|---|---|---|
| 1–25 | Strong genetic and clinical evidence, expressed in your focus cells | Hit recovery, ranking quality |
| 26–70 | Model-nominated regulators with moderate supporting evidence | Hit recovery, functional coverage |
| 71–100 | Model-only nominations that pass druggability | Functional coverage, the discovery story |

**Cap any one pathway at eight to ten genes.** A hundred chemokines would be a bad list even if every one were real, because the functional score asks whether you cover IBD biology.

**Axes to cover**, so you can check your spread: TNF signalling · IL-23/Th17 · integrin trafficking · JAK/STAT · IL-1 · OSM/gp130 family · innate sensing and autophagy (NOD2, ATG16L1, LRRK2, CARD9) · epithelial barrier · fibrosis and TGF-β · chemokine recruitment (CCR2, CXCR3, CXCR1/2) · S1P · complement and scavenging · oxidative stress · epigenetic and transcription-factor regulators.

**Direction of effect matters and is cheap to get right.** Loss of function in **IL10, IL10RA, IL10RB, NOD2, XIAP** causes IBD. Those need agonism or restoration, not blockade. A list that implicitly proposes inhibiting IL10RA is wrong in a way a judge will notice immediately.

## 6.2 Genes to exclude

The brief scores "avoiding certain genes" explicitly, and a differential expression baseline returns exactly this junk — so filtering is part of how you beat the baseline.

**Drop outright:** mitochondrial (`MT-`) · ribosomal (`RPL`, `RPS`, `MRPL`, `MRPS`) · `MALAT1`, `NEAT1`, `XIST` · heat-shock (`HSP`) · histones (`H1-`, `H2A`, `H2B`, `H3-`, `H4-`) · cell-cycle (`MKI67`, `TOP2A`, cyclins) · immunoglobulin and T-cell-receptor segments (`IGH`, `IGK`, `IGL`, `TRBV`, `TRAV`) · pseudogenes and uncharacterised loci (`AC`/`AL`/`AP`-prefixed Ensembl-only entries) · lncRNAs without a protein product · the 24 duplicated `-1` suffixed symbols.

**Then restrict to plausible targets:** secreted proteins, cell-surface receptors, enzymes, ion channels, transporters. Keep intracellular transcription factors only where the mouse causal evidence is strong, and **penalise them on modality rather than silently including them** — saying "TWIST1 has the best causal data and the worst tractability, so it sits at rank 80 not rank 5" is exactly the reasoning the rubric asks for.

**Safety pass:** flag DepMap pan-essential genes. Flag CSF1R specifically — it is highly tractable, but it marks the resident macrophage compartment that heritability analysis suggests is protective.

## 6.3 Validate without seeing the leaderboard

You cannot see the hidden list, so build a proxy and hold part of it out.

1. **Assemble a plausible hidden list**: the 45 curated effector genes (in your repo), the 419 colocalisation-nominated genes (in your repo), approved and trial-stage IBD drug targets.
2. **Hold out a third at random.** Tune on the rest; measure recall@100 and ranking quality on the held-out third.
3. **Separately, test retrospective recovery.** Hide targets that entered trials recently — TL1A is the obvious one — and check whether your pipeline surfaces them. That's a much more persuasive result than recovering TNF.
4. **Run the Discovery/Replication split.** Build on Discovery donors, show the ranking holds on Replication. Almost nobody will do this.

## 6.4 Timeline

Hacking runs Saturday 12:00 to Sunday 12:00. Two submissions; best score counts.

| When | What |
|---|---|
| Sat 12:00–15:00 | Subsets and pseudobulk. Evidence files loaded. Gene filter built. |
| Sat 15:00–19:00 | Model fine-tuning starts. Evidence-only ranking assembled. |
| **Sat ~19:00** | **Submission 1 — evidence + DE + filters. Your floor.** |
| Sat 19:00–Sun 08:00 | Perturbation scoring, score fusion, proxy benchmark |
| Sun 08:00–09:00 | Freeze the pipeline |
| Sun 09:00–11:00 | Final ranking, rationale, slides |
| **Sun 11:00** | **Submission 2** |
| Sun 11:30 | Tools down |

The building is not expected to allow overnight hacking, so plan the Saturday-night block remotely and decide before dinner who is working it.

## 6.5 Ask the Helical scientists on Saturday morning

They're on site both days. These answers are worth more than an hour of compute each.

1. Does the hidden list include approved targets, or only ones not yet drugged?
2. Roughly how large is it? Recall@100 against a list of 40 behaves very differently from one of 400.
3. Is ranking quality scored on the whole hundred or weighted to the top?
4. Does "filter for the right targets" mean druggability, or excluding junk genes, or both?
5. Are external databases allowed? (The brief says "how you get there is up to you," so presumably yes — but confirm.)
6. Is the leaderboard score broken down by component, or a single number?

## 6.6 Submission checklist

- [ ] Exactly 100 rows, ranks 1–100, no duplicates, no gaps
- [ ] Ensembl IDs from `var['gene_ids']` — avoids the 24 duplicated symbols
- [ ] No excluded-category genes left in
- [ ] No pathway over ~10 genes
- [ ] Direction of effect sane for every loss-of-function gene
- [ ] Rationale is half a page and covers all five scored elements: data use, model use, ranking logic, gene filtering, one worked example
- [ ] The worked example is **OSM→OSMR, told as a nuance story** — see §6.8, and read it before writing the rationale
- [ ] Both submissions actually uploaded

## 6.7 Paper priority

If someone has one hour, read in this order.

| # | Paper | Why |
|---|---|---|
| 1 | Krzak 2026, *Nat Genet* — IBDverse | Your data. doi:10.1038/s41588-026-02634-7 |
| 2 | Alegbe 2026, *Nature* — cell-type eQTLs | Your genetics layer. doi:10.1038/s41586-026-10627-z |
| 3 | West 2017, *Nat Med* — OSM | The anchor mechanism. doi:10.1038/nm.4307 |
| 4 | Friedrich 2021, *Nat Med* — IL-1 stromal/neutrophil | Reorders your list. doi:10.1038/s41591-021-01520-5 |
| 5 | Koplev 2026, *Nat Immunol* — stromal epigenetics | Ileal, and splits prevention from reversal. doi:10.1038/s41590-026-02617-0 |
| 6 | Smillie 2019, *Cell* — inflammatory fibroblasts | Defines the IAF. doi:10.1016/j.cell.2019.06.029 |
| 7 | Martin 2019, *Cell* — GIMATS | Ileal, draws the circuit. doi:10.1016/j.cell.2019.08.008 |
| 8 | Ahlmann-Eltze 2025, *Nat Methods* | Why your baseline must be strong. doi:10.1038/s41592-025-02772-6 |

Worth twenty minutes: **Joglekar et al. 2026**, bioRxiv — an Immunai × AstraZeneca preprint that ran essentially this task on a harmonised IBD atlas, ranked targets on genetics, network, druggability and safety, and validated two hits in the lab: **PTGIR** in macrophages and **IL6ST** in fibroblasts. Not peer reviewed, and its internal numbers are inconsistent — take the method, not the figures. But if your pipeline doesn't surface TNF, ITGA4, JAK2, IL23 and OSMR, it's broken, and their benchmark list says so too.

## 6.8 Three things that will separate you from the field

### OSM/OSMR has failed in the clinic. Say so.

Everything in Part 2 points at the OSM→OSMR axis: it spans both your focus cell types, your own atlas maps it ligand-to-receptor, OSMR is the only mesenchymal gene among the 45 high-confidence effectors, and the biomarker evidence is phase-3-backed.

**And both drugs failed.**

- **GSK2330811** (anti-OSM), NCT04151225, phase 2 Crohn's — **withdrawn**. The registry entry reads: *"the sponsor internally decided to end the Crohn's disease program due to a potentially narrow therapeutic window. No subjects were enrolled."*
- **Vixarelimab** (anti-OSMRβ), NCT06137183 "Moonglow", phase 2 ulcerative colitis — **terminated for futility.**

This is the best slide in your presentation, not a problem with your list. If your model ranks OSMR in the top ten, that is **correct recapitulation of the transcriptomic literature — and not evidence the drug works.** Judges reward the team that knows the difference between "the data agree" and "the drug works", and almost no one else will.

Keep OSMR in the list — the hidden list is built from genetic, clinical and experimental evidence, and OSMR has all three. Just don't present it as a discovery.

### Your gold standard has a hole exactly where your best hit will be

**TNFSF15/TL1A is invisible to Open Targets' `clinical` datatype**, returns zero interactions in DGIdb, and is classed `Tbio` in Pharos — despite having **three phase 3 IBD programmes running right now**. It is also a top-16 gene in the GWAS Catalog's Crohn's mapped-gene list.

So a benchmark built naively from clinical-precedence data will grade TL1A as a **false positive**. **Hard-code it as a positive control** before you measure anything.

Assume the same hole exists elsewhere. A target that is genetically strong, mechanistically sensible and absent from your gold standard is as likely to be a gap in the gold standard as an error in your ranking — and saying that out loud is more honest than quietly deleting it.

### One repositioning hypothesis worth checking for

**LRRC15** marks a conserved fibrosis-associated fibroblast state (Shyer JA, et al., *PNAS* 2026;123:e2536550123, PMC13214008, from Genentech). That state is at 22.6% in systemic sclerosis and 16.1% in interstitial lung disease, against **0.5% in healthy tissue** — and the authors show **LRRC15 staining in Crohn's ileitis, in areas of active fibrosis near ulceration and fistulae.** It appears independently in Friedrich 2021's inflammatory-fibroblast markers and in a cross-tissue pathological fibroblast cluster.

It is also **druggable today**: three anti-LRRC15 assets are in trials — an antibody-drug conjugate, a radioligand and another ADC — **all in oncology, none in fibrosis or IBD.**

If LRRC15 lands in your top 100 you have a complete repositioning hypothesis with existing clinical-stage assets. Worth explicitly checking whether it is in your fibroblast data. Note the authors do not themselves propose it as an IBD target — that inference would be yours.

## 6.9 Decisions to make before 12:00 Saturday

These are yours, not the organisers'. Each one changes what someone builds, so settle them at breakfast rather than discovering disagreement at midnight.

**Scope**

1. **Are you ranking IBD targets or Crohn's targets?** Your data is Crohn's-only; the hidden list is almost certainly IBD-wide. If IBD, you need external evidence to cover ulcerative colitis, and that should be in the plan from hour one rather than bolted on.
2. **Fibroblasts, macrophages, or both?** The brief names both, but your data supports macrophages far better (§1.3, §2.9). Equal effort is not the obvious split. Deciding to weight macrophages and *saying why* is defensible; drifting into it is not.
3. **What is your unit of analysis — the resident populations, the emergent inflammatory states, or both?** They need different methods (§1.3).

**Method**

4. **Does the foundation model rank a shortlist or the genome?** §4.1 argues strongly for a shortlist. If you go genome-wide, you need the expression-matched null and you should expect most hits not to survive it.
5. **What is your goal state?** Healthy, or CD-uninflamed? They answer different questions — "reverse inflammation" versus "reverse disease". You can run both, but only if you decide now.
6. **Does external evidence enter as a ranking input, a prior, or only as validation?** §3.5 warns against ranking on the evidence you are scored against. Pick one and be able to defend it.
7. **How do you combine channels into one score?** Weighted sum, rank aggregation, or tiered filtering. A weighted sum invites "why those weights?" — have an answer.

**Validation**

8. **What is your proxy gold standard, and what is held out?** Without this you cannot tell whether anything you do helps.
9. **Which nulls do you run?** At minimum expression-matched. Degree-matched too if you use a network step.
10. **Discovery/Replication split — yes or no?** It is nearly free and almost nobody will do it.

**Logistics**

11. **Who holds the Helical MCP session?** All model work funnels through one authenticated session. That person is the bottleneck; everything that does not need the models should be parallelised away from them.
12. **Who works the Saturday night block, and from where?** The building is not expected to permit overnight hacking.
13. **What is the submission-1 cutoff, and who presses send?** Set a wall-clock time, not a condition. "When the evidence list is ready" becomes 23:00.
14. **Who writes the rationale?** It is 25 points, it takes longer than people expect, and it cannot be written by the person debugging the GPU job at 11:00 Sunday.
