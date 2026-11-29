# Lane D verification

Script: `src/fable/lane_d_verify.py` (run: `uv run --no-project --with pandas python src/fable/lane_d_verify.py`).
Raw API responses: `outputs/fable/api/{chembl,ctgov,crossref}/`.

**Drug->target source.** Mode = `chembl`. Distinct drug strings by source actually used: {'opentargets(ChEMBL-derived)': 140, 'chembl_rest': 22}.
The ChEMBL REST API (`www.ebi.ac.uk/chembl/api/data`) was intermittently returning HTTP 500; any drug whose ChEMBL
REST calls still failed after retries (or after 3 consecutive failing drugs, which opens a circuit breaker) was resolved via the Open Targets Platform GraphQL API instead
(`drug(chemblId)` → `mechanismsOfAction`, `maximumClinicalStage`; ChEMBL-derived, keyed by ChEMBL IDs). Every
row also carries an independent Open Targets cross-check (`ot_status`, `ot_target_genes`).

## 1. Drug -> target (amass_ibd_trial_targets.csv, 159 rows)

`final_status` = best verdict across ChEMBL REST and the OT ChEMBL-derived record. `yes_alias` = claimed gene is a
previous/alias HGNC symbol of a ChEMBL target gene. `not_found` = no molecule, or molecule with no mechanism record.

| final_status | all rows | source=knowledge | source=amass_trialcore |
|---|---|---|---|
| yes | 75 | 21 | 54 |
| yes_alias | 1 | 0 | 1 |
| mismatch | 1 | 0 | 1 |
| not_found | 81 | 2 | 79 |
| n/a_multiple | 1 | 0 | 1 |

Distinct drug strings: 129. Of the not_found rows, 35 have a ChEMBL molecule but no mechanism record, 46 have no ChEMBL molecule at all.

### Mismatches (amass)

| row | gene | drug | source | ChEMBL id | ChEMBL genes | MoA | note |
|---|---|---|---|---|---|---|---|
| 3 | CD40 | ravagalimab (ABBV-323) | amass_trialcore | CHEMBL4298212 | CD40LG | CD40 ligand antagonist | ChEMBL annotates CD40LG ('CD40 ligand antagonist'), but the sponsor/publications describe ravagalimab as an anti-CD40 antagonist mAb (Adv Ther 2026, doi:10.1007/s12325-026-03517-3); the CSV's CD40 is probably right and the ChEMBL mechanism looks mis-annotated. |

Per-source verdicts: primary=not_found=84, yes=72, mismatch=1, yes_alias=1, n/a_multiple=1; OT cross-check=not_found=81, yes=75, mismatch=1, yes_alias=1, n/a_multiple=1; rows where they differ: 3

| row | gene | drug | primary status / genes (source) | OT status / genes |
|---|---|---|---|---|
| 10 | CYSLTR1 | montelukast | not_found /  (chembl_rest) | yes / CYSLTR1 |
| 19 | HMGCR | rosuvastatin | not_found /  (chembl_rest) | yes / HMGCR |
| 20 | HMGCR | atorvastatin | not_found /  (chembl_rest) | yes / HMGCR |

(ChEMBL REST returned an empty mechanism list (HTTP 200) for these during the outage; OT's ChEMBL-derived
record has the mechanism, so the REST response is treated as unreliable.)

### Matched only via HGNC previous/alias symbol (amass)

| row | gene | drug | ChEMBL genes | note |
|---|---|---|---|---|
| 34 | IL1RL2 | spesolimab | IL1RAP|IL36R | IL1RL2 is the previous HGNC symbol of IL36R; claim is correct. |

### Not found (amass)

| row | gene | drug | source | names tried | ChEMBL id (molecule found, no mechanism) |
|---|---|---|---|---|---|
| 1 | CCR9 | AZD7798 | amass_trialcore | AZD7798 |  |
| 2 | CD19 | ICG318 (BCMA-CD19 CAR-T) | amass_trialcore | ICG318 |  |
| 7 | CXCL1 | eltrekibart (LY3041658) | amass_trialcore | eltrekibart|LY3041658 | CHEMBL5314628 |
| 9 | CXCL8 | eltrekibart (LY3041658) | amass_trialcore | eltrekibart|LY3041658 | CHEMBL5314628 |
| 12 | EGLN1 | ISM5411 | amass_trialcore | ISM5411 |  |
| 13 | EGLN1 | GB004 | amass_trialcore | GB004 |  |
| 14 | EGLN2 | ISM5411 | amass_trialcore | ISM5411 |  |
| 24 | IL10RA | AMT-101 (oral IL-10 fusion) | amass_trialcore | AMT-101 | CHEMBL5314977 |
| 25 | IL10RA | PF-06687234 (F8-IL10) | amass_trialcore | PF-06687234 |  |
| 31 | IL17RB | SM17 | amass_trialcore | SM17 |  |
| 35 | IL22RA1 | efmarodocokin alfa (UTTR1147A IL-22Fc) | amass_trialcore | efmarodocokin alfa | CHEMBL4650250 |
| 39 | IL23A | JNJ-78934804 (guselkumab+golimumab co-formulation) | amass_trialcore | JNJ-78934804 |  |
| 41 | IL23A | SPY003 | amass_trialcore | SPY003 |  |
| 42 | IL23A | picankibart (IBI112) | amass_trialcore | picankibart|IBI112 | CHEMBL5314763 |
| 43 | IL23R | icotrokinra (JNJ-77242113) | amass_trialcore | icotrokinra|JNJ-77242113 | CHEMBL6068124 |
| 44 | IL23R | JNJ-67864238 (PTG-200) | amass_trialcore | JNJ-67864238|PTG-200 |  |
| 45 | IL2RA | efavaleukin alfa | amass_trialcore | efavaleukin alfa | CHEMBL4298204 |
| 46 | IL2RA | rezpegaldesleukin (LY3471851) | amass_trialcore | rezpegaldesleukin|LY3471851 | CHEMBL5095458 |
| 48 | IL6 | olamkicept (sgp130Fc) | knowledge | olamkicept|sgp130Fc |  |
| 50 | IL7R | lusvertikimab (OSE-127) | amass_trialcore | lusvertikimab|OSE-127 | CHEMBL4650498 |
| 53 | ITGA4 | MORF-057 | amass_trialcore | MORF-057 |  |
| 54 | ITGA4 | PN-943 (oral a4b7 peptide) | amass_trialcore | PN-943 |  |
| 55 | ITGA4 | emvistegrast (GS-1427) | amass_trialcore | emvistegrast|GS-1427 |  |
| 56 | ITGA4 | SPY001 | amass_trialcore | SPY001 |  |
| 59 | ITGB7 | MORF-057 | amass_trialcore | MORF-057 |  |
| 60 | ITGB7 | PN-943 (oral a4b7 peptide) | amass_trialcore | PN-943 |  |
| 61 | ITGB7 | emvistegrast (GS-1427) | amass_trialcore | emvistegrast|GS-1427 |  |
| 62 | ITGB7 | SPY001 | amass_trialcore | SPY001 |  |
| 66 | JAK1 | ivarmacitinib (SHR0302) | amass_trialcore | ivarmacitinib|SHR0302 | CHEMBL5095398 |
| 70 | JAK1 | TLL018 | amass_trialcore | TLL018 |  |
| 75 | JAK3 | OST-122 | amass_trialcore | OST-122 |  |
| 76 | JAK3 | ZL-82 | amass_trialcore | ZL-82 |  |
| 77 | KLRK1 | tesnatilimab (JNJ-64304500) | amass_trialcore | tesnatilimab|JNJ-64304500 | CHEMBL4594564 |
| 78 | KLRK1 | NNC0142-0002 (anti-NKG2D Novo) | knowledge | NNC0142-0002 |  |
| 79 | LAG3 | GSK2831781 | amass_trialcore | GSK2831781 |  |
| 80 | LANCL2 | omilancor (BT-11) | amass_trialcore | omilancor|BT-11 | CHEMBL4788758 |
| 81 | LTA4H | LYS006 | amass_trialcore | LYS006 | CHEMBL4852381 |
| 84 | MC1R | PL8177 | amass_trialcore | PL8177 | CHEMBL3977876 |
| 86 | NLRP3 | usnoflast (ZYIL1) | amass_trialcore | usnoflast | CHEMBL5314548 |
| 87 | NLRX1 | NX-13 | amass_trialcore | NX-13 |  |
| 88 | NR1H4 | LY4395089 | amass_trialcore | LY4395089 |  |
| 89 | NR3C1 | ABBV-154 | amass_trialcore | ABBV-154 | CHEMBL5314652 |
| 91 | OSM | GSK2330811 | amass_trialcore | GSK2330811 | CHEMBL6068608 |
| 93 | PDCD1 | rosnilimab | amass_trialcore | rosnilimab | CHEMBL5095287 |
| 94 | PDE4B | mufemilast (Hemay005) | amass_trialcore | mufemilast|Hemay005 | CHEMBL5095240 |
| 95 | PDE4B | PALI-2108 | amass_trialcore | PALI-2108 |  |
| 96 | PDE4B | orismilast | amass_trialcore | orismilast | CHEMBL3654384 |
| 98 | PDE4D | mufemilast (Hemay005) | amass_trialcore | mufemilast|Hemay005 | CHEMBL5095240 |
| 99 | PDE4D | PALI-2108 | amass_trialcore | PALI-2108 |  |
| 100 | PDE4D | orismilast | amass_trialcore | orismilast | CHEMBL3654384 |
| 102 | PELI1 | BBT-401 | amass_trialcore | BBT-401 |  |
| 105 | RIPK1 | ABBV-668 | amass_trialcore | ABBV-668 |  |
| 106 | RIPK1 | eclitasertib (SAR443122) | amass_trialcore | eclitasertib|SAR443122 | CHEMBL4861471 |
| 107 | RIPK2 | BI 706321 | amass_trialcore | BI 706321 |  |
| 108 | RIPK2 | OD-07656 | amass_trialcore | OD-07656 |  |
| 109 | ROCK1 | RXC008 | amass_trialcore | RXC008 |  |
| 110 | ROCK2 | RXC008 | amass_trialcore | RXC008 |  |
| 115 | S1PR1 | tamuzimod (VTX002) | amass_trialcore | tamuzimod|VTX002 | CHEMBL5314488 |
| 116 | S1PR1 | icanbelimod (CBP-307) | amass_trialcore | icanbelimod|CBP-307 | CHEMBL4097139 |
| 117 | S1PR1 | LC51-0255 | amass_trialcore | LC51-0255 |  |
| 122 | SELPLG | ALTB-268 | amass_trialcore | ALTB-268 |  |
| 126 | STAT3 | nifuroxazide | amass_trialcore | nifuroxazide | CHEMBL244888 |
| 128 | TGFBR1 | ontunisertib (AGMB-129) | amass_trialcore | ontunisertib|AGMB-129 |  |
| 134 | TNF | JNJ-78934804 (guselkumab+golimumab co-formulation) | amass_trialcore | JNJ-78934804 |  |
| 135 | TNF | brivekimig (SAR443765) | amass_trialcore | brivekimig|SAR443765 | CHEMBL6068097 |
| 136 | TNF | balinatunfib (SAR441566) | amass_trialcore | balinatunfib|SAR441566 | CHEMBL6068043 |
| 137 | TNF | ABBV-154 | amass_trialcore | ABBV-154 | CHEMBL5314652 |
| 138 | TNFRSF17 | ICG318 (BCMA-CD19 CAR-T) | amass_trialcore | ICG318 |  |
| 139 | TNFRSF25 | SL-325 | amass_trialcore | SL-325 |  |
| 141 | TNFSF15 | tulisokibart (MK-7240/PRA023) | amass_trialcore | tulisokibart|MK-7240|PRA023 | CHEMBL5095370 |
| 142 | TNFSF15 | afimkibart (RVT-3101/PF-06480605/RO7790121) | amass_trialcore | afimkibart|RVT-3101|PF-06480605|RO7790121 | CHEMBL6068198 |
| 143 | TNFSF15 | duvakitug (TEV-48574/SAR447189) | amass_trialcore | duvakitug|TEV-48574|SAR447189 | CHEMBL5314733 |
| 144 | TNFSF15 | SPY002 | amass_trialcore | SPY002 |  |
| 145 | TNFSF15 | BCD-261 (anti-TL1A Biocad) | amass_trialcore | BCD-261 |  |
| 146 | TNFSF15 | XmAb942 | amass_trialcore | XmAb942 |  |
| 147 | TNFSF15 | ABS-101 | amass_trialcore | ABS-101 |  |
| 148 | TNFSF4 | brivekimig (SAR443765) | amass_trialcore | brivekimig|SAR443765 | CHEMBL6068097 |
| 149 | TNFSF8 | MK-8690 | amass_trialcore | MK-8690 |  |
| 152 | TYK2 | zasocitinib (TAK-279) | amass_trialcore | zasocitinib|TAK-279 | CHEMBL5314423 |
| 153 | TYK2 | VTX958 | amass_trialcore | VTX958 | CHEMBL6068046 |
| 156 | TYK2 | TLL018 | amass_trialcore | TLL018 |  |

## 1b. Drug -> target (ibd_clinical_targets_curated.csv, 34 rows)

Row-level: yes=19, partial=4, mismatch=0, not_found=11

Drug-level (55 gene-drug pairs): yes=37, yes_alias=1, mismatch=0, not_found=17

| row | gene | drug token | status | ChEMBL id | ChEMBL genes |
|---|---|---|---|---|---|
| 0 | TNF | balinatunfib (ph2) | not_found | CHEMBL6068043 |  |
| 5 | JAK1 | ivarmacitinib (ph2) | not_found | CHEMBL5095398 |  |
| 11 | NR3C1 | ABBV-154 payload | not_found | CHEMBL5314652 |  |
| 13 | TNFSF15 | tulisokibart | not_found | CHEMBL5095370 |  |
| 13 | TNFSF15 | duvakitug | not_found | CHEMBL5314733 |  |
| 13 | TNFSF15 | afimkibart (anti-TL1A) | not_found | CHEMBL6068198 |  |
| 14 | TYK2 | zasocitinib (TAK-279) | not_found | CHEMBL5314423 |  |
| 15 | IL1RL2 | spesolimab (IL-36R) | yes_alias | CHEMBL4297911 | IL1RAP|IL36R |
| 19 | TNFRSF25 | SL-325 (DR3 antagonist) | not_found |  |  |
| 20 | OSM | GSK2330811 (anti-OSM; target unverified in Amass) | not_found | CHEMBL6068608 |  |
| 21 | IL22 | UTTR1147A (IL-22 Fc agonist; agonist not inhibitor) | not_found | CHEMBL4650250 |  |
| 22 | TGFBR1 | AGMB-129 (gut-restricted ALK5 inhibitor; fibrostenosis) | not_found |  |  |
| 23 | LANCL2 | omilancor (BT-11) | not_found | CHEMBL4788758 |  |
| 24 | TNFSF4 | brivekimig (TNF/OX40L bispecific) | not_found | CHEMBL6068097 |  |
| 25 | IL23R | icotrokinra (oral IL-23R peptide) | not_found | CHEMBL6068124 |  |
| 26 | IL6ST | olamkicept (sgp130Fc) | not_found |  |  |
| 30 | TREM1 | CEL383 | not_found |  |  |
| 33 | IL7R | lusvertikimab (UC) | not_found | CHEMBL4650498 |  |

## 2. ClinicalTrials.gov (example_nct)

- rows with an example id: 136; NCT ids queried: 128 (distinct 96); non-NCT registry ids skipped: 8
- found in registry: 128; not found: 0
- phase consistent (registry phase <= CSV max_phase): 128; inconsistent: 0; registry phase NA: 0
- phase exactly equal: 110
- condition is IBD: 128; not IBD: 0
- drug among interventions: 124; not among interventions: 4 (of which drug named in title: 4)
- fully matched (found & phase consistent & IBD & drug in interventions): 124

### Trial failures

| row | gene | drug | NCT | CSV phase | registry phases | IBD | drug in interventions | interventions | conditions |
|---|---|---|---|---|---|---|---|---|---|
| 86 | NLRP3 | usnoflast (ZYIL1) | NCT06398808 | 2.0 | PHASE2 | True | False | Arm1|Arm 2 | Ulcerative Colitis |
| 109 | ROCK1 | RXC008 | NCT07832435 | 2.0 | PHASE2 | True | False | High Dose|Low Dose|Placebo | Strictures Due to Crohn's Disease |
| 110 | ROCK2 | RXC008 | NCT07832435 | 2.0 | PHASE2 | True | False | High Dose|Low Dose|Placebo | Strictures Due to Crohn's Disease |
| 145 | TNFSF15 | BCD-261 (anti-TL1A Biocad) | NCT07078994 | 2.0 | PHASE2 | True | False | anti-TL1A monoclonal antibody, low dose|anti-TL1A monoclonal antibody, medium dose|anti-TL1A monoclonal antibody, high d | Crohn's Disease (CD) |

## 3. Crossref DOIs

- DOI occurrences: 24 (distinct 21); resolve in Crossref: 24; citation ok: 24; failed: 0

| doc:line | DOI | cited | Crossref first author / year / journal | title | score | problem |
|---|---|---|---|---|---|---|
| WORKFLOW_PLAN_v3.md:59 | 10.1038/s41467-021-25960-2 | Squair 2021 *Nat Commun* | Squair / 2021 / Nature Communications | Confronting false discoveries in single-cell differential expression | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:59 | 10.1186/s13059-014-0550-8 | Love 2014 *Genome Biol* | Love / 2014 / Genome Biology | Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2 | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:59 | 10.1093/bioinformatics/btad547 | Muzellec 2023 *Bioinformatics* | Muzellec / 2023 / Bioinformatics | PyDESeq2: a python package for bulk RNA-seq differential expression analysis | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:60 | 10.1038/s41588-026-02634-7 | Krzak 2026 *Nat Genet* | Krzak / 2026 / Nature Genetics | Single-cell RNA sequencing of terminal ileal biopsies identifies signatures of Crohn’s dis | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:60 | 10.1038/s41588-022-01167-z | scDRS: Zhang 2022 *Nat Genet* | Zhang / 2022 / Nature Genetics | Polygenic enrichment distinguishes disease associations of individual cells in single-cell | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:61 | 10.1038/s41587-021-01033-z | Milo: Dann 2022 *Nat Biotechnol* | Dann / 2021|2022 / Nature Biotechnology | Differential abundance testing on single-cell data using k-nearest neighbor graphs | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:62 | 10.15252/msb.20209923 | OmniPath: Türei 2021 *Mol Syst Biol* | Türei / 2021 / Molecular Systems Biology | Integrated intra‐ and intercellular signaling knowledge for multicellular omics analysis | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:62 | 10.1038/s41467-022-30755-0 | LIANA: Dimitrov 2022 *Nat Commun* | Dimitrov / 2022 / Nature Communications | Comparison of methods and resources for cell-cell communication inference from single-cell | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:62 | 10.1038/nm.4307 | OSM: West 2017 *Nat Med* | West / 2017 / Nature Medicine | Oncostatin M drives intestinal inflammation and predicts response to tumor necrosis factor | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:64 | 10.1093/gigascience/giaa151 | SoupX: Young & Behjati 2020 *GigaScience* | Young / 2020 / GigaScience | SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:65 | 10.1038/s41586-023-06139-9 | Geneformer: Theodoris 2023 *Nature* | Theodoris / 2023 / Nature | Transfer learning enables predictions in network biology | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:65 | 10.1038/s41596-026-01364-8 | protocol Nat Protoc 2026 | Zhang / 2026 / Nature Protocols | Discovery of candidate therapeutic targets with Geneformer | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:66 | 10.1038/s41592-024-02201-0 | scGPT: Cui 2024 *Nat Methods* | Cui / 2024 / Nature Methods | scGPT: toward building a foundation model for single-cell multi-omics using generative AI | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:70 | 10.1038/s41586-024-07316-0 | §9). Genetic support doubles success rates: Minikel 2024 *Nature* | Minikel / 2024 / Nature | Refining the impact of genetic evidence on clinical success | 1.0 | OK  |
| WORKFLOW_PLAN_v3.md:70 | 10.1038/ng.3314 | Nelson 2015 *Nat Genet* | Nelson / 2015 / Nature Genetics | The support of human genetic evidence for approved drug indications | 1.0 | OK  |
| LITERATURE.md:11 | 10.1038/s41588-026-02634-7 | Krzak et al., *Nat Genet* 2026 | Krzak / 2026 / Nature Genetics | Single-cell RNA sequencing of terminal ileal biopsies identifies signatures of Crohn’s dis | 1.0 | OK  |
| LITERATURE.md:12 | 10.1038/nm.4307 | West et al., *Nat Med* 2017 | West / 2017 / Nature Medicine | Oncostatin M drives intestinal inflammation and predicts response to tumor necrosis factor | 1.0 | OK  |
| LITERATURE.md:13 | 10.1038/s41591-021-01520-5 | Friedrich et al., *Nat Med* 2021 | Friedrich / 2021 / Nature Medicine | IL-1-driven stromal–neutrophil interactions define a subset of patients with inflammatory  | 1.0 | OK  |
| LITERATURE.md:14 | 10.1172/JCI179472 | Zhang et al., *JCI* 2024 | Zhang / 2024 / Journal of Clinical Investigation | TWIST1+FAP+ fibroblasts in the pathogenesis of intestinal fibrosis in Crohn’s disease | 1.0 | OK  |
| LITERATURE.md:15 | 10.1172/jci.insight.198895 | Li et al., *JCI Insight* 2026 | Li / 2026 / JCI Insight | IL11+ fibroblasts are implicated in nonresponse to anti–TNF-α via fibrosis in inflammatory | 1.0 | OK  |
| LITERATURE.md:18 | 10.1016/j.immuni.2023.01.002 | Kong et al., *Immunity* 2023 | Kong / 2023 / Immunity | The landscape of immune dysregulation in Crohn’s disease revealed through single-cell tran | 1.0 | OK  |
| LITERATURE.md:19 | 10.1038/s41586-024-07571-1 | Oliver et al., *Nature* 2024 | Oliver / 2024 / Nature | Single-cell integration reveals metaplasia in inflammatory gut diseases | 1.0 | OK  |
| LITERATURE.md:20 | 10.7554/eLife.91792 | Zheng et al., *eLife* 2026 | Zheng / 2026 / eLife | Concerted changes in the pediatric single-cell intestinal ecosystem before and after anti- | 1.0 | OK  |
| LITERATURE.md:21 | 10.1038/s41596-026-01364-8 | Zhang, Venkatesh, Theodoris, *Nat Protoc* 2026 | Zhang / 2026 / Nature Protocols | Discovery of candidate therapeutic targets with Geneformer | 1.0 | OK  |
