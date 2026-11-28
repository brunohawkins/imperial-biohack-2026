# Literature and external data log (Amass BiomedCore / TrialCore / DrugCore, Open Targets)

## Priors pulled (data/priors/)
- `opentargets_{crohn,ibd,uc}.csv`: Open Targets Platform release 26.09 associations (MONDO_0005011 Crohn disease, MONDO_0005265 IBD, MONDO_0005101 UC), overall plus per-datatype scores (genetic_association, clinical [= known drugs], literature, animal_model, rna_expression, somatic_mutation, genetic_literature). About 8.7k targets for IBD.
- `ibd_clinical_targets_curated.csv`: approved and pipeline IBD drug targets. The Phase 2/3 Crohn's trials since 2018 came from Amass TrialCore (`raw/trials_CD_ph23_2018.json`). Rows marked `curated` are from domain knowledge and not yet verified in Amass.
- `ibdverse_paper_effector_genes.txt`: the 45 GWAS effector genes in the organiser paper's Fig. 4.

## Key papers (for rationale and orthogonal validation)
| Topic | Paper | Use |
|---|---|---|
| Organiser dataset | Krzak et al., *Nat Genet* 2026, doi:10.1038/s41588-026-02634-7 | ITGA4+ macrophage JAK–STAT; S-LDSC enrichment in S100A8/9+ and SOD2+ monocytes and CXCL9/10+ macrophages; OSM→OSMR |
| OSM axis | West et al., *Nat Med* 2017, doi:10.1038/nm.4307 | OSM drives inflammation; OSMR is on stromal cells; predicts anti-TNF failure |
| IL-1 / stromal–neutrophil | Friedrich et al., *Nat Med* 2021, doi:10.1038/s41591-021-01520-5 | IL-1R-dependent inflammatory fibroblasts in non-responders |
| Fibrosis | Zhang et al., *JCI* 2024, doi:10.1172/JCI179472 | TWIST1+FAP+ fibroblasts induced by CXCL9+ macrophages via IL-1β/TGF-β |
| IL11+ fibroblasts | Li et al., *JCI Insight* 2026, doi:10.1172/jci.insight.198895 | IL11+ fibroblasts and anti-TNF non-response |
| TREM1 | Grant et al., ECCO 2023 (DOP02); Gaujoux et al., *Gut* 2018 | TREM1+ inflammatory monocytes; anti-TNF non-response (TREM1, CCR2–CCL7) |
| TWEAK | Matellan et al., *JCC* 2026 | TNFSF12/TNFRSF12A fibroblast–monocyte crosstalk; NIK (MAP3K14) |
| CD scRNA-seq | Kong et al., *Immunity* 2023, doi:10.1016/j.immuni.2023.01.002 | 720k cells, ileum and colon, 71 donors. **Orthogonal validation dataset** |
| Integrated gut atlas | Oliver et al., *Nature* 2024, doi:10.1038/s41586-024-07571-1 | 1.6M cells (gutcellatlas.org) |
| Paediatric CD | Zheng et al., *eLife* 2026, doi:10.7554/eLife.91792 | Treatment-naive TI biopsies, anti-TNF |
| Geneformer targets | Zhang, Venkatesh, Theodoris, *Nat Protoc* 2026, doi:10.1038/s41596-026-01364-8; Theodoris et al., *Nature* 2023 | Protocol for in-silico perturbation target discovery |
| FM caveat | Yan et al., *BMC Genomics* 2026 | Foundation models gain little on perturbation prediction. **Ensemble FM output with genetics; don't rely on it alone** |
| Genetics → success | Minikel et al., *Nature* 2024; Nelson et al., *Nat Genet* 2015 | Genetic support raises the probability of success about 2.6× |
| Safety filter | Razuvayevskaya et al., *Nat Genet* 2024 | Trials stop for safety more often when the target is LoF-constrained and broadly expressed. **Basis for the "avoid" penalty** |
| Genetic priority score | Duffy et al., *Nat Genet* 2024 | GPS for 19k genes × 399 indications |

## Genes to avoid or down-weight (for rationale)
- Targets whose blockade worsened CD in trials: IL17A, IL17RA (secukinumab, brodalumab). IFNG (fontolizumab) and CTLA4 (abatacept) were ineffective.
- Housekeeping genes, ribosomal (RPL/RPS) and mitochondrial (MT-) genes, and ambient epithelial/plasma genes (DEFA5/6, REG1A/3A, IGKC/IGH*).
- Highly constrained, ubiquitously expressed genes (safety).
- Sex-chromosome genes (XIST, RPS4Y1) and batch-driven genes.
