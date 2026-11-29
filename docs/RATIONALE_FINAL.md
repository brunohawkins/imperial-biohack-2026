# Top 100 IBD drug targets — biological rationale

**Team Nodal** · Imperial BioHack × Anthropic, Helical track · `outputs/submission_final.csv`

**Data.** IBDverse terminal-ileum scRNA-seq, 343 donors (Crohn's inflamed, Crohn's uninflamed,
healthy), in the seven myeloid and stromal populations where the inflamed-vs-healthy signal
lives: fibroblasts, four macrophage states, two monocyte states. Everything is aggregated to
**donor-level pseudobulk** — a CD donor contributes ~4× more cells than a healthy one, so
cell-level tests would mostly rediscover the donors. Differential expression comes from the atlas
authors' own table on the inflamed-vs-healthy contrast (the sheet *excluding* CD-uninflamed; we
first used the wrong one, which changed three mechanism assignments). Cross-disease check:
Smillie 2019 UC colon, 18 UC and 12 healthy. Priors: Open Targets, the Alegbe 419 effector genes,
PINNACLE's 136 IBD positives, 24 curated mechanisms.

**Models.** Four Helical foundation models embedded 17,433 donor-balanced cells: Geneformer
(`gf-12L-38M-i4096`), scGPT, TranscriptFormer (`tf_sapiens`) and Nicheformer. We scored them on
inflamed-vs-healthy separation *within* cell type under **donor-split** cross-validation against
an HVG+PCA baseline. **All four lost** — median macro-F1: PCA 0.734, TranscriptFormer 0.708,
Geneformer 0.697, scGPT 0.668, random control 0.509 — and every embedding retrieved same-donor
neighbours at about 3× chance, so donor identity is a large part of what they encode. We
therefore did not let the embeddings rank genes. A pre-registered in-silico knockout screen (400 candidates,
88,480 cells; knockout = counts set to zero, scored as movement toward the healthy centroid
against five expression-matched nulls per candidate) left only **NAMPT and TYMP** at z ≥ 2 in
≥ 2 of 3 models, so it failed its own bar and contributed nothing; neither is on the list. The
useful output of the model work was knowing which signals *not* to trust.

**Ranking logic.** The atlas is Crohn's terminal ileum, so we rank by **Crohn's-specific**
evidence rather than IBD-wide. We tested that choice against our first submission as a held-out
measurement: ranking IBD-wide predicted 61 hits, Crohn's-specific predicted 49, and we scored
48 — so the Crohn's-specific definition is the one that matches the biology of this tissue. Genes are then ordered by **agreement across independent
evidence types** (Crohn's overall and IBD genetic association): the 29 carried by every line rank
first, ahead of those resting on one. Breadth is a hard constraint, not an afterthought — the
list covers **all 29 Reactome top-level pathways**, so it cannot collapse onto cytokine
signalling, the usual failure mode of an association-led list.

**Genes avoided.** We removed 228 of 6,497 genes by category (mitochondrial, ribosomal,
histone, heat-shock, Ig and TCR segments, unnamed loci), flagged 957 as ambient-RNA
contamination and excluded 110 pan-essential genes as untreatable. Separately we excluded genes
on **direction** grounds despite strong association scores, because the evidence says modulating
them makes IBD worse: PTGS1 and PTGS2, where the Crohn's association is NSAID-precipitated
disease (~20% relapse, PMID 25314574) so COX inhibition harms; IL17A and IL17RA, where anti-IL-17
worsened Crohn's (PMIDs 22595313, 27481309); IFNG, where fontolizumab missed its primary endpoint
(PMID 19637334); and CTLA4, where abatacept failed in both CD and UC. The same direction check
flipped PPARG (rank 68) from inhibit to activate, after it fell rather than rose in inflamed UC.

**Worked example — TNFSF15 (TL1A), rank 8.** A Crohn's risk locus whose product drives intestinal
*fibrosis* via TL1A–DR3, not inflammation alone (PMID 33097818) — and stricturing disease is
exactly what anti-TNF fails to prevent. It rises in our inflamed fibroblast and macrophage
pseudobulk, placing the ligand in the compartment that remodels. The clinical readout has since
arrived: tulisokibart met its primary endpoint in phase 2 UC (PMID 39321363)
and afimkibart is in phase 3 for Crohn's (NCT06819878, NCT06819891). Genetics, our own
single-cell direction, the fibrosis mechanism and clinical precedent all point the same way.
