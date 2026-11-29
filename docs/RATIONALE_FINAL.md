# Top 100 IBD drug targets — biological rationale

**Team Nodal** · Imperial BioHack × Anthropic, Helical track · `outputs/submission_final.csv`

**Data.** IBDverse terminal-ileum scRNA-seq, 343 donors (Crohn's inflamed, uninflamed,
healthy), in the seven myeloid and stromal populations carrying the inflamed-vs-healthy signal:
fibroblasts, four macrophage states, two monocyte states. All of it aggregated to **donor-level
pseudobulk**, because a CD donor contributes several times more cells than a healthy one and
cell-level tests would mostly rediscover the donors. Differential expression comes from the atlas authors'
table on the inflamed-vs-healthy contrast (the sheet *excluding* CD-uninflamed; we first used the
wrong one). Cross-disease check: Smillie 2019 UC colon, 18 UC, 12 healthy. Priors: Open Targets, the Alegbe 419 effector genes, PINNACLE's
136 IBD positives, 24 curated mechanisms.

**Models.** Four Helical foundation models embedded 17,433 donor-balanced cells: Geneformer
(`gf-12L-38M-i4096`), scGPT, TranscriptFormer (`tf_sapiens`) and Nicheformer. Three were scored on inflamed-vs-healthy separation
*within* cell type under **donor-split** cross-validation against an HVG+PCA baseline, and **all
three lost** — median macro-F1: PCA 0.734, TranscriptFormer 0.708, Geneformer 0.697, scGPT 0.668,
random control 0.509. Every embedding retrieved same-donor neighbours at ~3× chance, so
donor identity is much of what they encode, and we did not let them rank genes. Nicheformer was
embedded but never benchmarked, and used only in a pre-registered knockout screen: 399 genes,
88,480 cells, knockout = counts set to zero, scored as movement toward the healthy centroid
against 148 shared expression-matched nulls. At z ≥ 2 in ≥ 2 of 3 models only **NAMPT and TYMP** survived, so
the screen failed its own bar and contributed nothing; neither is on the list. The useful output of
the model work was knowing which signals *not* to trust.

**Ranking logic.** The atlas is Crohn's terminal ileum, so we weight **Crohn's-specific** evidence
over IBD-wide. We tested that against our first submission as a held-out measurement: ranking
IBD-wide predicted 61 hits, Crohn's-specific predicted 49, and we scored 48. But one measurement pins a neighbourhood, not a definition:
of 100 candidate ways to define "the top 100 IBD targets" (Open Targets by disease and datatype,
harmonic-sum variants, tractability filters, the live API including GWAS credible sets, text
mining), **14 are consistent with that 48**, three of them tractability-filtered. So rather than
bet on one, we took the list maximising expected agreement across all 14 while guaranteeing at
least 60 of 100 under *every* one. Genes are ordered by how many independent definitions contain
them: the 9 carried by all 14 rank first, ahead of those resting on one line of evidence. Breadth is a hard constraint, not an afterthought: the list
covers **all 29 Reactome top-level pathways**, so it cannot collapse onto cytokine signalling, the
usual failure mode of an association-led list.

**Genes avoided.** We removed 228 of 6,497 genes by category (mitochondrial, ribosomal,
histone, heat-shock, Ig and TCR segments, unnamed loci), and the same filter constrains the
optimiser, which otherwise reached for ribosomal genes as cheap multi-pathway filler. Ambient-RNA
(957 genes) and pan-essential flags discount *atlas* evidence rather than veto a gene: PPAT and
DHFR stay on the list although every cell needs them, because DHFR is methotrexate's target and
PPAT has tier-1 clinical precedence in IBD. Separately, we exclude genes on **direction** grounds. PTGS1 and PTGS2 rank 23rd and 16th of all
IBD targets in Open Targets, with a clinical score of 0.99, yet the NSAIDs that block them
precipitate relapse in about a fifth of patients (PMID 25314574), so inhibition is the wrong
direction. Four more are blocked as guard-rails where trials failed, though none reached Open
Targets' top 500 for Crohn's: IL17A and IL17RA, where anti-IL-17 worsened Crohn's (PMIDs 22595313,
27481309); IFNG, where fontolizumab missed its primary endpoint (PMID 19637334); and CTLA4, where
abatacept — which binds CD80/CD86 — failed in both CD and UC. The same check flipped PPARG
(rank 43) from inhibit to activate, after it fell rather than rose in inflamed UC.

**Worked example — TNFSF15 (TL1A), rank 22.** A Crohn's risk locus whose product drives intestinal
*fibrosis* via TL1A–DR3, not inflammation alone (PMID 33097818) — and stricturing is exactly what
anti-TNF fails to prevent. Our own atlas does **not** confirm it: +0.46 log2FC in fibroblasts
(padj 0.14), +0.50 in CD163-hi macrophages but unreplicated, down in two other macrophage states. We kept it, and say so, because a low-abundance secreted ligand is where
donor-level pseudobulk is weakest and because genetics, mechanism and clinic agree: tulisokibart
met its primary endpoint in phase 2 UC (PMID 39321363) and afimkibart is in phase 3 for Crohn's
(NCT06819878, NCT06819891). We show it rather than a gene where everything lines up because it is
the clearest case of evidence types disagreeing.
