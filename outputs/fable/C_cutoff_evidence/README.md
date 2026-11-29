# Lane C: Amass evidence for genes near the Open Targets cutoff

Script: `src/fable/lane_c_cutoff_evidence.py`
(`uv run --no-project --with pandas python src/fable/lane_c_cutoff_evidence.py`, run from the repo root. Reruns pick up from the cache.)
Output: `cutoff_evidence.csv` (119 rows, one per gene) and `run_stats.json`.
Raw responses: `outputs/fable/api/amass_C/<core>__<query-slug>.json`, each saved as `{"core","query","response"}`.

This lane only gathers and tabulates evidence. It does not rank anything or make decisions.

## Gene pool (119 genes)
- Open Targets Crohn's (`data/priors/opentargets_crohn.csv`), sorted by `ot_overall` descending, ranks 80–150: 71 genes.
- Open Targets IBD (`opentargets_ibd.csv`) top 150 by `ot_overall`, minus anything in the Crohn's top 100: 66 genes.
- Union: 119 genes (18 genes are in both sets).
- `cd_rank` and `ibd_rank` are 1-based ranks in each full file. Where a symbol appears more than once in a file, the first occurrence counts.

## Queries and matching rules
1. **drugcore**, query = gene symbol, limit 10. I kept a record only if one of its `mechanismsOfAction[].targets[]` has `symbol` equal to the gene (case-insensitive) or `ensemblId` equal to the gene's Ensembl ID from the OT file. I checked the response structure on S1PR1, IL6R and ZNF831 first, plus earlier abatacept output. The MoA targets carry structured symbols and Ensembl IDs, so I didn't need free-text matching on `description`. In practice drugcore returned nothing at all for 77/119 genes. Only DAP (2 hits) and ADO (3 hits) returned records that the target rule rejected.
   - `best_stage` = highest `maxClinicalStage`, ordered APPROVAL > PHASE3 > PHASE2 > PHASE1 > UNKNOWN.
   - `drugs` lists every matched record as `name:chemblId`, sorted by stage. Salt forms appear as separate ChEMBL entries.
2. **trialcore**: I picked up to 2 distinct parent drugs per gene. Salt suffixes were collapsed (e.g. OZANIMOD HYDROCHLORIDE counts as OZANIMOD). Drugs were sorted by stage, with ties broken by the number of indications parsed from the drugcore `description`.
   - Query = `"<drug> inflammatory bowel disease"`, limit 10.
   - The search is semantic and almost always returns *something*. Most of what it returns are generic IBD studies that have nothing to do with the drug. So I treated "returned nothing" as "no IBD trial naming this drug", and in that case also ran `"<drug> Crohn"` (limit 10).
   - A trial was counted only if both of these held:
     - (a) `conditions` or `conditionMeshTerms` match Crohn / ulcerative colitis / inflammatory bowel / IBD;
     - (b) the drug's name, salt-stripped name, a synonym or a trade name (each ≥5 characters) appears in `interventionNames`, `interventionMeshTerms` or the titles.
   - Rule (b) is stricter than the brief asked for. Without it, nearly every gene would have shown 5–20 IBD "trials" for unrelated drugs. The `notes` column records how many IBD trials were excluded for not naming the drug.
   - `ncts` contains registry IDs. Non-ClinicalTrials.gov registries (EUCTR, NL-OMON, CTIS, ACTRN, CTRI) appear as `registryId` because their `nctId` is null.
   - `max_ibd_phase` is the registry's phase string. NA means no phase (observational) or a missing phase.
3. **biomedcore**, query = `"<gene> colitis knockout mice"`, limit 5.
   - `n_colitis_papers` = number of records returned. This was 5 for every gene.
   - `pmids` / `paper_titles` list only records whose title + abstract contains the gene symbol as a whole word (case-insensitive, so mouse `Il10ra` matches) **and** colitis / Crohn / inflammatory bowel / IBD / enterocolitis / ileitis. Where a record has no PMID, its DOI is shown instead.

## Counts
- Genes: 119. Genes with at least one target-matched drug: 40. Best stage: APPROVAL 21, PHASE3 10, PHASE2 7, PHASE1 1, UNKNOWN 1 (RORC / JTE-151).
- Genes with at least one drug-named IBD trial: 15 (SMAD7, DHFR, S1PR1, S1PR5, CSF2RA, MADCAM1, OSMR, PTGS2, ALOX5, S1PR4, RIPK1, IL18RAP, IL21, TNFSF11, IL18R1).
- Genes with at least one gene+colitis paper: 76.
- Genes with no matched drug **and** no matched paper (35): ZNF831, ELF1, C1orf141, TNRC18, ZFP36L1, TSPAN14, ADCY3, CUL2, ADAP1, ADAD1, IKZF1, IL7R, LDLRAP1, APOBR, TPRG1, RTEL1, B3GNT2, SYNGR1, AKAP11, USP34, UBASH3A, RNASET2, ATRAID, ACOXL, IAH1, SLC39A11, PLCG2, GPSM1, SMURF1, TMCO4, ADO, GPR12, ERGIC1, CCRL2, HELZ2.
- API calls: 350 unique queries saved (119 drugcore, 112 trialcore, 119 biomedcore). The first run made 299 calls and the second (after the fallback logic changed) made 51. I hit no rate limits.

## Caveats
- **Nothing here has been checked against primary sources** (ClinicalTrials.gov, ChEMBL, PubMed). Treat every row as a lead, not a fact.
- Text and semantic search can miss records or match the wrong ones:
  - The 5-paper biomedcore window is tiny.
  - Short or ambiguous symbols (DAP, ADO, LPP, DLD, MUC1) may match unrelated words or papers.
  - Gene aliases are not searched.
- A drug-in-IBD trial is not evidence that the gene is a valid target, for several reasons:
  - Several matches come from broad or old drugs whose ChEMBL MoA happens to list the gene: mesalamine/sulfasalazine→ALOX5, methotrexate→DHFR, sargramostim (a GM-CSF *agonist*)→CSF2RA, iboctadekin (IL-18 *agonist*)→IL18R1/IL18RAP, NSAIDs→PTGS1/2, pan-PKC inhibitors→PRKCB/PRKCQ, and nonselective K⁺ channel blockers→KCNH8.
  - Direction of action (agonist vs antagonist) is not taken into account.
  - Shared multi-target drugs make genes look alike. S1PR1, S1PR5 and S1PR4 all inherit ozanimod/etrasimod trials.
- Only 2 drugs per gene were followed up in trialcore, with limit 10 per query. As a result, genes with many drugs (e.g. IL6R, TNFSF4, TLR4, PPARG, IL1R1/anakinra) can show 0 IBD trials even though IBD trials of other drugs against them may exist. The tie-break also chose siponimod over etrasimod for S1PR1.
- Trial status, phase and registry metadata are as indexed by Amass. Several records are duplicates across registries (e.g. EUCTR plus NCT for the same study).
