# Example target: TNFSF15 (TL1A), v5 rank 30

All identifiers below come from Amass responses saved in `outputs/fable/api/amass2/tl1a_*.json` (pulled 28 Nov 2026).

## Why it is a target
- **Genetics.** TNFSF15 variants are associated with Crohn's disease in European, Japanese, Korean and Indian cohorts
  (PMID 18338776, 18422820, 25998826, 25501099). It is also on the IBDverse colocalisation list (our eQTL channel).
- **Biology.** TL1A binds DR3 (TNFRSF25) and co-stimulates T cells and innate lymphoid cells in the gut mucosa (PMID 30972074).
  Sustained TL1A expression causes spontaneous intestinal inflammation in mice (PMID 23638306). TL1A–DR3 signalling acts
  directly on fibroblasts to drive intestinal fibrosis (PMID 33097818). This fits our focus cells: myeloid TL1A, the
  ligand, and stromal or T-cell DR3, the receptor.
- **Our data.** Isaac's ligand–receptor channel nominated TNFSF15→TNFRSF25 (SOD2+ monocytes → T cells), and TNFSF15 rises in
  inflamed UC myeloid cells (Smillie atlas).

## Clinical proof
- **Tulisokibart** (PRA-023 / MK-7240): a phase 2 trial in ulcerative colitis was "more effective than placebo in inducing
  clinical remission" (PMID 39321363). A Crohn's long-term extension is recruiting (NCT06651281).
- **Duvakitug** (TEV-48574): phase 2 completed in UC and CD (NCT05499130). Phase 3 induction and maintenance is recruiting
  (NCT07184996, NCT07185009, NCT07184931, NCT07184944).
- **Afimkibart** (RO7790121 / RVT-3101 / PF-06480605): phase 2a in UC showed "statistically significant" endoscopic
  improvement (PMID 34126262; NCT02840721). A phase 2 in Crohn's is running (NCT05910528). Phase 3 is recruiting (NCT07846683, NCT07298421).
- DrugCore lists all three antibodies at maximum stage PHASE3.

## Why it makes a good worked example for the rationale
It joins every evidence type the hidden list draws on: genetics, our single-cell data (a ligand from disease myeloid
cells to a receptor), mouse models, and three independent phase 3 programmes. Open Targets' clinical datatype under-calls
it, so v0 hard-coded it as a positive control. That shows why we fuse several sources instead of relying on one.
