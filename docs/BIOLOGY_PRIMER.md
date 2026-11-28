# IBD biology — what to know before you build

One hour of reading. Semi-plain English. Everything here is sourced; the detail is in `reading_pack.md`.

---

## 1. The disease

Crohn's disease is chronic inflammation of the gut wall. Your data is from the **terminal ileum** — the last stretch of small intestine, the commonest site.

Two things are broken:

- **The gut can't tolerate its own bacteria.** Normally the immune system ignores them. In Crohn's it attacks.
- **The inflammation won't switch off.** This is the interesting part, and it's where the drug targets are.

Current drugs block one inflammatory signal each. They work for some patients, partially, for a while. **Roughly a third of patients never respond to anti-TNF, and more lose response over time.** That's the gap you're trying to fill.

---

## 2. The vicious circle

This is the single most important idea. Read it twice.

**Normal gut wall:** fibroblasts are the structural cells — quiet scaffolding that holds tissue together. Macrophages are resident immune cells that clean up debris and keep things calm.

**Inflamed gut wall:**

1. **Monocytes** (immature white blood cells) pour in from the bloodstream.
2. They shout chemical signals — **OSM, IL-1β** — at the fibroblasts.
3. The fibroblasts **change character**. They stop being scaffolding and start producing inflammatory signals themselves.
4. Those converted fibroblasts release **CCL2 and CCL7**, which recruit *more* monocytes from the blood.
5. Go to step 2.

The loop feeds itself. **No new infection, no new trigger — it just keeps going.**

### The part that breaks drug design

Converting a fibroblast needs **four signals together** — IL-1β, TNF, IL-17A and OSM — delivered repeatedly. One alone does nothing.

Worse: once converted, **the fibroblast stays converted for months even if you remove every signal.** The change is baked into its DNA packaging (epigenetics), not its chemistry.

So there are three distinct problems, needing three different drugs:

| Phase | What's happening | What stops it |
|---|---|---|
| **Induction** | Signals convert a resting fibroblast | Blocking any of the four — early |
| **Amplification** | The loop pulls in more monocytes | Breaking either arrow — CCR2, OSMR, IL1R1 |
| **Maintenance** | Cell is locked in the inflamed state | Nothing cytokine-based. Only epigenetic drugs |

**Most of your targets are induction/amplification targets.** If you have a maintenance target (an epigenetic one), that's a genuinely distinct contribution — say so.

---

## 3. Your two cell types

**Macrophages — the strong half of your data.**

Four subtypes in your file, and they are not interchangeable:

- **CD163-hi and CD163-lo** — the resident, calm, tidying-up population. These are *protective*. The disease is partly a failure of new monocytes to mature into these. Don't propose killing them.
- **ITGA4+** — the star. Expands from 10% to 16% of immune cells in inflamed tissue. Its top two genes are **JAK2 and STAT1** — and JAK inhibitors are already approved IBD drugs. Also: ITGA4 is the target of **vedolizumab**, an approved drug. Nobody has published whether this cell state predicts who responds to it. **That is your open question.**
- **CCL3/4+ CXCL9/10+** — barely exists in healthy tissue, appears with inflammation. Recruits T cells. Also drives fibrosis.

Plus **S100A8/9+ monocytes**, which go from under 2% to **25%** of immune cells — the biggest shift in the dataset. S100A8/A9 is **calprotectin**, the protein measured in the standard faecal IBD test. So this cell is the thing your clinician's test is detecting.

**Fibroblasts — the weak half.**

You have 7,738 of them, in one undifferentiated lump. No subtypes. The atlas authors admit why: pinch biopsies plus enzymes that favour epithelial cells. The interesting fibroblast is the inflammatory one, and you'll have to find it yourself by scoring cells on marker genes rather than relying on clustering.

---

## 4. The targets

### Already approved — include these, they're free marks

`TNF` · `ITGA4` · `ITGB7` · `IL12B` · `IL23A` · `JAK1` · `JAK2` · `JAK3` · `TYK2` · `S1PR1` · `S1PR5` · `NR3C1`

The hidden list is built from "genetic, clinical and experimental evidence". Approved targets have all three. **This is not a novelty contest.**

### In trials right now

**`TNFSF15` (TL1A)** is the hottest target in IBD — four antibody programmes, two in phase 3. Made by monocytes, acts on a receptor on fibroblasts, drives fibrosis directly.

⚠️ **It's invisible to Open Targets' clinical data and to DGIdb.** If you build a benchmark naively, you'll mark your best hit as a false positive. Hard-code it as a positive control.

### Strong genetics, undrugged

`NOD2` (the single biggest Crohn's risk gene) · `IL10`, `IL10RA`, `IL10RB` · `ATG16L1` · `LRRK2` · `CARD9` · `NCF4` · `PTAFR`

**But read §5 first — most of these need the opposite of what you'd assume.**

### Your circuit — mechanistically strong

| Target | Why |
|---|---|
| `IL1B` / `IL1R1` | IL-1β is **~100× more potent than TNF** at converting fibroblasts. In lab tests on patient tissue, anakinra (anti-IL-1) blocked it where adalimumab (anti-TNF) didn't |
| `OSM` / `OSMR` | The cleanest macrophage→fibroblast signal. **But see §5** |
| `TREM1` | High levels predict anti-TNF failure (AUC 0.78). Druggable |
| `CCR2` / `CCL2` | The return arm of the loop |
| `IL11`, `IL13RA2`, `TNFRSF11B` | The three genes most associated with anti-TNF resistance. All fibroblast genes |
| `LRRC15` | Marks fibrosis-associated fibroblasts. 0.5% in healthy tissue, 22.6% in scleroderma. **Three drugs exist — all in cancer, none in IBD.** A repositioning story if it shows up |
| `CSF1R` | Highly druggable — **and probably harmful.** It marks the protective resident macrophages. Good example of tractability and biology disagreeing |

---

## 5. Four traps

### Trap 1 — direction of effect

**A gene being linked to IBD tells you nothing about which way to push it.**

For most monogenic IBD genes, **losing** the gene causes disease. So the drug would need to *boost* them, not block them:

- `IL10`, `IL10RA`, `IL10RB` — loss causes severe infant-onset IBD
- `NOD2` — loss-of-function **increases** Crohn's risk
- `XIAP`, `TNFAIP3`, `NCF4`

Four of Open Targets' top five IBD genes are in this category. **A naive genetics-weighted list implicitly proposes inhibiting IL10RA**, which would make patients worse. A judge spots that instantly.

The ones that *did* produce drugs went the other way: people born with a **weakened** `IL23R` are *protected* from IBD → so blocking IL-23 works. Same logic for `TYK2`.

And the cautionary tale: IL-17 genetics looked supportive, so they tried anti-IL-17. **It made Crohn's worse.**

### Trap 2 — OSMR has failed in the clinic

Everything points at the OSM→OSMR axis. It spans both your cell types, it's mapped in your own data, and it's the only fibroblast gene among the 45 high-confidence IBD genes.

**Both drugs failed.** Anti-OSM was withdrawn from phase 2 Crohn's ("narrow therapeutic window", no patients enrolled). Anti-OSMR was terminated for futility in ulcerative colitis.

Keep it in your list — the evidence is real. But if you present it as a discovery you'll look naive. **Present it as the difference between "the data agree" and "the drug works".** That's your best slide.

### Trap 3 — TNF will top your list for the wrong reason

TNF is one of the most-annotated genes in the genome. A ranking of genes purely by *how much is written about them* scores AUC 0.90 at predicting gene function. Your pipeline will surface TNF whether or not your method works.

**Controls are what prove you did something.**

### Trap 4 — the AI trick mostly finds busy genes

The in-silico perturbation method (delete a gene, see if the cell looks healthier) has a known flaw: **the score correlates with how highly expressed the gene is.** One study found no gene survived correction against expression-matched controls.

Fix: run the same test on random genes picked to be *equally busy*. If your candidates don't beat those, you've found nothing.

---

## 6. Data

**What you have is enough.** 300,000 cells, 343 donors. You are time-limited, not data-limited.

**What it can't tell you:**

- **No ulcerative colitis** — but the hidden list is "IBD". Cover UC with external evidence, not more cells.
- **No colon, no deep tissue** — the fibroblast precursors live in the submucosa, which pinch biopsies don't reach.
- **Composition is partly artificial.** Non-focus cell types were capped at 1,915 cells per group. Fibroblast, macrophage and monocyte counts are real; everything else isn't. **Don't read abundance shifts in T cells.**

**Already in `data/reference/`:**

| File | What it gives you |
|---|---|
| `krzak_natgenet2026_table4_DGE.xlsx` | The authors' own differential expression — **your baseline, pre-computed** |
| `krzak_..._tables_1-2-5-6.xlsx` | Which cell types' results actually replicate. Two of your seven fail |
| `alegbe_nature2026_table2_*.tsv` | 419 genes from IBD genetic studies, with confidence scores |
| `krzak_45_ibd_effector_genes.csv` | 45 curated IBD genes — a ready-made positive-control set |
| `opentargets_ibd_clinical_precedence.csv` | Approved and trial-stage targets, tiered |

**Worth fetching:** the PINNACLE paper's IBD label set — 114 targets that reached phase 2, plus a negative set of *druggable but IBD-unrelated* proteins. That negative design is the clever bit: it stops you just rediscovering "is this a kinase".

---

## 7. How to win

1. **Include the famous targets.** Half the marks are overlap with a list that contains them.
2. **Spread across pathways.** Cap any one mechanism at ~10 genes. A hundred chemokines is a bad list.
3. **Get direction of effect right** on your top 25. Cheap, and wrong is obvious.
4. **Filter the junk** — mitochondrial, ribosomal, immunoglobulin genes. It's explicitly scored.
5. **Run the controls.** Expression-matched nulls. This is the single biggest differentiator.
6. **Show where known failures rank.** IL17A should score badly. Demonstrating that beats demonstrating TNF scores well.
7. **Tell one mechanism story properly** — the monocyte→fibroblast loop, in your own data, with the OSMR nuance.

**The one-sentence pitch:** *recruited monocytes — not resident macrophages — convert fibroblasts into an inflammatory state that recruits more monocytes, and the targets that break that loop are the ones worth betting on.*

---

### If you read nothing else

- The loop is the mechanism. §2.
- ITGA4+ macrophages are your best cell type and contain an unanswered question. §3.
- Half the famous genes need **boosting**, not blocking. §5, Trap 1.
- OSMR failed in the clinic. Knowing that is worth more than finding it. §5, Trap 2.
- Controls, not models, are what will separate you. §5, Trap 4.
