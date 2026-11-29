# Demo voiceover — Team Nodal

**About 2:56, 9 slides.** Read calmly. Slow down on every number.

**→** = press the right arrow once.

### Before you start

- Open the deck in **Present** mode, full screen.
- Start a QuickTime recording: File › New Screen Recording, then pick your mic under **Options**.
- Start on slide 1 and wait one second before you speak.
- If you stumble, just restart. It's only three minutes.

---

## 1 · The task · 0:00

Our task: rank the 100 drug targets most likely to work in inflammatory bowel disease, using single-cell data and foundation models.

The easy answer is to rank genes by how strongly databases link them to IBD.

**→ next slide**

---

## 2 · The easy answer fails · 0:15

But a strong link isn’t a good target. Open Targets ranks COX-2 sixteenth for IBD —

**→**

— yet the painkillers that block it, like ibuprofen, trigger flares in about one patient in five. Our pipeline is built to catch that.

**→ next slide**

---

## 3 · Data · 0:31

Our data is the IBDverse atlas: single cells from the terminal ileum of 343 people, with Crohn’s or without.

We summed each person’s macrophages, monocytes and fibroblasts into one profile — Crohn’s donors give several times more cells, so otherwise you mostly learn who the donor is.

**→ next slide**

---

## 4 · Models · 0:50

We embedded those cells with four Helical foundation models: Geneformer, scGPT, TranscriptFormer and Nicheformer.

The first three we tested head-to-head: on donors they’d never seen, can they tell inflamed from healthy better than plain PCA?

On average, no — PCA scored 0.73, the best model 0.71.

**→ next slide**

---

## 5 · Rare cells · 1:10

But on the two rarest cell states, TranscriptFormer won — 0.81 to 0.76 on the CXCL9/10 macrophages.

Small margins, so a hint — but that’s where we’d point these models next.

**→ next slide**

---

## 6 · Knockout screen · 1:22

We also ran an in-silico knockout screen: 399 genes, each scored against decoys matched for expression.

Only two cleared the bar in two of three models, so the screen failed its own test, and ranks nothing.

**→ next slide**

---

## 7 · What decides the list · 1:36

*Five presses on this slide.*

So the list rests on public evidence, plus what we add on top.

**→**

We drop artefact genes outright: mitochondrial, ribosomal, heat-shock.

**→**

We drop COX-1 and COX-2, and block four more where trials failed.

**→**

Our UC check flipped PPARG: activate it, don’t inhibit it.

**→**

All 29 Reactome pathway families are covered, so the list can’t collapse onto cytokines.

**→**

And there’s no single definition of a top IBD target: our first leaderboard result fits fourteen, so instead of betting on one, we optimised across all of them.

**→ next slide**

---

## 8 · TL1A · 2:11

One example: TL1A, gene TNFSF15, rank 16.

It’s a Crohn’s risk gene, and in mouse models it drives fibrosis — the strictures today’s drugs don’t prevent.

Our own atlas didn’t confirm it: a weak signal that didn’t replicate.

We kept it because a scarce signalling molecule is exactly where single-cell data is weakest — and genetics, mechanism and the clinic agree.

Tulisokibart hit its primary endpoint in a phase 2 UC trial, and afimkibart is now in phase 3 for Crohn’s.

**→ next slide**

---

## 9 · Close · 2:42

The list leans on public evidence, and we say so.

What we add is a system that tests its own models honestly, catches targets that would hurt patients, and doesn’t bet everything on one definition.

*Hold two seconds, then stop recording.*

---

### Say it this way

- **Fibrosis:** “in mouse models”, not “in patients”.
- **Tulisokibart’s phase 2 was in UC.** The Crohn’s phase 3 is afimkibart.
- **TL1A:** “our atlas didn’t confirm it”, never “it rises in our data”.
- **Three** models were benchmarked, not four.
