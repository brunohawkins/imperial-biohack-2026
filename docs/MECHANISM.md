# The mechanism, drawn

## The loop

```
┌─ BLOOD ───────────────────────────────────────────────────────────┐
│  classical monocytes, waiting                                     │
└───────────────────────────┬───────────────────────────────────────┘
                            │   CCR2   ◄── target
                            │   (ACKR1 on the vessel wall
                            │    ferries the signal outward)
                            ▼
══════════════════ GUT WALL · terminal ileum ══════════════════════

   RECRUITED MYELOID                         STRUCTURAL
   ─────────────────                         ──────────

   Monocytes S100A8/9+   ┐
   Monocytes SOD2+       │  OSM   ───────►  OSMR   ┐
   Mac CCL3/4+CXCL9/10+  │  IL1B  ───────►  IL1R1  │   resting
                         │  TNF   ───────►  TNFR   ├─  FIBROBLAST
         ▲               │                         │
         │        + IL17A from T cells ───────────►┘
         │                                          │
         │              all four, repeatedly        │
         │                                          ▼
         │                            ┌───────────────────────────┐
         │                            │  INFLAMMATORY FIBROBLAST  │
         │                            │  PDPN FAP IL11 IL13RA2    │
         │                            └─────────────┬─────────────┘
         │                                          │
         └──────  CCL2 / CCL7  ◄────────────────────┤
                  recruits more monocytes           │
                  ── THE LOOP CLOSES ──             │
                                                    ├──► CXCL1/5/6/8
                                                    │    → neutrophils
                                                    │
                                                    └──► IL11
                                                         → fibrosis,
                                                           strictures
```

**Read the loop once more.** Myeloid cells convert a fibroblast. The converted
fibroblast recruits more myeloid cells. Nothing external is needed to keep it
running.

---

## Meanwhile, the protective population is failing

```
   monocyte ──► immature mac ──► CD163-lo ──► CD163-hi
                                                 │
                                        resident, tolerant,
                                        IL-10 producing,
                                        cleans up quietly

   In Crohn's:  ──► immature mac ──╳  maturation ARRESTS here
                        │
                        └─► accumulates as inflammatory macrophages
```

So the disease is partly **a failure to mature**, not only an excess of
inflammation. `CD163-hi` cells carry Crohn's heritability — the genetics say
they are *causal and protective*.

**Do not propose depleting them.** This is why `CSF1R` is a trap: highly
druggable, and it marks exactly this population.

---

## Three phases, three different drugs

```
   INDUCTION          AMPLIFICATION          MAINTENANCE
   ─────────          ─────────────          ───────────
   4 cytokines        the loop spins         chromatin is
   together,          and recruits           rewritten; the
   repeatedly         more myeloid           cell no longer
        │                   │                needs any signal
        ▼                   ▼                      │
   block any one       break either                ▼
   of the four         arm of the loop        cytokine blockade
        │                   │                 DOES NOTHING
        ▼                   ▼                      │
   IL1B  IL1R1         CCR2  CCL2                  ▼
   TNF   OSM           OSMR  IL1R1            HDAC inhibitors
   IL17A TL1A          TREM1                  GLI3 TWIST1
                                              ETV4 PRDM1
```

Once established, the inflammatory fibroblast state persists **for more than
eight weeks** with every cytokine removed. That is why single-signal drugs
plateau, and why almost every target you will rank is a *prevention* target.

If you have a maintenance target in your hundred, say so explicitly — it is a
different and rarer claim.

---

## Where the approved drugs act

```
   TNF ──────────────► infliximab, adalimumab        (the loop's cytokines)
   ITGA4 / ITGB7 ────► vedolizumab                   (stops cells entering)
   IL12B / IL23A ────► ustekinumab, risankizumab     (T-cell arm)
   JAK1/2/3, TYK2 ───► tofacitinib, upadacitinib     (signal transduction)
   S1PR1/5 ──────────► ozanimod, etrasimod           (traps cells in nodes)
   TNFSF15 (TL1A) ───► tulisokibart, duvakitug       (phase 3, myeloid→fibro)
```

Note what is missing: **nothing approved acts on the fibroblast.** That is the
gap, and it is why the organisers named fibroblasts a focus cell type.

---

## Two cautions, on the same diagram

```
   OSM ──────────► OSMR          biology: perfect
                                 GSK2330811  → WITHDRAWN (Crohn's ph2)
                                 vixarelimab → TERMINATED, futility (UC ph2)

   IL17A ────────► IL17RA        genetics looked supportive
                                 anti-IL-17 → MADE CROHN'S WORSE
```

Both belong in your list — the hidden list is built from evidence, and both have
it. Neither should be presented as a discovery.

---

## Direction of effect

Half the famous IBD genes need **boosting**, not blocking.

```
   LOSS causes disease          →  drug must ACTIVATE
   ─────────────────────           (mostly undrugged)
   IL10  IL10RA  IL10RB
   NOD2  XIAP  TNFAIP3  NCF4

   PROTECTIVE loss-of-function  →  drug can INHIBIT
   ───────────────────────────     (this is where drugs came from)
   IL23R R381Q  →  anti-IL-23 works
   TYK2 P1104A  →  TYK2 inhibitors work
```

Four of Open Targets' top five IBD genes are in the upper box. A ranking that
ignores direction implicitly proposes inhibiting `IL10RA`, which would make
patients worse.
