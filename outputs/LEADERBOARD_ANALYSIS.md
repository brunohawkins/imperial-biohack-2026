# Leaderboard decoded — Sat 28 Nov, evening

Both scoring formulas are confirmed exact across 10 rows:

    overlap     = 35 x hits / 100      the hidden list is 100 genes
    functional  = 25 x n / 7           there are 7 mechanisms

| team | hits | mech | rankQ | rankQ per hit |
|---|---|---|---|---|
| EEEcon Tech | 60 | 4/7 | 9.35 | 0.156 |
| Base Coders | 56 | **6/7** | 10.19 | 0.182 |
| Nodal | 48 | 5/7 | **10.27** | 0.214 |
| The Fourth Codon | 42 | 5/7 | 7.87 | 0.187 |
| vit angels | 34 | 5/7 | 7.51 | 0.221 |
| AY AYE | 29 | 5/7 | 5.40 | 0.186 |
| Construct Bio | 26 | 5/7 | 5.76 | 0.222 |
| 14 Blubbery Farmers | 24 | 5/7 | 3.34 | 0.139 |
| DE baseline | 2 | 3/7 | 0.31 | 0.155 |
| panacea | 2 | 0/7 | 0.29 | 0.145 |

## Best observed per component — nobody holds more than two

    overlap     21.00  EEEcon Tech (60 hits)
    rank quality 10.27  Nodal
    functional  21.43  Base Coders, the only 6/7
    data use     5     panacea
    model use    5     panacea
    rank logic   4     panacea
    expr filter  4     Construct Bio, Blubbery
    example      4     Construct Bio
    rationale   14.00  14 Blubbery Farmers

Best possible from observed parts: **66.70**. Current leader: 52.42.

## What this says about our submission

Our v3 predicted 61 hits against the Open Targets IBD top-100 proxy. EEEcon
scored 60 real hits, so a list of that quality is clearly attainable and our
proxy is plausibly close.

Three things nobody has done:
  * 7/7 mechanisms. Base Coders reached 6/7; v3 targets 7/7 by guaranteeing
    >=4 genes on each of seven coarse axes.
  * Overlap above 21 together with good mechanism coverage. EEEcon has the
    most hits (60) but only 4/7 mechanisms - they optimised one and lost the
    other. v3 is built to hold both.
  * Model use 5/5 AND a real list. panacea scored 5/5 on data and model use
    but 2 hits and 0/7 mechanisms.

## Rank quality is worth studying

Not proportional to hits. Per-hit value ranges 0.139 to 0.222, so PLACEMENT
matters, not just count. Nodal earns 10.27 from 48 hits; EEEcon only 9.35 from
60. Highest per-hit goes to teams with fewer, better-placed hits.

All 25 of v3's top 25 are hits under our proxy, which should put us near the
top of this component.
