# Lane G: recent IBD trial landscape (Amass) vs Open Targets

Gather and tabulate only. Nothing here is ranked.
Script: `src/fable/lane_g_landscape.py` (run: `uv run --no-project --with pandas python src/fable/lane_g_landscape.py`).
Raw responses: `outputs/fable/api/amass_G/*.json` (`{"core","query","params","response"}`). `probe_*.json` files are the step-1 parameter tests. The script reuses cached files, so re-running it makes no new calls.

## Files
- `recent_trials.csv`: one row per (trial, intervention). 209 rows covering 168 unique NCT IDs.
- `ot_gaps.csv`: one row per target gene from `target_source == amass_moa` (33 genes). Ranks come from `data/priors/opentargets_crohn.csv` / `opentargets_ibd.csv`, sorted by `ot_overall` in descending order, with rank 1 the highest. Sort order: genes outside both top-100s first, then genes outside the CD top 100 only, then the rest.
- `run_stats.json`: per-query counts and lists of unmatched interventions.

## Step 1: API behaviour (tested, see `probe_*.json`)
- trialcore `GET /cores/trialcore/records?query=...&limit=N`. The response is `{"data":[...]}` with no total and no next cursor.
- Relevant fields: `nctId` (null for non-CT.gov registries), `registryId`, `sourceRegistry` (clinicaltrials_gov / euctr / jprn ...), `phase` (`PHASE2`, `PHASE2/PHASE3`, `PHASE3`, ...), `overallStatus`, `studyType`, `startDate`, `conditions`, `conditionMeshTerms`, `interventionNames`, `interventionTypes`, `interventionMeshTerms`, `briefTitle`.
- `limit` works. The maximum is 300: `limit=500` returns HTTP 400 "expected number to be <=300".
- `offset=10`, `page=2`, `cursor=10`, `sort=startDate`, `phase=PHASE3`, `startDateFrom=2022-01-01`, `studyType=INTERVENTIONAL` and `filters={"phase":"PHASE2"}` are all **silently ignored**: each one returns exactly the same records as with no extra parameter. **There is no working pagination or server-side filtering**, so every query used `limit=300` (top 300 by relevance only).
- drugcore record fields used: `name`, `synonyms`, `chemblId`, `mechanismsOfAction`. The last one is a JSON string, a list of `{actionType, mechanismOfAction, targets:[{symbol, ensemblId,...}]}`.

## Step 2: trial queries (all `limit=300`)
- Disease: "Crohn's disease phase 3", "ulcerative colitis phase 3", "Crohn's disease phase 2", "ulcerative colitis phase 2".
- Mechanisms, run bare: anti-TL1A, IL-23, JAK, S1P, integrin, TREM1, obefazimod, RIPK1, PDE4, IL-36, OX40, IL-6, "anti-fibrotic Crohn".
- The same mechanism words run again with " inflammatory bowel disease" appended (12 queries; "anti-fibrotic Crohn" was not suffixed). Bare mechanism queries drift towards other diseases.

The filters are applied locally (they are not API parameters):
- `nctId` present (CT.gov only). 3,660 non-NCT hits across queries were dropped (counted with duplicates).
- `studyType == INTERVENTIONAL`.
- `phase` in {PHASE2, PHASE2/PHASE3, PHASE3}.
- `startDate >= 2022-01-01`. A null start date is excluded.
- `conditions` + `conditionMeshTerms` contain "crohn" or "ulcerative colitis".

Results are de-duplicated by NCT. Per-query returned/kept counts are in `run_stats.json`.

The result is 168 trials:
- Phase: 124 PHASE2 rows, 71 PHASE3, 14 PHASE2/3 (row-level counts).
- Status: 106 rows recruiting.

## Step 3: drug to target
- Intervention names were normalised: dose, route and arm labels stripped, and placebo, saline, SoC, device and similar non-drug names dropped.
- Each name was searched in drugcore with `limit=5`. A hit is accepted **only if** its `name` or one of its `synonyms` equals the normalised name, ignoring case and punctuation. If no hit matches and the raw name had a parenthetical, that text is tried once.
- `target_genes` holds the `targets[].symbol` values from `mechanismsOfAction` only. If there is no hit, or the hit has no MoA, the row gets `target_source = UNVERIFIED` and the targets are left empty. No targets were filled in from prior knowledge.

Of the 122 unique interventions:
- 25 have an Amass MoA.
- 29 have a drugcore hit with no MoA.
- 68 have no exact drugcore match.

## API call total
About 165 calls:
- 13 probes, one of which was the failed `limit=500` call.
- 29 trialcore queries.
- 123 drugcore lookups.

There was no rate limiting. Note: `amass_client.py` also appends a log line to the amass repo's `ledger/queries/amass.jsonl`. That is the client's built-in behaviour.

## Caveats
- **Retrieval is capped by relevance.** Only the top 300 results per query are returned and there is no pagination, so recall is incomplete. Hits are dominated by older trials and by EUCTR/JPRN records (dropped here). EU-only and China-only registrations without an NCT ID are missing.
- **Many novel agents lack an Amass MoA**, so they are UNVERIFIED and have no gene in `ot_gaps.csv`:
  - TL1A antibodies: tulisokibart, duvakitug/TEV-48574, afimkibart, "anti-TL1A monoclonal antibody".
  - icotrokinra/JNJ-77242113, zasocitinib/TAK-279, VTX958, rosnilimab, eltrekibart, brivekimig, balinatunfib, trosunilimab, tilpisertib fosmecarbil.
  - SAR443122, efavaleukin alfa, ABBV-154, IBI112, MORF-057, emvistegrast, NX-13, PALI-2108, SAR441566, SPY001-003, LY4268989, LY4395089, AZD7798, MK-8690, RO7837195, and others (see `run_stats.json`).
  - As a result, the absence of a target such as TNFSF15 from `ot_gaps.csv` means it is unverified in Amass, not that it is absent from trials.
- **Probable false match:** `MT-201` in NCT07113522 matched drugcore ADECATUMUMAB (CHEMBL2108018, EPCAM) through a synonym. This is very likely a drug-code collision. Treat EPCAM as suspect.
- **Other matches to sanity-check:**
  - CICR-NAM matched niacinamide (CHEMBL1140), which is plausible but has no MoA.
  - SPH3127 matched CHEMBL4110551 with target REN (renin).
- Some "gap" genes come from repurposed or comorbidity drugs rather than IBD mechanisms: tirzepatide (GIPR/GLP1R), omeprazole (ATP4A/B), ranolazine (SCN5A/SCN4A), rupatadine (PTAFR/HRH1), dupilumab (IL4R), lutikizumab (IL1A/IL1B).
- Multi-target MoAs (e.g. JAK1/2/3/TYK2 for upadacitinib, the mesalamine targets) are listed as given by Amass.
- `max_phase` is the maximum registry phase among the recent trials collected here, with PHASE2/PHASE3 treated as 2.5. It is not the drug's overall max stage.
