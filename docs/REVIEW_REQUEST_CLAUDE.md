# Review request: recent work + plan after the organisers' Open Targets feedback

You are reviewing as a senior computational biologist who has built target-identification systems in pharma and
judged hackathons. Be a skeptic, not a cheerleader. We want the review that changes our decision, not one that
reassures us. If something we did is weak, wrong, or self-serving, say so plainly and show why.

Time is short: the hackathon ends **Sun 29 Nov 12:00 (London)**. We have **one submission left**, and the better of our
two counts. The humans submit; you don't.

---

## 1. Ground rules for this review

- **Verify; don't trust our prose.** Every number below comes from a file in the repo. Open the files and re-run the
  commands where they are cheap (all are seconds on a laptop). If a number doesn't reproduce, report it first.
- **Separate evidence from opinion.** Tag each point **[verified]** (you checked it in a file or by running code),
  **[inferred]** (reasoned from evidence) or **[opinion]** (judgement).
- **No new Amass API calls.** About 1,000 raw responses are already saved under `outputs/fable/api/`; use those.
- **Don't edit `outputs/submission_*`, `src/rank_v*.py` or anything already in `outputs/fable/`.** If you want to try
  something, write it to `outputs/review/` and `src/review/`.
- **Never commit or print an API key.** The Amass key lives in a git-ignored `.env.amass` in another repo; you don't
  need it.

Repo: `/Users/tinlokisaaclai/Biohack/imperial-biohack-2026`, branch `devin/fable-targets`, open PR #11 into `main`
(https://github.com/brunohawkins/imperial-biohack-2026/pull/11). Run python with
`PYTHONPATH=src uv run --no-project --with pandas --with numpy --with scipy python ...` from the repo root.

---

## 2. The competition, briefly

Imperial BioHack × Anthropic, Helical track. Deliverable: a ranked top-100 list of IBD drug targets plus a half-page
rationale. Data: the IBDverse terminal-ileum single-cell atlas (Crohn's only, 343 donors). Focus cells: fibroblasts,
macrophages, monocytes. Score out of 100:

- **Hit recovery (50):** overlap with a hidden 100-gene list "from genetic, clinical and experimental evidence" (35),
  plus ranking quality (15).
- **Functional coverage (25):** 25 × n/7 mechanisms covered (the 7 are unknown).
- **Biological rationale (25):** data use, model use, ranking logic, avoiding certain genes, one example target.

What we decoded from the leaderboard (`outputs/leaderboard/ANALYSIS_2026-11-28_2045.md`):
- overlap = 35 × hits/100;
- ranking quality fits 15 × Σ(101 − rank of each hit)/5050;
- the Open Targets **Crohn's** top 100 predicts our submitted v3 at 49 hits (real: 48). The IBD top 100 predicts 61.
- **Caveat:** our own reconstruction of the DE baseline gets 7 hits under that stand-in against the real 2. Our
  reconstruction may not be the organisers' list.

Our submitted v3 scored 44.93 before rationale (3rd of 14). The leader had 51.22.

---

## 3. NEW information from an official (verbatim)

> "Seeing a lot of opentarget priors - you'll see that the scoring on biological rationale is going to be low - your
> method doesn't offer much on top of what open targets give you, which is not what we're looking for per se! The
> videos are going to help us make a decision - and methods that are more aligned with what pharma is looking for will
> score higher (pharma wants a system that isn't heavily injected with tailored biases!)"

A teammate asked: *"If people use Open Targets priors, won't they still top the leaderboard and win, even with weak
biological rationale, since hit recovery and functional scores are 75% of the total?"* **There was no reply.**

---

## 4. Recent work to review

All on `devin/fable-targets` (PR #11).

| Item | Where | What it claims |
|---|---|---|
| Shared scorer | `src/fable/proxy_score.py` | Scores any list under 3 hidden-list stand-ins (Open Targets Crohn's, IBD, IBD-genetics top 100), plus coverage |
| v5-final (handoff T1) | `outputs/submission_v5_final.csv`, `src/rankopt/` (Bruno's MILP) + `src/rankopt/amass_rules.py` | Maximises expected hits across the 3 Open Targets scenarios under coverage constraints; Amass avoid list, a penalty on genes with no drug, a bonus on 7 drug-backed genes. Crohn's 75 hits / 39.1 of 50; worst case 39.1 |
| Variants | `outputs/fable/A_list/` | v5-final with a v3-calibrated prior (82 hits / 43.2); v5b, mostly Crohn's order (95 / 48.2, worst case 30.5) |
| Amass rule costs | `outputs/rankopt_amass/amass_rule_cost.tsv`, `nodrug_penalty_sensitivity.tsv`, `comparison_proxy_score.csv`, `diff_final_vs_rankopt.csv` | What each rule costs in expected points |
| Rationale draft | `docs/RATIONALE.md` | ~480 words, five headings; every NCT/PMID present in `outputs/fable/` |
| Mechanism audit | `outputs/fable/B_mechanisms/` | Only Reactome top-level at k=1 reproduces v3 = 5/7 and DE ≈ 3/7, and it is biased by annotation coverage |
| Atlas analyses | `outputs/fable/E_atlas/` (`README.md`, `E1_loop.png`) | Monocyte→fibroblast loop: rho 0.68 in inflamed CD (n = 48), rho 0.59 in UC (n = 47); Discovery/Replication rho 0.72–0.84; direction-of-effect flags (PPARG, NR5A2, SATB2 fall in disease) |
| Near-cutoff evidence | `outputs/fable/C_cutoff_evidence/` | Amass drugs/trials/papers for 119 genes around the Crohn's top-100 cutoff |
| Verification | `outputs/fable/D_verification/` | Drug→target: 76 verified, 1 mismatch (ravagalimab, probably a ChEMBL error), 81 not found. 128/128 NCTs real IBD trials. 24/24 DOIs OK |
| Trial landscape | `outputs/fable/G_landscape/` | 168 recent IBD trials; most new agents lack mechanism data in Amass |
| Trial summary (T3) | `outputs/fable/v5_ibd_trials_amass*.csv` | 150 trials, 30 genes, from saved responses only |
| Foundation models | `outputs/embeddings/eval_*`, `outputs/integrated/perturb_test3.tsv`, `outputs/STATUS.md` | Geneformer 0.697, scGPT 0.668, TranscriptFormer 0.708 vs HVG+PCA 0.734 (macro-F1). Knockout screen failed test 3 (AUROC 0.46/0.47). Louis's fine-tuning (branch `feat/model_trials`): smoke runs only |

How less Open-Targets-heavy lists score (Crohn's stand-in hits / recovery out of 50):

| List | Hits / recovery |
|---|---|
| v5-final | 75 / 39.1 |
| v3 (submitted) | 49 / 27.2 |
| Bruno's v1 | 52 / 27.4 |
| primary priors only | 47 / 25.1 |
| Isaac's v1 (data + primary priors) | 40 / 21.2 |
| DE baseline | 7 / 3.3 |

Reproduce with:
`python src/fable/proxy_score.py outputs/submission_v5_final.csv outputs/submission_v3.csv outputs/submission_v1.csv results/priors_only_top100.csv outputs/submission_isaac_v1.csv results/baseline_de_top100.csv`

---

## 5. Our proposed plan

**Keep v5-final as the fallback. Make the final submission "v6", a principled, data-led system**, unless the organisers
confirm the leaderboard total alone decides the winner.

v6:
- **Inputs:** primary evidence only, with weights fixed in advance and not tuned to the leaderboard or to Open Targets:
  - human genetics: Alegbe 2026 cell-type eQTL colocalisation (`data/reference/alegbe_*`), the 45 curated effector
    genes, monogenic IBD genes;
  - verified clinical evidence from trial registries and ChEMBL (lane D), phase- and outcome-aware, with failures
    going to an avoid list;
  - our data: replicated DE, disease-state markers, ligand–receptor pairs, UC replication, the loop, direction of
    effect;
  - tractability and safety as a filter.
- **Removed:** Open Targets disease-association scores, the leaderboard-calibrated optimiser, PINNACLE as an input,
  forced coverage fill.
- **Bias controls:**
  - build on Discovery donors, validate on Replication;
  - expression-matched nulls, plus a check for literature/annotation-count bias;
  - a prospective test: hide targets that entered trials from 2022 onward and check recovery;
  - leave-one-channel-out ablations;
  - Open Targets overlap reported as an external benchmark only.
- **Expected:** about 45–52 Crohn's stand-in hits, roughly v3's level. The leaderboard floor is protected because v3
  already counts.

Decision rule at about 10:00: pure leaderboard → v5-final with an honest rationale; judgement or videos matter, or no
answer → v6.

---

## 6. Questions to answer, in this order

1. **The strategic call.** Given the official's message and the silence on the follow-up, which should we submit:
   v5-final or v6? Put rough numbers on both outcomes. Check our claim that "the better of two submissions counts, so
   v3 is a floor"; the sources are `docs/DEVIN_BRIEF_FABLE.md` and `docs/WORKFLOW_PLAN.md`. Is there a third option we
   are missing?
2. **Is v6 actually free of "tailored bias"?** Genetics and clinical evidence are what Open Targets is built from. Would
   a judge see v6 as Open Targets with extra steps? What would make the distinction real and demonstrable? Is the
   Alegbe colocalisation use defensible when it comes from the organisers' own consortium?
3. **What would pharma actually want to see?** Name the 3–5 most important properties of a target-ID system that a pharma
   reviewer checks (e.g. genetic support for direction of effect, cell-type specificity and safety window,
   tractability, prospective validation, reproducibility). Which of these can we demonstrate with what is already in
   the repo by 10:00?
4. **The data and model story.** Does `outputs/fable/E_atlas/` support the claim "the monocyte→fibroblast loop is visible
   in our data"? Is the inflamed-only correlation (rho 0.68, n = 48) the right number to lead with, or is it still
   confounded by severity? Is there a better use of the atlas we've missed that could rank genes, not just validate
   them?
5. **The foundation models.** We reported an honest negative. Is there a cheap, defensible way to make model use a
   strength by 10:00 without a GPU, e.g. using the existing embeddings or perturbation detail tables
   (`outputs/perturb/*_detail.tsv`) differently? Or should we lead with the negative as rigour?
6. **The rationale.** Rewrite outline only (not full text): five headings, 1–3 bullets each, for v6, aimed at what
   the official said they want. Flag any sentence in the current `docs/RATIONALE.md` that a judge would read as
   "Open Targets with extra steps".
7. **Errors.** Anything wrong in the work so far: a bug, a mislabelled number, an overclaim, a misread file. Name the
   file and line.

---

## 7. Output format

1. **Verdict (≤5 lines):** what to submit and the single most important thing to do in the next 3 hours.
2. **Answers to Q1–Q7,** each with [verified]/[inferred]/[opinion] tags and file references.
3. **A prioritised action list** to 11:30, with an estimate of how much each item moves the score or the judges'
   impression, and which items can run in parallel.
4. **Reproduction notes:** the commands you ran and anything that didn't reproduce.

Keep it under about 1,500 words. Prefer concrete and checkable over comprehensive.
