#!/usr/bin/env python3
"""Lane G: recent (start >= 2022) phase 2/3 interventional IBD trial landscape via Amass.

Gather-and-tabulate only (no ranking). Steps:
  1. trialcore searches (limit=300, the API max; offset/page/cursor/sort/filter
     params are silently ignored by the API, so there is no pagination).
  2. Local filters: ClinicalTrials.gov record (nctId present), studyType ==
     INTERVENTIONAL, phase in {PHASE2, PHASE2/PHASE3, PHASE3}, startDate >=
     2022-01-01, conditions / condition MeSH mention Crohn or ulcerative colitis.
     De-duplicated by NCT ID.
  3. drugcore search per unique intervention name (limit=5); a hit is accepted
     only if its name or a synonym equals the normalised intervention name.
     Targets come only from the hit's mechanismsOfAction; otherwise UNVERIFIED.
  4. Write recent_trials.csv, ot_gaps.csv, README stats.

Raw responses are cached in outputs/fable/api/amass_G/ (re-runs reuse them).

    uv run --no-project --with pandas python src/fable/lane_g_landscape.py
"""
from __future__ import annotations
import json, pathlib, re, sys, time, hashlib
import pandas as pd

sys.path.insert(0, "/Users/tinlokisaaclai/Biohack/imperial-biohack-2026-amass/src")
import amass_client as A  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
RAW = ROOT / "outputs/fable/api/amass_G"
OUT = ROOT / "outputs/fable/G_landscape"
RAW.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

TRIAL_LIMIT = 300
DRUG_LIMIT = 5
MAX_DRUG_CALLS = int(__import__("os").environ.get("LANE_G_MAX_DRUG_CALLS", 300))
DISEASE_Q = ["Crohn's disease phase 3", "ulcerative colitis phase 3",
             "Crohn's disease phase 2", "ulcerative colitis phase 2"]
MECH = ["anti-TL1A", "IL-23", "JAK", "S1P", "integrin", "TREM1", "obefazimod", "RIPK1",
        "PDE4", "IL-36", "OX40", "IL-6", "anti-fibrotic Crohn"]
# each mechanism word is run bare and with an IBD suffix (bare queries drift to other diseases)
TRIAL_Q = DISEASE_Q + MECH + [f"{m} inflammatory bowel disease" for m in MECH if "Crohn" not in m]
PHASES = {"PHASE2", "PHASE2/PHASE3", "PHASE3"}
PH_NUM = {"PHASE2": 2, "PHASE2/PHASE3": 2.5, "PHASE3": 3}
NON_DRUG = re.compile(r"placebo|saline|standard of care|standard care|vehicle|sham|\bdiet|device|system"
                      r"|surgery|questionnaire|usual care|best supportive|no intervention|matching", re.I)

STATS = {"calls": 0, "cached": 0}


def call(core, query, **params):
    key = hashlib.md5(json.dumps([core, query, params], sort_keys=True).encode()).hexdigest()[:10]
    slug = re.sub(r"[^A-Za-z0-9]+", "_", query)[:50]
    f = RAW / f"{core}_{slug}_{key}.json"
    if f.exists():
        STATS["cached"] += 1
        return json.loads(f.read_text())["response"]
    time.sleep(0.3)
    r = A.search(core, query, **params)  # raises on HTTP error / rate-limit -> stop
    STATS["calls"] += 1
    f.write_text(json.dumps({"core": core, "query": query, "params": params, "response": r}))
    return r


def is_ibd(t):
    txt = " ".join((t.get("conditions") or []) + (t.get("conditionMeshTerms") or [])).lower()
    return "crohn" in txt or "ulcerative colitis" in txt or "colitis, ulcerative" in txt


def norm(s):
    s = re.sub(r"\(.*?\)", " ", s)
    s = re.sub(r"\b\d+(\.\d+)?\s*(mg|mcg|µg|g|ml|mg/kg|iu)\b(/\w+)?", " ", s, flags=re.I)
    s = re.sub(r"\b(tablets?|capsules?|injection|infusion|oral|sc|iv|subcutaneous|intravenous|dose|high|low"
               r"|induction|maintenance|regimen|arm|group|open[- ]label)\b", " ", s, flags=re.I)
    s = re.sub(r"\b(period|phase|cohort|part)\s*\d+\b", " ", s, flags=re.I)
    s = re.sub(r"\bregimen?t?\s+\w\b", " ", s, flags=re.I)
    s = re.sub(r"(\s+(\d+|[A-D]))+\s*$", "", s.strip(" .,;:"))  # trailing arm labels
    s = re.sub(r"\s+", " ", s).strip(" -,;:.").strip()
    if (len(s) < 3 or re.fullmatch(r"(and|part|arm\s*\d*|infusions?|investigational product|phase\d.*|.*investigator decision"
                                   r"|\d.*sodium chloride)", s, re.I)):
        return ""
    return s


def key(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


# ---------- 1-2. trials ----------
query_counts, trials, n_non_nct = {}, {}, 0
for q in TRIAL_Q:
    data = call("trialcore", q, limit=TRIAL_LIMIT).get("data", [])
    kept = 0
    for t in data:
        nct = t.get("nctId")
        if not nct:
            n_non_nct += 1
            continue
        if (t.get("studyType") == "INTERVENTIONAL" and t.get("phase") in PHASES
                and (t.get("startDate") or "") >= "2022-01-01" and is_ibd(t)):
            kept += 1
            trials.setdefault(nct, {**t, "_queries": []})["_queries"].append(q)
    query_counts[q] = {"returned": len(data), "kept": kept}
print(f"unique trials: {len(trials)}  (calls so far {STATS['calls']})")

# ---------- 3. drugs ----------
names = {}
for nct, t in trials.items():
    for raw in t.get("interventionNames") or []:
        if NON_DRUG.search(raw) and not re.search(r"\(.*\)", raw):
            continue
        n = norm(raw)
        if not n or NON_DRUG.fullmatch(n) or NON_DRUG.search(n):
            # e.g. "CT-P13 SC (Infliximab)" -> try parenthetical
            par = re.findall(r"\((.*?)\)", raw)
            n = norm(par[0]) if par and not NON_DRUG.search(par[0]) else ""
        if n:
            names.setdefault(key(n), {"name": n, "raw": set(), "ncts": set()})
            names[key(n)]["raw"].add(raw)
            names[key(n)]["ncts"].add(nct)


def lookup(name):
    r = call("drugcore", name, limit=DRUG_LIMIT).get("data", [])
    k = key(name)
    for d in r:
        if k in {key(d.get("name") or "")} | {key(s) for s in d.get("synonyms") or []}:
            return d
    return None


drug_info, n_drug_calls, skipped = {}, 0, []
for k, v in sorted(names.items()):
    if n_drug_calls >= MAX_DRUG_CALLS:
        skipped.append(v["name"]); continue
    d = lookup(v["name"]); n_drug_calls += 1
    if d is None:
        par = [norm(p) for r in v["raw"] for p in re.findall(r"\((.*?)\)", r)]
        par = [p for p in par if p and key(p) != k]
        if par and n_drug_calls < MAX_DRUG_CALLS:
            d = lookup(par[0]); n_drug_calls += 1
    genes, chembl, src = [], "", "UNVERIFIED"
    if d is not None:
        chembl = d.get("chemblId") or ""
        moa = d.get("mechanismsOfAction")
        if isinstance(moa, str):
            try: moa = json.loads(moa)
            except json.JSONDecodeError: moa = []
        for m in moa or []:
            for tg in m.get("targets") or []:
                if tg.get("symbol") and tg["symbol"] not in genes:
                    genes.append(tg["symbol"])
        if genes:
            src = "amass_moa"
    drug_info[k] = {"chembl": chembl, "genes": genes, "src": src,
                    "matched": (d or {}).get("name", "")}

# ---------- 4. recent_trials.csv ----------
rows = []
for nct, t in sorted(trials.items()):
    base = {"nct": nct, "title": t.get("briefTitle"), "phase": t.get("phase"),
            "status": t.get("overallStatus"), "start_date": t.get("startDate"),
            "conditions": "; ".join(t.get("conditions") or [])}
    ivs = [(k, v) for k, v in names.items() if nct in v["ncts"]]
    if not ivs:
        rows.append({**base, "intervention": "; ".join(t.get("interventionNames") or []),
                     "drug_chembl_id": "", "target_genes": "", "target_source": "UNVERIFIED"})
    for k, v in ivs:
        di = drug_info.get(k, {"chembl": "", "genes": [], "src": "UNVERIFIED"})
        rows.append({**base, "intervention": v["name"], "drug_chembl_id": di["chembl"],
                     "target_genes": ";".join(di["genes"]), "target_source": di["src"]})
rt = pd.DataFrame(rows)
rt.to_csv(OUT / "recent_trials.csv", index=False)

# ---------- 5. ot_gaps.csv ----------
def ranks(path):
    df = pd.read_csv(path).sort_values("ot_overall", ascending=False).drop_duplicates("symbol")
    return dict(zip(df["symbol"], range(1, len(df) + 1)))

cd, ibd = ranks(ROOT / "data/priors/opentargets_crohn.csv"), ranks(ROOT / "data/priors/opentargets_ibd.csv")
g = {}
for _, r in rt[rt.target_source == "amass_moa"].iterrows():
    for gene in r.target_genes.split(";"):
        e = g.setdefault(gene, {"ncts": set(), "ph": 0, "drugs": set()})
        e["ncts"].add(r.nct); e["drugs"].add(r.intervention)
        e["ph"] = max(e["ph"], PH_NUM.get(r.phase, 0))
inv = {v: k for k, v in PH_NUM.items()}
gap = pd.DataFrame([{"target_gene": gene, "n_trials": len(e["ncts"]), "max_phase": inv[e["ph"]],
                     "drugs": "; ".join(sorted(e["drugs"])),
                     "example_ncts": ";".join(sorted(e["ncts"])[:5]),
                     "cd_rank": cd.get(gene), "ibd_rank": ibd.get(gene)} for gene, e in g.items()])
if len(gap):
    gap["in_cd_top100"] = gap.cd_rank.notna() & (gap.cd_rank <= 100)
    gap["in_ibd_top100"] = gap.ibd_rank.notna() & (gap.ibd_rank <= 100)
    gap["_both_out"] = ~(gap.in_cd_top100 | gap.in_ibd_top100)
    gap = gap.sort_values(["_both_out", "in_cd_top100", "n_trials"], ascending=[False, True, False]).drop(columns="_both_out")
    for c in ("cd_rank", "ibd_rank"):
        gap[c] = gap[c].astype("Int64")
gap.to_csv(OUT / "ot_gaps.csv", index=False)

stats = {"api_calls_this_run": STATS["calls"], "cached_responses_reused": STATS["cached"],
         "trial_queries": query_counts, "non_nct_records_dropped": n_non_nct,
         "unique_trials": len(trials), "unique_interventions": len(names),
         "interventions_with_moa": sum(d["src"] == "amass_moa" for d in drug_info.values()),
         "interventions_drugcore_hit_no_moa": sum(bool(d["chembl"]) and d["src"] != "amass_moa" for d in drug_info.values()),
         "interventions_no_drugcore_match": sorted(names[k]["name"] for k, d in drug_info.items() if not d["chembl"]),
         "interventions_skipped_budget": skipped, "drug_lookup_calls": n_drug_calls,
         "n_target_genes": len(gap)}
(OUT / "run_stats.json").write_text(json.dumps(stats, indent=1))
print(json.dumps({k: v for k, v in stats.items() if k != "trial_queries"}, indent=1))
