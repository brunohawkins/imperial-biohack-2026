"""Lane C: gather Amass drug / trial / literature evidence for genes around the OT cutoff.

Gene pool = Open Targets Crohn's rank 80-150  UNION  OT IBD top-150 genes not in the Crohn's top 100.
Gathers and tabulates only; no ranking decisions.

Run from repo root:
    uv run --no-project --with pandas python src/fable/lane_c_cutoff_evidence.py
Raw responses are cached under outputs/fable/api/amass_C/ (one JSON per query) so reruns resume.
"""
import json
import re
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, "/Users/tinlokisaaclai/Biohack/imperial-biohack-2026-amass/src")
import amass_client as A  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "outputs/fable/api/amass_C"
OUT = ROOT / "outputs/fable/C_cutoff_evidence"
RAW.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

STAGE_ORDER = {"APPROVAL": 7, "PHASE4": 7, "PHASE3": 6, "PHASE2/PHASE3": 5.5, "PHASE2_3": 5.5,
               "PHASE2": 5, "PHASE1/PHASE2": 4.5, "PHASE1_2": 4.5, "PHASE1": 4, "EARLY_PHASE1": 3.5,
               "CLINICAL": 3, "PRECLINICAL": 2, "UNKNOWN": 0}
IBD_RE = re.compile(r"crohn|ulcerative colitis|colitis,? ulcerative|inflammatory bowel|\bIBD\b", re.I)
COLITIS_RE = re.compile(r"colitis|crohn|inflammatory bowel|\bIBD\b|enterocolitis|ileitis", re.I)
SALT_RE = re.compile(r"\b(HYDROCHLORIDE|DIHYDROCHLORIDE|HCL|FUMARIC ACID|FUMARATE|ARGININE|SODIUM|POTASSIUM|"
                     r"CALCIUM|MESYLATE|MALEATE|TOSYLATE|CITRATE|PHOSPHATE|SULFATE|LAURYL SULFATE|ACETATE|"
                     r"TARTRATE|SUCCINATE|BESYLATE|HYDROBROMIDE|MONOHYDRATE|HYDRATE|ANHYDROUS|L-LYSINE|"
                     r"MEGLUMINE|TROMETHAMINE|BITARTRATE|DIMESYLATE|HEMIFUMARATE)\b", re.I)

N_CALLS = {"api": 0, "cached": 0}


def slug(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")[:90]


def cached_search(core, query, limit):
    f = RAW / f"{core}__{slug(query)}.json"
    if f.exists():
        N_CALLS["cached"] += 1
        return json.loads(f.read_text())["response"]
    resp = A.search(core, query, limit=limit)  # client retries on 429; raises if still limited
    N_CALLS["api"] += 1
    f.write_text(json.dumps({"core": core, "query": query, "response": resp}, indent=1))
    time.sleep(0.3)
    return resp


def stage_val(s):
    return STAGE_ORDER.get((s or "UNKNOWN").upper(), 0)


def base_name(name):
    return re.sub(r"\s+", " ", SALT_RE.sub("", name or "")).strip().upper()


def n_indications(desc):
    m = re.search(r"(\d+) approved and (\d+) investigational", desc or "")
    return int(m.group(1)) + int(m.group(2)) if m else 0


def ranks():
    cd = pd.read_csv(ROOT / "data/priors/opentargets_crohn.csv").sort_values("ot_overall", ascending=False, kind="stable").reset_index(drop=True)
    ibd = pd.read_csv(ROOT / "data/priors/opentargets_ibd.csv").sort_values("ot_overall", ascending=False, kind="stable").reset_index(drop=True)
    cd_rank = {s: i + 1 for i, s in reversed(list(enumerate(cd.symbol)))}  # first occurrence wins
    ibd_rank = {s: i + 1 for i, s in reversed(list(enumerate(ibd.symbol)))}
    ens = {**dict(zip(ibd.symbol, ibd.gene_id)), **dict(zip(cd.symbol, cd.gene_id))}
    a = list(cd.symbol[79:150])
    top100 = set(cd.symbol[:100])
    b = [s for s in ibd.symbol[:150] if s not in top100]
    pool = list(dict.fromkeys(a + b))
    return pool, cd_rank, ibd_rank, ens


def drug_targets(d):
    out = []
    for m in d.get("mechanismsOfAction") or []:
        for t in m.get("targets") or []:
            out.append((t.get("symbol"), t.get("ensemblId")))
    return out


def drug_hits(gene, ensg):
    """Rule: keep a drugcore record only if one of its mechanismsOfAction targets has
    symbol == gene (exact, case-insensitive) or ensemblId == the gene's Ensembl ID."""
    resp = cached_search("drugcore", gene, 10)
    data = resp.get("data", [])
    keep = [d for d in data if any((s or "").upper() == gene.upper() or (e and e == ensg)
                                   for s, e in drug_targets(d))]
    return data, keep


def drug_terms(d):
    terms = {base_name(d.get("name")), (d.get("name") or "").upper()}
    terms |= {s.upper() for s in (d.get("synonyms") or []) if len(s) >= 5}
    terms |= {s.upper() for s in (d.get("tradeNames") or []) if len(s) >= 5}
    return {t for t in terms if t}


def trial_mentions_drug(t, terms):
    blob = " ".join([*(t.get("interventionNames") or []), *(t.get("interventionMeshTerms") or []),
                     t.get("briefTitle") or "", t.get("officialTitle") or ""]).upper()
    return any(term in blob for term in terms)


def trial_is_ibd(t):
    return bool(IBD_RE.search(" ".join([*(t.get("conditions") or []), *(t.get("conditionMeshTerms") or [])])))


def phase_num(p):
    nums = [int(x) for x in re.findall(r"\d", p or "")]
    return max(nums) if nums else (0.5 if p and "EARLY" in p.upper() else 0)


def trials_for(drug):
    name = base_name(drug["name"]).lower()
    terms = drug_terms(drug)
    # Search is semantic, so it nearly always returns *something*; "returns nothing" is therefore
    # interpreted as "no IBD trial naming this drug", which triggers the "<drug> Crohn" fallback.
    data = list(cached_search("trialcore", f"{name} inflammatory bowel disease", 10).get("data", []))
    used = [f"{name} inflammatory bowel disease"]
    ibd_drug = [t for t in data if trial_is_ibd(t) and trial_mentions_drug(t, terms)]
    if not ibd_drug:
        data += cached_search("trialcore", f"{name} Crohn", 10).get("data", [])
        used.append(f"{name} Crohn")
    uniq = {tid(t): t for t in data}
    ibd = [t for t in uniq.values() if trial_is_ibd(t)]
    ibd_drug = [t for t in ibd if trial_mentions_drug(t, terms)]
    return ibd_drug, len(ibd) - len(ibd_drug), len(uniq), used


def tid(t):
    return t.get("nctId") or t.get("registryId") or t.get("amassId")


def gene_mentioned(gene, text):
    return bool(re.search(rf"(?<![A-Za-z0-9]){re.escape(gene)}(?![A-Za-z0-9])", text, re.I))


def papers_for(gene):
    resp = cached_search("biomedcore", f"{gene} colitis knockout mice", 5)
    data = resp.get("data", [])
    hits = []
    for p in data:
        text = f"{p.get('title') or ''} {p.get('abstract') or ''}"
        if gene_mentioned(gene, text) and COLITIS_RE.search(text):
            hits.append(p)
    return data, hits


def main():
    pool, cd_rank, ibd_rank, ens = ranks()
    print(f"gene pool: {len(pool)}")
    rows = []
    for i, g in enumerate(pool, 1):
        notes = []
        try:
            raw_drugs, drugs = drug_hits(g, ens.get(g))
            if raw_drugs and not drugs:
                notes.append(f"{len(raw_drugs)} drugcore hits, none target {g}")
            drugs_sorted = sorted(drugs, key=lambda d: (-stage_val(d.get("maxClinicalStage")),
                                                        -n_indications(d.get("description"))))
            best_stage = drugs_sorted[0].get("maxClinicalStage") if drugs_sorted else ""
            # pick up to 2 distinct parent drugs (salts collapsed) with highest stage
            picked, seen = [], set()
            for d in drugs_sorted:
                b = base_name(d["name"])
                if b not in seen:
                    seen.add(b)
                    picked.append(d)
                if len(picked) == 2:
                    break
            trials, n_other = {}, 0
            for d in picked:
                tr, other, nret, used = trials_for(d)
                n_other += other
                for t in tr:
                    trials[tid(t)] = t
            if n_other:
                notes.append(f"{n_other} IBD trials returned not naming the queried drug (excluded)")
            if picked:
                notes.append("trial drugs: " + ",".join(base_name(d["name"]) for d in picked))
            tlist = sorted(trials.values(), key=lambda t: -phase_num(t.get("phase")))
            papers_raw, papers = papers_for(g)
        except RuntimeError as e:
            print(f"STOPPED at gene {i} ({g}): {e}")
            notes.append(f"API error: {e}")
            rows.append({"gene": g, "cd_rank": cd_rank.get(g, ""), "ibd_rank": ibd_rank.get(g, ""), "notes": "; ".join(notes)})
            break
        rows.append({
            "gene": g,
            "cd_rank": cd_rank.get(g, ""),
            "ibd_rank": ibd_rank.get(g, ""),
            "n_drugs": len(drugs),
            "best_stage": best_stage,
            "drugs": ";".join(f"{d['name']}:{d.get('chemblId')}" for d in drugs_sorted),
            "n_ibd_trials": len(tlist),
            "max_ibd_phase": (tlist[0].get("phase") or "NA") if tlist else "",
            "ncts": ";".join(tid(t) for t in tlist),
            "trial_statuses": ";".join(f"{tid(t)}:{t.get('phase') or 'NA'}:{t.get('overallStatus') or 'NA'}" for t in tlist),
            "n_colitis_papers": len(papers_raw),
            "pmids": ";".join(str(p.get("pmid") or p.get("doi") or "") for p in papers),
            "paper_titles": " || ".join((p.get("title") or "").strip() for p in papers),
            "notes": "; ".join(notes + ([f"{len(papers)}/{len(papers_raw)} papers mention gene+colitis"] if papers_raw else ["0 biomedcore hits"])),
        })
        print(f"[{i}/{len(pool)}] {g}: drugs={len(drugs)} stage={best_stage} ibd_trials={len(tlist)} papers={len(papers)}/{len(papers_raw)}")
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "cutoff_evidence.csv", index=False)
    print(f"wrote {len(df)} rows; api calls this run={N_CALLS['api']} cached={N_CALLS['cached']}")
    (OUT / "run_stats.json").write_text(json.dumps({**N_CALLS, "n_raw_files_total": len(list(RAW.glob("*.json"))), "n_genes": len(pool), "n_rows": len(df)}, indent=1))


if __name__ == "__main__":
    main()
