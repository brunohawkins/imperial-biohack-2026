#!/usr/bin/env python3
"""T3: per-gene IBD trial tables from the SAVED Amass responses only.

Reads ``outputs/fable/api/amass2/trial_<GENE>.json`` (30 files; no new Amass
calls). Each file is one Amass response: ``response.data`` is a list of
clinicaltrials_gov records. Writes:

* ``outputs/fable/v5_ibd_trials_amass.csv`` -- one row per (gene, trial):
  gene (from the file name), nct, title, phase, overallStatus, whyStopped
  (empty when absent/null, never invented), conditions, interventions,
  start_date, ibd_condition (True when conditions or conditionMeshTerms mention
  Crohn, ulcerative colitis, colitis or inflammatory bowel).
* ``outputs/fable/v5_ibd_trials_amass_summary.csv`` -- per gene: n_ibd_trials,
  max_phase, statuses, example NCTs.

Fields absent from the records (present as keys but always null/empty, or not
present): ``lastKnownStatus`` (null), ``acronym`` (null), ``createDate``,
``resultsFirstPostDate``. ``whyStopped`` exists as a key but is null on every
non-terminated record -- we keep it verbatim. ``interventions`` is taken from
``interventionNames`` (the records carry no ``interventions`` field);
``conditions`` and ``conditionMeshTerms`` are string lists.

    PYTHONPATH=src python src/fable/t3_trials_from_saved.py
"""
from __future__ import annotations
import json
import re
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parents[2]
SRC = R / "outputs/fable/api/amass2"
OUT = R / "outputs/fable"

IBD_RE = re.compile(r"crohn|ulcerative colitis|colitis|inflammatory bowel", re.I)
PHASE_ORDER = {"PHASE4": 4, "PHASE3": 3, "PHASE2": 2, "PHASE1": 1,
               "EARLY_PHASE1": 0, "NA": -1, "": -1}


def max_phase(phases: list[str]) -> str:
    vals = [p for p in phases if p]
    return max(vals, key=lambda p: PHASE_ORDER.get(p, -1), default="")


def main() -> None:
    rows = []
    for path in sorted(SRC.glob("trial_*.json")):
        gene = path.stem.removeprefix("trial_")
        data = json.loads(path.read_text())
        for rec in data.get("response", {}).get("data", []):
            conditions = rec.get("conditions") or []
            mesh = rec.get("conditionMeshTerms") or []
            text = " ".join(str(c) for c in conditions + mesh)
            rows.append({
                "gene": gene,
                "nct": rec.get("nctId") or rec.get("registryId") or "",
                "title": rec.get("briefTitle") or rec.get("officialTitle") or "",
                "phase": rec.get("phase") or "",
                "overallStatus": rec.get("overallStatus") or "",
                "whyStopped": rec.get("whyStopped") or "",
                "conditions": "; ".join(conditions),
                "interventions": "; ".join(rec.get("interventionNames") or []),
                "start_date": rec.get("startDate") or "",
                "ibd_condition": bool(IBD_RE.search(text)),
            })
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "v5_ibd_trials_amass.csv", index=False)

    ibd = df[df.ibd_condition]
    summary = ibd.groupby("gene").agg(
        n_ibd_trials=("nct", "size"),
        max_phase=("phase", lambda s: max_phase(list(s))),
        statuses=("overallStatus", lambda s: "; ".join(sorted(set(s)))),
        example_ncts=("nct", lambda s: "; ".join(list(s)[:3])),
    ).reset_index().sort_values("n_ibd_trials", ascending=False)
    summary.to_csv(OUT / "v5_ibd_trials_amass_summary.csv", index=False)

    print(f"genes: {df.gene.nunique()}, trial rows: {len(df)}, IBD rows: {len(ibd)}")
    print(summary.head(15).to_string(index=False))
    missing = df.isna().sum().add((df == "").sum()).clip(upper=1)
    print("\nempty-field counts:", df.eq("").sum().to_dict())


if __name__ == "__main__":
    main()
