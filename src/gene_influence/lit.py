#!/usr/bin/env python3
"""Literature / drug check (Amass) for new top upstream genes, with the target_clf rules.

    python src/gene_influence/lit.py [--n 50] [--budget 3000]

Genes: the top 100 by upstream score (results/gene_influence/top100_upstream.csv) that are not in
v3 or the OT-Crohn top 100, in rank order, at most --n. Evidence and classes come from
src/target_clf/lit_check.py (check/classify): every PMID and trial ID is taken from a returned
Amass record (cached in outputs/amass_cache/), none is typed in. The comparison group is the
random-universe control already checked with the same rules (results/target_clf/lit_check_control.csv).

Writes results/gene_influence/lit_check.csv and lit_check_evidence.json.
"""
from __future__ import annotations
import argparse
import json
import pathlib
import sys
import pandas as pd
from scipy.stats import fisher_exact

R = pathlib.Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(R / "src/target_clf"))
sys.path.insert(0, str(R / "src"))
import common as C  # noqa: E402
import lit_check as LC  # noqa: E402
import amass_client as A  # noqa: E402

RES = R / "results/gene_influence"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=50)
    ap.add_argument("--budget", type=float, default=3000)
    a = ap.parse_args()
    excl = set(C.lists()["v3"]) | set(C.lists()["OT_crohn_top100"])
    top = pd.read_csv(RES / "top100_upstream.csv")
    top["rank"] = range(1, len(top) + 1)
    genes = top[~top.gene_id.isin(excl)].head(a.n)
    names = LC.gene_names()
    start = A.credits()
    print(f"{len(genes)} genes; Amass credits {start:.0f}, budget {a.budget:.0f}")
    rows, evid = [], {}
    for i, r in enumerate(genes.itertuples()):
        if i % 10 == 0 and start - A.credits() > a.budget - 60:
            print(f"budget reached after {i} genes")
            break
        ev = LC.check(r.symbol, r.gene_id, names.get(r.gene_id))
        cls, basis = LC.classify(ev)
        evid[r.symbol] = ev
        P = ev["papers"]
        rows.append({"rank": r.rank, "symbol": r.symbol, "gene_id": r.gene_id, "class": cls, "basis": basis,
                     "is_ifn_hallmark": r.is_ifn_hallmark, "is_tf": r.is_tf, "in_program": r.in_program,
                     "n_ibd_papers": len(P), "n_functional": sum(v["functional"] for v in P.values()),
                     "n_genetic": sum(v["genetic"] for v in P.values()), "n_drugs": len(ev["drugs"]),
                     "n_ibd_trials": len(ev["trials"]), "pmids": ";".join(list(P)[:8]),
                     "paper_titles": " | ".join(f"{k}: {v['title'][:90]}" for k, v in list(P.items())[:2])})
        print(f"  {r.rank:3d} {r.symbol:10s} {cls:15s} papers {len(P):2d} drugs {len(ev['drugs']):2d}  {basis[:60]}")
    out = pd.DataFrame(rows)
    out.to_csv(RES / "lit_check.csv", index=False)
    (RES / "lit_check_evidence.json").write_text(json.dumps(evid, indent=1))
    ctrl = pd.read_csv(R / "results/target_clf/lit_check_control.csv")
    good = lambda d: d["class"].isin(["validated", "strong biology"])
    t = [[good(out).sum(), (~good(out)).sum()], [good(ctrl).sum(), (~good(ctrl)).sum()]]
    orr, p = fisher_exact(t)
    print(out["class"].value_counts().to_dict(), f"\nvalidated/strong {t[0][0]}/{len(out)} vs control {t[1][0]}/{len(ctrl)}: "
          f"OR {orr:.2f}, Fisher p {p:.3g}; credits spent {start - A.credits():.0f}")
    (RES / "lit_summary.json").write_text(json.dumps({"n": len(out), "classes": out["class"].value_counts().to_dict(),
        "good": int(t[0][0]), "control_good": int(t[1][0]), "control_n": len(ctrl), "odds_ratio": orr, "fisher_p": p,
        "control_classes": ctrl["class"].value_counts().to_dict()}, indent=1, default=float))


if __name__ == "__main__":
    main()
