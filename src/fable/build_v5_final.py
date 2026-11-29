#!/usr/bin/env python3
"""T1 driver: cost table, penalty sensitivity, diff, and proxy-score comparison for v5-final.

The submission lists themselves are built by ``python -m rankopt.optimise``;
this script produces only the supporting tables under ``outputs/rankopt_amass/``.

    PYTHONPATH=src python src/fable/build_v5_final.py
"""
from __future__ import annotations
import pathlib
import sys
import pandas as pd

R = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(R / "src"))
sys.path.insert(0, str(R / "src/fable"))

from rankopt import amass_rules, calibrate, optimise  # noqa: E402
from rankopt.partitions import partition_sets  # noqa: E402
from pipeline.paths import OUTPUT_DIR  # noqa: E402
import proxy_score  # noqa: E402

OUT = OUTPUT_DIR / "rankopt_amass"
FINAL = OUTPUT_DIR / "submission_v5_final.csv"
RANKOPT = OUTPUT_DIR / "submission_v5.csv"
CAL = OUTPUT_DIR / "fable/A_list/submission_v5_final_calibrated.csv"


def cd_ibd_ranks():
    cd = pd.read_csv(R / "data/priors/opentargets_crohn.csv").sort_values("ot_overall", ascending=False)
    ibd = pd.read_csv(P := R / "data/priors/opentargets_ibd.csv").sort_values("ot_overall", ascending=False)
    cd_rank = {s: i + 1 for i, s in enumerate(cd.symbol)}
    ibd_rank = {s: i + 1 for i, s in enumerate(ibd.symbol)}
    return cd_rank, ibd_rank


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    prior = optimise.equal_prior()
    table, sets = optimise.gene_table(prior), partition_sets()

    cost = amass_rules.cost_table(table, sets, prior)
    cost.to_csv(OUT / "amass_rule_cost.tsv", sep="\t", index=False)
    print("amass_rule_cost:\n" + cost.round(2).to_string(index=False))

    sens, lists = amass_rules.penalty_sensitivity(table, sets, prior)
    sens.to_csv(OUT / "nodrug_penalty_sensitivity.tsv", sep="\t", index=False)
    print("\nsensitivity:\n" + sens.round(2).to_string(index=False))
    verdicts = amass_rules.load_verdicts()
    for x, ids in lists.items():
        symbols = table.loc[ids, "gene_symbol"]
        tag = f"{x:g}".replace(".", "p")
        pd.DataFrame(
            {"rank": range(1, len(ids) + 1), "gene": list(symbols), "ensembl_id": ids}
        ).to_csv(OUT / f"sensitivity_nodrug_{tag}.csv", index=False)

    cd_rank, ibd_rank = cd_ibd_ranks()
    new = set(pd.read_csv(FINAL).sort_values("rank").gene.astype(str))
    old = set(pd.read_csv(RANKOPT).sort_values("rank").gene.astype(str))
    rows = []
    for g in sorted(new - old):
        reason = "in: drug-bonus hit" if verdicts.get(g) == "drug-backed" else "in: replaces penalised/avoided gene"
        rows.append({"gene": g, "in_out": "in", "cd_rank": cd_rank.get(g, ""), "ibd_rank": ibd_rank.get(g, ""),
                     "amass_verdict": verdicts.get(g, ""), "reason": reason})
    for g in sorted(old - new):
        if g in amass_rules.EXPECTED_AVOID:
            reason = "out: Amass avoid list"
        elif verdicts.get(g) == "no drug route":
            reason = "out: no drug route, penalised"
        else:
            reason = "out: displaced"
        rows.append({"gene": g, "in_out": "out", "cd_rank": cd_rank.get(g, ""), "ibd_rank": ibd_rank.get(g, ""),
                     "amass_verdict": verdicts.get(g, ""), "reason": reason})
    diff = pd.DataFrame(rows)
    diff.to_csv(OUT / "diff_final_vs_rankopt.csv", index=False)
    print("\ndiff vs v5-rankopt:\n" + diff.to_string(index=False))

    # no avoid gene in either final list
    for path in (FINAL, CAL):
        genes = set(pd.read_csv(path).gene.astype(str))
        bad = genes & amass_rules.EXPECTED_AVOID
        assert not bad, f"{path}: avoid-list genes present: {bad}"
    print("\nno avoid gene in submission_v5_final.csv or submission_v5_final_calibrated.csv")

    px = proxy_score.proxies()
    score_rows = []
    for name, path in [
        ("v4", R / "outputs/submission_v4.csv"),
        ("v5_amass", R / "outputs/submission_v5_amass.csv"),
        ("v5_rankopt", RANKOPT),
        ("v5_final", FINAL),
        ("v5_final_calibrated", CAL),
        ("v5b", R / "outputs/fable/A_list/submission_v5b.csv"),
    ]:
        d = pd.read_csv(path).sort_values("rank")
        col = "gene_symbol" if "gene_symbol" in d else "gene"
        score_rows.append(proxy_score.score(name, d[col].astype(str).tolist(), px))
    st = pd.DataFrame(score_rows)
    st.to_csv(OUT / "comparison_proxy_score.csv", index=False)
    show = ["list", "CD_hits", "CD_recovery", "IBD_hits", "IBD_recovery", "IBDgen_hits",
            "IBDgen_recovery", "worst_recovery", "fine_mechanisms_24", "axes_ge4_of_7"]
    print("\n" + st[show].to_string(index=False))


if __name__ == "__main__":
    main()
