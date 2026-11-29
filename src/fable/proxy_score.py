#!/usr/bin/env python3
"""Score candidate top-100 lists under the leaderboard model (the single scorer every lane uses).

Leaderboard model (outputs/leaderboard/ANALYSIS_2026-11-28_2045.md):
    overlap          = 35 * hits / 100
    ranking quality  = 15 * sum(101 - rank of each hit) / 5050
    hit recovery     = overlap + ranking quality          (out of 50)
Hidden-list stand-ins (top 100 of each, by score):
    CD      Open Targets Crohn's disease, ot_overall          (calibrated: v3 predicted 49 hits, real 48)
    IBD     Open Targets IBD, ot_overall
    IBDgen  Open Targets IBD, ot_genetic_association
Coverage: fine = number of the 24 mechanisms in data/reference/ibd_mechanisms.tsv with >= 1 gene;
          axes = number of the 7 rank_v3.AXES with >= 4 genes.

    PYTHONPATH=src python src/fable/proxy_score.py outputs/submission_v3.csv outputs/submission_v4.csv ...
"""
from __future__ import annotations
import pathlib
import sys
import pandas as pd

R = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(R / "src"))
import rank_v3  # noqa: E402

PRI, REF = R / "data/priors", R / "data/reference"


def proxies() -> dict[str, list[str]]:
    cd = pd.read_csv(PRI / "opentargets_crohn.csv").sort_values("ot_overall", ascending=False)
    ibd = pd.read_csv(PRI / "opentargets_ibd.csv")
    return {
        "CD": cd.symbol.head(100).tolist(),
        "IBD": ibd.sort_values("ot_overall", ascending=False).symbol.head(100).tolist(),
        "IBDgen": ibd.sort_values("ot_genetic_association", ascending=False).symbol.head(100).tolist(),
    }


def read_list(path: str | pathlib.Path) -> list[str]:
    d = pd.read_csv(path).sort_values("rank")
    col = "gene_symbol" if "gene_symbol" in d else "gene"
    return d[col].astype(str).tolist()


def hit_recovery(genes: list[str], hidden: set[str]) -> tuple[int, float, float, float]:
    ranks = [i + 1 for i, g in enumerate(genes[:100]) if g in hidden]
    overlap = 35 * len(ranks) / 100
    rq = 15 * sum(101 - r for r in ranks) / 5050
    return len(ranks), round(overlap, 2), round(rq, 2), round(overlap + rq, 2)


def coverage(genes: list[str]) -> tuple[int, int]:
    fine = pd.read_csv(REF / "ibd_mechanisms.tsv", sep="\t")
    n_fine = fine[fine.gene_symbol.isin(genes)].mechanism.nunique()
    n_axes = sum(sum(rank_v3.GENE2AXIS.get(g) == a for g in genes) >= 4 for a in rank_v3.AXES)
    return int(n_fine), int(n_axes)


def score(name: str, genes: list[str], px: dict[str, list[str]] | None = None) -> dict:
    px = px or proxies()
    row: dict = {"list": name, "n": len(genes)}
    for p, top in px.items():
        h, ov, rq, rec = hit_recovery(genes, set(top))
        row |= {f"{p}_hits": h, f"{p}_overlap": ov, f"{p}_rq": rq, f"{p}_recovery": rec}
    row["worst_recovery"] = min(row[f"{p}_recovery"] for p in px)
    row["fine_mechanisms_24"], row["axes_ge4_of_7"] = coverage(genes)
    return row


def main(paths: list[str]) -> pd.DataFrame:
    px = proxies()
    t = pd.DataFrame([score(pathlib.Path(p).stem, read_list(p), px) for p in paths])
    show = ["list", "CD_hits", "CD_recovery", "IBD_hits", "IBD_recovery", "IBDgen_hits", "IBDgen_recovery",
            "worst_recovery", "fine_mechanisms_24", "axes_ge4_of_7"]
    print(t[show].to_string(index=False))
    return t


if __name__ == "__main__":
    main(sys.argv[1:])
