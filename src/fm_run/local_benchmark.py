#!/usr/bin/env python3
"""Local, non-circular benchmark: is our ranking any good before we spend a submission?

The trap: ranking with clinical precedence and PINNACLE, then scoring against
clinical precedence and PINNACLE, measures nothing. So each ranking here is
scored only against gold standards it did NOT use as input.

    python src/fm_run/local_benchmark.py
"""
from __future__ import annotations
import pathlib
import sys
import numpy as np
import pandas as pd

R = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(R / "src"))
from pipeline.benchmark import evaluate, load_gold_standards  # noqa: E402
from pipeline.genefilter import is_excluded  # noqa: E402

SC = R / "outputs/scores"


def channel(name: str) -> pd.Series:
    df = pd.read_parquet(SC / f"{name}.parquet")
    return df.set_index("ensembl_id")["score"]


def fuse(weights: dict[str, float], universe: pd.Index) -> list[str]:
    tot = pd.Series(0.0, index=universe)
    for name, w in weights.items():
        s = channel(name).reindex(universe)
        tot += s.rank(pct=True).fillna(0.0) * w
    return list(tot.sort_values(ascending=False).index)


def main() -> None:
    syms = pd.concat([pd.read_parquet(p)[["ensembl_id", "gene_symbol"]]
                      for p in SC.glob("*.parquet")]).drop_duplicates("ensembl_id")
    keep = syms[~syms.gene_symbol.astype(str).map(is_excluded)]
    universe = pd.Index(keep.ensembl_id.unique())
    gold = load_gold_standards()

    v0 = pd.read_csv(R / "outputs/submission_v0.csv")
    s2e = dict(zip(syms.gene_symbol, syms.ensembl_id))
    v0_ids = [s2e[g] for g in v0.gene_symbol if g in s2e]

    rankings = {
        # what the leaderboard's 11.72 baseline is doing
        "DE only": (fuse({"dge": 1.0}, universe), "fair vs both"),
        # no clinical / PINNACLE input -> fair against both gold standards
        "genetics + DE": (fuse({"genetics": 2.5, "dge": 1.5}, universe), "fair vs both"),
        # uses PINNACLE, so only fair against Open Targets clinical
        "genetics + DE + PINNACLE": (
            fuse({"genetics": 2.5, "dge": 1.5, "pinnacle": 2.0}, universe),
            "fair vs OT only"),
        # uses everything -> circular against both; an upper bound, not a result
        "full v0 (circular)": (v0_ids, "CIRCULAR"),
    }

    rows = []
    for name, (ids, note) in rankings.items():
        for gname, g in gold.items():
            res = evaluate(ids, g, nulls=("random",), n_null=200, n_boot=200)
            obs = res[res.kind == "observed"].set_index("metric")["value"]
            nul = res[res.kind == "random"].set_index("metric")["value"]
            rows.append({"ranking": name, "gold": gname, "note": note,
                         "recall@100": round(obs["recall@100"], 3),
                         "hits@20": int(obs["hits@20"]),
                         "precision@25": round(obs["precision@25"], 2),
                         "mechanisms@100": int(obs["mechanisms@100"]),
                         "random recall@100": round(nul["recall@100"], 3)})
    out = pd.DataFrame(rows)
    pd.set_option("display.width", 200)
    print(out.to_string(index=False))
    out.to_csv(R / "outputs/local_benchmark.csv", index=False)


if __name__ == "__main__":
    main()
