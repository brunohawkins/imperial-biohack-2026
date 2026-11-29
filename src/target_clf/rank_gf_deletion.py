#!/usr/bin/env python3
"""Rank the target_clf Geneformer deletion screen with src/models/rank_deletion.py's statistics.

    python src/target_clf/rank_gf_deletion.py   # -> results/target_clf/gf_deletion_ranking[_by_label].csv
"""
import pathlib
import sys
import pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(R / "src/models"))
from rank_deletion import cell_metrics, rank  # noqa: E402

df = cell_metrics(pd.read_parquet(R / "outputs/target_clf/gf_deletion.parquet"))
genes = pd.read_parquet(R / "outputs/target_clf/gf_deletion_genes.parquet")
ok = df.groupby("gene_id")["individual_id"].nunique() >= 5
df = df[df["gene_id"].isin(ok[ok].index)]
out = R / "results/target_clf"
pooled, by_label = rank(df, genes, [], "rel", 25), rank(df, genes, ["label"], "rel", 25)
pooled.to_csv(out / "gf_deletion_ranking.csv", index=False, float_format="%.5g")
by_label.to_csv(out / "gf_deletion_ranking_by_label.csv", index=False, float_format="%.5g")
print(f"{len(pooled)} genes ranked; top 15:")
print(pooled[["rank", "symbol", "margin", "z", "p_null", "mean_rel", "n_donors"]].head(15).to_string(index=False))
