#!/usr/bin/env python3
"""Gene sets for the Geneformer gene-influence screen (src/gene_influence/).

    python src/gene_influence/sets.py   # -> results/gene_influence/gene_sets.json

All genes are Ensembl IDs. Sets:
  candidates      the target_clf screen universe (results/target_clf/screen_genes.txt: PINNACLE
                  labels, v3, v5_final, OT-Crohn top 100, the 1,000 knockout candidates); the
                  Modal step keeps those Geneformer tokenises in enough of the influence cells
  v3              submitted v3 list
  screen_nulls    the 300 expression-matched null genes of the earlier Geneformer deletion screen
                  (outputs/target_clf/gf_deletion_genes.parquet); reused as controls
  program/<type>  inflamed program: replicated (same sign, p < 0.05 in Discovery and Replication)
                  up-regulated donor-pseudobulk DE genes, CD_inflamed vs Healthy, per cell type
  tf/<TF>         CollecTRI (OmniPath) high-confidence targets: >= 2 distinct PMIDs and curation
                  effort >= 3, TFs with >= 5 such targets
  ligand/<L>      known downstream programs for the ligands, which CollecTRI cannot cover:
                  TNF, IL1B -> MSigDB Hallmark TNF-alpha signalling via NF-kB;
                  OSM -> Hallmark IL-6/JAK/STAT3 signalling; STAT1 also gets Hallmark IFN-gamma
                  response as a secondary set (ligand_or_pathway/STAT1_IFNG)
"""
from __future__ import annotations
import json
import pathlib
import sys
import pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(R / "src/target_clf"))
import common as C  # noqa: E402

OUT = R / "results/gene_influence"
TYPES = ["Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+"]
MIN_PMID, MIN_EFFORT, MIN_TARGETS = 2, 3, 5
HALLMARK = {"TNF": "TNF-alpha Signaling via NF-kB", "IL1B": "TNF-alpha Signaling via NF-kB",
            "OSM": "IL-6/JAK/STAT3 Signaling", "STAT1_IFNG": "Interferon Gamma Response"}


def ens(symbols) -> list[str]:
    return list(dict.fromkeys(e for e in C.to_ens(symbols) if e))


def collectri_hc() -> pd.DataFrame:
    c = pd.read_csv(C.EXT / "collectri_curation.tsv", sep="\t")
    c["n_pmid"] = c.references.fillna("").map(lambda s: len({x.split(":")[-1] for x in s.split(";") if x}))
    c = c[c.is_directed & (c.n_pmid >= MIN_PMID) & (c.curation_effort >= MIN_EFFORT)].copy()
    c["tf"], c["target"] = C.to_ens(c.source_genesymbol), C.to_ens(c.target_genesymbol)
    c = c.dropna(subset=["tf", "target"])
    c = c[c.tf != c.target].drop_duplicates(["tf", "target"])
    n = c.groupby("tf").size()
    return c[c.tf.isin(n[n >= MIN_TARGETS].index)]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    de = pd.read_csv(R / "results/de_focus_annotated.csv.gz")
    up = de[de.replicated & (de.log2FoldChange > 0) & de.label.isin(TYPES)]
    hc = collectri_hc()
    gmt = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2:] for l in (C.EXT / "msigdb_hallmark_2020.gmt").read_text().splitlines()}
    nulls = pd.read_parquet(R / "outputs/target_clf/gf_deletion_genes.parquet").query("kind == 'null'").gene_id.tolist()
    sets = {"candidates": (R / "results/target_clf/screen_genes.txt").read_text().split(),
            "v3": C.lists()["v3"], "screen_nulls": nulls,
            **{f"program/{t}": up[up.label == t].gene_id.drop_duplicates().tolist() for t in TYPES},
            **{f"tf/{tf}": g.target.tolist() for tf, g in hc.groupby("tf")},
            **{f"ligand/{k}": [g for g in ens(gmt[v]) if g != C.to_ens([k.split("_")[0]])[0]] for k, v in HALLMARK.items()}}
    sym = C.ens_to_symbol()
    meta = {"tf_symbols": {tf: sym.get(tf, tf) for tf in hc.tf.unique()},
            "ligand_genes": {k: C.to_ens([k.split("_")[0]])[0] for k in HALLMARK}}
    (OUT / "gene_sets.json").write_text(json.dumps({"sets": sets, "meta": meta}))
    hc[["tf", "target", "source_genesymbol", "target_genesymbol", "n_pmid", "curation_effort", "consensus_stimulation",
        "consensus_inhibition"]].to_csv(OUT / "collectri_high_confidence.csv", index=False)
    print({k: len(v) for k, v in sets.items() if not k.startswith("tf/")})
    print(f"CollecTRI high-confidence: {len(hc)} pairs, {hc.tf.nunique()} TFs, {hc.target.nunique()} targets")


if __name__ == "__main__":
    main()
