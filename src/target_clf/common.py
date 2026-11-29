"""Shared inputs for the gene-level IBD target classifier (src/target_clf/).

Labels: PINNACLE IBD positives (136, plus TNFSF15) = 1, PINNACLE negatives (1,377) = 0.
Universe to score: labelled genes, v3, v5_final, the OT-Crohn top 100 and the knockout
screen's 1000 candidates. Gene keys are Ensembl IDs throughout; symbols only for display.

Reference tables that live on other branches are copied into data/reference_ext/ by
`python src/target_clf/common.py` (from origin/main and origin/devin/fable-targets).
"""
from __future__ import annotations
import functools
import pathlib
import subprocess
import pandas as pd

R = pathlib.Path(__file__).resolve().parent.parent.parent
REF, EXT, OUT = R / "data/reference", R / "data/reference_ext", R / "results/target_clf"
EXTERNAL = {  # file in data/reference_ext -> git object it comes from
    "hgnc_gene_map.tsv": "origin/main:data/reference/hgnc_gene_map.tsv",
    "ibd_mechanisms.tsv": "origin/main:data/reference/ibd_mechanisms.tsv",
    "opentargets_pathways.csv": "origin/main:data/reference/opentargets_pathways.csv",
    "opentargets_target_annotation.csv": "origin/main:data/reference/opentargets_target_annotation.csv",
    "opentargets_ibd_associations.csv": "origin/main:data/reference/opentargets_ibd_associations.csv",
    "submission_v3.csv": "origin/main:outputs/submission_v3.csv",
    "submission_v5_final.csv": "origin/devin/fable-targets:outputs/submission_v5_final.csv",
}
EXTRA_POSITIVES = ["TNFSF15"]


def fetch_external() -> None:
    EXT.mkdir(parents=True, exist_ok=True)
    for name, obj in EXTERNAL.items():
        if not (EXT / name).exists():
            (EXT / name).write_bytes(subprocess.run(["git", "show", obj], cwd=R, check=True, capture_output=True).stdout)


@functools.cache
def symbol_map() -> dict[str, str]:
    """symbol -> Ensembl: atlas var first, then HGNC current, previous and alias symbols."""
    import anndata as ad
    a = ad.read_h5ad(R / "data/helical/ibdverse_focus_val.h5ad", backed="r")
    m = dict(zip(a.var_names.astype(str), a.var["ensembl_id"].astype(str)))
    h = pd.read_csv(EXT / "hgnc_gene_map.tsv", sep="\t").dropna(subset=["ensembl_gene_id"])
    cur = dict(zip(h.symbol, h.ensembl_gene_id))
    old: dict[str, str] = {}
    for col in ("prev_symbol", "alias_symbol"):
        for s, e in zip(h[col].fillna(""), h.ensembl_gene_id):
            for x in filter(None, s.split("|")):
                old.setdefault(x, e)
    return {**old, **cur, **{k: v for k, v in m.items() if k not in cur}}


@functools.cache
def ens_to_symbol() -> dict[str, str]:
    h = pd.read_csv(EXT / "hgnc_gene_map.tsv", sep="\t").dropna(subset=["ensembl_gene_id"])
    return dict(zip(h.ensembl_gene_id, h.symbol))


def to_ens(symbols) -> list[str | None]:
    m = symbol_map()
    return [s if str(s).startswith("ENSG") else m.get(str(s)) for s in symbols]


def labels() -> pd.DataFrame:
    pos = pd.read_csv(REF / "pinnacle_ibd_positives_136_raw.tsv", sep="\t").gene_symbol.tolist() + EXTRA_POSITIVES
    neg = pd.read_csv(REF / "pinnacle_ibd_negatives_1377.tsv", sep="\t").gene_symbol.tolist()
    df = pd.DataFrame({"symbol": pos + neg, "y": [1] * len(pos) + [0] * len(neg)})
    df["gene_id"] = to_ens(df.symbol)
    lost = df[df.gene_id.isna()]
    if len(lost):
        print(f"labels: no Ensembl ID for {len(lost)} genes: {lost.symbol.tolist()}")
    return df.dropna(subset=["gene_id"]).drop_duplicates("gene_id")


def ot_crohn_top(n: int = 100) -> list[str]:
    ot = pd.read_csv(R / "data/priors/opentargets_crohn.csv").sort_values("ot_overall", ascending=False, kind="stable")
    return ot.gene_id.drop_duplicates().head(n).tolist()


def lists() -> dict[str, list[str]]:
    """Comparison lists, as Ensembl IDs in rank order."""
    def sub(path):
        d = pd.read_csv(path)
        col = next(c for c in d.columns if c in ("gene", "gene_symbol", "symbol"))
        if "ensembl_id" in d.columns:
            return [e if isinstance(e, str) and e.startswith("ENSG") else s for e, s in zip(d.ensembl_id, to_ens(d[col]))]
        return [e for e in to_ens(d[col]) if e]
    return {"v3": sub(EXT / "submission_v3.csv"), "v5_final": sub(EXT / "submission_v5_final.csv"),
            "OT_crohn_top100": ot_crohn_top(), "knockout_pca": sub(R / "outputs/submission_pca.csv")}


def knockout_candidates() -> list[str]:
    """The 1000 candidates of the original knockout screens (v1 top 100, then composite_v0)."""
    ev = pd.read_csv(R / "results/gene_evidence.csv", usecols=["gene_id", "excluded", "composite_v0"])
    v1 = pd.read_csv(R / "results/v1/ranking_v1_top100.csv", usecols=["gene_id"])["gene_id"].tolist()
    v0 = ev[~ev["excluded"].fillna(False).astype(bool)].sort_values("composite_v0", ascending=False)["gene_id"].tolist()
    return list(dict.fromkeys(v1 + v0))[:1000]


def universe() -> list[str]:
    lab = labels().gene_id.tolist()
    extra = [g for l in lists().values() for g in l] + knockout_candidates()
    return list(dict.fromkeys(g for g in lab + extra if isinstance(g, str) and g.startswith("ENSG")))


if __name__ == "__main__":
    fetch_external()
    OUT.mkdir(parents=True, exist_ok=True)
    lab = labels()
    u = universe()
    (OUT / "screen_genes.txt").write_text("\n".join(u) + "\n")
    print(f"labels: {lab.y.sum()} positives, {(lab.y == 0).sum()} negatives; universe {len(u)} genes "
          f"-> {OUT.relative_to(R)}/screen_genes.txt")
    for k, v in lists().items():
        print(f"  {k}: {len(v)} genes, {sum(x in set(lab.gene_id) for x in v)} labelled")
