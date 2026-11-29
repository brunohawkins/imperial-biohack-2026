#!/usr/bin/env python3
"""Gene-level feature table for the IBD target classifier.

    python src/target_clf/features.py        # -> results/target_clf/features.parquet + feature_sets.json

Every feature is tagged with a set. Variant (a) uses only the HONEST sets: atlas data, the
knockout models and protein-level druggability. Variant (b) adds PRIOR: Open Targets, clinical,
genetics and literature evidence.

  knockout_pca   HVG+PCA logistic-regression deletion screen (src/models/pca_deletion.py --tag
                 _target_clf): margin over matched nulls, z, mean shifts, share of donors moved
                 toward Healthy, best per-cell-type margin; attribution = the gene's weight in the
                 linear model (signed and absolute) and HVG membership
  knockout_gf    fine-tuned Geneformer deletion screen (src/target_clf/modal_gf_deletion.py), same
                 statistics via src/models/rank_deletion.py
  gf_context     contextual Geneformer gene embedding: norm and Healthy-vs-inflamed context shift.
                 Similarity to the training-fold positives is computed inside each CV fold
                 (train.py), never here, because it depends on the labels
  de             donor-pseudobulk DE (results/gene_evidence.csv, de_focus_annotated.csv.gz)
  specificity    cell-state specificity (v1 state markers) and tau over the 7 focus cell types
  expression     expression level and detection in focus cells, ambient (epithelial/plasma) level
  druggability   tractability buckets that need no clinical history (small-molecule discovery
                 evidence, antibody-accessible), secreted / membrane location
  tract_clinical tractability buckets that require a compound already in the clinic (any disease):
                 kept out of (a) by default because it partly encodes "is a drug target"; tested
                 as a sensitivity in train.py
  prior          Open Targets IBD/CD/UC association (overall and per datatype), clinical score,
                 curated GWAS, colocalisation, clinical precedence, Amass trials, ligand-receptor
"""
from __future__ import annotations
import json
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import common as C  # noqa: E402

R = C.R
FOCUS = ["Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
         "Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+"]
HONEST = ["knockout_pca", "knockout_gf", "gf_context", "de", "specificity", "expression", "druggability"]


def knockout(rank_csv, by_label_csv, genes_parquet, prefix: str) -> pd.DataFrame:
    if not rank_csv.exists():
        print(f"{prefix}: {rank_csv.name} missing, features left empty")
        return pd.DataFrame(columns=["gene_id"])
    r = pd.read_csv(rank_csv)
    cols = {"margin": "margin", "z": "z", "p_null": "p_null", "mean_rel": "mean_rel", "mean_dp": "mean_dp",
            "mean_dlogodds": "mean_dlogodds", "mean_flip": "mean_flip", "frac_donors_toward_healthy": "frac_toward_healthy"}
    out = r[["gene_id", *[c for c in cols if c in r]]].rename(columns=cols)
    bl = pd.read_csv(by_label_csv)
    out = out.merge(bl.groupby("gene_id").margin.max().rename("best_label_margin"), on="gene_id", how="left")
    out = out.merge(bl.groupby("gene_id").margin.apply(lambda s: (s > 0).mean()).rename("frac_labels_positive"),
                    on="gene_id", how="left")
    g = pd.read_parquet(genes_parquet)
    keep = [c for c in ("in_hvg", "weight") if c in g]
    if keep:
        g = g[["gene_id", *keep]].copy()
        if "weight" in g:
            g["abs_weight"] = g.weight.abs()
        out = out.merge(g, on="gene_id", how="left")
    return out.set_index("gene_id").add_prefix(prefix).reset_index()


def gf_context() -> pd.DataFrame:
    f = R / "outputs/target_clf/gf_gene_emb.npz"
    if not f.exists():
        print("gf_context: gf_gene_emb.npz missing, features left empty")
        return pd.DataFrame(columns=["gene_id"])
    z = np.load(f)
    nh, ni = z["n_healthy"], z["n_inflamed"]
    mh, mi = z["sum_healthy"] / np.maximum(nh, 1)[:, None], z["sum_inflamed"] / np.maximum(ni, 1)[:, None]
    unit = lambda X: X / np.linalg.norm(X, axis=1, keepdims=True).clip(1e-9)
    shift = 1 - (unit(mh) * unit(mi)).sum(1)
    shift[(nh < 20) | (ni < 20)] = np.nan
    m = (z["sum_healthy"] + z["sum_inflamed"]) / np.maximum(nh + ni, 1)[:, None]
    return pd.DataFrame({"gene_id": z["gene_id"].astype(str), "gfctx_shift": shift,
                         "gfctx_norm": np.linalg.norm(m, axis=1), "gfctx_log_cells": np.log10(nh + ni + 1)})


def gene_embeddings(min_cells: int = 20) -> tuple[np.ndarray, np.ndarray]:
    """(gene_ids, centred unit embeddings) for the in-fold similarity feature in train.py."""
    z = np.load(R / "outputs/target_clf/gf_gene_emb.npz")
    n = z["n_healthy"] + z["n_inflamed"]
    ok = n >= min_cells
    E = ((z["sum_healthy"] + z["sum_inflamed"]) / n[:, None])[ok]
    E = E - E.mean(0)
    return z["gene_id"][ok].astype(str), E / np.linalg.norm(E, axis=1, keepdims=True).clip(1e-9)


def de() -> pd.DataFrame:
    ev = pd.read_csv(R / "results/gene_evidence.csv", usecols=["gene_id", "de_best", "de_n_celltypes_repl",
                                                               "de_best_lfc", "de_up_any"])
    ev["de_up_any"] = ev.de_up_any.astype(float)
    d = pd.read_csv(R / "results/de_focus_annotated.csv.gz", usecols=["gene_id", "label", "stat", "padj", "de_score",
                                                                      "replicated", "log2FoldChange"])
    d = d[d.label.isin(FOCUS)]
    agg = d.groupby("gene_id").agg(de_max_stat=("stat", "max"), de_min_stat=("stat", "min"),
                                   de_max_score=("de_score", "max"), de_min_padj=("padj", "min"),
                                   de_n_replicated=("replicated", lambda s: s.fillna(False).astype(bool).sum()),
                                   de_max_lfc=("log2FoldChange", "max"))
    agg["de_neglog10_padj"] = -np.log10(agg.pop("de_min_padj").clip(1e-300))
    return ev.merge(agg.reset_index(), on="gene_id", how="left")


def specificity_expression() -> pd.DataFrame:
    f = pd.read_csv(R / "results/v1/features_v1.csv")
    cpm = f[[f"cpm_I|{l}" for l in FOCUS]].to_numpy(float)
    x = np.log1p(np.nan_to_num(cpm))
    mx = x.max(1)
    tau = np.where(mx > 0, (1 - x / np.where(mx > 0, mx, 1)[:, None]).sum(1) / (len(FOCUS) - 1), np.nan)
    out = pd.DataFrame({"gene_id": f.gene_id, "spec_state_score": f.s_state, "spec_state_log2": f.state_spec_log2,
                        "spec_tau_focus": tau, "expr_log_max_cpm_inflamed": mx, "expr_log_mean_cpm_inflamed": x.mean(1)})
    ev = pd.read_csv(R / "results/v1/evidence_v1.csv", usecols=["gene_id", "focus_max_cpm", "epi_plasma_max_cpm"])
    out = out.merge(ev, on="gene_id", how="left")
    out["expr_log_focus_max_cpm"] = np.log1p(out.pop("focus_max_cpm"))
    out["expr_log_epi_plasma_cpm"] = np.log1p(out.pop("epi_plasma_max_cpm"))
    g = pd.read_parquet(R / "outputs/pca/pca_deletion_genes_target_clf.parquet")[["gene_id", "detection", "mean_pos"]]
    return out.merge(g.rename(columns={"detection": "expr_detection_inflamed", "mean_pos": "expr_mean_rank_pos"}),
                     on="gene_id", how="left")


def druggability() -> tuple[pd.DataFrame, pd.DataFrame]:
    t = pd.read_csv(R / "data/priors/opentargets_tractability.csv")
    a = pd.read_csv(C.EXT / "opentargets_target_annotation.csv").rename(columns={"ensembl_id": "gene_id"})
    honest = t[["gene_id", "sm_discovery", "ab_accessible"]].merge(
        a[["gene_id", "is_secreted", "is_in_membrane"]].drop_duplicates("gene_id"), on="gene_id", how="outer")
    honest = honest.rename(columns={c: f"drug_{c}" for c in honest.columns if c != "gene_id"})
    clin = t[["gene_id", "sm_clinical", "ab_clinical", "other_clinical", "s_tract"]].rename(
        columns={"sm_clinical": "tract_sm_clinical", "ab_clinical": "tract_ab_clinical",
                 "other_clinical": "tract_other_clinical", "s_tract": "tract_score"})
    return honest, clin


def prior() -> pd.DataFrame:
    ev = pd.read_csv(R / "results/v1/evidence_v1.csv", usecols=["gene_id", "ot_overall", "ot_genetic_association",
                                                                "ot_clinical", "ot_literature", "ot_animal_model",
                                                                "clin_score", "paper_gwas", "coloc_pph4", "s_prec",
                                                                "s_amass", "s_lr", "s_gen", "s_clin"])
    ot = pd.read_csv(C.EXT / "opentargets_ibd_associations.csv")
    w = ot.pivot_table(index="ensembl_id", columns="disease", values="overall", aggfunc="max")
    w.columns = [f"ot_assoc_{str(c).lower().replace(' ', '_').replace(chr(39), '')}" for c in w.columns]
    cd = pd.read_csv(R / "data/priors/opentargets_crohn.csv").drop_duplicates("gene_id")
    cd = cd[["gene_id", "ot_overall", "ot_genetic_association", "ot_clinical", "ot_literature"]].add_prefix("cd_").rename(
        columns={"cd_gene_id": "gene_id"})
    a = pd.read_csv(C.EXT / "opentargets_target_annotation.csv").rename(columns={"ensembl_id": "gene_id"})
    stage = a[["gene_id", "max_clinical_stage"]].drop_duplicates("gene_id")
    stage["max_clinical_stage"] = pd.to_numeric(stage.max_clinical_stage, errors="coerce")
    out = ev.merge(w.reset_index().rename(columns={"ensembl_id": "gene_id"}), on="gene_id", how="left")
    return out.merge(cd, on="gene_id", how="left").merge(stage, on="gene_id", how="left")


def main() -> None:
    u = pd.DataFrame({"gene_id": C.universe()})
    lab = C.labels()[["gene_id", "y"]]
    sets: dict[str, list[str]] = {}

    def add(df: pd.DataFrame, name: str) -> None:
        nonlocal u
        df = df.drop_duplicates("gene_id")
        cols = [c for c in df.columns if c != "gene_id"]
        sets[name] = cols
        u = u.merge(df, on="gene_id", how="left")

    add(knockout(R / "results/pca/deletion_ranking_target_clf.csv", R / "results/pca/deletion_ranking_by_label_target_clf.csv",
                 R / "outputs/pca/pca_deletion_genes_target_clf.parquet", "ko_pca_"), "knockout_pca")
    add(knockout(R / "results/target_clf/gf_deletion_ranking.csv", R / "results/target_clf/gf_deletion_ranking_by_label.csv",
                 R / "outputs/target_clf/gf_deletion_genes.parquet", "ko_gf_"), "knockout_gf")
    add(gf_context(), "gf_context")
    add(de(), "de")
    se = specificity_expression()
    add(se[["gene_id", *[c for c in se if c.startswith("spec_")]]], "specificity")
    add(se[["gene_id", *[c for c in se if c.startswith("expr_")]]], "expression")
    honest, clin = druggability()
    add(honest, "druggability")
    add(clin, "tract_clinical")
    add(prior(), "prior")

    u = u.merge(lab, on="gene_id", how="left")
    u.insert(1, "symbol", u.gene_id.map(C.ens_to_symbol()))
    u.to_parquet(C.OUT / "features.parquet")
    sets = {k: [c for c in v if u[c].notna().any()] for k, v in sets.items()}
    (C.OUT / "feature_sets.json").write_text(json.dumps({"honest": HONEST, "sets": sets}, indent=1))
    lab_rows = u.y.notna()
    print(f"{len(u)} genes ({int(lab_rows.sum())} labelled, {int(u.y.sum())} positive)")
    for k, v in sets.items():
        cov = u.loc[lab_rows, v].notna().any(axis=1).mean() if v else 0
        print(f"  {k:15s} {len(v):3d} features, labelled-gene coverage {cov:.0%}")


if __name__ == "__main__":
    main()
