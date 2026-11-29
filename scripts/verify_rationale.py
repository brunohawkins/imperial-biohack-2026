"""Recompute the numbers in docs/RATIONALE_v5_revised.md from the files it cites.

    python scripts/verify_rationale.py

Prints one line per number: what the rationale says, what the cited file gives.
Citations (PMIDs, NCT numbers) were checked by hand against Amass; see
docs/RATIONALE_VERIFICATION.md.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def show(claim: str, found: object, source: str) -> None:
    """Print one comparison line."""
    print(f"{claim:58s} | {found!s:60s} | {source}")


def main() -> None:
    """Recompute every file-backed number."""
    de = pd.read_csv(ROOT / "results/de_focus_annotated.csv.gz", low_memory=False)
    evidence = pd.read_csv(ROOT / "results/v1/evidence_v1.csv", low_memory=False)
    excluded = set(evidence.loc[evidence["excluded"].astype(str).str.lower() == "true", "gene_id"])
    ambient = set(evidence.loc[evidence["ambient"].astype(str).str.lower() == "true", "gene_id"])
    replicated = set(de.loc[(de["sig"] == True) & (de["replicated"] == True), "gene_id"])  # noqa: E712
    show(
        "931 genes replicate in both cohorts",
        f"{len(replicated)} ({len(replicated - excluded)} after the junk filter)",
        "results/de_focus_annotated.csv.gz",
    )
    show("748 ambient-RNA genes", f"{len(ambient)} flagged", "results/v1/evidence_v1.csv")

    rep = (
        pd.read_csv(ROOT / "outputs/fable/E_atlas/E3_disc_rep.csv").set_index("label")["spearman_rho"].dropna().round(3)
    )
    show("replication rho 0.72-0.84; monocytes 0.17", rep.to_dict(), "outputs/fable/E_atlas/E3_disc_rep.csv")
    abundance = (
        pd.read_csv(ROOT / "results/v1/abundance.csv")
        .set_index("label")[["mean_prop_H", "mean_prop_I"]]
        .mul(100)
        .round(2)
    )
    show("S100A8/9+ monocytes 2.4% -> 19.9%", abundance.loc["Monocytes S100A8/9+"].tolist(), "results/v1/abundance.csv")
    show("SOD2+ monocytes 0.3% -> 2.4%", abundance.loc["Monocytes SOD2+"].tolist(), "results/v1/abundance.csv")
    loop = pd.read_csv(ROOT / "outputs/review/loop_checks.csv", index_col=0)["value"]
    keys = [
        "n_inflamed",
        "rho_signature_vs_inflmyeloid",
        "null_median_rho",
        "partial_rho_given_epithelial",
        "partial_p_epithelial",
    ]
    show(
        "48 donors; rho 0.70 vs 0.02; partial 0.46, p = 0.0009",
        loop[keys].round(4).tolist(),
        "outputs/review/loop_checks.csv",
    )
    uc = pd.read_csv(ROOT / "outputs/fable/E_atlas/E1_loop_stats.csv").set_index("analysis")
    show(
        "UC colon 0.49, n = 47",
        uc.filter(like="UC score", axis=0)[["rho", "n"]].round(3).values.tolist(),
        "outputs/fable/E_atlas/E1_loop_stats.csv (all samples, inflamed only)",
    )

    coupling = pd.read_csv(ROOT / "outputs/review/ligand_coupling.csv")
    itga4 = coupling[coupling["sender"] == "Macrophages ITGA4+"]
    null = pd.read_csv(ROOT / "outputs/review/ligand_coupling_null_ITGA4mac.csv")
    show(
        "ITGA4+ ligands replicate 30% vs 11% of all genes",
        f"{itga4['replicated'].mean():.3f} of {len(itga4)} vs {null['replicated'].mean():.3f} of {len(null)}",
        "outputs/review/ligand_coupling*.csv",
    )
    ranks = {
        column: int(itga4[column].rank(ascending=False)[itga4["ligand"] == "NAMPT"].iloc[0])
        for column in ("rho_all", "rho_Disc", "rho_Repl")
    }
    show(
        "NAMPT leads, in both cohorts",
        f"NAMPT rank {ranks}; first is {itga4.sort_values('rho_all', ascending=False)['ligand'].iloc[0]}",
        "outputs/review/ligand_coupling.csv",
    )

    f1 = {
        p.stem[5:-8]: json.loads(p.read_text())["median_macro_f1_inflamed_vs_healthy"]
        for p in sorted((ROOT / "outputs/embeddings").glob("eval_*_summary.json"))
    }
    show("macro-F1 TF 0.708, GF 0.697, scGPT 0.668, PCA 0.734", f1, "outputs/embeddings/eval_*_summary.json")
    screen = (
        pd.read_csv(ROOT / "outputs/integrated/perturb_test3.tsv", sep="\t")
        .query("positives == 'any known target'")
        .set_index("channel")
    )
    show(
        "396 genes; AUROC 0.46 Geneformer, 0.47 scGPT",
        screen.loc[["geneformer", "scgpt"], ["n_scored", "auroc"]].round(3).values.tolist(),
        "outputs/integrated/perturb_test3.tsv",
    )
    probe = pd.read_csv(ROOT / "outputs/condition_probe.tsv", sep="\t")
    show(
        "donor AUROC available for",
        probe.query("label == 'ALL'")[["embedding", "donor_auroc"]].values.tolist(),
        "outputs/condition_probe.tsv",
    )

    final = pd.read_csv(ROOT / "outputs/submission_v5_final_annotated.csv")
    rank = final.set_index("gene_symbol")["rank"]
    in_lists = final[["in_ot_ibd_overall", "in_ot_crohn_overall", "in_ot_ibd_genetic"]]
    show(
        "98 of 100 from the Open Targets lists; 75 Crohn's hits",
        f"{int(in_lists.any(axis=1).sum())} of 100; {int(final['in_ot_crohn_overall'].sum())}",
        "outputs/submission_v5_final_annotated.csv",
    )
    show(
        "TNFSF15 rank 9; GPX1, CR1 ranks 99-100",
        [int(rank[g]) for g in ("TNFSF15", "GPX1", "CR1")],
        "outputs/submission_v5_final_annotated.csv",
    )
    show(
        "10 genes need activation",
        sorted(final.loc[final["direction"] == "ACTIVATE", "gene_symbol"]),
        "outputs/submission_v5_final_annotated.csv",
    )
    avoided = [g for g in ("IL17A", "IL17RA", "IL17F", "CTLA4", "IFNG", "PTGS1", "PTGS2") if g in rank.index]
    show("trial failures removed", f"still present: {avoided}", "outputs/submission_v5_final_annotated.csv")
    crohn = (
        pd.read_csv(ROOT / "data/reference/opentargets_ibd_associations.csv")
        .query("disease == 'Crohn disease'")
        .sort_values("overall", ascending=False)
    )
    show(
        "Crohn's scenario ranks PTGS2 #89",
        list(crohn["gene_symbol"]).index("PTGS2") + 1,
        "data/reference/opentargets_ibd_associations.csv",
    )
    otfree = pd.read_csv(ROOT / "outputs/review/otfree_scores.csv").set_index("list")["CD_hits"]
    show("Open Targets-free list recovers 34-37", otfree.to_dict(), "outputs/review/otfree_scores.csv")
    rules = pd.read_csv(ROOT / "outputs/rankopt_amass/amass_rule_cost.tsv", sep="\t")
    show(
        "genetics-only, no drug route: 7 -> 3",
        rules["n_nodrug_kept"].tolist(),
        "outputs/rankopt_amass/amass_rule_cost.tsv",
    )
    direction = pd.read_csv(ROOT / "outputs/fable/E_atlas/E4_direction.csv").set_index("gene").loc["PPARG"]
    show(
        "PPARG falls in 4 of 5 measures",
        f"n_falls {direction['n_falls']}, n_rises {direction['n_rises']}",
        "outputs/fable/E_atlas/E4_direction.csv",
    )
    pairs = (
        pd.read_csv(ROOT / "results/v1/lr_pairs.csv.gz")
        .query("ligand == 'TNFSF15' and receptor == 'TNFRSF25'")
        .sort_values("pair_score", ascending=False)
    )
    show(
        "TNFSF15->TNFRSF25 from SOD2+ monocytes to T cells",
        pairs[["sender", "receiver"]].iloc[0].tolist(),
        "results/v1/lr_pairs.csv.gz",
    )


if __name__ == "__main__":
    main()
