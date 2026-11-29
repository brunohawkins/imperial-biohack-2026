"""The whole perturbation pipeline on the synthetic fixture with the toy models (``make perturb-smoke``).

fixture -> shortlist -> combined file -> toy embeddings -> scores -> agreement,
then the three planted-gene sanity checks. Everything is written under
``outputs/smoke/perturb/``; nothing here is biology and no GPU is involved.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

from perturb import agree, build_file, score, shortlist, toy_models
from perturb.fixtures import PLANTED, write_fixture
from pipeline.paths import SMOKE_DIR
from pipeline.report import expect

SMOKE_PERTURB_DIR = SMOKE_DIR / "perturb"


def sanity_checks(out_dir: Path) -> dict[str, str]:
    """Assert the three planted-gene checks on a finished smoke run; return one line per check."""
    passed = {}
    consensus = pd.read_csv(out_dir / "consensus_detail.tsv", sep="\t").set_index("gene_symbol")
    for model in toy_models.MODELS:
        detail = pd.read_csv(out_dir / f"{model}_detail.tsv", sep="\t")
        candidates = detail[detail["kind"] == "candidate"]
        z = pd.read_parquet(out_dir / "scores" / f"perturbation_{model}.parquet").set_index("gene_symbol")["score"]
        rank = z.rank(ascending=False, method="min").astype(int)
        raw_rank = candidates.groupby("gene_symbol")["shift"].max().rank(ascending=False, method="min").astype(int)

        driver = PLANTED["driver"]
        expect(
            rank[driver] == 1 and z[driver] >= agree.MIN_Z,
            f"{model}: planted driver {driver} is rank {rank[driver]} (z={z[driver]:.2f}), expected rank 1",
        )
        passed[f"{model}: driver ranks first"] = f"{driver} rank 1 of {len(z)}, z={z[driver]:.1f}"

        bystander = PLANTED["bystander"]
        expect(
            z[bystander] < agree.MIN_Z and rank[bystander] > 5,
            f"{model}: highly expressed bystander {bystander} still ranks {rank[bystander]} with z={z[bystander]:.2f}",
        )
        passed[f"{model}: bystander not rewarded"] = (
            f"{bystander} raw-shift rank {raw_rank[bystander]}, rank {rank[bystander]} after the matched null (z={z[bystander]:.2f})"
        )

        identity = candidates[
            (candidates["gene_symbol"] == PLANTED["identity"]) & (candidates["cell_type"] == "Fibroblasts")
        ].iloc[0]
        expect(
            bool(identity["identity_flag"]) and identity["status"] == "identity_flag",
            f"{model}: identity check missed {PLANTED['identity']} (loss {identity['identity_loss']:.2f})",
        )
        expect(
            z[PLANTED["identity"]] < agree.MIN_Z,
            f"{model}: identity-collapsing gene was rewarded (z={z[PLANTED['identity']]:.2f})",
        )
        passed[f"{model}: identity collapse caught"] = (
            f"{PLANTED['identity']} flagged, {identity['identity_loss']:.0%} of fibroblasts left their type, z={z[PLANTED['identity']]:.2f}"
        )
    linear = pd.read_parquet(out_dir / "scores" / "perturbation_toy_linear.parquet").set_index("gene_symbol")["score"]
    expect(linear[bystander_raw_check(out_dir)] is not None, "unreachable")
    expect(bool(consensus.loc[PLANTED["driver"], "hit"]), "consensus: the planted driver is not a hit")
    expect(
        linear[PLANTED["one_model"]] >= agree.MIN_Z and not consensus.loc[PLANTED["one_model"], "hit"],
        "consensus: a gene only one model likes must not be a hit",
    )
    passed["agreement: one-model gene is not a hit"] = (
        f"{PLANTED['one_model']} z={linear[PLANTED['one_model']]:.1f} in toy_linear only; hits: {consensus.index[consensus['hit']].tolist()}"
    )
    return passed


def bystander_raw_check(out_dir: Path) -> str:
    """Assert that the bystander really does rank highly on raw shift in ``toy_linear`` (else check 2 proves nothing)."""
    detail = pd.read_csv(out_dir / "toy_linear_detail.tsv", sep="\t")
    raw = (
        detail[detail["kind"] == "candidate"].groupby("gene_symbol")["shift"].max().rank(ascending=False, method="min")
    )
    expect(
        raw[PLANTED["bystander"]] <= 5,
        f"bystander raw-shift rank is {raw[PLANTED['bystander']]:.0f}: the fixture no longer plants an expression bias",
    )
    return PLANTED["bystander"]


def main(out_dir: Path = SMOKE_PERTURB_DIR) -> int:
    """Run every step through its command-line entry point, then the sanity checks."""
    out_dir = Path(out_dir)
    scores_dir = out_dir / "scores"
    fixture = write_fixture(out_dir / "fake_fm_input_focus.h5ad")
    combined = out_dir / "perturb_combined.h5ad"
    steps = [
        (shortlist.main, ["--input", str(fixture), "--out-dir", str(out_dir), "--include", *PLANTED.values()]),
        (
            build_file.main,
            [
                "--input",
                str(fixture),
                "--shortlist",
                str(out_dir / "shortlist.tsv"),
                "--dropped",
                str(out_dir / "shortlist_dropped.tsv"),
                "--out",
                str(combined),
                "--out-dir",
                str(out_dir),
                "--control-per-type",
                "30",
                "--reference-per-type",
                "40",
                "--overwrite",
            ],
        ),  # fmt: skip
    ]
    for model in toy_models.MODELS:
        steps.append((toy_models.main, ["--input", str(combined), "--model", model, "--out-dir", str(out_dir)]))
        steps.append((score.main, ["--emb", str(out_dir / f"emb_{model}.npy"), "--obs", str(out_dir / f"emb_{model}_obs.csv"), "--model", model,
                                   "--design", str(out_dir / "design.tsv"), "--scores-dir", str(scores_dir), "--out-dir", str(out_dir)]))  # fmt: skip
    steps.append((agree.main, ["--scores-dir", str(scores_dir), "--out-dir", str(out_dir)]))
    for step, argv in steps:
        code = step(argv)
        expect(code == 0, f"{step.__module__} exited with {code}")
    print("\nplanted-gene sanity checks (synthetic fixture, toy models):")
    for name, line in sanity_checks(out_dir).items():
        print(f"  PASS  {name}: {line}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
