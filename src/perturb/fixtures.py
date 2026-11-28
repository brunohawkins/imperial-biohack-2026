"""A synthetic stand-in for ``data/atlas/fm_input_focus.h5ad`` with planted perturbation effects.

Same layout as the real file (checked against it): raw counts in CSR float32,
symbols as ``var_names``, ``.var['ensembl_id']`` / ``['gene_symbol']`` /
``['gene_ids']``, the eleven ``.obs`` columns plus ``n_counts``, index ``cell_id``.

Four genes are planted so the pipeline can be checked end to end with the toy
models in ``perturb.toy_models``. Nothing computed from this file is biology.

    python -m perturb.fixtures      # -> tests/fixtures/fake_fm_input_focus.h5ad
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from perturb.common import CONTROL_CONDITION, REFERENCE_CONDITION
from pipeline.fixtures import make_fake_ibdverse
from pipeline.genefilter import is_excluded
from pipeline.paths import FIXTURE_DIR
from pipeline.report import expect

FIXTURE_PATH = FIXTURE_DIR / "fake_fm_input_focus.h5ad"
FOCUS = ("Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
         "Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+")  # fmt: skip
CONDITIONS = (REFERENCE_CONDITION, "CD_uninflamed", CONTROL_CONDITION)
# Planted genes, by role. Real symbols (they must flow through the ID mapping), arbitrary choice.
PLANTED = {
    "driver": "CHRM3",  # its knockout moves inflamed cells back to healthy in both toy models
    "bystander": "XDH",  # very highly expressed, unrelated to disease: large raw shift, no margin over its nulls
    "identity": "ACHE",  # the only thing telling fibroblasts from CD163-lo macrophages: knockout erases identity
    "one_model": "CNR1",  # looks like a driver to toy_linear only
}
N_MARKERS, N_DISEASE, N_ABUNDANT = 3, 20, 40


def gene_sets(var_names: pd.Index) -> dict[str, np.ndarray]:
    """Column positions of the planted programmes; the toy models use the same sets as their 'weights'."""
    names = pd.Index(var_names)
    missing = [g for g in PLANTED.values() if g not in names]
    expect(not missing, f"planted genes missing from the gene axis: {missing}")
    universe = set(names)
    plain = np.array(
        [i for i, g in enumerate(names) if not is_excluded(g, universe) and g not in PLANTED.values() and "-" not in g]
    )
    order = np.random.default_rng(4).permutation(plain)
    sets = {role: np.array([names.get_loc(gene)]) for role, gene in PLANTED.items()}
    for i, cell_type in enumerate(FOCUS):
        sets[cell_type] = order[i * N_MARKERS : (i + 1) * N_MARKERS]
    start = len(FOCUS) * N_MARKERS
    sets["disease"] = order[start : start + N_DISEASE]
    sets["abundant"] = order[start + N_DISEASE : start + N_DISEASE + N_ABUNDANT]
    return sets


def make_fake_fm_input(n_per_group: int = 60, seed: int = 0, n_donors: int = 12) -> ad.AnnData:
    """Build the fixture: ``n_per_group`` cells for each of 7 focus labels x 3 conditions.

    Planted structure: every label has marker genes; disease genes, the driver
    and the one-model gene are up in inflamed cells; a block of abundant genes
    (the bystander among them) is mildly up in inflamed cells, which is what
    makes raw shifts track expression; fibroblasts carry the CD163-lo marker
    set too and differ from those macrophages only by the identity gene.
    """
    var = make_fake_ibdverse(n_cells=20, seed=0).var.copy()
    var["gene_symbol"] = var.index.astype(str)
    var["ensembl_id"] = var["gene_ids"].astype(str)
    sets = gene_sets(var.index)
    fixed = np.random.default_rng(11)
    base = fixed.normal(0.0, 1.0, len(var))
    base[sets["abundant"]] = 3.0 + fixed.normal(0.0, 0.25, N_ABUNDANT)
    base[sets["bystander"]] = np.sort(base[sets["abundant"]])[-5]
    base[sets["disease"]] = 0.0
    base[sets["driver"]], base[sets["one_model"]], base[sets["identity"]] = 0.5, 0.3, -2.0
    for cell_type in FOCUS:
        base[sets[cell_type]] = -1.0

    rng = np.random.default_rng(seed)
    obs = pd.DataFrame(
        [(label, condition) for label in FOCUS for condition in CONDITIONS for _ in range(n_per_group)],
        columns=["label", "condition"],
    )
    donors = {c: [f"IBDverse-1-{fixed.bytes(7).hex().upper()}" for _ in range(n_donors // 3)] for c in CONDITIONS}
    obs["individual_id"] = [donors[c][i % len(donors[c])] for i, c in enumerate(obs["condition"])]
    eta = np.tile(base, (len(obs), 1))
    inflamed = (obs["condition"] == CONTROL_CONDITION).to_numpy()[:, None] * 1.0 + (
        obs["condition"] == "CD_uninflamed"
    ).to_numpy()[:, None] * 0.4
    for cell_type in FOCUS:
        rows = (obs["label"] == cell_type).to_numpy()
        eta[np.ix_(rows, sets[cell_type])] += np.log(20.0)
    fibroblast = (obs["label"] == "Fibroblasts").to_numpy()
    eta[np.ix_(fibroblast, sets["Macrophages CD163-lo"])] += np.log(20.0)
    eta[np.ix_(fibroblast, sets["identity"])] += np.log(400.0)
    eta[:, sets["disease"]] += inflamed * np.log(3.0)
    eta[:, sets["driver"]] += inflamed * np.log(6.0)
    eta[:, sets["one_model"]] += inflamed * np.log(3.0)
    eta[:, np.concatenate([sets["abundant"], sets["bystander"]])] += inflamed * np.log(1.4)
    depth = 3500.0 / np.exp(base).sum() * rng.lognormal(0.0, 0.25, len(obs))
    counts = rng.poisson(depth[:, None] * np.exp(eta)).astype(np.float32)

    obs["category"] = np.where(obs["label"] == "Fibroblasts", "Mesenchymal", "Myeloid")
    donor_index = pd.Index(sorted(set(obs["individual_id"])))
    code = donor_index.get_indexer(obs["individual_id"])
    obs["cohort"] = np.where(code % 2 == 0, "Discovery", "Replication")
    obs["sex"] = np.where(code % 3 == 0, "male", "female")
    obs["age_binned_10"] = (20 + 10 * (code % 6)).astype(np.int64)
    for column, lots in (("bead_lot", 3), ("chip_lot", 2), ("gem_lot", 4), ("enzyme_lot_BLP", 2)):
        obs[column] = [f"lot_{200000 + c % lots}" for c in code]
    obs["n_counts"] = counts.sum(axis=1).astype(np.float32)
    obs = obs[
        [
            "individual_id",
            "condition",
            "label",
            "category",
            "cohort",
            "sex",
            "age_binned_10",
            "bead_lot",
            "chip_lot",
            "gem_lot",
            "enzyme_lot_BLP",
            "n_counts",
        ]
    ]
    for column in obs.columns.difference(["age_binned_10", "n_counts"]):
        obs[column] = pd.Categorical(obs[column])  # how the real file reads back
    barcodes = ["".join(row) for row in rng.choice(list("ACGT"), size=(len(obs), 16))]
    obs.index = pd.Index([f"{b}-1-fixture{i}" for i, b in enumerate(barcodes)], name="cell_id")
    adata = ad.AnnData(X=sp.csr_matrix(counts), obs=obs, var=var)
    adata.uns["source"] = "synthetic fixture (perturb.fixtures.make_fake_fm_input)"
    return adata


def write_fixture(path: Path = FIXTURE_PATH, **kwargs: int) -> Path:
    """Write the fixture .h5ad and return its path."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    make_fake_fm_input(**kwargs).write_h5ad(path, compression="gzip")
    return Path(path)


if __name__ == "__main__":
    print(write_fixture())
