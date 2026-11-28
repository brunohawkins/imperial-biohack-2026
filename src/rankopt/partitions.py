"""Seven-way partitions of IBD biology, used to check that mechanism coverage does not rest on one guess.

``v3_axes`` is read from ``src/rank_v3.py``, the single source of truth for the
team's seven axes. The three alternatives regroup the 24 curated mechanisms of
``data/reference/ibd_mechanisms.tsv`` along a different organising principle
each (signalling pathway, cell compartment, drug class). All four are guesses
at what the organisers' seven mechanisms are.
"""

from __future__ import annotations

import ast
from collections.abc import Iterable
from pathlib import Path

import pandas as pd

from pipeline.geneids import to_ensembl
from pipeline.mechanisms import load_mechanisms
from pipeline.paths import REPO_ROOT, require_file
from pipeline.report import expect

V3_SCRIPT = REPO_ROOT / "src" / "rank_v3.py"
V3_AXES = "v3_axes"
N_GROUPS = 7

ALTERNATIVES: dict[str, dict[str, tuple[str, ...]]] = {
    "pathway": {
        "tnf_superfamily": ("TNF signalling",),
        "il12_il23_th17": ("IL-23 / Th17 axis",),
        "jak_stat_gp130": ("JAK / STAT signalling", "IL-6 / gp130 / OSM"),
        "pattern_recognition_inflammasome": (
            "Innate sensing / autophagy",
            "IL-1 / inflammasome",
            "Complement",
            "Oxidative stress",
        ),
        "chemotaxis_adhesion": (
            "Integrin trafficking",
            "S1P / lymphocyte egress",
            "Monocyte / chemokine recruitment",
            "Neutrophil recruitment",
        ),
        "lymphocyte_activation_regulation": (
            "IL-10 / regulatory tolerance",
            "T-cell costimulation",
            "Antigen presentation",
            "B cell / plasma cell",
            "Antimetabolite / immunosuppression",
        ),
        "tissue_homeostasis": (
            "Epithelial barrier",
            "Fibrosis / stromal remodelling",
            "Metabolic / bile acid",
            "Eicosanoid / prostaglandin",
            "Glucocorticoid signalling",
            "cAMP / PDE signalling",
            "Epigenetic state maintenance",
        ),
    },
    "cell_type": {
        "epithelium": ("Epithelial barrier", "Metabolic / bile acid"),
        "stroma": ("Fibrosis / stromal remodelling", "IL-6 / gp130 / OSM"),
        "macrophage_monocyte": (
            "Innate sensing / autophagy",
            "IL-1 / inflammasome",
            "Monocyte / chemokine recruitment",
            "TNF signalling",
            "cAMP / PDE signalling",
        ),
        "neutrophil_granulocyte": (
            "Neutrophil recruitment",
            "Oxidative stress",
            "Eicosanoid / prostaglandin",
            "Complement",
        ),
        "effector_t_cell": (
            "IL-23 / Th17 axis",
            "JAK / STAT signalling",
            "T-cell costimulation",
            "Antimetabolite / immunosuppression",
        ),
        "regulatory_tolerance": (
            "IL-10 / regulatory tolerance",
            "Antigen presentation",
            "Glucocorticoid signalling",
            "Epigenetic state maintenance",
        ),
        "b_cell_and_recirculation": ("B cell / plasma cell", "S1P / lymphocyte egress", "Integrin trafficking"),
    },
    "drug_class": {
        "anti_cytokine_biologics": ("TNF signalling", "IL-23 / Th17 axis"),
        "jak_inhibitors": ("JAK / STAT signalling", "IL-6 / gp130 / OSM"),
        "anti_trafficking": (
            "Integrin trafficking",
            "S1P / lymphocyte egress",
            "Monocyte / chemokine recruitment",
            "Neutrophil recruitment",
        ),
        "lymphocyte_immunosuppressants": (
            "Antimetabolite / immunosuppression",
            "T-cell costimulation",
            "B cell / plasma cell",
            "Antigen presentation",
        ),
        "steroids_aminosalicylates_pde4": (
            "Glucocorticoid signalling",
            "Eicosanoid / prostaglandin",
            "cAMP / PDE signalling",
            "Oxidative stress",
        ),
        "innate_inflammasome_pipeline": ("IL-1 / inflammasome", "Innate sensing / autophagy", "Complement"),
        "barrier_repair_tolerance_pipeline": (
            "Epithelial barrier",
            "Fibrosis / stromal remodelling",
            "IL-10 / regulatory tolerance",
            "Metabolic / bile acid",
            "Epigenetic state maintenance",
        ),
    },
}


def read_literal(script: Path, name: str) -> object:
    """Read the literal assigned to top-level ``name`` in a script, without importing the script.

    The team's ranking scripts read generated files when imported, so their
    constants are taken straight from the source instead.
    """
    tree = ast.parse(require_file(Path(script), "ranking script").read_text())
    nodes = [
        node
        for node in tree.body
        if isinstance(node, ast.AnnAssign | ast.Assign)
        and name
        in {getattr(target, "id", None) for target in (node.targets if isinstance(node, ast.Assign) else [node.target])}
    ]
    expect(len(nodes) == 1, f"{script}: expected exactly one top-level assignment to {name}, found {len(nodes)}")
    return ast.literal_eval(nodes[0].value)


def load_v3_axes(script: Path = V3_SCRIPT) -> dict[str, list[str]]:
    """Read the seven ``AXES`` of ``src/rank_v3.py``: axis -> gene symbols."""
    axes = {axis: genes.split() for axis, genes in read_literal(script, "AXES").items()}
    expect(len(axes) == N_GROUPS, f"{script}: expected {N_GROUPS} axes, found {len(axes)}: {list(axes)}")
    return axes


def v3_axis_of() -> dict[str, str]:
    """Ensembl ID -> v3 axis. A gene listed on two axes belongs to the first, as in ``rank_v3.GENE2AXIS``."""
    axis_of: dict[str, str] = {}
    for axis, symbols in load_v3_axes().items():
        ids, _ = to_ensembl(symbols, min_rate=0.0)
        unresolved = [s for s, i in zip(symbols, ids, strict=True) if i is None]
        expect(not unresolved, f"rank_v3.AXES[{axis!r}]: symbols that do not resolve to an Ensembl ID: {unresolved}")
        for ensembl_id in ids:
            axis_of.setdefault(ensembl_id, axis)
    return axis_of


def partition_sets() -> dict[str, dict[str, set[str]]]:
    """Return every partition as ``{partition: {group: set of Ensembl IDs}}``; ``v3_axes`` first."""
    axis_of = v3_axis_of()
    sets = {V3_AXES: {axis: {g for g, a in axis_of.items() if a == axis} for axis in load_v3_axes()}}
    mechanisms = load_mechanisms()
    genes_of = mechanisms.groupby("mechanism")["ensembl_id"].agg(set)
    for name, groups in ALTERNATIVES.items():
        assigned = [m for members in groups.values() for m in members]
        expect(len(groups) == N_GROUPS, f"partition {name!r} has {len(groups)} groups, expected {N_GROUPS}")
        expect(
            sorted(assigned) == sorted(genes_of.index),
            f"partition {name!r} must use each of the {len(genes_of)} curated mechanisms exactly once; off by {sorted(set(assigned) ^ set(genes_of.index))}",
        )
        sets[name] = {group: set().union(*(genes_of[m] for m in members)) for group, members in groups.items()}
    return sets


def group_counts(genes: Iterable[str], sets: dict[str, dict[str, set[str]]]) -> pd.DataFrame:
    """Count ``genes`` in every group of every partition: columns ``partition``, ``group``, ``n_genes``."""
    genes = set(genes)
    return pd.DataFrame(
        [
            (partition, group, len(genes & members))
            for partition, groups in sets.items()
            for group, members in groups.items()
        ],
        columns=["partition", "group", "n_genes"],
    )


def groups_covered(genes: Iterable[str], sets: dict[str, dict[str, set[str]]], min_genes: int) -> dict[str, int]:
    """Count how many of each partition's seven groups hold at least ``min_genes`` of ``genes``."""
    counts = group_counts(genes, sets)
    return (counts["n_genes"] >= min_genes).groupby(counts["partition"], sort=False).sum().astype(int).to_dict()
