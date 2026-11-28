"""Synthetic stand-ins for the three atlases, structurally identical to the real files.

Column names, dtypes, label vocabularies and identifier conventions were checked
against the real h5ads. Counts are simulated with *planted* cell-type and
disease programmes so that the scaffold has something to find; nothing computed
from a fixture means anything biologically.

    python -m pipeline.fixtures      # writes tests/fixtures/fake_*.h5ad
"""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from pipeline.genefilter import is_excluded
from pipeline.geneids import GENE_MAP_PATH, to_ensembl
from pipeline.labels import to_h5ad
from pipeline.paths import ATLAS_PATHS, FIXTURE_DIR, REFERENCE_DIR
from pipeline.signatures import load_signatures

CATALOGUE_SEED = 20261128
DEPTH_MEDIAN = 3500.0

FOCUS_LABELS = (
    "Fibroblasts",
    "Macrophages CD163-lo",
    "Macrophages CD163-hi",
    "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+",
    "Monocytes SOD2+",
)
DISEASE_RESTRICTED = ("Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+")

# The 24 symbols that the real IBDverse var index carries twice (10x GRCh38-3.0.0):
# symbol, Ensembl ID of the plain entry, Ensembl ID of the "-1" entry.
TWINS = (
    ("RGS5", "ENSG00000143248", "ENSG00000232995"), ("TBCE", "ENSG00000285053", "ENSG00000284770"),
    ("PDE11A", "ENSG00000128655", "ENSG00000284741"), ("LINC01238", "ENSG00000237940", "ENSG00000261186"),
    ("PRSS50", "ENSG00000283706", "ENSG00000206549"), ("CYB561D2", "ENSG00000114395", "ENSG00000271858"),
    ("ATXN7", "ENSG00000285258", "ENSG00000163635"), ("TXNRD3NB", "ENSG00000283374", "ENSG00000206483"),
    ("CCDC39", "ENSG00000284862", "ENSG00000145075"), ("MATR3", "ENSG00000280987", "ENSG00000015479"),
    ("SOD2", "ENSG00000112096", "ENSG00000285441"), ("POLR2J3", "ENSG00000168255", "ENSG00000285437"),
    ("ABCF2", "ENSG00000285292", "ENSG00000033050"), ("TMSB15B", "ENSG00000158427", "ENSG00000269226"),
    ("PINX1", "ENSG00000258724", "ENSG00000254093"), ("LINC01505", "ENSG00000234323", "ENSG00000234229"),
    ("IGF2", "ENSG00000284779", "ENSG00000167244"), ("HSPA14", "ENSG00000284024", "ENSG00000187522"),
    ("EMG1", "ENSG00000126749", "ENSG00000268439"), ("DIABLO", "ENSG00000284934", "ENSG00000184047"),
    ("LINC02203", "ENSG00000280709", "ENSG00000284988"), ("COG8", "ENSG00000213380", "ENSG00000272617"),
    ("SCO2", "ENSG00000130489", "ENSG00000284194"), ("H2BFS", "ENSG00000274559", "ENSG00000234289"),
)  # fmt: skip
# Real loci without a gene symbol (clone-based name, Ensembl ID).
UNNAMED_LOCI = (
    ("AL627309.1", "ENSG00000238009"), ("AL627309.3", "ENSG00000239945"), ("AL627309.2", "ENSG00000239906"),
    ("AL732372.1", "ENSG00000236601"), ("AC114498.1", "ENSG00000235146"), ("AL669831.2", "ENSG00000229905"),
    ("AL645608.7", "ENSG00000272438"), ("AL645608.3", "ENSG00000230699"), ("AL645608.5", "ENSG00000241180"),
    ("AL645608.1", "ENSG00000223764"), ("Z98747.1", "ENSG00000227169"), ("BX005132.2", "ENSG00000284739"),
)  # fmt: skip
# Excluded-category genes, by approved symbol. LEGACY_NAMES gives the pre-2019
# spelling that the IBDverse (Ensembl 93) and Smillie (hg19) gene axes still use.
JUNK = ("MT-CO1", "MT-ND1", "RPL13", "RPS6", "MRPL20", "MALAT1", "NEAT1", "XIST", "HSPA1A", "HSP90AA1",
        "H4C3", "H2AZ1", "IGKC", "IGHA1", "TRBV7-9")  # fmt: skip
LEGACY_NAMES = {"H4C3": "HIST1H4C", "H2AZ1": "H2AFZ", "SEPTIN7": "SEPT7", "MARCHF1": "MARCH1", "SELENOP": "SEPP1"}
PROGRAMME_GENES = {
    "fibroblast_core": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"],
    "itga4_macrophage": ["ITGA4", "JAK2", "STAT1"],
    "chemokine_macrophage": ["CCL3", "CCL4", "CXCL9", "CXCL10"],
}
ALWAYS_PRESENT = ("TNFSF15", "SEPTIN7", "MARCHF1", "AREG")
# Smillie-only symbols that exercise the awkward mapping cases.
SMILLIE_AMBIGUOUS = ("MUM1", "QARS")  # previous symbol of two different genes
SMILLIE_COLLISION = ("AREGB", "AREG")  # AREGB is a previous symbol of AREG -> both hit one Ensembl ID

SMILLIE_CLUSTERS = {
    "Best4+ Enterocytes": "Epithelial", "CD4+ Activated Fos-hi": "T_cells", "CD4+ Activated Fos-lo": "T_cells",
    "CD4+ Memory": "T_cells", "CD4+ PD1+": "T_cells", "CD8+ IELs": "T_cells", "CD8+ IL17+": "T_cells",
    "CD8+ LP": "T_cells", "CD69+ Mast": "Myeloid", "CD69- Mast": "Myeloid", "Cycling B": "B_cells",
    "Cycling Monocytes": "Myeloid", "Cycling T": "T_cells", "Cycling TA": "Epithelial", "DC1": "Myeloid",
    "DC2": "Myeloid", "Endothelial": "Endothelial", "Enterocyte Progenitors": "Epithelial",
    "Enterocytes": "Epithelial", "Enteroendocrine": "Epithelial", "Follicular": "B_cells", "GC": "B_cells",
    "Glia": "Glia", "Goblet": "Epithelial", "ILCs": "T_cells", "Immature Enterocytes 1": "Epithelial",
    "Immature Enterocytes 2": "Epithelial", "Immature Goblet": "Epithelial",
    "Inflammatory Fibroblasts": "Fibroblasts", "Inflammatory Monocytes": "Myeloid", "M cells": "Epithelial",
    "MT-hi": "T_cells", "Macrophages": "Myeloid", "Microvascular": "Endothelial", "Myofibroblasts": "Fibroblasts",
    "NKs": "T_cells", "Pericytes": "Endothelial", "Plasma": "B_cells", "Post-capillary Venules": "Endothelial",
    "RSPO3+": "Fibroblasts", "Secretory TA": "Epithelial", "Stem": "Epithelial", "TA 1": "Epithelial",
    "TA 2": "Epithelial", "Tregs": "T_cells", "Tuft": "Epithelial", "WNT2B+ Fos-hi": "Fibroblasts",
    "WNT2B+ Fos-lo 1": "Fibroblasts", "WNT2B+ Fos-lo 2": "Fibroblasts", "WNT5B+ 1": "Fibroblasts",
    "WNT5B+ 2": "Fibroblasts",
}  # fmt: skip
SMILLIE_COMPARTMENT = {"Epithelial": "Epi", "Fibroblasts": "Fib", "Endothelial": "Fib", "Glia": "Fib",
                       "B_cells": "Imm", "T_cells": "Imm", "Myeloid": "Imm"}  # fmt: skip
SMILLIE_NICHE = ("WNT2B+ Fos-hi", "WNT2B+ Fos-lo 1", "WNT2B+ Fos-lo 2", "RSPO3+")

_EPI, _PC, _T, _MY, _ST = ("colon epithelial cell", "plasma cell", "T cell of anorectum", "myeloid cell",
                           "stromal cell of lamina propria of colon")  # fmt: skip
GARRIDO_FINE = {
    "Activated endothelium": _ST, "B cell": _PC, "B cell Ribhi": _PC, "BEST4 OTOP2": _EPI, "CD4 ANXA1": _T,
    "CD4 naïve": _T, "CD8 CTL": _T, "CD8 CTL TRM": _T, "CD8 FGFBP2": _T, "Colonocyte 1": _EPI,
    "Colonocyte 2": _EPI, "Cycling T cells": _T, "Cycling TA": _EPI, "Cycling cells": _PC,
    "Cycling cells 3": _PC, "Cycling myeloid": _MY, "DCs CCL22": _MY, "DCs CCL22_Ribhi": _MY, "DCs CD1c": _MY,
    "DN EOMES": _T, "DN TNF": _T, "Endothelium": _ST, "Enteroendocrine": _EPI, "Eosinophils": _MY,
    "Epithelium Ribhi": _EPI, "FRCs": _ST, "Fibroblasts Ribhi": _ST, "GC B cell": _PC, "Glia": _ST,
    "Goblet": _EPI, "IDA macrophage": _MY, "IER fibroblasts": _ST, "ILC3": _T, "Inflammatory colonocyte": _EPI,
    "Inflammatory fibroblasts": _ST, "Inflammatory monocytes": _MY, "Laminin colonocytes": _EPI,
    "Lymphatic endothelium": _ST, "M0": _MY, "M0_Ribhi": _MY, "M1 ACOD1": _MY, "M1 CXCL5": _MY, "M2": _MY,
    "M2.2": _MY, "MAIT": _T, "MT T cells": _T, "MT fibroblasts": _ST, "Mast 1": _MY, "Mast 2": _MY,
    "Mast Ribhi": _MY, "Mature goblet": _EPI, "Memory B cell": _PC, "Myofibroblasts": _ST, "NK": _T,
    "Naïve B cell": _PC, "Neutrophil 1": _MY, "Neutrophil 2": _MY, "Neutrophil 3": _MY,
    "PC  immediate early response": _PC, "PC IGLL5": _PC, "PC IgA 1": _PC, "PC IgA 2": _PC, "PC IgA 3": _PC,
    "PC IgA 4": _PC, "PC IgA IgM": _PC, "PC IgA Lambda 1": _PC, "PC IgA heat shock 1": _PC,
    "PC IgA heat shock 2": _PC, "PC IgG 1": _PC, "PC IgG 2": _PC, "PLCG2 colonocytes": _EPI,
    "Paneth-like": _EPI, "Pericytes": _ST, "Plasmablast IgA Lambda 2": _PC, "Plasmablast IgG": _PC,
    "Plasmablast IgG Lambda": _PC, "Ribhi T cells 1": _T, "Ribhi T cells 2": _T, "S1": _ST, "S1 Ribhi": _ST,
    "S1.2": _ST, "S1PR1 T cells": _T, "S2a": _ST, "S2b": _ST, "S3": _ST, "Secretory progenitor": _EPI,
    "T cells CCL20": _T, "ThF": _T, "Tregs": _T, "Tuft cells": _EPI, "gd IEL": _T,
}  # fmt: skip
GARRIDO_KEY_LABELS = ("IDA macrophage", "M1 ACOD1", "M2", "Inflammatory fibroblasts", "S1", "S2a",
                      "Inflammatory monocytes", "M0")  # fmt: skip
GARRIDO_DISEASE = {"HC": "normal", "CD": "Crohn disease", "UC": "ulcerative colitis"}


@lru_cache(maxsize=1)
def _catalogue() -> pd.DataFrame:
    """Candidate genes shared by the fixtures, indexed by Ensembl ID.

    ``role`` is ``required`` (signature / programme genes, in every fixture),
    ``evidence`` (genes from the committed gold-standard tables) or ``filler``.
    ``legacy`` is a previous symbol that still resolves to the same gene, or ''.
    """
    table = pd.read_csv(GENE_MAP_PATH, sep="\t", dtype=str, keep_default_na=False)
    by_symbol = table[table.ensembl_gene_id != ""].drop_duplicates("ensembl_gene_id").set_index("symbol")
    required = [g for genes in load_signatures().values() for g in genes]
    required += [g for genes in PROGRAMME_GENES.values() for g in genes] + list(ALWAYS_PRESENT) + list(JUNK)
    absent = [g for g in required if g not in by_symbol.index]
    if absent:
        raise ValueError(f"{GENE_MAP_PATH}: fixture genes are not approved symbols with an Ensembl ID: {absent}")

    ref = REFERENCE_DIR
    evidence = pd.concat(
        [
            pd.read_csv(ref / "pinnacle_ibd_positives_136_raw.tsv", sep="\t")["gene_symbol"],
            pd.read_csv(ref / "opentargets_ibd_clinical_precedence.csv")["gene_symbol"],
            pd.read_csv(ref / "krzak_45_ibd_effector_genes.csv")["gene_symbol"],
            pd.read_csv(ref / "pinnacle_ibd_negatives_1377.tsv", sep="\t")["gene_symbol"].sort_values().head(300),
        ]
    )
    evidence_ids = [e for e in to_ensembl(evidence.unique(), min_rate=0.9)[0] if e is not None]

    coding = table[(table.locus_group == "protein-coding gene") & (table.ensembl_gene_id != "")]
    coding = coding.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    role = pd.Series("filler", index=coding.index)
    role[role.index.isin(evidence_ids)] = "evidence"
    required_ids = by_symbol.loc[required, "ensembl_gene_id"]
    extra = table.set_index("ensembl_gene_id").loc[required_ids[~required_ids.isin(coding.index)]]
    coding = pd.concat([coding, extra])
    role = role.reindex(coding.index, fill_value="required")
    role[required_ids.to_numpy()] = "required"
    junk = coding.symbol.map(is_excluded) & ~coding.symbol.isin(JUNK)
    coding, role = coding[~junk], role[~junk]

    first_previous = coding.prev_symbol.str.split("|").str[0]
    first_previous = first_previous[first_previous != ""]
    resolved = pd.Series(to_ensembl(first_previous, min_rate=0.0)[0], index=first_previous.index)
    legacy = first_previous.where(resolved == first_previous.index, "").reindex(coding.index, fill_value="")
    legacy.update(pd.Series(LEGACY_NAMES).rename(index=by_symbol.ensembl_gene_id))

    rng = np.random.default_rng(CATALOGUE_SEED)
    order = pd.Series(rng.permutation(len(coding)), index=coding.index)
    catalogue = pd.DataFrame({"symbol": coding.symbol, "legacy": legacy, "role": role, "order": order})
    catalogue["base"] = rng.normal(0.0, 1.6, len(catalogue))
    return catalogue.sort_values(["role", "order"], ascending=[False, True])


def _select(filler: slice, drop_every: int | None = None, offset: int = 0) -> pd.DataFrame:
    """Pick the required genes, the evidence genes (optionally thinned) and a slice of the filler genes."""
    cat = _catalogue()
    evidence = cat[cat.role == "evidence"]
    if drop_every:
        evidence = evidence[(np.arange(len(evidence)) + offset) % drop_every != 0]
    return pd.concat([cat[cat.role == "required"], evidence, cat[cat.role == "filler"].iloc[filler]])


def disease_programme() -> tuple[list[str], list[str]]:
    """Ensembl IDs planted as up- and down-regulated in disease in every fixture."""
    cat = _catalogue()
    gold = pd.concat(
        [
            pd.read_csv(REFERENCE_DIR / "pinnacle_ibd_positives_136_raw.tsv", sep="\t")["gene_symbol"],
            pd.read_csv(REFERENCE_DIR / "opentargets_ibd_clinical_precedence.csv").query("tier <= 2")["gene_symbol"],
        ]
    )
    gold_ids = sorted({e for e in to_ensembl(gold.unique(), min_rate=0.9)[0] if e in cat.index})
    filler = cat.index[cat.role == "filler"]
    return gold_ids[::2][:60] + list(filler[900:940]), list(filler[940:970])


def _ids(symbols: list[str]) -> list[str]:
    lookup = _catalogue().reset_index().set_index("symbol")["ensembl_gene_id"]
    return lookup.loc[symbols].tolist()


def _programme(genes: pd.Index, levels: list[str], spec: dict[str, list[tuple[list[str], float]]]) -> np.ndarray:
    """(n_levels x n_genes) additive log-rate matrix from ``{level: [(ensembl ids, log fold), ...]}``."""
    matrix = np.zeros((len(levels), len(genes)))
    for level, effects in spec.items():
        for ids, log_fold in effects:
            matrix[levels.index(level), genes.get_indexer([i for i in ids if i in genes])] += log_fold
    return matrix


def _simulate(
    rng: np.random.Generator, base: np.ndarray, effects: list[tuple[np.ndarray, np.ndarray]]
) -> sp.csr_matrix:
    """Poisson counts from log-rates ``base + sum(effect[codes])``, ~3,500 UMIs per cell."""
    eta = np.tile(base, (len(effects[0][0]), 1))
    for codes, matrix in effects:
        eta += matrix[codes]
    rate = np.exp(eta - eta.max(axis=1, keepdims=True))
    rate /= rate.sum(axis=1, keepdims=True)
    depth = rng.lognormal(np.log(DEPTH_MEDIAN), 0.45, size=len(rate))
    return sp.csr_matrix(rng.poisson(depth[:, None] * rate).astype(np.float32))


def _base(genes: pd.DataFrame, markers: list[str]) -> np.ndarray:
    """Baseline log-rates; marker genes start near-silent so their programmes stand out."""
    base = genes["base"].to_numpy().copy()
    base[genes.index.get_indexer([m for m in markers if m in genes.index])] = np.quantile(base, 0.03)
    return base


def _marker_ids() -> dict[str, list[str]]:
    sets = {name: _ids(genes) for name, genes in load_signatures().items()}
    sets.update({name: _ids(genes) for name, genes in PROGRAMME_GENES.items()})
    return sets


def _draw_labels(rng: np.random.Generator, weights: pd.DataFrame, condition: np.ndarray) -> np.ndarray:
    """Draw one label per cell from the weight column of that cell's condition."""
    out = np.empty(len(condition), dtype=object)
    for level in weights.columns:
        mask = condition == level
        p = weights[level].to_numpy()
        out[mask] = rng.choice(weights.index.to_numpy(), size=int(mask.sum()), p=p / p.sum())
    return out


def _barcodes(rng: np.random.Generator, n: int, length: int) -> list[str]:
    return ["".join(row) for row in rng.choice(list("ACGT"), size=(n, length))]


def _categorical(frame: pd.DataFrame, skip: tuple[str, ...] = ()) -> pd.DataFrame:
    for column in frame.columns:
        if column not in skip:
            frame[column] = pd.Categorical(frame[column])
    return frame


def make_fake_ibdverse(n_cells: int = 2000, seed: int = 0, n_donors: int = 12) -> ad.AnnData:
    """Fake IBDverse terminal-ileum atlas: symbol index with ``-1`` twins, ``var['gene_ids']`` Ensembl.

    All 57 real labels (the seven focus labels by exact name carry most cells),
    three conditions with one condition per donor, Discovery/Replication cohort
    and the batch columns. Raw integer counts, CSR float32, as in the real file.
    """
    rng = np.random.default_rng(seed)
    genes = _select(slice(0, 1300))
    twin_ids = {e for _, a, b in TWINS for e in (a, b)}
    genes = genes[~genes.index.isin(twin_ids | {e for _, e in UNNAMED_LOCI})]
    names = genes.symbol.where(~genes.symbol.isin(LEGACY_NAMES) | (genes.symbol == "SELENOP"), genes.legacy)
    extra = [(s, a) for s, a, _ in TWINS] + [(f"{s}-1", b) for s, _, b in TWINS] + list(UNNAMED_LOCI)
    var_names = [*names, *(s for s, _ in extra)]
    ensembl = [*genes.index, *(e for _, e in extra)]
    base = np.concatenate([_base(genes, sum(_marker_ids().values(), [])), rng.normal(-1.0, 1.0, len(extra))])
    gene_index = pd.Index(ensembl)

    s5 = pd.read_excel(REFERENCE_DIR / "krzak_natgenet2026_tables_1-2-5-6.xlsx", sheet_name="TableS5")
    labels = pd.Series(s5["category"].to_numpy(), index=to_h5ad(s5["manual_annotation"]))
    if len(labels) != 57 or not set(FOCUS_LABELS) <= set(labels.index):
        raise ValueError("TableS5: expected 57 cell types including the seven focus labels")
    conditions = ["Healthy", "CD_uninflamed", "CD_inflamed"]
    weights = pd.DataFrame(0.25 / (len(labels) - len(FOCUS_LABELS)), index=labels.index, columns=conditions)
    weights.loc[list(FOCUS_LABELS)] = np.array([0.10, 0.16, 0.12, 0.12, 0.07, 0.12, 0.06])[:, None]
    weights.loc[list(DISEASE_RESTRICTED), "Healthy"] *= 0.12

    donors = pd.DataFrame({"condition": [conditions[i % 3] for i in range(n_donors)]})
    donors["individual_id"] = [f"IBDverse-1-{rng.bytes(7).hex().upper()}" for _ in range(n_donors)]
    donors["sanger_sample_id"] = [f"5892STDY{rng.integers(8_000_000, 9_999_999)}" for _ in range(n_donors)]
    donors["disease_status"] = np.where(donors.condition == "Healthy", "Healthy", "CD")
    donors["ti_ses_inflamed"] = np.where(donors.condition == "CD_inflamed", "inflamed", "uninflamed")
    donors["sex"] = rng.choice(["female", "male"], n_donors)
    donors["age_binned_10"] = rng.choice([20, 30, 40, 50, 60, 70], n_donors).astype(np.int64)
    donors["cohort"] = [("Discovery", "Replication")[(i // 3) % 2] for i in range(n_donors)]
    donors["atlas"] = rng.choice(["atlas70", "not_atlas70"], n_donors)
    donors["biopsy_type"] = "terminal ileum"
    donors["bead_version"] = rng.choice(["V3.1", "V3"], n_donors)
    donors["bead_lot"] = rng.choice(["lot_201193", "lot_200994", "lot_154178", "lot_160848"], n_donors)
    donors["chip_version"] = rng.choice(["chip-g", "chip-b"], n_donors)
    donors["chip_lot"] = rng.choice(["lot_201606", "lot_160673", "lot_200747"], n_donors)
    donors["enzyme_lot_BLP"] = rng.choice(["SLCP0325", "SLBZ4589", "SLCM2136"], n_donors)
    donors["gem_lot"] = rng.choice(["lot_200698", "lot_201078", "lot_200838"], n_donors)
    donors["f2_f1_ratio"] = rng.choice(["NA", "04:01:00", "01:00:00"], n_donors)

    donor_code = rng.integers(0, n_donors, n_cells)
    obs = donors.iloc[donor_code].reset_index(drop=True)
    obs["label"] = _draw_labels(rng, weights, obs["condition"].to_numpy())
    obs["category"] = labels.loc[obs["label"]].to_numpy()
    columns = ["individual_id", "sanger_sample_id", "disease_status", "ti_ses_inflamed", "condition", "sex",
               "age_binned_10", "cohort", "category", "label", "atlas", "biopsy_type", "bead_version", "bead_lot",
               "chip_version", "chip_lot", "enzyme_lot_BLP", "gem_lot", "f2_f1_ratio"]  # fmt: skip
    obs = _categorical(obs[columns], skip=("age_binned_10",))
    suffix = obs["sanger_sample_id"].astype(str)
    obs.index = pd.Index(
        [
            f"{b}-1-{s}__41618__cellranger720_count_{s}_GRCh38-3_0_0"
            for b, s in zip(_barcodes(rng, n_cells, 16), suffix, strict=True)
        ],
        name="cell_id",
    )

    m = _marker_ids()
    up, down = disease_programme()
    label_levels = list(labels.index)
    cell_type = _programme(gene_index, label_levels, {
        "Fibroblasts": [(m["fibroblast_core"], 3.0), (m["inflammatory_fibroblast"], 1.6), (m["niche_fibroblast"], 1.6)],
        "Monocytes S100A8/9+": [(m["inflammatory_monocyte"], 3.0)],
        "Monocytes SOD2+": [(m["inflammatory_monocyte"], 2.2)],
        "Macrophages CD163-hi": [(m["resident_macrophage"], 3.0)],
        "Macrophages CD163-lo": [(m["resident_macrophage"], 2.3)],
        "Macrophages ITGA4+": [(m["itga4_macrophage"], 3.0)],
        "Macrophages CCL3/4+ CXCL9/10+": [(m["chemokine_macrophage"], 3.0)],
    })  # fmt: skip
    disease = _programme(gene_index, conditions, {
        "CD_inflamed": [(up, 1.1), (down, -1.1)],
        "CD_uninflamed": [(up, 0.4), (down, -0.4)],
    })  # fmt: skip
    donor_noise = rng.normal(0.0, 0.15, (n_donors, len(gene_index)))
    matrix = _simulate(rng, base, [
        (pd.Index(label_levels).get_indexer(obs["label"].astype(str)), cell_type),
        (pd.Index(conditions).get_indexer(obs["condition"].astype(str)), disease),
        (donor_code, donor_noise),
    ])  # fmt: skip
    var = pd.DataFrame(
        {"gene_ids": ensembl, "feature_types": pd.Categorical(["Gene Expression"] * len(ensembl))}, index=var_names
    )
    adata = ad.AnnData(X=matrix, obs=obs, var=var)
    adata.uns["source"] = "synthetic fixture (pipeline.fixtures.make_fake_ibdverse)"
    return adata


def make_fake_smillie(n_cells: int = 2000, seed: int = 1, n_subjects: int = 10) -> ad.AnnData:
    """Fake Smillie 2019 UC colon atlas: gene symbols only, **no Ensembl anywhere**.

    All 51 real ``Cluster`` names, 3-level ``Health`` with paired Inflamed /
    Non-inflamed biopsies per UC subject, and a 2019-era symbol space: some genes
    under a previous symbol (``SEPP1``), ~19% unmappable clone names
    (``RP11-...``), two ambiguous symbols and one pair that collapses onto a
    single Ensembl ID.
    """
    rng = np.random.default_rng(seed)
    genes = _select(slice(600, 1500), drop_every=7)
    aged = (genes.legacy != "") & ((np.arange(len(genes)) % 5 == 0) | genes.symbol.isin(LEGACY_NAMES))
    names = genes.symbol.where(~aged, genes.legacy).tolist()
    n_clone = int(0.19 * len(names) / 0.81)
    naming = np.random.default_rng(CATALOGUE_SEED)  # the gene axis must not change with the cell seed
    clones = [
        f"RP11-{naming.integers(1, 999)}{'ABCDEFGHKLMNP'[i % 13]}{naming.integers(1, 24)}.{i % 9 + 1}"
        for i in range(n_clone)
    ]
    oddities = [*SMILLIE_AMBIGUOUS, SMILLIE_COLLISION[0]]
    var_names = [*names, *dict.fromkeys(clones), *oddities]
    n_extra = len(var_names) - len(names)
    base = np.concatenate([_base(genes, sum(_marker_ids().values(), [])), rng.normal(-1.5, 1.0, n_extra)])
    gene_index = pd.Index([*genes.index, *[f"_extra{i}" for i in range(n_extra)]])

    n_healthy = max(2, round(n_subjects * 0.4))
    subjects = [f"N{7 + i}" for i in range(n_subjects)]
    arms = [(s, "Healthy", r) for s in subjects[:n_healthy] for r in "AB"]
    arms += [(s, h, r) for s in subjects[n_healthy:] for h, r in (("Non-inflamed", "A"), ("Inflamed", "B"))]
    arm = pd.DataFrame(arms, columns=["Subject", "Health", "replicate"]).iloc[rng.integers(0, len(arms), n_cells)]
    obs = arm.reset_index(drop=True)

    health_levels = ["Healthy", "Non-inflamed", "Inflamed"]
    clusters = list(SMILLIE_CLUSTERS)
    boosted = {"Inflammatory Fibroblasts": 0.10, "WNT2B+ Fos-lo 1": 0.10, "WNT2B+ Fos-hi": 0.05, "WNT2B+ Fos-lo 2": 0.04,
               "WNT5B+ 1": 0.05, "WNT5B+ 2": 0.05, "RSPO3+": 0.03, "Myofibroblasts": 0.05, "Macrophages": 0.10,
               "Inflammatory Monocytes": 0.06}  # fmt: skip
    weights = pd.DataFrame(
        (1 - sum(boosted.values())) / (len(clusters) - len(boosted)), index=clusters, columns=health_levels
    )
    for cluster, weight in boosted.items():
        weights.loc[cluster] = weight
    weights.loc["Inflammatory Fibroblasts", ["Healthy", "Non-inflamed"]] *= [0.02, 0.6]
    weights.loc["Inflammatory Monocytes", ["Healthy", "Non-inflamed"]] *= [0.1, 0.6]
    obs["Cluster"] = _draw_labels(rng, weights, obs["Health"].to_numpy())
    obs["lineage"] = obs["Cluster"].map(SMILLIE_CLUSTERS)
    obs["compartment"] = obs["lineage"].map(SMILLIE_COMPARTMENT)
    obs["Location"] = np.where(obs["compartment"] == "Epi", "Epi", "LP")
    obs["Sample"] = obs["Subject"] + "." + obs["Location"] + obs["replicate"]
    obs["disease"] = np.where(obs["Health"] == "Healthy", "normal", "ulcerative colitis")

    m = _marker_ids()
    up, down = disease_programme()
    fibro = [c for c, lineage in SMILLIE_CLUSTERS.items() if lineage == "Fibroblasts"]
    spec: dict[str, list[tuple[list[str], float]]] = {c: [(m["fibroblast_core"], 3.0)] for c in fibro}
    spec["Inflammatory Fibroblasts"].append((m["inflammatory_fibroblast"], 2.9))
    for cluster in SMILLIE_NICHE:
        spec[cluster].append((m["niche_fibroblast"], 2.5))
    spec["Macrophages"] = [(m["resident_macrophage"], 3.0)]
    spec["Inflammatory Monocytes"] = [(m["inflammatory_monocyte"], 3.0)]
    reversed_up = up[::8]  # planted to move the *other* way in UC colon
    concordant = [g for g in up if g not in reversed_up]
    disease = _programme(gene_index, health_levels, {
        "Inflamed": [(concordant, 1.1), (reversed_up, -1.1), (down, -1.1)],
        "Non-inflamed": [(concordant, 0.4), (reversed_up, -0.4), (down, -0.4)],
    })  # fmt: skip
    subject_noise = rng.normal(0.0, 0.15, (n_subjects, len(gene_index)))
    matrix = _simulate(rng, base, [
        (pd.Index(clusters).get_indexer(obs["Cluster"]), _programme(gene_index, clusters, spec)),
        (pd.Index(health_levels).get_indexer(obs["Health"]), disease),
        (pd.Index(subjects).get_indexer(obs["Subject"]), subject_noise),
    ])  # fmt: skip
    obs["nGene"] = np.asarray((matrix > 0).sum(axis=1)).ravel().astype(np.int64)
    obs["nUMI"] = np.asarray(matrix.sum(axis=1)).ravel().astype(np.int64)
    columns = [
        "Cluster",
        "nGene",
        "nUMI",
        "Subject",
        "Health",
        "Location",
        "Sample",
        "compartment",
        "disease",
        "lineage",
    ]
    obs = _categorical(obs[columns], skip=("nGene", "nUMI"))
    obs.index = pd.Index(
        [f"{s}.{b}" for s, b in zip(obs["Sample"].astype(str), _barcodes(rng, n_cells, 14), strict=True)]
    )
    adata = ad.AnnData(X=matrix, obs=obs, var=pd.DataFrame(index=pd.Index(var_names)))
    adata.uns["X_is"] = "raw UMI counts"
    adata.uns["source"] = "synthetic fixture (pipeline.fixtures.make_fake_smillie)"
    return adata


def make_fake_garrido(n_cells: int = 1000, seed: int = 2, n_donors: int = 9) -> ad.AnnData:
    """Fake Garrido-Trigo 2023 colon atlas: **Ensembl ID index**, CELLxGENE-style ``.var``.

    All 91 real ``annotation_fine`` labels under the 5 coarse ``cell_type``
    values, 3-level ``disease`` (``normal`` / ``Crohn disease`` /
    ``ulcerative colitis``) and ``donor_id`` (the real column name).
    """
    rng = np.random.default_rng(seed)
    genes = _select(slice(900, 2400), drop_every=7, offset=3)
    genes = genes[~genes.index.isin({e for _, e in UNNAMED_LOCI})]
    ensembl = [*genes.index, *(e for _, e in UNNAMED_LOCI)]
    symbols = [*genes.symbol, *(s for s, _ in UNNAMED_LOCI)]
    base = np.concatenate([_base(genes, sum(_marker_ids().values(), [])), rng.normal(-1.0, 1.0, len(UNNAMED_LOCI))])
    gene_index = pd.Index(ensembl)

    donors = pd.DataFrame({"donor_id": [f"{('HC', 'CD', 'UC')[i % 3]}_{i // 3 + 1}" for i in range(n_donors)]})
    donors["disease"] = donors["donor_id"].str[:2].map(GARRIDO_DISEASE)
    donors["treatment"] = np.where(
        donors.disease == "normal",
        "na",
        rng.choice(["Mesalazine", "Ustekinumab", "Vedolizumab", "Adalimumab"], n_donors),
    )
    donors["sex"] = rng.choice(["male", "female"], n_donors)
    donors["tissue"] = rng.choice(["mucosa of sigmoid colon", "mucosa of rectum"], n_donors)
    donor_code = rng.integers(0, n_donors, n_cells)
    obs = donors.iloc[donor_code].reset_index(drop=True)

    disease_levels = list(GARRIDO_DISEASE.values())
    fine = list(GARRIDO_FINE)
    weights = pd.DataFrame(0.28 / (len(fine) - len(GARRIDO_KEY_LABELS)), index=fine, columns=disease_levels)
    weights.loc[list(GARRIDO_KEY_LABELS)] = 0.09
    weights.loc["Inflammatory fibroblasts", "normal"] *= 0.03
    obs["annotation_fine"] = _draw_labels(rng, weights, obs["disease"].to_numpy())
    obs["cell_type"] = obs["annotation_fine"].map(GARRIDO_FINE)
    obs["assay"] = "10x 3' v3"
    obs["suspension_type"] = "cell"
    columns = [
        "donor_id",
        "cell_type",
        "annotation_fine",
        "disease",
        "treatment",
        "sex",
        "tissue",
        "assay",
        "suspension_type",
    ]
    obs = _categorical(obs[columns])
    obs["is_primary_data"] = True
    obs.index = pd.Index([f"cell{i + 1}" for i in range(n_cells)])

    m = _marker_ids()
    up, down = disease_programme()
    spec = {
        "Inflammatory fibroblasts": [(m["fibroblast_core"], 3.0), (m["inflammatory_fibroblast"], 2.9)],
        "S1": [(m["fibroblast_core"], 3.0), (m["niche_fibroblast"], 2.5)],
        "S2a": [(m["fibroblast_core"], 3.0)],
        "Inflammatory monocytes": [(m["inflammatory_monocyte"], 3.0)],
        "M1 ACOD1": [(m["inflammatory_monocyte"], 2.2)],
        "M2": [(m["resident_macrophage"], 3.0)],
        "IDA macrophage": [(m["resident_macrophage"], 2.3)],
        "M0": [(m["resident_macrophage"], 1.5)],
    }
    disease = _programme(gene_index, disease_levels, {
        "Crohn disease": [(up, 1.1), (down, -1.1)],
        "ulcerative colitis": [(up, 1.1), (down, -1.1)],
    })  # fmt: skip
    matrix = _simulate(rng, base, [
        (pd.Index(fine).get_indexer(obs["annotation_fine"].astype(str)), _programme(gene_index, fine, spec)),
        (pd.Index(disease_levels).get_indexer(obs["disease"].astype(str)), disease),
        (donor_code, rng.normal(0.0, 0.15, (n_donors, len(gene_index)))),
    ])  # fmt: skip
    unnamed = np.array([s.endswith(tuple("0123456789")) and "." in s for s in symbols])
    var = pd.DataFrame(
        {
            "gene_symbols": symbols,
            "feature_is_filtered": False,
            "feature_name": pd.Categorical(np.where(unnamed, ensembl, symbols)),
            "feature_reference": pd.Categorical(["NCBITaxon:9606"] * len(ensembl)),
            "feature_biotype": pd.Categorical(["gene"] * len(ensembl)),
            "feature_length": pd.Categorical(rng.integers(400, 9000, len(ensembl)).astype(str)),
            "feature_type": pd.Categorical(np.where(unnamed, "lncRNA", "protein_coding")),
        },
        index=pd.Index(ensembl, name="gene_ids"),
    )
    adata = ad.AnnData(X=matrix, obs=obs, var=var)
    adata.uns["title"] = "synthetic fixture (pipeline.fixtures.make_fake_garrido)"
    return adata


MAKERS = {"ibdverse": make_fake_ibdverse, "smillie": make_fake_smillie, "garrido": make_fake_garrido}


def build_fixtures(out_dir: Path = FIXTURE_DIR) -> dict[str, Path]:
    """Build the three fixtures with default sizes and write ``fake_<name>.h5ad`` into ``out_dir``."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name, maker in MAKERS.items():
        paths[name] = out_dir / ATLAS_PATHS[name].name
        maker().write_h5ad(paths[name], compression="gzip")
    return paths


if __name__ == "__main__":
    for name, path in build_fixtures().items():
        print(f"{name}: {path}")
