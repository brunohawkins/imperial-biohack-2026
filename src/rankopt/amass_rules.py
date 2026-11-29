"""Amass evidence rules for the final list (v5-final).

Kept out of ``rules.py``: that module holds the decoded leaderboard
ranking-quality formulas, while these are evidence-based adjustments to the
selection, all derived from files under ``outputs/fable/``:

* ``--avoid``: the seven genes of ``avoid_list_amass.csv`` (PTGS1, PTGS2,
  IL17A, IL17RA, IL17F, IFNG, CTLA4) become ineligible.
* ``--nodrug-penalty X``: "no drug route" genes of
  ``v5_swap_candidates_amass.csv`` lose X from their expected-hits objective
  coefficient. A penalty, not an exclusion: coverage can still force one in.
* ``--drug-bonus Y``: the seven "drug-backed" genes of the same file gain Y on
  their objective coefficient.

The true ``p_hit`` is untouched: it still drives ``order_genes`` and every
reported metric. Only the coefficient vector inside ``select``'s objective
(column :data:`OBJECTIVE_COLUMN`) reflects the penalty/bonus, so the frontier
and tolerance logic trade adjusted hits against worst case while the true
expected hits are reported alongside.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pandas as pd

from pipeline.paths import OUTPUT_DIR, require_file
from pipeline.report import expect

AVOID_PATH = OUTPUT_DIR / "fable" / "avoid_list_amass.csv"
CANDIDATES_PATH = OUTPUT_DIR / "fable" / "v5_swap_candidates_amass.csv"
OBJECTIVE_COLUMN = "p_hit_amass"

EXPECTED_AVOID = {"IL17A", "IL17RA", "IL17F", "IFNG", "CTLA4", "PTGS1", "PTGS2"}
EXPECTED_DRUG_BACKED = {"IMPDH1", "TNFSF4", "CCL2", "BIRC3", "PPP5C", "PTPRC", "RSPO3"}


def load_avoid(path: Path = AVOID_PATH) -> set[str]:
    """The avoid list from ``avoid_list_amass.csv``; asserted against the expected seven.

    Only the ``gene`` column is read (stdlib csv): the finding column carries
    embedded quotes that a strict parser rejects.
    """
    with open(require_file(Path(path), "Amass avoid list")) as handle:
        rows = list(csv.reader(handle))
    expect(rows and rows[0][0] == "gene", f"{path}: first column is not 'gene'")
    genes = {row[0] for row in rows[1:] if row}
    expect(genes == EXPECTED_AVOID, f"{path}: avoid genes {sorted(genes)} != expected {sorted(EXPECTED_AVOID)}")
    return genes


def load_verdicts(path: Path = CANDIDATES_PATH) -> pd.Series:
    """symbol -> Amass verdict; the 'drug-backed' subset is asserted against the expected seven."""
    table = pd.read_csv(require_file(Path(path), "Amass swap-candidate verdicts"))
    verdicts = table.set_index("gene")["verdict"]
    backed = set(verdicts.index[verdicts == "drug-backed"])
    expect(
        backed == EXPECTED_DRUG_BACKED,
        f"{path}: drug-backed genes {sorted(backed)} != expected {sorted(EXPECTED_DRUG_BACKED)}",
    )
    return verdicts


def no_drug_genes(verdicts: pd.Series) -> set[str]:
    return set(verdicts.index[verdicts == "no drug route"])


def apply(
    table: pd.DataFrame,
    *,
    avoid: bool = False,
    nodrug_penalty: float = 0.0,
    drug_bonus: float = 0.0,
    avoid_path: Path = AVOID_PATH,
    candidates_path: Path = CANDIDATES_PATH,
) -> tuple[pd.DataFrame, dict[str, str]]:
    """Apply the Amass rules to a gene table.

    Returns the table (mutated: ``eligible`` and the objective column
    :data:`OBJECTIVE_COLUMN` when a penalty/bonus is given) plus a map
    symbol -> rule name (``avoid`` | ``nodrug_penalty`` | ``drug_bonus``) for
    annotation. With no flags the table is returned untouched and the map is
    empty, so default behaviour is identical to before.
    """
    if not avoid and nodrug_penalty == 0.0 and drug_bonus == 0.0:
        return table, {}
    verdicts = load_verdicts(candidates_path)
    symbols = table["gene_symbol"]
    rule_of: dict[str, str] = {}
    if avoid:
        avoided = load_avoid(avoid_path)
        table.loc[symbols.isin(avoided), "eligible"] = False
        rule_of.update({g: "avoid" for g in avoided})
    adjustment = pd.Series(0.0, index=table.index)
    if nodrug_penalty:
        nodrug = no_drug_genes(verdicts)
        adjustment[symbols.isin(nodrug)] -= nodrug_penalty
        rule_of.update({g: "nodrug_penalty" for g in nodrug})
    if drug_bonus:
        backed = set(verdicts.index[verdicts == "drug-backed"])
        adjustment[symbols.isin(backed)] += drug_bonus
        rule_of.update({g: "drug_bonus" for g in backed})
    table[OBJECTIVE_COLUMN] = table["p_hit"] + adjustment
    return table, rule_of


def amass_columns(symbols: pd.Series, rule_of: dict[str, str],
                  candidates_path: Path = CANDIDATES_PATH) -> tuple[pd.Series, pd.Series]:
    """``amass_verdict`` and ``amass_rule`` annotation columns for a ranked symbol list."""
    verdicts = load_verdicts(candidates_path)
    return (
        symbols.map(verdicts).fillna(""),
        symbols.map(rule_of).fillna(""),
    )


def _select(table, sets, prior, *, avoid=False, nodrug_penalty=0.0, drug_bonus=0.0, tolerance=1.0):
    """Apply the rules to a copy of ``table`` and run ``optimise.select`` (lazy import)."""
    from rankopt import optimise

    t, _ = apply(table.copy(), avoid=avoid, nodrug_penalty=nodrug_penalty, drug_bonus=drug_bonus)
    return optimise.select(
        t,
        sets,
        prior,
        tolerance=tolerance,
        objective_column=OBJECTIVE_COLUMN if OBJECTIVE_COLUMN in t.columns else "p_hit",
    )


def cost_table(
    table: pd.DataFrame,
    sets: dict,
    prior: dict,
    *,
    nodrug_penalty: float = 0.5,
    drug_bonus: float = 0.1,
    tolerance: float = 1.0,
) -> pd.DataFrame:
    """What each Amass rule costs, in ``constraint_cost.tsv`` style.

    Rows: rankopt baseline; + avoid; + avoid + nodrug penalty; + avoid +
    penalty + drug bonus. ``expected_points`` uses the TRUE ``p_hit`` (the
    penalty only steers the objective); the last two columns show how many
    'no drug route' genes still make the list and which.
    """
    from rankopt import calibrate

    hidden = {name: set(s.index) for name, s in calibrate.scenarios().items()}
    nodrug = no_drug_genes(load_verdicts())
    steps = [
        ("rankopt baseline", dict()),
        ("+ avoid", dict(avoid=True)),
        (f"+ avoid + nodrug penalty {nodrug_penalty:g}", dict(avoid=True, nodrug_penalty=nodrug_penalty)),
        (
            f"+ avoid + penalty + drug bonus {drug_bonus:g}",
            dict(avoid=True, nodrug_penalty=nodrug_penalty, drug_bonus=drug_bonus),
        ),
    ]
    rows = []
    for label, kw in steps:
        sel = _select(table, sets, prior, tolerance=tolerance, **kw)
        genes = set(sel.genes)
        hits = {name: len(genes & members) for name, members in hidden.items()}
        symbols = set(table.loc[list(genes), "gene_symbol"])
        kept = sorted(symbols & nodrug)
        rows.append(
            {
                "rules": label,
                "expected_points": 35.0 * sel.true_expected_hits / 100,
                "worst_case_points": 35.0 * min(hits.values()) / 100,
                **{f"hits_{name}": n for name, n in hits.items()},
                "n_nodrug_kept": len(kept),
                "nodrug_kept": ";".join(kept),
            }
        )
    return pd.DataFrame(rows)


def penalty_sensitivity(
    table: pd.DataFrame,
    sets: dict,
    prior: dict,
    *,
    penalties=(0.0, 0.25, 0.5, 1.0),
    drug_bonus: float = 0.1,
    tolerance: float = 1.0,
) -> tuple[pd.DataFrame, dict[float, list[str]]]:
    """Sweep the no-drug penalty (avoid on, drug bonus fixed). Returns the summary
    table and each selected gene list (ordered)."""
    from rankopt import calibrate, optimise

    hidden = {name: set(s.index) for name, s in calibrate.scenarios().items()}
    nodrug = no_drug_genes(load_verdicts())
    rows, lists = [], {}
    for x in penalties:
        t, _ = apply(table.copy(), avoid=True, nodrug_penalty=x, drug_bonus=drug_bonus)
        sel = optimise.select(t, sets, prior, tolerance=tolerance, objective_column=OBJECTIVE_COLUMN)
        genes = set(sel.genes)
        hits = {name: len(genes & members) for name, members in hidden.items()}
        symbols = set(table.loc[list(genes), "gene_symbol"])
        kept = sorted(symbols & nodrug)
        rows.append(
            {
                "nodrug_penalty": x,
                "drug_bonus": drug_bonus,
                "expected_hits_true": sel.true_expected_hits,
                "worst_case_hits": min(hits.values()),
                "n_nodrug_kept": len(kept),
                "nodrug_kept": ";".join(kept),
            }
        )
        lists[x] = optimise.order_genes(t, sel.genes)
    return pd.DataFrame(rows), lists
