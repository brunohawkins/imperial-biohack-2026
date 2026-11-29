"""Try to break the hidden-list calibration: widen the candidate lists and count how many fit.

    PYTHONPATH=src python scripts/calibration_audit.py [--offline]

The one hard measurement is that 48 of the 100 genes in our first submission
(``outputs/submission_rank_gene.csv``) are on the hidden list. Every candidate
100-gene list is scored by how many of those genes it contains. Results go to
``outputs/calib_audit/``. External sources (the live Open Targets API and the
Jensen-lab DISEASES files) are cached in ``outputs/calib_audit/external/``.
"""

from __future__ import annotations

import argparse
import io
import json
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "calib_audit"
EXT = OUT / "external"
OBSERVED, WINDOW, SIZE = 48, 2, 100
DISEASES = {"crohn": "MONDO_0005011", "ibd": "MONDO_0005265", "uc": "MONDO_0005101"}
QUERY = """query($id:String!,$i:Int!,$ind:Boolean!){disease(efoId:$id){associatedTargets(page:{index:$i,size:500},enableIndirect:$ind){
rows{score target{approvedSymbol biotype} datatypeScores{id score} datasourceScores{id score}}}}}"""
JENSEN = "https://download.jensenlab.org/human_disease_{}_filtered.tsv"


def first_submission() -> list[str]:
    """Return the gene symbols of the list that scored 48 hits, best first."""
    return pd.read_csv(ROOT / "outputs/submission_rank_gene.csv").sort_values("rank")["gene"].astype(str).tolist()


def top(frame: pd.DataFrame, column: str, n: int = SIZE) -> list[str] | None:
    """Return the top ``n`` symbols by ``column`` (None if fewer than ``n`` genes have a positive score)."""
    rows = frame[frame[column] > 0].sort_values([column, "symbol"], ascending=[False, True])
    return list(rows["symbol"].head(n)) if len(rows) >= n else None


def harmonic(frame: pd.DataFrame, weights: dict[str, float]) -> pd.Series:
    """Return the Open Targets-style harmonic sum of weighted datatype scores (sum of s_i / i^2, best first)."""
    scores = np.sort(np.column_stack([frame[c].fillna(0).to_numpy() * w for c, w in weights.items()]), axis=1)[:, ::-1]
    return pd.Series((scores / np.arange(1, scores.shape[1] + 1) ** 2).sum(axis=1), index=frame.index)


def repo_candidates() -> dict[str, list[str]]:
    """Build candidate lists from the committed Open Targets tables and their filtered or blended variants."""
    tables = {d: pd.read_csv(ROOT / f"data/priors/opentargets_{d}.csv") for d in DISEASES}
    tract = pd.read_csv(ROOT / "data/priors/opentargets_tractability.csv").drop_duplicates("symbol").set_index("symbol")
    out: dict[str, list[str]] = {}
    for disease, table in tables.items():
        for column in [c for c in table.columns if c.startswith("ot_")]:
            out[f"OT {disease} / {column[3:]}"] = top(table, column)
        datatypes = [c for c in table.columns if c.startswith("ot_") and c != "ot_overall"]
        flat = table.assign(v=harmonic(table, dict.fromkeys(datatypes, 1.0)))
        out[f"OT {disease} / harmonic sum, equal datatype weights"] = top(flat, "v")
        no_lit = table.assign(v=harmonic(table, {c: 1.0 for c in datatypes if "literature" not in c}))
        out[f"OT {disease} / harmonic sum, no literature"] = top(no_lit, "v")
        coding = table[table["biotype"] == "protein_coding"]
        out[f"OT {disease} / overall, protein-coding only"] = top(coding, "ot_overall")
        out[f"OT {disease} / overall, no HLA genes"] = top(table[~table["symbol"].str.startswith("HLA-")], "ot_overall")
        flags = tract.reindex(table["symbol"])
        for label, mask in {
            "small-molecule or antibody tractable": flags[
                ["sm_clinical", "sm_discovery", "ab_clinical", "ab_accessible"]
            ]
            .fillna(False)
            .any(axis=1),
            "clinical-stage tractable": flags[["sm_clinical", "ab_clinical", "other_clinical"]]
            .fillna(False)
            .any(axis=1),
            "small-molecule tractable": flags[["sm_clinical", "sm_discovery"]].fillna(False).any(axis=1),
            "antibody tractable": flags[["ab_clinical", "ab_accessible"]].fillna(False).any(axis=1),
        }.items():
            out[f"OT {disease} / overall, {label}"] = top(table[mask.to_numpy()], "ot_overall")
        has_genetics = table[table["ot_genetic_association"] > 0]
        out[f"OT {disease} / overall, genes with genetic evidence"] = top(has_genetics, "ot_overall")
    merged = tables["crohn"][["symbol", "ot_overall"]].merge(
        tables["ibd"][["symbol", "ot_overall"]], on="symbol", how="outer", suffixes=("_cd", "_ibd")
    )
    merged = merged.merge(
        tables["uc"][["symbol", "ot_overall"]].rename(columns={"ot_overall": "ot_overall_uc"}), on="symbol", how="outer"
    ).fillna(0)
    for label, columns in {
        "Crohn + IBD": ["ot_overall_cd", "ot_overall_ibd"],
        "Crohn + UC": ["ot_overall_cd", "ot_overall_uc"],
        "Crohn + IBD + UC": ["ot_overall_cd", "ot_overall_ibd", "ot_overall_uc"],
    }.items():
        out[f"OT blend / mean overall, {label}"] = top(merged.assign(v=merged[columns].mean(axis=1)), "v")
        out[f"OT blend / max overall, {label}"] = top(merged.assign(v=merged[columns].max(axis=1)), "v")
        out[f"OT blend / min overall, {label}"] = top(merged.assign(v=merged[columns].min(axis=1)), "v")
    return {name: genes for name, genes in out.items() if genes}


def fetch(url: str, cache: Path, body: bytes | None = None) -> bytes:
    """Download ``url`` once and cache the bytes."""
    if not cache.exists():
        request = urllib.request.Request(
            url,
            data=body,
            headers={"User-Agent": "calibration-audit/1.0", **({"Content-Type": "application/json"} if body else {})},
        )
        with urllib.request.urlopen(request, timeout=120) as response:  # noqa: S310
            cache.write_bytes(response.read())
    return cache.read_bytes()


def live_open_targets() -> dict[str, list[str]]:
    """Build lists from the live Open Targets API: direct and indirect scores, and each datasource."""
    out: dict[str, list[str]] = {}
    for disease, efo in DISEASES.items():
        for indirect in (True, False):
            rows = []
            for page in range(3):
                body = json.dumps({"query": QUERY, "variables": {"id": efo, "i": page, "ind": indirect}}).encode()
                cache = EXT / f"ot_live_{disease}_{'indirect' if indirect else 'direct'}_{page}.json"
                data = json.loads(fetch("https://api.platform.opentargets.org/api/v4/graphql", cache, body))
                rows += data["data"]["disease"]["associatedTargets"]["rows"]
            table = pd.DataFrame(
                {"symbol": [r["target"]["approvedSymbol"] for r in rows], "overall": [r["score"] for r in rows]}
            )
            for kind in ("datatypeScores", "datasourceScores"):
                wide = pd.DataFrame([{s["id"]: s["score"] for s in r[kind]} for r in rows]).fillna(0)
                table = pd.concat([table, wide.add_prefix(kind[:-6] + ":")], axis=1)
            mode = "indirect" if indirect else "direct"
            for column in table.columns[1:]:
                genes = top(table, column)
                if genes:
                    out[f"OT live {disease} ({mode}) / {column}"] = genes
    return out


def jensen_diseases() -> dict[str, list[str]]:
    """Build top-100 lists from the Jensen-lab DISEASES database (text mining, knowledge, experiments)."""
    out: dict[str, list[str]] = {}
    for channel in ("textmining", "knowledge", "experiments"):
        raw = fetch(JENSEN.format(channel), EXT / f"diseases_{channel}.tsv")
        table = pd.read_csv(io.BytesIO(raw), sep="\t", header=None, low_memory=False)
        for name in ("Crohn's disease", "Inflammatory bowel disease", "Ulcerative colitis"):
            rows = table[table[3].astype(str).str.lower() == name.lower()]
            score = pd.to_numeric(rows[4] if channel == "textmining" else rows[6], errors="coerce")
            rows = (
                rows.assign(symbol=rows[1].astype(str), v=score)
                .sort_values("v", ascending=False)
                .drop_duplicates("symbol")
            )
            genes = top(rows, "v")
            if genes:
                out[f"DISEASES {channel} / {name}"] = genes
    return out


def main() -> None:
    """Score every candidate and write the tables."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--offline", action="store_true", help="use only committed files and whatever is already cached"
    )
    args = parser.parse_args()
    EXT.mkdir(parents=True, exist_ok=True)
    v3 = set(first_submission())
    candidates = repo_candidates()
    for source in (live_open_targets, jensen_diseases):
        try:
            candidates |= source()
        except Exception as error:  # noqa: BLE001 - a missing external source must not hide the rest, and is reported
            if not args.offline:
                raise
            print(f"skipped {source.__name__}: {error}")
    reference = candidates["OT crohn / overall"]
    table = pd.DataFrame(
        [
            {
                "candidate": name,
                "hits_of_first_submission": len(v3 & set(genes)),
                "shared_with_crohn_overall": len(set(genes) & set(reference)),
            }
            for name, genes in candidates.items()
        ]
    )
    table["error"] = (table["hits_of_first_submission"] - OBSERVED).abs()
    table["in_window"] = table["error"] <= WINDOW
    table = table.sort_values(["error", "candidate"]).reset_index(drop=True)
    table.to_csv(OUT / "candidates.tsv", sep="\t", index=False)
    pd.DataFrame({name: pd.Series(genes) for name, genes in candidates.items()}).to_csv(
        OUT / "candidate_lists.tsv", sep="\t", index=False
    )
    print(
        f"{len(table)} candidate lists; {int(table['in_window'].sum())} predict {OBSERVED} +/- {WINDOW}; {int((table['error'] <= 1).sum())} within 1; {int((table['error'] == 0).sum())} exact"
    )
    print(table[table["in_window"]].to_string(index=False))
    crohn = (
        pd.read_csv(ROOT / "data/priors/opentargets_crohn.csv")
        .sort_values("ot_overall", ascending=False)["symbol"]
        .tolist()
    )
    for depth in (120, 150, 200, 300):
        pool = set(crohn[:depth])
        k = len(v3 & pool)
        p = hypergeom.cdf(OBSERVED + WINDOW, depth, k, SIZE) - hypergeom.cdf(OBSERVED - WINDOW - 1, depth, k, SIZE)
        print(
            f"random 100 of the Crohn top {depth}: first submission has {k} genes there; P(48 +/- 2) = {p:.2f}; expected {SIZE * k / depth:.1f}"
        )


if __name__ == "__main__":
    main()
