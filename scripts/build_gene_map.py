"""Rebuild the committed gene-identifier tables from a pinned HGNC release.

Development-time only: this is the single place that touches the network, and
the pipeline never calls it. Run it to regenerate

    data/reference/hgnc_gene_map.tsv    symbol <-> Ensembl map used by pipeline.geneids
    data/reference/pathway_lookup.tsv   gene -> HGNC gene group, used by pipeline.validate

Usage:  uv run python scripts/build_gene_map.py [path/to/hgnc_complete_set_2026-10-06.txt]
"""

from __future__ import annotations

import hashlib
import sys
import urllib.request
from pathlib import Path

import pandas as pd

RELEASE = "2026-10-06"
URL = (
    "https://storage.googleapis.com/public-download-files/hgnc/archive/archive/"
    f"monthly/tsv/hgnc_complete_set_{RELEASE}.txt"
)
SHA256 = "8bf6f686e640dbc864a346484626953621b0500d900d26cd085a35c2782d725d"
OUT_DIR = Path(__file__).resolve().parents[1] / "data" / "reference"
MAP_COLUMNS = ["hgnc_id", "symbol", "ensembl_gene_id", "locus_group", "prev_symbol", "alias_symbol"]
# Structural-domain families and the CD catch-all are not mechanisms; keeping
# them would make the ">10 genes per pathway" warning fire on every immune list.
UNINFORMATIVE_GROUPS = (
    r"domain containing|^CD molecules$|^Proteins encoded by multiple genes$|^MicroRNA protein coding host genes$"
)


def main(argv: list[str]) -> int:
    """Download (if needed), verify and slim the pinned HGNC release."""
    src = Path(argv[1]) if len(argv) > 1 else Path(f"hgnc_complete_set_{RELEASE}.txt")
    if not src.exists():
        print(f"downloading {URL}")
        urllib.request.urlretrieve(URL, src)  # noqa: S310 - pinned https URL
    digest = hashlib.sha256(src.read_bytes()).hexdigest()
    if digest != SHA256:
        raise SystemExit(f"{src}: sha256 {digest} does not match pinned release {RELEASE} ({SHA256})")

    hgnc = pd.read_csv(src, sep="\t", dtype=str, keep_default_na=False)
    missing = [c for c in [*MAP_COLUMNS, "status", "gene_group"] if c not in hgnc.columns]
    if missing:
        raise SystemExit(f"{src}: expected HGNC columns missing: {missing}")
    if set(hgnc["status"]) != {"Approved"}:
        raise SystemExit(f"{src}: expected only Approved records, got {sorted(set(hgnc['status']))}")
    if not hgnc["symbol"].is_unique:
        raise SystemExit(f"{src}: approved symbols are not unique")

    gene_map = hgnc[MAP_COLUMNS].sort_values("symbol")
    gene_map.to_csv(OUT_DIR / "hgnc_gene_map.tsv", sep="\t", index=False)
    print(
        f"hgnc_gene_map.tsv: {len(gene_map):,} symbols, {(gene_map.ensembl_gene_id != '').sum():,} with an Ensembl ID"
    )

    groups = hgnc.loc[
        (hgnc.gene_group != "") & (hgnc.ensembl_gene_id != ""),
        ["symbol", "ensembl_gene_id", "gene_group", "gene_group_id"],
    ]
    names, ids = groups.gene_group.str.split("|"), groups.gene_group_id.str.split("|")
    if not (names.str.len() == ids.str.len()).all():
        raise SystemExit(f"{src}: gene_group and gene_group_id lists differ in length")
    groups = groups.assign(pathway_name=names, pathway_id=ids).explode(["pathway_name", "pathway_id"])
    n_all = len(groups)
    groups = groups[~groups.pathway_name.str.contains(UNINFORMATIVE_GROUPS, regex=True)]
    lookup = (
        groups.rename(columns={"symbol": "gene_symbol", "ensembl_gene_id": "ensembl_id"})
        .assign(pathway_id="HGNC_GG:" + groups.pathway_id, source=f"HGNC gene groups {RELEASE}")[
            ["ensembl_id", "gene_symbol", "pathway_id", "pathway_name", "source"]
        ]
        .sort_values(["pathway_name", "gene_symbol"])
    )
    lookup.to_csv(OUT_DIR / "pathway_lookup.tsv", sep="\t", index=False)
    print(
        f"pathway_lookup.tsv: {len(lookup):,} gene-group rows ({n_all - len(lookup):,} uninformative dropped), "
        f"{lookup.ensembl_id.nunique():,} genes, {lookup.pathway_id.nunique():,} groups"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
