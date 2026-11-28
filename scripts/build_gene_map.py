"""Rebuild the committed gene-identifier table from a pinned HGNC release.

Development-time only: this is the single place that touches the network, and
the pipeline never calls it. Run it to regenerate

    data/reference/hgnc_gene_map.tsv    symbol <-> Ensembl map used by pipeline.geneids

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
    missing = [c for c in [*MAP_COLUMNS, "status"] if c not in hgnc.columns]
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

    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
