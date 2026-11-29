"""Filesystem layout. Swapping a fixture for a real atlas is one edit in ATLAS_PATHS."""

from __future__ import annotations

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
REFERENCE_DIR = REPO_ROOT / "data" / "reference"
FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures"
OUTPUT_DIR = REPO_ROOT / "outputs"
SCORES_DIR = OUTPUT_DIR / "scores"
# The fixture smoke run writes here, never into outputs/scores/, so numbers
# derived from synthetic data cannot sit next to real channels.
SMOKE_DIR = OUTPUT_DIR / "smoke"

# One path per dataset. To run on the real data, change the right-hand side to
# the path in the trailing comment (data/atlas/ is gitignored, copy it by hand).
ATLAS_PATHS: dict[str, Path] = {
    "ibdverse": FIXTURE_DIR / "fake_ibdverse.h5ad",  # data/atlas/IBDverse_TI_atlas_300k_cells.h5ad
    "smillie": FIXTURE_DIR / "fake_smillie.h5ad",  # data/atlas/smillie_2019_colon_UC_atlas_365k.h5ad
    "garrido": FIXTURE_DIR
    / "fake_garrido.h5ad",  # data/atlas/garrido_trigo_2023/garrido_trigo_2023_ibd_colon.fine_annotated.h5ad
}


def require_file(path: Path, what: str) -> Path:
    """Return ``path`` if it exists, else raise naming the file and its purpose."""
    if not Path(path).is_file():
        raise FileNotFoundError(f"{what} not found at {path}")
    return Path(path)
