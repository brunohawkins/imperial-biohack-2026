.PHONY: test lint all fixtures gene-map perturb-smoke rank-opt

# Unit tests with coverage (fails under 80% on src/pipeline).
test:
	uv run pytest

lint:
	uv run ruff check src/pipeline src/perturb src/rankopt tests scripts
	uv run ruff format --check src/pipeline src/perturb src/rankopt tests scripts

# End-to-end smoke run on synthetic fixtures: offline, no real atlas needed.
all:
	uv run python -m pipeline.run_all

fixtures:
	uv run python -m pipeline.fixtures

# Development only: rebuild the committed HGNC tables (needs network once).
gene-map:
	uv run python scripts/build_gene_map.py

# In-silico perturbation pipeline end to end on a synthetic fixture with toy models (no GPU).
perturb-smoke:
	uv run python -m perturb.smoke

# Ticket 5: reproduce the leaderboard calibration, then rebuild submission_v5 and its clinical-hedge variant.
rank-opt:
	uv run python -m rankopt.calibrate
	uv run python -m rankopt.optimise --hedge-clinical
	uv run python -m rankopt.optimise --also outputs/submission_v5_clinical_hedge.csv
