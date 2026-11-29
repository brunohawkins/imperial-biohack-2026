.PHONY: test lint all fixtures gene-map perturb-smoke

# Unit tests with coverage (fails under 80% on src/pipeline).
test:
	uv run pytest

lint:
	uv run ruff check src/pipeline src/perturb tests scripts
	uv run ruff format --check src/pipeline src/perturb tests scripts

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
