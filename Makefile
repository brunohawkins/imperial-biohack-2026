.PHONY: test lint all fixtures gene-map

# Unit tests with coverage (fails under 80% on src/pipeline).
test:
	uv run pytest

lint:
	uv run ruff check src/pipeline tests scripts
	uv run ruff format --check src/pipeline tests scripts

# End-to-end smoke run on synthetic fixtures: offline, no real atlas needed.
all:
	uv run python -m pipeline.run_all

fixtures:
	uv run python -m pipeline.fixtures

# Development only: rebuild the committed HGNC tables (needs network once).
gene-map:
	uv run python scripts/build_gene_map.py
