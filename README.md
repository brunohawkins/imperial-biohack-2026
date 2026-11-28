# Imperial BioHack 2026

Our team's repo for [Imperial BioHack x Anthropic](https://luma.com/m21rdpv1), 28–29 November 2026, City & Guilds Building, Imperial College London.

## Track

_TBD: Adaptyv Bio / Helical Bio / Novogaia Bio_

## Problem

_What challenge are we solving?_

## Approach

_How are we solving it?_

## Team

| Name | GitHub | Role |
|------|--------|------|
| Bruno Hawkins | [@brunohawkins](https://github.com/brunohawkins) | |

## Repo layout

```
data/        small datasets and sample inputs (large files are gitignored)
notebooks/   exploration and analysis notebooks
src/         pipeline and model code
docs/        slides, write-up, figures
```

## Setup

```bash
git clone https://github.com/brunohawkins/imperial-biohack-2026.git
cd imperial-biohack-2026
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

## Pipeline scaffold

The deterministic pipeline lives in `src/pipeline/` and is managed with `uv`
(see [`src/pipeline/README.md`](src/pipeline/README.md)):

```bash
make test && make all                                            # tests, then the end-to-end smoke run on fixtures
uv run python -m pipeline.provenance outputs/submission_v0.csv   # mechanism coverage, filter report, per-gene provenance
uv run python -m pipeline.validate outputs/submission_v0.csv     # submission checks
```

## Key times

- **Sat 28 Nov, 12:00**: hacking starts
- **Sun 29 Nov, 12:00**: hacking ends, submission
- **Sun 29 Nov, 14:00–16:00**: presentations
