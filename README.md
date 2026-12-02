# Protocol D - BAO-anchored dipole harness (v0.6.5)

## Methodological scope clarification (2026-12-02)

[Gravitational modelling scope](docs/gravitational_model_scope.md): distinguish effective statistical proxies from self-consistent gravitational evolution. No change to the released protocol or results.


Lightweight reproduction repository for the analysis harness used in Protocol D.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18726149.svg)](https://doi.org/10.5281/zenodo.18726149)

## What it does
- compares NULL vs BAO_P1 models for a set of tracer dipoles
- fits a global excess direction g_hat and BAO-anchored effective amplitudes A_eff
- uses an approximate directional covariance (sigma_mag + sigma_dir proxy)

## What it does not do
- does not re-measure dipoles from raw catalogues (estimator + mask handling live upstream)

## Quick start (Linux/macOS/Git Bash)
```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# BAO harness on all packs (baseline + 2MRS_clean)
bash scripts/repro_bao_only.sh

# Operator O2 reproduction (packs 03 + 06, both variants)
bash scripts/repro_operator_runs.sh
```

Outputs are written to `REPRO_OUT/`.

## What to verify (publishable checks)
- Key claims + where to verify: `docs/07_key_claims.md`
- One-stop summary tables: `docs/06_master_summary.md`

## Release checklist
See `RELEASE.md` (tagging, Zenodo DOI, verification).

## Windows note
On Windows, `aux` is a reserved device name (Win32/NTFS). This repo therefore uses `data/aux_data/`.

## Context
- Research context: `docs/context_summary.txt`
- AI assistance disclosure: `docs/ai_assistance.md`

## Bibliography (data sources)

Protocol D analyses rely on several public survey catalogues. Please cite the underlying data releases when using results from this repository.

See: `docs/09_bibliography.md` and `bib/protocol_d.bib`.
