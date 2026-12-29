# US FDA Oncology Accelerated Approvals, 1992–2026: OS Verification, FDORA, and US–EU–Japan Divergence

Reproducible Python 3.10 and R 4.5.3 statistical analysis, analytic drug-clustered Fine–Gray and cause-specific Cox competing-risks verification, proportional-hazards RMTL/piecewise/lead-time/E-value sensitivities, vector figure-generation scripts, and frozen primary-source audit ledgers accompanying the study above. All analyses rely exclusively on open-access US FDA (Drugs@FDA, openFDA SPL, CDER/CBER accelerated approval lists and letters, Federal Register), ClinicalTrials.gov v2, EU EMA EPAR (including verbatim therapeutic-indication texts), Japan PMDA, and ESMO-MCBS public datasets.

## Contents

### `code/`
- `code/01_download_full_data.py` — Checksum-verified acquisition of public regulatory and clinical-trial archives
- `code/02_analyze_p13.py` — Complete 213-indication cohort assembly, PMR anchoring, verbatim EMA indication audit, ESMO-MCBS linkage, and Python–R parity verification
- `code/02b_r_p13_cmprsk.R` — Independent R 4.5.3 analytic drug-clustered Fine–Gray (`survival::finegray`), cause-specific Cox, RMTL, piecewise/lead-time/E-value, common-cutoff tri-agency, and Form-3-stratified ESMO-MCBS modeling
- `code/04_make_figures.py` — Publication-grade vector figure generation (Figures 1–3 and Supplementary eFigures 1–4)

### `results/`
- `results/master_results.json` — Complete machine-readable statistical ledger (14/14 Python–R exact parity)
- `results/r_p13_exact_stats.json` — Full R 4.5.3 regression and sensitivity outputs
- `results/p13_master_aa_cohort.csv` — Deduplicated 213-indication cohort (137 drugs; 205 CDER, 8 CBER)
- `results/p13_pmr_audit_213.csv` — Full 213-indication official FDA approval/conversion-letter PMR audit ledger
- `results/p13_conversion_os_ledger_123.csv` — Complete 123-indication conversion OS verification ledger with official FDA notice URLs and automated-check concordance flags
- `results/p13_ongoing_completed_backlog.csv` — Complete 20-indication audit of ongoing AAs with actual completed confirmatory primary endpoints
- `results/p13_withdrawn_exposure.csv` — All 36 withdrawn US oncology AAs with exposure duration, verbatim December 2026 EU EMA indication-level status, and molecule-level Japan PMDA status
- `results/p13_transcontinental_drugs.csv` — Harmonized 137-drug FDA–EMA–PMDA approval-lag dataset
- `results/p13_esmo_linked_scorecards.csv` — Strictly 1-to-1 indication-linked ESMO-MCBS dataset (N = 560)
- `results/p13_multiverse_20_specs.csv` — Twenty-specification multiverse sensitivity table

### `environment/`
- `environment/manifest_sha256.json` — Exact byte-size and SHA-256 checksum manifest for all code and result files
- `environment/python_environment.txt` — Python 3.10 environment record
- `environment/r_session_info.txt` — R 4.5.3 session and package version record

## Reproduction

1. Install the Python 3.10 and R 4.5.3 dependencies recorded in `environment/python_environment.txt` and `environment/r_session_info.txt`.
2. Verify file integrity against `environment/manifest_sha256.json`.
3. Run the numbered scripts in `code/` sequentially (`04_make_figures.py` reproduces all 7 publication figures directly from `results/`).

## License

Released under the MIT License (see `LICENSE`).
