# US FDA Oncology Accelerated Approvals, 1992–2026: Survival, FDORA, and Global Divergence

Reproducible Python and R 4.5.3 statistical analysis, competing-risks Fine-Gray cross-verification, vector figure-generation scripts, and frozen summary tables accompanying the study above. All analyses rely exclusively on open-access US FDA (Drugs@FDA, openFDA SPL, CDER/CBER accelerated approval lists), ClinicalTrials.gov v2, EMA EPAR, PMDA, and ESMO-MCBS public datasets.

## Contents

### `code/`
- `code/01_download_full_data.py`
- `code/02_analyze_p13.py`
- `code/02b_r_p13_cmprsk.R`
- `code/04_make_figures.py`

### `results/`
- `results/master_results.json`
- `results/p13_esmo_linked_scorecards.csv`
- `results/p13_master_aa_cohort.csv`
- `results/p13_multiverse_20_specs.csv`
- `results/p13_pmr_audit_213.csv`
- `results/p13_transcontinental_drugs.csv`
- `results/p13_withdrawn_exposure.csv`
- `results/r_p13_exact_stats.json`

### `environment/`
- `environment/manifest_sha256.json`
- `environment/python_environment.txt`
- `environment/r_session_info.txt`

## Reproduction

1. Install the Python 3.10 and R 4.5.3 dependencies recorded in `environment/python_environment.txt` and `environment/r_session_info.txt`.
2. Verify file integrity against `environment/manifest_sha256.json`.
3. Run the numbered data-acquisition, statistical analysis, independent R cross-verification, and figure-generation scripts in `code/` sequentially. Frozen summary outputs matching the published study are provided in `results/`.

## License

Released under the MIT License (see `LICENSE`).
