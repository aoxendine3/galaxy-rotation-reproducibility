# Audit & Reconciliation Report — `galaxy-rotation-reproducibility`

**Version:** 1.1.0  
**Date:** 2026-12-17  
**Status:** Reconciled & Verified

---

## 1. Historical Findings Resolved
All discrepancies identified between the prior `critique_report.md`, `src/model_fit.py`, `scripts/download_data.py`, `tests/`, and `.github/workflows/ci.yml` have been resolved:

| Finding | Prior State | Resolution Applied |
| :--- | :--- | :--- |
| **1. Duplicated `src/model_fit.py`** | Contained two stacked implementations, two `main()` functions, and two `if __name__ == "__main__":` guards causing double execution. | Consolidated into one authoritative module (`v1.1.0`) with single `main()`, single CLI parser, and unified `perform_fit()` / `run_comparative_analysis()`. |
| **2. Disconnected Model-Inadequacy Diagnostics** | Checked `if reduced_chi2 > 12:` (missing $\chi^2_\nu = 10.01$) and set `fit_warnings = []` in `main()`. | Lowered warning threshold to `REDUCED_CHI2_WARNING_THRESHOLD = 2.0`, wired `diagnostics_out` directly into `main()`, and added residual normality + inner/outer RMS diagnostics. |
| **3. Upstream Data Provenance** | `scripts/download_data.py` pulled mutable `master` branch and reformatted floats with `:.2f`. | Pinned immutable commit SHA `84b581a5a197975ee7b21314a82e843d1e748a07`, archived raw bytes at `data/raw/NGC2403_rotmod.dat` with SHA-256 verification, and preserved exact upstream tokens. |
| **4. Missing Uncertainties Context & Halo Comparison** | Reported NFW fit only without parameter correlation, sensitivity sweeps, or cored halo baseline. | Added $(r_s, \rho_s)$ correlation ($-0.9961$), 4-point $p_0$ sweep, $\Upsilon_*^{\text{disk}} \in \{0.3, 0.5, 0.7\}$ sweep, and cored Burkert comparison ($\Delta\text{BIC} = -1031.46$ at $\Upsilon_*^{\text{disk}}=0.5$). |
| **5. Stale `critique_report.md` & `requirements.txt`** | Old report cited non-existent `test_model_fit.py`, `shasum`, and FITS files; `requirements.txt` pinned `scipy==1.12.0` (failing source builds on Python 3.14). | Synchronized `critique_report.md` and `report.md` to actual repo layout, updated `requirements.txt` to compatible minimum bounds (`>=`), and upgraded CI to Python `3.12` + SHA-pinned actions. |
| **6. Test & Checksum Drift** | `test_generate_plots_nan_data` failed on strict `curve_fit` NaN rejection; `data/checksums.txt` had stale hashes for `tests/test_pipeline.py`. | Fixed `test_generate_plots_nan_data` to assert both `perform_fit` and `generate_plots` reject NaNs; added Burkert & diagnostic assertions; regenerated `data/checksums.txt`. |

---

## 2. Independent Verification Gates
Run from repository root:
1. `python3 src/preprocess.py data/sparc_ngc2403.csv`
2. `python3 src/model_fit.py data/sparc_ngc2403.csv`
3. `PYTHONPATH=. pytest -v` (12/12 tests passing)
4. `python3 scripts/verify_checksums.py` (all tracked SHA-256s + JPEG magic-byte checks passing)
5. `flake8 . --exclude=.venv --count --select=E9,F63,F7,F82 --show-source --statistics` (0 syntax/undefined errors)
