# Galaxy Rotation Curve Reproducibility Report (NGC 2403)

**Version:** 1.1.0  
**Date:** 2026-12-17

---

## Executive Summary
This repository provides a consolidated, reviewer-ready reproducibility package analyzing the rotation curve of the spiral galaxy **NGC 2403** (`73` radial data points from SPARC) under both a cuspy **Navarro–Frenk–White (NFW)** halo and a cored **Burkert** halo.

The analysis reproduces the NFW best fit ($r_s = 11.0551 \pm 0.1798\,\text{kpc}$, $\rho_s = 0.010042 \pm 0.000264\,M_\odot\,\text{pc}^{-3}$) with a reduced $\chi^2_\nu = 10.0125$ ($\text{dof} = 71$). Rather than treating this solely as a converged fit, the pipeline explicitly flags **model inadequacy** ($\chi^2_\nu > 2.0$, non-normal residuals $p = 2.536 \times 10^{-2}$) and benchmarks NFW against a cored Burkert profile, initial-guess ($p_0$) sensitivity, and stellar mass-to-light ($\Upsilon_*^{\text{disk}}$) sensitivity.

---

## 1. Repository Layout
```
galaxy-rotation-reproducibility/
├── README.md
├── requirements.txt
├── pyproject.toml
├── data/
│   ├── raw/NGC2403_rotmod.dat      # Exact raw upstream SPARC mirror bytes (SHA-256 verified)
│   ├── sparc_ngc2403.csv           # 73-row CSV preserving upstream precision
│   └── checksums.txt               # SHA-256 manifest of raw data & source/test files
├── src/
│   ├── preprocess.py               # Schema & monotonicity validation
│   └── model_fit.py                # Consolidated NFW + Burkert fitting, diagnostics, plots
├── scripts/
│   ├── download_data.py            # Commit-SHA pinned SPARC downloader
│   └── verify_checksums.py         # Cross-platform SHA-256 & JPEG header gate
├── tests/
│   ├── test_pipeline.py
│   └── test_figure_error_handling.py
├── report.md                       # This scientific reproducibility report
└── critique_report.md              # Synchronized engineering & audit log
```

---

## 2. Data Provenance & Precision
- **Catalog:** SPARC (Lelli, McGaugh & Schombert 2016, DOI: [10.3847/0004-6256/152/6/157](https://doi.org/10.3847/0004-6256/152/6/157)).
- **Pinned Upstream Source:** `carsondowns-cte/Rotmod_LTG` at commit `84b581a5a197975ee7b21314a82e843d1e748a07` (`data/raw/NGC2403_rotmod.dat`, SHA-256 `9be193eccc5c363e74d04270290d831738f41ec9225a3b2c95353fd3812170b8`).
- **Precision Note:** The upstream `.dat` table itself stores 2-decimal-place values; `scripts/download_data.py` preserves exact upstream tokens into `data/sparc_ngc2403.csv` without lossy reformatting.

---

## 3. Reproduced Results & Diagnostics ($\Upsilon_*^{\text{disk}} = 0.5$, $\Upsilon_*^{\text{bulge}} = 0.5$)

### 3.1 NFW vs. Burkert Halo Comparison
| Model | Scale Radius | Characteristic Density | $\chi^2$ (dof=71) | $\chi^2_\nu$ | BIC | Inner RMS ($r < 3$ kpc) | Outer RMS ($r \ge 3$ kpc) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **NFW (Cuspy)** | $11.0551 \pm 0.1798\text{ kpc}$ | $0.010042 \pm 0.000264\,M_\odot/\text{pc}^3$ | `710.89` | **`10.0125`** | `719.47` | `5.035 km/s` | `3.872 km/s` |
| **Burkert (Cored)** | $3.8059 \pm 0.0306\text{ kpc}$ | $0.075081 \pm 0.001049\,M_\odot/\text{pc}^3$ | `1742.35` | `24.5402` | `1750.93` | `8.908 km/s` | `6.849 km/s` |

- **Model Selection ($\Delta\text{BIC} = \text{BIC}_{\text{NFW}} - \text{BIC}_{\text{Burkert}}$):** `-1031.46` (at $\Upsilon_*^{\text{disk}} = 0.5$, NFW is strongly preferred over Burkert, though both exhibit $\chi^2_\nu \gg 2.0$ and fail residual normality).
- **Parameter Covariance Correlation:** NFW $(r_s, \rho_s)$ correlation is **$r = -0.9961$** (Burkert: $-0.9861$), demonstrating strong degeneracy between scale radius and density.

### 3.2 Sensitivity Analysis
- **Initial Guess ($p_0$) Stability:** Across 4 distinct starting guesses (`[5, 0.02]`, `[10, 0.01]`, `[20, 0.005]`, `[30, 0.002]`), NFW converges identically to $r_s = 11.0551\text{ kpc}$, $\rho_s = 0.010042\,M_\odot/\text{pc}^3$, $\chi^2_\nu = 10.0125$.
- **Stellar Mass-to-Light ($\Upsilon_*^{\text{disk}}$) Sensitivity:**
  - $\Upsilon_*^{\text{disk}} = 0.3$: NFW $\chi^2_\nu = 9.0114$ ($r_s = 7.3004\text{ kpc}$) vs. Burkert $\chi^2_\nu = 39.7707$.
  - $\Upsilon_*^{\text{disk}} = 0.5$: NFW $\chi^2_\nu = 10.0125$ ($r_s = 11.0551\text{ kpc}$) vs. Burkert $\chi^2_\nu = 24.5402$.
  - $\Upsilon_*^{\text{disk}} = 0.7$: **Burkert ($\chi^2_\nu = 12.6983$) outperforms NFW ($\chi^2_\nu = 15.0629$)** — showing halo preference is coupled to stellar $M/L$.

### 3.3 Generated Figures
- `figures/rotation_curve_fit.jpg` — Observed SPARC points, NFW total fit, Burkert total fit, and baryonic decomposition.
- `figures/rotation_curve_residuals.jpg` — Radial $(O - C)$ residuals showing systematic inner-galaxy structure.
- `figures/fit_summary.json` — Machine-readable summary of all parameters, correlations, and sensitivity sweeps.

---

## 4. Reproducibility Commands
```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt pytest flake8
python3 src/preprocess.py data/sparc_ngc2403.csv
python3 src/model_fit.py data/sparc_ngc2403.csv
PYTHONPATH=. pytest -v
python3 scripts/verify_checksums.py
```
