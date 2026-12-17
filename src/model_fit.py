"""
Consolidated Galaxy Rotation Curve Modeling & Comparative Diagnostics (NGC 2403)
================================================================================
Single authoritative implementation comparing:
  1. Navarro-Frenk-White (NFW) cuspy dark-matter halo profile
  2. Burkert cored dark-matter halo profile (identical baryonic assumptions)

Includes:
  - Explicit model-inadequacy diagnostics (reduced chi^2 > 2.0 & residual normality)
  - Parameter covariance and Pearson correlation matrix
  - Multi-start initial-guess sensitivity & stellar M/L (Upsilon_*) sensitivity sweeps
  - Inner (r < 3 kpc) vs. outer (r >= 3 kpc) radial residual breakdown
  - AIC / BIC model comparison and reproducible figure + JSON summary generation
"""
from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import curve_fit

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")

# Newtonian gravitational constant G in units of kpc * (km/s)^2 / M_sun.
# Derived from G = 4.30091e-3 pc * (km/s)^2 / M_sun * 1e-3 kpc/pc.
G = 4.30091e-6

# Threshold above which reduced chi-square indicates substantial model inadequacy
REDUCED_CHI2_WARNING_THRESHOLD = 2.0


def nfw_velocity(r: np.ndarray | float, rs: float, rho_s: float) -> np.ndarray | float:
    """Circular velocity (km/s) of a spherical Navarro-Frenk-White (NFW) halo."""
    rs = np.abs(rs)
    rho_s = np.abs(rho_s)
    rho_s_kpc = rho_s * 1e9  # M_sun/pc^3 -> M_sun/kpc^3
    x = np.maximum(np.asarray(r, dtype=float) / rs, 1e-5)
    term = np.log(1.0 + x) - x / (1.0 + x)
    v_nfw_sq = 4.0 * np.pi * G * rho_s_kpc * (rs ** 3) * term / np.maximum(np.asarray(r, dtype=float), 1e-5)
    return np.sqrt(np.maximum(v_nfw_sq, 0.0))


def burkert_velocity(r: np.ndarray | float, r0: float, rho0: float) -> np.ndarray | float:
    """Circular velocity (km/s) of a spherical cored Burkert (1995) dark-matter halo."""
    r0 = np.abs(r0)
    rho0 = np.abs(rho0)
    rho0_kpc = rho0 * 1e9  # M_sun/pc^3 -> M_sun/kpc^3
    r_arr = np.maximum(np.asarray(r, dtype=float), 1e-5)
    x = np.maximum(r_arr / r0, 1e-5)
    term = np.log(1.0 + x) + 0.5 * np.log(1.0 + x ** 2) - np.arctan(x)
    v_bur_sq = 2.0 * np.pi * G * rho0_kpc * (r0 ** 3) * term / r_arr
    return np.sqrt(np.maximum(v_bur_sq, 0.0))


def fit_model(
    r: np.ndarray,
    rs: float,
    rho_s: float,
    v_gas: np.ndarray,
    v_disk: np.ndarray,
    v_bulge: np.ndarray,
    upsilon_disk: float = 0.5,
    upsilon_bulge: float = 0.5,
) -> np.ndarray:
    """Total circular velocity combining baryons and an NFW dark-matter halo."""
    v_nfw = nfw_velocity(r, rs, rho_s)
    v_model_sq = (
        (v_gas ** 2)
        + (upsilon_disk * (v_disk ** 2))
        + (upsilon_bulge * (v_bulge ** 2))
        + (v_nfw ** 2)
    )
    return np.sqrt(np.maximum(v_model_sq, 0.0))


def fit_burkert_model(
    r: np.ndarray,
    r0: float,
    rho0: float,
    v_gas: np.ndarray,
    v_disk: np.ndarray,
    v_bulge: np.ndarray,
    upsilon_disk: float = 0.5,
    upsilon_bulge: float = 0.5,
) -> np.ndarray:
    """Total circular velocity combining baryons and a cored Burkert halo."""
    v_bur = burkert_velocity(r, r0, rho0)
    v_model_sq = (
        (v_gas ** 2)
        + (upsilon_disk * (v_disk ** 2))
        + (upsilon_bulge * (v_bulge ** 2))
        + (v_bur ** 2)
    )
    return np.sqrt(np.maximum(v_model_sq, 0.0))


def validate_cli_args(args: argparse.Namespace) -> None:
    """Validate command-line arguments for physical and mathematical plausibility."""
    if args.upsilon_disk < 0:
        raise ValueError(f"upsilon_disk must be non-negative (got {args.upsilon_disk})")
    if args.upsilon_bulge < 0:
        raise ValueError(f"upsilon_bulge must be non-negative (got {args.upsilon_bulge})")
    if len(args.p0) != 2 or args.p0[0] <= 0 or args.p0[1] <= 0:
        raise ValueError(f"Initial guess p0 must contain two positive values (got {args.p0})")
    if len(args.bounds) != 4:
        raise ValueError(f"bounds must contain exactly 4 values (got {len(args.bounds)})")

    min_rs, min_rho, max_rs, max_rho = args.bounds
    if min_rs <= 0 or min_rho <= 0 or max_rs <= 0 or max_rho <= 0:
        raise ValueError(f"All bounds must be positive (got {args.bounds})")
    if min_rs >= max_rs:
        raise ValueError(f"rs bounds invalid: min ({min_rs}) >= max ({max_rs})")
    if min_rho >= max_rho:
        raise ValueError(f"rho_s bounds invalid: min ({min_rho}) >= max ({max_rho})")
    if not (min_rs <= args.p0[0] <= max_rs):
        raise ValueError(f"Initial rs guess {args.p0[0]} outside bounds [{min_rs}, {max_rs}]")
    if not (min_rho <= args.p0[1] <= max_rho):
        raise ValueError(f"Initial rho_s guess {args.p0[1]} outside bounds [{min_rho}, {max_rho}]")


def _validate_dataframe(df: pd.DataFrame) -> None:
    if df.empty:
        raise ValueError("Empty dataframe provided.")
    required = ["radius_kpc", "velocity_kms", "error_kms", "v_gas", "v_disk", "v_bulge"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise KeyError(f"Missing required columns: {missing}")
    if df[required].isnull().any().any():
        raise ValueError("Dataframe contains NaN values; cannot perform fit or generate plots.")
    if not np.all(np.isfinite(df[required].values)):
        raise ValueError("Dataframe contains non-finite (inf/-inf) values.")


def _fit_halo(
    df: pd.DataFrame,
    halo_kind: str = "nfw",
    upsilon_disk: float = 0.5,
    upsilon_bulge: float = 0.5,
    p0: Optional[List[float]] = None,
    bounds: Tuple[List[float], List[float]] = ([0.1, 1e-5], [100.0, 1.0]),
) -> Dict[str, Any]:
    _validate_dataframe(df)
    if p0 is None:
        p0 = [10.0, 0.01]

    r = df["radius_kpc"].values
    v_obs = df["velocity_kms"].values
    err_v = df["error_kms"].values
    v_gas = df["v_gas"].values
    v_disk = df["v_disk"].values
    v_bulge = df["v_bulge"].values

    model_fn = fit_model if halo_kind == "nfw" else fit_burkert_model

    def fit_func(r_data: np.ndarray, p_r: float, p_rho: float) -> np.ndarray:
        return model_fn(r_data, p_r, p_rho, v_gas, v_disk, v_bulge, upsilon_disk, upsilon_bulge)

    popt, pcov = curve_fit(
        fit_func, r, v_obs, sigma=err_v, absolute_sigma=True,
        p0=p0, bounds=bounds, maxfev=5000,
    )
    perr = np.sqrt(np.diag(pcov))
    corr = float(pcov[0, 1] / (perr[0] * perr[1])) if (perr[0] > 0 and perr[1] > 0) else 0.0

    v_fit = fit_func(r, *popt)
    residuals = v_obs - v_fit
    chi2 = float(np.sum((residuals / err_v) ** 2))
    n_pts = len(r)
    k_params = len(popt)
    dof = max(n_pts - k_params, 1)
    reduced_chi2 = chi2 / dof
    aic = chi2 + 2.0 * k_params
    bic = chi2 + k_params * float(np.log(n_pts))

    warnings_list: List[str] = []
    if reduced_chi2 > REDUCED_CHI2_WARNING_THRESHOLD:
        warnings_list.append(
            f"{halo_kind.upper()} reduced chi^2 = {reduced_chi2:.2f} (> {REDUCED_CHI2_WARNING_THRESHOLD:.1f}); "
            "fit converged mathematically, but systematic residuals indicate model inadequacy."
        )

    p_val: Optional[float] = None
    if n_pts >= 8:
        try:
            _, p_val_raw = stats.normaltest(residuals)
            p_val = float(p_val_raw)
            if p_val < 0.05:
                warnings_list.append(
                    f"{halo_kind.upper()} residuals fail D'Agostino-Pearson normality test (p={p_val:.3e})."
                )
        except Exception as exc:
            warnings_list.append(f"Residual normality test failed: {exc}")

    return {
        "halo": halo_kind,
        "popt": popt,
        "perr": perr,
        "pcov": pcov,
        "param_correlation": corr,
        "chi2": chi2,
        "dof": dof,
        "reduced_chi2": reduced_chi2,
        "aic": aic,
        "bic": bic,
        "v_fit": v_fit,
        "residuals": residuals,
        "normality_p": p_val,
        "warnings": warnings_list,
    }


def perform_fit(
    df: pd.DataFrame,
    upsilon_disk: float = 0.5,
    upsilon_bulge: float = 0.5,
    p0: Optional[List[float]] = None,
    bounds: Tuple[List[float], List[float]] = ([0.1, 1e-5], [100.0, 1.0]),
    diagnostics_out: Optional[List[str]] = None,
) -> Tuple[np.ndarray, np.ndarray, float, np.ndarray, np.ndarray]:
    """Fit NFW halo to rotation curve; preserves 5-tuple API while exposing diagnostics."""
    if p0 is None:
        p0 = [10.0, 0.01]
    logging.info(f"Initializing NFW fit: p0={p0}, bounds={bounds}")
    res = _fit_halo(df, "nfw", upsilon_disk=upsilon_disk, upsilon_bulge=upsilon_bulge, p0=p0, bounds=bounds)
    if diagnostics_out is not None:
        diagnostics_out.extend(res["warnings"])
    return res["popt"], res["perr"], res["reduced_chi2"], res["v_fit"], res["residuals"]


def run_comparative_analysis(
    df: pd.DataFrame,
    upsilon_disk: float = 0.5,
    upsilon_bulge: float = 0.5,
    p0: Optional[List[float]] = None,
    bounds: Tuple[List[float], List[float]] = ([0.1, 1e-5], [100.0, 1.0]),
) -> Dict[str, Any]:
    """Run full NFW vs. Burkert comparison, sensitivity sweeps, and radial diagnostics."""
    nfw = _fit_halo(df, "nfw", upsilon_disk=upsilon_disk, upsilon_bulge=upsilon_bulge, p0=p0, bounds=bounds)
    bur = _fit_halo(df, "burkert", upsilon_disk=upsilon_disk, upsilon_bulge=upsilon_bulge, p0=[5.0, 0.03], bounds=bounds)

    r = df["radius_kpc"].values
    inner_mask = r < 3.0
    outer_mask = r >= 3.0

    def _rms(arr: np.ndarray) -> float:
        return float(np.sqrt(np.mean(arr ** 2))) if len(arr) > 0 else 0.0

    # Multi-start initial guess sensitivity for NFW
    p0_grid = [[5.0, 0.02], [10.0, 0.01], [20.0, 0.005], [30.0, 0.002]]
    p0_sens = []
    for guess in p0_grid:
        g = _fit_halo(df, "nfw", upsilon_disk=upsilon_disk, upsilon_bulge=upsilon_bulge, p0=guess, bounds=bounds)
        p0_sens.append({
            "p0": guess,
            "rs_kpc": round(float(g["popt"][0]), 4),
            "rho_s_msun_pc3": round(float(g["popt"][1]), 6),
            "reduced_chi2": round(float(g["reduced_chi2"]), 4),
        })

    # Stellar M/L sensitivity sweep (Upsilon_disk = 0.3, 0.5, 0.7)
    ups_sens = []
    for ups in (0.3, 0.5, 0.7):
        n_u = _fit_halo(df, "nfw", upsilon_disk=ups, upsilon_bulge=upsilon_bulge, p0=p0, bounds=bounds)
        b_u = _fit_halo(df, "burkert", upsilon_disk=ups, upsilon_bulge=upsilon_bulge, p0=[5.0, 0.03], bounds=bounds)
        ups_sens.append({
            "upsilon_disk": ups,
            "nfw_reduced_chi2": round(float(n_u["reduced_chi2"]), 4),
            "burkert_reduced_chi2": round(float(b_u["reduced_chi2"]), 4),
            "nfw_rs_kpc": round(float(n_u["popt"][0]), 4),
            "burkert_r0_kpc": round(float(b_u["popt"][0]), 4),
        })

    return {
        "nfw": {
            "rs_kpc": round(float(nfw["popt"][0]), 4),
            "rs_err_kpc": round(float(nfw["perr"][0]), 5),
            "rho_s_msun_pc3": round(float(nfw["popt"][1]), 6),
            "rho_s_err_msun_pc3": round(float(nfw["perr"][1]), 7),
            "param_correlation": round(float(nfw["param_correlation"]), 4),
            "chi2": round(float(nfw["chi2"]), 4),
            "dof": int(nfw["dof"]),
            "reduced_chi2": round(float(nfw["reduced_chi2"]), 4),
            "aic": round(float(nfw["aic"]), 2),
            "bic": round(float(nfw["bic"]), 2),
            "inner_rms_kms": round(_rms(nfw["residuals"][inner_mask]), 3),
            "outer_rms_kms": round(_rms(nfw["residuals"][outer_mask]), 3),
            "warnings": nfw["warnings"],
        },
        "burkert": {
            "r0_kpc": round(float(bur["popt"][0]), 4),
            "r0_err_kpc": round(float(bur["perr"][0]), 5),
            "rho0_msun_pc3": round(float(bur["popt"][1]), 6),
            "rho0_err_msun_pc3": round(float(bur["perr"][1]), 7),
            "param_correlation": round(float(bur["param_correlation"]), 4),
            "chi2": round(float(bur["chi2"]), 4),
            "dof": int(bur["dof"]),
            "reduced_chi2": round(float(bur["reduced_chi2"]), 4),
            "aic": round(float(bur["aic"]), 2),
            "bic": round(float(bur["bic"]), 2),
            "inner_rms_kms": round(_rms(bur["residuals"][inner_mask]), 3),
            "outer_rms_kms": round(_rms(bur["residuals"][outer_mask]), 3),
            "warnings": bur["warnings"],
        },
        "delta_bic_nfw_minus_burkert": round(float(nfw["bic"] - bur["bic"]), 2),
        "p0_sensitivity": p0_sens,
        "upsilon_disk_sensitivity": ups_sens,
    }


def generate_plots(
    df: pd.DataFrame,
    popt: np.ndarray,
    v_fit: Optional[np.ndarray],
    residuals: Optional[np.ndarray],
    reduced_chi2: float,
    output_fit: str,
    output_res: str,
    upsilon_disk: float = 0.5,
    upsilon_bulge: float = 0.5,
    burkert_fit: Optional[Dict[str, Any]] = None,
) -> None:
    """Generate publication-quality rotation curve and residual plots."""
    _validate_dataframe(df)
    logging.info("Generating and saving figures...")

    r = df["radius_kpc"].values
    v_obs = df["velocity_kms"].values
    err_v = df["error_kms"].values
    v_gas = df["v_gas"].values
    v_disk = df["v_disk"].values
    v_bulge = df["v_bulge"].values

    if v_fit is None:
        v_fit = fit_model(r, *popt, v_gas, v_disk, v_bulge, upsilon_disk, upsilon_bulge)
    if residuals is None:
        residuals = v_obs - v_fit

    rs, rho_s = popt
    v_nfw = nfw_velocity(r, rs, rho_s)
    v_bar = np.sqrt(v_gas ** 2 + upsilon_disk * (v_disk ** 2) + upsilon_bulge * (v_bulge ** 2))

    plt.rcParams.update({
        "font.size": 12,
        "axes.labelsize": 13,
        "axes.titlesize": 14,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
    })

    # Figure 1: Rotation Curve Fit (NFW + optional Burkert comparison)
    plt.figure(figsize=(9, 6))
    plt.errorbar(r, v_obs, yerr=err_v, fmt="ko", mfc="none", label="Observed (SPARC)", capsize=3, markersize=4)
    plt.plot(r, v_fit, "r-", linewidth=2, label=f"NFW Total Fit ($\\chi^2_\\nu = {reduced_chi2:.2f}$)")
    if burkert_fit is not None:
        plt.plot(
            r,
            burkert_fit["v_fit"],
            "g-",
            linewidth=2,
            alpha=0.85,
            label=f"Burkert Total Fit ($\\chi^2_\\nu = {burkert_fit['reduced_chi2']:.2f}$)",
        )
    plt.plot(r, v_nfw, "b--", label="NFW Halo")
    plt.plot(r, v_bar, "k:", label="Total Baryons")
    plt.plot(r, v_gas, "c-.", alpha=0.55, label="Gas")
    plt.plot(r, np.sqrt(upsilon_disk) * v_disk, "m-.", alpha=0.55, label=f"Disk ($\\Upsilon_*^d={upsilon_disk}$)")
    if np.any(v_bulge > 0):
        plt.plot(r, np.sqrt(upsilon_bulge) * v_bulge, "y-.", alpha=0.55, label=f"Bulge ($\\Upsilon_*^b={upsilon_bulge}$)")

    plt.xlabel("Radius (kpc)")
    plt.ylabel("Circular Velocity (km/s)")
    plt.title("NGC 2403 Rotation Curve: NFW vs. Cored Burkert Halo")
    plt.legend(loc="lower right", frameon=True, fontsize=9)
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.tight_layout()

    os.makedirs(os.path.dirname(os.path.abspath(output_fit)), exist_ok=True)
    plt.savefig(output_fit, dpi=300)
    plt.close()

    # Figure 2: Fit Residuals
    plt.figure(figsize=(9, 4))
    plt.errorbar(r, residuals, yerr=err_v, fmt="ko", mfc="none", capsize=3, markersize=4, label="NFW Residuals")
    if burkert_fit is not None:
        plt.plot(r, burkert_fit["residuals"], "g.-", alpha=0.75, linewidth=1.2, label="Burkert Residuals")
    plt.axhline(0, color="r", linestyle="--", linewidth=1.5)
    plt.xlabel("Radius (kpc)")
    plt.ylabel("Residual (O - C) (km/s)")
    plt.title("Rotation Curve Fit Residuals for NGC 2403")
    plt.legend(loc="upper right", frameon=True, fontsize=9)
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.tight_layout()

    os.makedirs(os.path.dirname(os.path.abspath(output_res)), exist_ok=True)
    plt.savefig(output_res, dpi=300)
    plt.close()


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Fit NFW & Burkert dark matter halos to galaxy rotation curves.")
    parser.add_argument("csv_path", nargs="?", default="data/sparc_ngc2403.csv", help="Path to SPARC data CSV.")
    parser.add_argument("--upsilon-disk", type=float, default=0.5, help="Stellar mass-to-light ratio for disk (>= 0).")
    parser.add_argument("--upsilon-bulge", type=float, default=0.5, help="Stellar mass-to-light ratio for bulge (>= 0).")
    parser.add_argument("--p0", type=float, nargs=2, default=[10.0, 0.01], help="Initial guesses [rs, rho_s].")
    parser.add_argument(
        "--bounds",
        type=float,
        nargs=4,
        default=[0.1, 1e-5, 100.0, 1.0],
        help="Fitting bounds: min_rs min_rho_s max_rs max_rho_s.",
    )
    parser.add_argument("--output-fit", default="figures/rotation_curve_fit.jpg", help="Path to write fit plot.")
    parser.add_argument("--output-res", default="figures/rotation_curve_residuals.jpg", help="Path to write residuals plot.")
    parser.add_argument("--summary-json", default="figures/fit_summary.json", help="Path to write JSON diagnostics.")
    parser.add_argument("--version", action="version", version="galaxy_rotation_reproducibility 1.1.0")
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    try:
        validate_cli_args(args)
    except ValueError as exc:
        logging.error(f"Invalid argument: {exc}")
        return 1

    if not os.path.exists(args.csv_path):
        logging.error(f"Data file {args.csv_path} not found.")
        return 1

    df = pd.read_csv(args.csv_path)
    bounds_tuple = ([args.bounds[0], args.bounds[1]], [args.bounds[2], args.bounds[3]])

    fit_warnings: List[str] = []
    popt, perr, reduced_chi2, v_fit, residuals = perform_fit(
        df,
        upsilon_disk=args.upsilon_disk,
        upsilon_bulge=args.upsilon_bulge,
        p0=args.p0,
        bounds=bounds_tuple,
        diagnostics_out=fit_warnings,
    )

    for w in fit_warnings:
        logging.warning(w)

    burkert = _fit_halo(df, "burkert", upsilon_disk=args.upsilon_disk, upsilon_bulge=args.upsilon_bulge, p0=[5.0, 0.03], bounds=bounds_tuple)
    for w in burkert["warnings"]:
        logging.warning(w)

    analysis = run_comparative_analysis(
        df,
        upsilon_disk=args.upsilon_disk,
        upsilon_bulge=args.upsilon_bulge,
        p0=args.p0,
        bounds=bounds_tuple,
    )

    print("\n--- Fit Convergence & Comparative Diagnostics ---")
    print(json.dumps(analysis, indent=2))
    print("-------------------------------------------------\n")

    os.makedirs(os.path.dirname(os.path.abspath(args.summary_json)), exist_ok=True)
    with open(args.summary_json, "w", encoding="utf-8") as sf:
        json.dump(analysis, sf, indent=2)

    generate_plots(
        df,
        popt,
        v_fit,
        residuals,
        reduced_chi2,
        args.output_fit,
        args.output_res,
        upsilon_disk=args.upsilon_disk,
        upsilon_bulge=args.upsilon_bulge,
        burkert_fit=burkert,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
