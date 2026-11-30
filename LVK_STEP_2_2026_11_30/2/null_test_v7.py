#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
null_test_v7.py
===============================================================================
Mirror-Symmetric In-Silico GR Injection Null-Test Suite for
PQG_LVK_v7_ChirpCalib_Ortho.py.

Purpose:
  Rigorously verifies whether the complete v7 two-stage pipeline—including:
    - Stage-1 pure-GR (kappa = 0) 2D + fine (dMc/Mc, d_chi) pre-calibration,
    - Higher-harmonic waveform support (IMRPhenomXHM alongside IMRPhenomD & IMRPhenomXAS),
    - 4x zero-padded IFFT sub-sample coalescence time marginalization (~0.061 ms),
    - Event-specific Fisher-weighted Gram-Schmidt orthogonalized dispersion basis,
    - 15-point residual PN chirp-mass phase profiling [-1.2, +1.2] rad—
  produces spurious Bayes factors (ln B_glob >> 0) or false physical scaling
  correlations r(S_PQG, ln B_i) > 0.5 when the true injected gravitational-wave
  signal is strictly General Relativity (kappa_true = 0.0 rad).

Realistic Null-Injection Realism:
  To faithfully test the Stage-1 calibration stage, each synthetic pure-GR
  signal is injected with:
    - Random astrophysical coalescence phase phi_true in [-pi, +pi],
    - Random coalescence time jitter dt_true in [-4 ms, +4 ms],
    - Realistic catalog parameter rounding perturbation (dMc_true in [-1.5%, +1.5%],
      dChi_true in [-0.05, +0.05]) so Stage-1 actively recovers the shifted GR
      template parameters just as it does on real catalog events,
    - Scaled to match the exact calibrated network SNR recovered in v7.

Two Complementary Noise Regimes:
  1. REAL_NOISE_GR_INJ:
     Injects pure GR signals into signal-free, off-source 4.0s real LIGO noise
     segments [t0 - 11.5s, t0 - 7.5s], testing sensitivity to real detector
     non-Gaussianity, glitches, spectral lines, and PSD estimation variance.
  2. COLORED_GAUSS_GR_INJ:
     Injects identical pure GR signals into stationary synthetic Gaussian noise
     colored by each detector's empirical median-averaged Welch PSD, testing
     pure statistical unbiasedness of the v7 two-stage estimator.
===============================================================================
"""

import os
import sys

# Enforce single-threaded BLAS/OpenMP per worker to prevent CPU thrashing on 2 cores
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("LAL_DEBUG_LEVEL", "0")

import glob
import time
import random
import argparse
import warnings
import multiprocessing as mp
from datetime import datetime
from math import erf, sqrt

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import simpson
from scipy.interpolate import interp1d
from scipy.signal import welch, windows
from scipy.special import i0e

warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)

try:
    from gwpy.timeseries import TimeSeries
    from pycbc.waveform import get_fd_waveform
except ImportError as e:
    print(f"[FATAL] Missing required gravitational-wave package: {e}")
    sys.exit(1)

try:
    from tqdm import tqdm
    HAS_TQDM = True
except ImportError:
    HAS_TQDM = False

# ==============================================================================
# MIRROR-SYMMETRIC CONSTANTS (IDENTICAL TO PQG_LVK_v7_ChirpCalib_Ortho.py)
# ==============================================================================
PIPELINE_NAME = "PQG_LVK_v7_NULL_TEST"
SUMMARY_FILENAME = f"summary_{PIPELINE_NAME}.txt"
PLOT_DIR = f"plots_{PIPELINE_NAME}"
os.makedirs(PLOT_DIR, exist_ok=True)

M_REF_MSUN = 60.0
D_REF_MPC  = 1000.0

REQUESTED_APPROXIMANTS = ["IMRPhenomD", "IMRPhenomXAS", "IMRPhenomXHM"]
DETECTORS = ["H1", "L1"]

FREQUENCY_BANDS = [
    ("Band1_Low_25_128Hz",   25.0, 128.0,  65.0),
    ("Band2_Mid_30_192Hz",   30.0, 192.0,  90.0),
    ("Band3_High_35_256Hz",  35.0, 256.0, 115.0),
    ("Band4_Wide_20_256Hz",  20.0, 256.0,  85.0),
]

FETCH_WIN      = 32.0    # Total window around t0 [s]
PSD_SEG_S      = 2.0     # Welch segment length [s] -> 0.5 Hz resolution
DT_MAX_S       = 0.015   # Coalescence time-shift marginalization window: [-15 ms, +15 ms]
IFFT_PAD_MULT  = 4       # 4x zero-padding -> dt_eff = dt / 4 (~0.061 ms sub-sample grid)
INJ_T0_OFFSET  = 3.5     # Coalescence time inside the 4.0s buffer [s]

# Stage-1 Pure-GR (kappa=0) Intrinsic Pre-Calibration Grid (Identical to v7)
DMC_REL_GRID   = np.linspace(-0.04, 0.04, 17)
DCHI_GRID      = np.linspace(-0.12, 0.12, 7)

# Widened Residual Chirp-Mass PN Phase Guard (Identical to v7)
PN_ALPHA_MAX   = 1.20
PN_ALPHA_N     = 15

DISPERSION_MODELS = {
    "ModelA_OrthoQuad_f2": {
        "desc": "Chirp-Calibrated Orthogonalized Quadratic Lattice Dispersion (f^2 _|_ {1, f, f^-5/3})",
        "power": 2.0,
        "k_min": -2.5,
        "k_max":  2.5,
        "k_n":    81,
    },
    "ModelB_OrthoCubic_f3": {
        "desc": "Chirp-Calibrated Orthogonalized Cubic Propagation LV Dispersion (f^3 _|_ {1, f, f^-5/3})",
        "power": 3.0,
        "k_min": -2.0,
        "k_max":  2.0,
        "k_n":    81,
    },
}

NULL_MODES = ["REAL_NOISE_GR_INJ", "COLORED_GAUSS_GR_INJ"]
_MEM_FETCH_CACHE = {}


def format_duration(seconds):
    if seconds < 0 or not np.isfinite(seconds):
        return "--:--"
    m, s = divmod(int(seconds), 60)
    h, m = divmod(m, 60)
    if h > 0:
        return f"{h:d}h {m:02d}m {s:02d}s"
    return f"{m:02d}m {s:02d}s"


def verify_available_approximants():
    valid_approx = []
    for apx in REQUESTED_APPROXIMANTS:
        try:
            hp, _ = get_fd_waveform(
                approximant=apx, mass1=35.0, mass2=30.0, delta_f=0.25, f_lower=20.0
            )
            if len(hp) > 10:
                valid_approx.append(apx)
        except Exception:
            print(f"[INIT][WARN] Approximant {apx} unavailable in local LAL data, skipping.")
    if not valid_approx:
        raise RuntimeError("No valid frequency-domain GR approximants found in PyCBC/LAL.")
    return valid_approx


def configure_offline_cache(num_workers, valid_approx):
    astropy_cache = os.path.expanduser("~/.astropy/cache")
    os.environ["ASTROPY_CACHE_DIR"] = astropy_cache
    os.environ["GWPY_CACHE"] = os.environ.get("GWPY_CACHE", os.path.expanduser("~/.cache/gwpy"))

    astropy_files = glob.glob(os.path.join(astropy_cache, "**", "*"), recursive=True)
    astropy_size_gb = sum(
        os.path.getsize(f) for f in astropy_files if os.path.isfile(f)
    ) / (1024**3)

    print("=========================================================================")
    print(f"  [{PIPELINE_NAME}] MIRROR-SYMMETRIC GR INJECTION NULL-TEST SUITE (v7)")
    print(f"  CPU Cores / Pool : {os.cpu_count()} detected -> {num_workers} parallel workers")
    print(f"  Offline Cache    : {astropy_cache} ({astropy_size_gb:.2f} GB ready)")
    print(f"  FD Approximants  : {', '.join(valid_approx)}")
    print(f"  Null Modes       : {', '.join(NULL_MODES)}")
    print(f"  Stage-1 GR Calib : {len(DMC_REL_GRID)}x{len(DCHI_GRID)} (dMc/Mc, d_chi) grid active")
    print("=========================================================================")
    return astropy_cache, astropy_size_gb


def curate_smart_catalog(
    csv_paths,
    target_events=25,
    min_snr=13.0,
    min_pastro=0.9,
    min_mass=10.0,
    max_mass=150.0,
):
    dfs = []
    for path in csv_paths:
        if os.path.exists(path):
            df_part = pd.read_csv(path)
            df_part["source_file"] = os.path.basename(path)
            dfs.append(df_part)
        else:
            print(f"[CATALOG][WARN] File not found, skipping: {path}")

    if not dfs:
        raise FileNotFoundError("No valid catalog CSV files found.")

    df = pd.concat(dfs, ignore_index=True)
    if "name" in df.columns:
        df = df.drop_duplicates(subset=["name"], keep="first")

    req_cols = ["name", "gps", "mass_1_source", "mass_2_source"]
    df = df.dropna(subset=req_cols).copy()

    if "network_matched_filter_snr" in df.columns:
        df = df[pd.to_numeric(df["network_matched_filter_snr"], errors="coerce") >= min_snr]
    if "p_astro" in df.columns:
        df = df[(df["p_astro"].isna()) | (pd.to_numeric(df["p_astro"], errors="coerce") >= min_pastro)]

    df["mass_1_source"] = pd.to_numeric(df["mass_1_source"], errors="coerce")
    df["mass_2_source"] = pd.to_numeric(df["mass_2_source"], errors="coerce")
    df["chi_eff"] = pd.to_numeric(df.get("chi_eff", 0.0), errors="coerce").fillna(0.0)
    df["luminosity_distance"] = pd.to_numeric(
        df.get("luminosity_distance", D_REF_MPC), errors="coerce"
    ).fillna(D_REF_MPC)
    df["catalog_snr"] = pd.to_numeric(
        df.get("network_matched_filter_snr", 20.0), errors="coerce"
    ).fillna(20.0)

    df = df[
        (df["mass_1_source"] >= min_mass)
        & (df["mass_2_source"] >= min_mass)
        & (df["mass_1_source"] <= max_mass)
        & (df["mass_2_source"] <= max_mass)
    ].copy()

    df["total_mass_source"] = df["mass_1_source"] + df["mass_2_source"]
    df["mass_ratio"] = df["mass_2_source"] / df["mass_1_source"]
    df = df[df["mass_ratio"] >= 0.25].copy()

    if "catalog_snr" in df.columns:
        df = df.sort_values(by="catalog_snr", ascending=False)

    if len(df) > target_events:
        df["mass_bin"] = pd.qcut(df["total_mass_source"], q=3, labels=["LowM", "MidM", "HighM"], duplicates="drop")
        per_bin = max(1, target_events // df["mass_bin"].nunique())
        curated_parts = []
        for _, grp in df.groupby("mass_bin", observed=False):
            curated_parts.append(grp.head(per_bin))
        df_curated = pd.concat(curated_parts).drop_duplicates(subset=["name"])
        if len(df_curated) < target_events:
            rem = df[~df["name"].isin(df_curated["name"])].head(target_events - len(df_curated))
            df_curated = pd.concat([df_curated, rem])
        df = df_curated.head(target_events)

    return df.sort_values(by="total_mass_source", ascending=True).reset_index(drop=True)


def compute_pqg_scaling_factor(m1, m2, chi_eff, d_lum, alpha_m=0.7, gamma_chi=0.5, alpha_d=0.2):
    m_tot = m1 + m2
    mass_term = (m_tot / M_REF_MSUN) ** alpha_m
    spin_term = max(0.1, 1.0 + gamma_chi * chi_eff)
    dist_term = (max(10.0, d_lum) / D_REF_MPC) ** alpha_d
    return mass_term * spin_term * dist_term


def fetch_open_data_resilient(det, t_start, t_end, max_retries=5):
    key = (det, round(float(t_start), 3), round(float(t_end), 3))
    if key in _MEM_FETCH_CACHE:
        return _MEM_FETCH_CACHE[key]

    last_err = None
    for attempt in range(max_retries):
        try:
            h = TimeSeries.fetch_open_data(det, t_start, t_end, cache=True)
            _MEM_FETCH_CACHE[key] = h
            return h
        except Exception as exc:
            last_err = exc
            if attempt < max_retries - 1:
                sleep_s = (0.8 * (2 ** attempt)) + random.uniform(0.1, 0.5)
                time.sleep(sleep_s)
    raise RuntimeError(f"Failed after {max_retries} attempts for {det}: {last_err}")


def prewarm_strain_cache(df_curated):
    items = [(row["name"], float(row["gps"]), det) for _, row in df_curated.iterrows() for det in DETECTORS]
    ok_count = 0
    iterator = tqdm(items, desc="Cache Warm-Up", unit="seg", ncols=100) if HAS_TQDM else items
    for _, t0, det in iterator:
        try:
            fetch_open_data_resilient(det, t0 - FETCH_WIN / 2.0, t0 + FETCH_WIN / 2.0, max_retries=4)
            ok_count += 1
        except Exception:
            pass
    print(f"[{PIPELINE_NAME}] Pre-warmed {ok_count}/{len(items)} detector segments in local cache.")


def sanitize_strain_array(arr, label=""):
    arr = np.asarray(arr, dtype=np.float64)
    bad = ~np.isfinite(arr)
    if np.all(bad) or len(arr) < 16:
        raise ValueError(f"Empty or completely non-finite strain segment ({label})")
    if np.any(bad):
        if np.mean(bad) > 0.05:
            raise ValueError(f"Too many non-finite samples ({100*np.mean(bad):.1f}%) in {label}")
        idx = np.arange(len(arr))
        arr = np.interp(idx, idx[~bad], arr[~bad])
    if np.std(arr) <= 1e-35:
        raise ValueError(f"Zero-variance / flat-line dropout in {label}")
    return arr


def generate_fd_gr_template(approximant, det_struct, m1, m2, chi_eff, f_lower=18.0):
    df = det_struct["df"]
    freqs_fft = det_struct["freqs_fft"]
    t0_offset = det_struct["t0_offset"]
    f_max = freqs_fft[-1]

    s1z = float(np.clip(chi_eff, -0.95, 0.95))
    s2z = float(np.clip(chi_eff, -0.95, 0.95))

    hp_fd, _ = get_fd_waveform(
        approximant=approximant,
        mass1=float(m1),
        mass2=float(m2),
        spin1z=s1z,
        spin2z=s2z,
        delta_f=df,
        f_lower=f_lower,
        f_final=f_max,
    )

    h_arr = np.zeros_like(freqs_fft, dtype=np.complex128)
    n_copy = min(len(h_arr), len(hp_fd))
    h_arr[:n_copy] = hp_fd.numpy()[:n_copy]
    h_arr *= np.exp(-2j * np.pi * freqs_fft * t0_offset)
    return h_arr


def chirp_mass_from_components(m1, m2):
    return ((m1 * m2) ** 0.6) / ((m1 + m2) ** 0.2)


def components_from_chirp_and_eta(m_chirp, eta):
    eta_c = float(np.clip(eta, 0.05, 0.25))
    m_tot = m_chirp / (eta_c ** 0.6)
    disc = max(0.0, 1.0 - 4.0 * eta_c)
    root = np.sqrt(disc)
    m1 = 0.5 * m_tot * (1.0 + root)
    m2 = 0.5 * m_tot * (1.0 - root)
    return m1, m2


def build_synthetic_null_det_structs(
    t0, approximant, m1_cat, m2_cat, chi_cat, target_net_snr, null_mode, rng
):
    """
    Constructs strictly zero-dispersion (kappa_true = 0.0 rad) H1+L1 observations:
      1. Perturbs true injected (M_chirp, chi_eff) slightly relative to the nominal
         catalog parameters (dMc_true in [-1.5%, +1.5%], dChi_true in [-0.05, +0.05])
         to mimic realistic catalog parameter rounding error.
      2. Generates the pure-GR frequency-domain waveform H_GR_true(f) with random
         astrophysical phase phi_true in [-pi, pi] and time offset dt_true in [-4, +4] ms,
         scaled so total H1+L1 wideband optimal SNR equals target_net_snr.
      3. Adds either signal-free off-source real LIGO noise [t0-11.5s, t0-7.5s]
         (REAL_NOISE_GR_INJ) or stationary Welch-PSD-colored Gaussian noise
         (COLORED_GAUSS_GR_INJ).
    """
    mc_cat = chirp_mass_from_components(m1_cat, m2_cat)
    eta_cat = (m1_cat * m2_cat) / ((m1_cat + m2_cat) ** 2)

    dmc_inj_rel = float(rng.uniform(-0.015, 0.015))
    dchi_inj    = float(rng.uniform(-0.05, 0.05))
    m1_true, m2_true = components_from_chirp_and_eta(mc_cat * (1.0 + dmc_inj_rel), eta_cat)
    chi_true = float(np.clip(chi_cat + dchi_inj, -0.95, 0.95))

    phi_true = float(rng.uniform(-np.pi, np.pi))
    dt_true  = float(rng.uniform(-0.004, 0.004))
    target_det_snr = target_net_snr / np.sqrt(float(len(DETECTORS)))

    det_structs = {}
    for det in DETECTORS:
        t_start = t0 - FETCH_WIN / 2.0
        t_end   = t0 + FETCH_WIN / 2.0
        h_full = fetch_open_data_resilient(det, t_start, t_end)
        dt = float(h_full.dt.value)
        fs = 1.0 / dt

        off_pre  = sanitize_strain_array(h_full.crop(t0 - 15.8, t0 - 11.8).value, f"{det}_psd_pre")
        off_post = sanitize_strain_array(h_full.crop(t0 + 2.0,  t0 + 15.5).value, f"{det}_psd_post")

        nperseg = int(round(PSD_SEG_S * fs))
        freqs_psd, psd_pre = welch(
            off_pre, fs=fs, window="hann", nperseg=nperseg, noverlap=nperseg // 2,
            detrend="linear", average="median"
        )
        _, psd_post = welch(
            off_post, fs=fs, window="hann", nperseg=nperseg, noverlap=nperseg // 2,
            detrend="linear", average="median"
        )
        psd_vals = np.sqrt(np.maximum(psd_pre, 1e-52) * np.maximum(psd_post, 1e-52))
        valid_psd = psd_vals[np.isfinite(psd_vals) & (psd_vals > 0)]
        if len(valid_psd) == 0:
            raise ValueError(f"Invalid PSD floor for {det}")
        psd_floor = np.median(valid_psd) * 1e-6
        psd_vals = np.maximum(psd_vals, psd_floor)
        psd_interp = interp1d(
            freqs_psd, psd_vals, kind="linear", bounds_error=False, fill_value=(psd_vals[0], psd_vals[-1])
        )

        bg_seg = h_full.crop(t0 - 11.5, t0 - 7.5)
        y_bg_raw = sanitize_strain_array(bg_seg.value, f"{det}_bg_noise")
        N = len(y_bg_raw)
        T_obs = N * dt
        df = 1.0 / T_obs
        freqs_fft = np.fft.rfftfreq(N, d=dt)
        S_n = psd_interp(freqs_fft)

        if null_mode == "REAL_NOISE_GR_INJ":
            tukey_win = windows.tukey(N, alpha=0.10)
            win_norm = np.sqrt(np.mean(tukey_win ** 2))
            y_bg_tapered = (y_bg_raw * tukey_win) / win_norm
            Noise_fft = np.fft.rfft(y_bg_tapered) * dt
        else:
            sigma_f = np.sqrt(0.25 * T_obs * S_n)
            re_n = rng.normal(0.0, sigma_f)
            im_n = rng.normal(0.0, sigma_f)
            im_n[0] = 0.0
            if N % 2 == 0:
                im_n[-1] = 0.0
            Noise_fft = re_n + 1j * im_n

        ds_tmp = {
            "det": det,
            "dt": dt,
            "fs": fs,
            "N": N,
            "T_obs": T_obs,
            "df": df,
            "t0_offset": INJ_T0_OFFSET,
            "freqs_fft": freqs_fft,
            "S_n": S_n,
        }

        H_true_unscaled = generate_fd_gr_template(
            approximant, ds_tmp, m1_true, m2_true, chi_true, f_lower=18.0
        )
        band_wide = (freqs_fft >= 20.0) & (freqs_fft <= 256.0)
        opt_snr_unscaled = np.sqrt(
            np.sum(4.0 * df * (np.abs(H_true_unscaled[band_wide]) ** 2) / S_n[band_wide])
        )
        amp_scale = target_det_snr / max(opt_snr_unscaled, 1e-30)

        H_inj_fft = (
            amp_scale
            * H_true_unscaled
            * np.exp(1j * phi_true - 2j * np.pi * freqs_fft * dt_true)
        )
        ds_tmp["Y_fft"] = Noise_fft + H_inj_fft
        det_structs[det] = ds_tmp

    return det_structs


def calibrate_gr_intrinsic_params(approximant, det_structs, m1_cat, m2_cat, chi_cat):
    """Identical Stage-1 Pure-GR (kappa == 0) Pre-Calibration as v7."""
    mc_cat = chirp_mass_from_components(m1_cat, m2_cat)
    eta_cat = (m1_cat * m2_cat) / ((m1_cat + m2_cat) ** 2)

    det_prep = {}
    for det in DETECTORS:
        ds = det_structs[det]
        freqs = ds["freqs_fft"]
        band = (freqs >= 20.0) & (freqs <= 256.0)
        w_f = np.zeros_like(freqs)
        w_f[band] = 4.0 * ds["df"] / ds["S_n"][band]
        N_pad = ds["N"] * IFFT_PAD_MULT
        dt_sub = ds["dt"] / float(IFFT_PAD_MULT)
        max_bins = max(4, int(np.ceil(DT_MAX_S / dt_sub)))
        shift_idx = np.arange(-max_bins, max_bins + 1)
        det_prep[det] = (w_f, N_pad, shift_idx)

    def eval_net_snr(m1_try, m2_try, chi_try):
        snr_sq_sum = 0.0
        for det in DETECTORS:
            ds = det_structs[det]
            w_f, N_pad, shift_idx = det_prep[det]
            H_try = generate_fd_gr_template(approximant, ds, m1_try, m2_try, chi_try, f_lower=18.0)
            hh = float(np.sum(w_f * (np.abs(H_try) ** 2))) + 1e-300
            cross = w_f * ds["Y_fft"] * np.conj(H_try)
            z_full = np.fft.irfft(cross, n=N_pad) * N_pad
            peak_z = float(np.max(np.abs(z_full[shift_idx])))
            snr_sq_sum += (peak_z ** 2) / hh
        return np.sqrt(snr_sq_sum)

    snr_cat = eval_net_snr(m1_cat, m2_cat, chi_cat)
    best_snr = snr_cat
    best_params = (m1_cat, m2_cat, chi_cat, 0.0, 0.0)

    for dmc_rel in DMC_REL_GRID:
        mc_try = mc_cat * (1.0 + dmc_rel)
        m1_try, m2_try = components_from_chirp_and_eta(mc_try, eta_cat)
        if m2_try < 3.0 or m1_try > 220.0:
            continue
        for dchi in DCHI_GRID:
            chi_try = float(np.clip(chi_cat + dchi, -0.95, 0.95))
            snr_try = eval_net_snr(m1_try, m2_try, chi_try)
            if snr_try > best_snr:
                best_snr = snr_try
                best_params = (m1_try, m2_try, chi_try, dmc_rel, dchi)

    _, _, chi_best, dmc_best, dchi_best = best_params
    fine_dmc = np.linspace(dmc_best - 0.005, dmc_best + 0.005, 11)
    for dmc_rel in fine_dmc:
        mc_try = mc_cat * (1.0 + dmc_rel)
        m1_try, m2_try = components_from_chirp_and_eta(mc_try, eta_cat)
        if m2_try < 3.0 or m1_try > 220.0:
            continue
        snr_try = eval_net_snr(m1_try, m2_try, chi_best)
        if snr_try > best_snr:
            best_snr = snr_try
            best_params = (m1_try, m2_try, chi_best, dmc_rel, dchi_best)

    return best_params + (snr_cat, best_snr)


def build_orthogonal_dispersion_basis(freqs, band_mask, fisher_weights, power, f_pivot):
    f_safe = np.maximum(freqs, 10.0)
    u0 = np.ones_like(freqs)
    u1 = (freqs - f_pivot) / 100.0
    u2 = (f_safe / 100.0) ** (-5.0 / 3.0)

    raw_basis = ((freqs - f_pivot) / 100.0) ** power if power == 2.0 else (freqs / 100.0) ** power

    w_b = fisher_weights[band_mask]
    if np.sum(w_b) <= 1e-30:
        return raw_basis

    ortho_vecs = []
    for u in (u0, u1, u2):
        v = u.copy()
        for q in ortho_vecs:
            proj = np.sum(w_b * v[band_mask] * q[band_mask])
            v = v - proj * q
        norm = np.sqrt(np.sum(w_b * (v[band_mask] ** 2)))
        if norm > 1e-12:
            ortho_vecs.append(v / norm)

    psi = raw_basis.copy()
    for q in ortho_vecs:
        proj = np.sum(w_b * psi[band_mask] * q[band_mask])
        psi = psi - proj * q

    psi_norm = np.sqrt(np.sum(w_b * (psi[band_mask] ** 2)) / np.sum(w_b))
    if psi_norm > 1e-12:
        psi = psi / psi_norm

    return psi


def evaluate_ortho_subsample_whittle(
    det_struct,
    H_gr_fft,
    scaling_factor,
    kappa_grid,
    power,
    f_low,
    f_high,
    f_pivot,
):
    freqs = det_struct["freqs_fft"]
    df = det_struct["df"]
    dt = det_struct["dt"]
    N = det_struct["N"]
    D_f = det_struct["Y_fft"]
    S_n = det_struct["S_n"]

    band_mask = (freqs >= f_low) & (freqs <= f_high)
    n_bins = int(np.sum(band_mask))
    w_f = np.zeros_like(freqs)
    w_f[band_mask] = 4.0 * df / S_n[band_mask]

    dd_inner = float(np.sum(w_f * (np.abs(D_f) ** 2)))
    fisher_weights = w_f * (np.abs(H_gr_fft) ** 2)
    hh_inner = float(np.sum(fisher_weights)) + 1e-300
    sqrt_hh = np.sqrt(hh_inner)

    disp_basis = build_orthogonal_dispersion_basis(
        freqs, band_mask, fisher_weights, power=power, f_pivot=f_pivot
    )

    N_pad = N * IFFT_PAD_MULT
    dt_sub = dt / float(IFFT_PAD_MULT)
    max_shift_bins = max(4, int(np.ceil(DT_MAX_S / dt_sub)))
    shift_indices = np.arange(-max_shift_bins, max_shift_bins + 1)
    tau_grid = shift_indices * dt_sub
    log_prior_tau = -0.5 * (tau_grid / 0.005) ** 2 - 0.5 * np.log(2.0 * np.pi * (0.005 ** 2))

    f_safe = np.maximum(freqs, 10.0)
    pn_basis = (f_safe / 100.0) ** (-5.0 / 3.0)
    pn_alphas = np.linspace(-PN_ALPHA_MAX, PN_ALPHA_MAX, PN_ALPHA_N)
    pn_exp_bank = np.exp(-1j * pn_alphas[:, None] * pn_basis[None, :])
    pn_log_prior = -0.5 * (pn_alphas / 0.60) ** 2

    cross_base = w_f * D_f * np.conj(H_gr_fft)

    def eval_at_kappa(kappa_val):
        dphi_pqg = kappa_val * scaling_factor * disp_basis
        base_vec = cross_base * np.exp(-1j * dphi_pqg)

        integrands = pn_exp_bank * base_vec[None, :]
        z_full_batch = np.fft.irfft(integrands, n=N_pad, axis=1) * N_pad
        z_win_batch = z_full_batch[:, shift_indices]

        rho_tau_batch = np.abs(z_win_batch) / sqrt_hh
        rho_sq_batch = rho_tau_batch ** 2
        log_i0_batch = np.log(np.maximum(i0e(rho_sq_batch), 1e-300)) + rho_sq_batch
        log_L_tau_batch = -0.5 * dd_inner + 0.5 * log_i0_batch

        log_post_tau_batch = log_L_tau_batch + log_prior_tau[None, :]
        max_lpt = np.max(log_post_tau_batch, axis=1, keepdims=True)
        rel_tau = np.exp(log_post_tau_batch - max_lpt)
        int_tau = simpson(rel_tau, x=tau_grid, axis=1)
        ll_by_alpha = max_lpt[:, 0] + np.log(np.maximum(int_tau, 1e-300)) + pn_log_prior

        max_la = float(np.max(ll_by_alpha))
        rel_a = np.exp(ll_by_alpha - max_la)
        int_a = simpson(rel_a, x=pn_alphas)
        marginal_ll = max_la + np.log(max(int_a, 1e-300))

        best_a_idx = int(np.argmax(ll_by_alpha))
        best_t_idx = int(np.argmax(log_L_tau_batch[best_a_idx]))
        best_snr = float(rho_tau_batch[best_a_idx, best_t_idx])
        best_rms = float(
            np.sqrt(np.maximum(0.0, (dd_inner - rho_sq_batch[best_a_idx, best_t_idx]) / max(1, 2 * n_bins)))
        )

        return marginal_ll, best_rms, best_snr, n_bins

    ll_gr, rms_gr, snr_gr, n_bins = eval_at_kappa(0.0)

    ll_prof = np.zeros(len(kappa_grid))
    rms_prof = np.zeros(len(kappa_grid))
    for i, k_val in enumerate(kappa_grid):
        m_ll, b_rms, _, _ = eval_at_kappa(k_val)
        ll_prof[i] = m_ll
        rms_prof[i] = b_rms

    return ll_gr, rms_gr, snr_gr, ll_prof, rms_prof, n_bins


def process_null_task(args):
    row_dict, approximant, null_mode, seed_idx = args
    rng = np.random.default_rng(70000 + seed_idx)

    name = row_dict["name"]
    t0 = float(row_dict["gps"])
    m1_cat = float(row_dict["mass_1_source"])
    m2_cat = float(row_dict["mass_2_source"])
    chi_cat = float(row_dict["chi_eff"])
    d_lum = float(row_dict["luminosity_distance"])
    net_snr = float(row_dict["catalog_snr"])

    try:
        det_structs = build_synthetic_null_det_structs(
            t0, approximant, m1_cat, m2_cat, chi_cat, net_snr, null_mode, rng
        )

        # STAGE 1: Pure-GR (kappa == 0) Chirp-Mass & Spin Pre-Calibration (identical to v7)
        m1_cal, m2_cal, chi_cal, _, _, _, snr_cal_wf = calibrate_gr_intrinsic_params(
            approximant, det_structs, m1_cat, m2_cat, chi_cat
        )
        scaling_factor = compute_pqg_scaling_factor(m1_cal, m2_cal, chi_cal, d_lum)

        H_gr_ffts = {
            det: generate_fd_gr_template(approximant, det_structs[det], m1_cal, m2_cal, chi_cal, f_lower=18.0)
            for det in DETECTORS
        }

        # STAGE 2: Orthogonalized Sub-Sample PQG Dispersion Sweep
        model_outputs = {}
        for model_key, m_cfg in DISPERSION_MODELS.items():
            kappa_grid = np.linspace(m_cfg["k_min"], m_cfg["k_max"], m_cfg["k_n"])
            band_outputs = {}

            for band_label, f_low, f_high, f_pivot in FREQUENCY_BANDS:
                log_L_GR_tot = 0.0
                log_L_kappa_tot = np.zeros(len(kappa_grid))
                rms_GR_sq = 0.0
                rms_PQG_sq_prof = np.zeros(len(kappa_grid))
                net_snr_GR_sq = 0.0

                for det in DETECTORS:
                    ll_gr, rms_gr, snr_gr, ll_prof, rms_prof, _ = evaluate_ortho_subsample_whittle(
                        det_structs[det],
                        H_gr_ffts[det],
                        scaling_factor,
                        kappa_grid,
                        power=m_cfg["power"],
                        f_low=f_low,
                        f_high=f_high,
                        f_pivot=f_pivot,
                    )
                    log_L_GR_tot += ll_gr
                    log_L_kappa_tot += ll_prof
                    rms_GR_sq += rms_gr ** 2
                    rms_PQG_sq_prof += rms_prof ** 2
                    net_snr_GR_sq += snr_gr ** 2

                n_det = float(len(DETECTORS))
                comb_rms_GR = np.sqrt(rms_GR_sq / n_det)
                comb_rms_PQG_prof = np.sqrt(rms_PQG_sq_prof / n_det)
                net_snr_GR = np.sqrt(net_snr_GR_sq)

                prior_kappa = 1.0 / (m_cfg["k_max"] - m_cfg["k_min"])
                max_ll_k = float(np.max(log_L_kappa_tot))
                rel_post_k = np.exp(log_L_kappa_tot - max_ll_k)
                ev_integral = simpson(rel_post_k, x=kappa_grid) * prior_kappa
                log_Z_PQG = max_ll_k + np.log(max(ev_integral, 1e-300))
                ln_B_event = log_Z_PQG - log_L_GR_tot

                idx_best = int(np.argmax(log_L_kappa_tot))
                kappa_best = kappa_grid[idx_best]
                delta_rms = comb_rms_GR - comb_rms_PQG_prof[idx_best]

                band_outputs[band_label] = {
                    "kappa_best": kappa_best,
                    "delta_rms": delta_rms,
                    "net_snr_GR": net_snr_GR,
                    "log_Z_GR": log_L_GR_tot,
                    "log_Z_PQG": log_Z_PQG,
                    "ln_B_event": ln_B_event,
                    "log_L_kappa_profile": log_L_kappa_tot,
                }

            model_outputs[model_key] = {
                "kappa_grid": kappa_grid,
                "bands": band_outputs,
            }

        return {
            "name": name,
            "approximant": approximant,
            "null_mode": null_mode,
            "snr_cal_wf": snr_cal_wf,
            "scaling_factor": scaling_factor,
            "models": model_outputs,
        }

    except Exception as exc:
        return {"error": f"{name} ({approximant} | {null_mode}): {exc}"}


def aggregate_null_inference(valid_results, null_mode, model_key, approximant, band_label):
    sub = [
        r for r in valid_results
        if r.get("null_mode") == null_mode
        and r.get("approximant") == approximant
        and model_key in r.get("models", {})
        and band_label in r["models"][model_key]["bands"]
    ]
    if not sub:
        return None

    m_cfg = DISPERSION_MODELS[model_key]
    kappa_grid = sub[0]["models"][model_key]["kappa_grid"]

    global_log_Z_GR = sum(r["models"][model_key]["bands"][band_label]["log_Z_GR"] for r in sub)
    global_log_L_kappa = np.sum(
        [r["models"][model_key]["bands"][band_label]["log_L_kappa_profile"] for r in sub], axis=0
    )

    prior_kappa = 1.0 / (m_cfg["k_max"] - m_cfg["k_min"])
    max_gll = float(np.max(global_log_L_kappa))
    unnorm_post = np.exp(global_log_L_kappa - max_gll)
    evidence_rel = simpson(unnorm_post, x=kappa_grid) * prior_kappa
    global_log_Z_PQG = max_gll + np.log(max(evidence_rel, 1e-300))
    global_ln_B = global_log_Z_PQG - global_log_Z_GR

    norm_const = simpson(unnorm_post, x=kappa_grid)
    post_pdf = unnorm_post / (norm_const + 1e-300)
    cdf = np.cumsum(post_pdf) * (kappa_grid[1] - kappa_grid[0])
    cdf /= cdf[-1]

    kappa_med = float(np.interp(0.50, cdf, kappa_grid))
    kappa_lo95 = float(np.interp(0.025, cdf, kappa_grid))
    kappa_hi95 = float(np.interp(0.975, cdf, kappa_grid))

    snrs = np.array([r["models"][model_key]["bands"][band_label]["net_snr_GR"] for r in sub])
    s_vals = np.array([r["scaling_factor"] for r in sub])
    lnb_vals = np.array([r["models"][model_key]["bands"][band_label]["ln_B_event"] for r in sub])
    corr_s_lnb = float(np.corrcoef(s_vals, lnb_vals)[0, 1]) if len(sub) > 2 else np.nan

    zero_inside = (kappa_lo95 <= 0.0 <= kappa_hi95)
    # Null test PASSES if kappa=0 lies inside the 95% credible interval OR global_ln_B < 5.0
    null_passed = zero_inside or (global_ln_B < 5.0)

    return {
        "null_mode": null_mode,
        "model_key": model_key,
        "approximant": approximant,
        "band_label": band_label,
        "n_events": len(sub),
        "kappa_grid": kappa_grid,
        "post_pdf": post_pdf,
        "global_ln_B": global_ln_B,
        "kappa_med": kappa_med,
        "kappa_95": (kappa_lo95, kappa_hi95),
        "zero_inside": zero_inside,
        "null_passed": null_passed,
        "mean_whittle_snr": float(np.mean(snrs)),
        "corr_scaling_lnB": corr_s_lnb,
    }


def generate_null_plots(all_stats, valid_approx):
    band_names = [b[0] for b in FREQUENCY_BANDS]
    model_keys = list(DISPERSION_MODELS.keys())
    plot_paths = []

    # --- PLOT 1: Null-Test Spurious Global ln(B) Across Both Modes, Models & Approximants ---
    fig, axes = plt.subplots(len(model_keys), len(NULL_MODES), figsize=(15.5, 9.0), sharey="row")
    x = np.arange(len(band_names))
    width = 0.8 / max(1, len(valid_approx))

    for row_i, m_key in enumerate(model_keys):
        for col_j, mode in enumerate(NULL_MODES):
            ax = axes[row_i, col_j]
            for k, apx in enumerate(valid_approx):
                offset = (k - (len(valid_approx) - 1) / 2.0) * width
                lnbs = [all_stats[(mode, m_key, apx, b)]["global_ln_B"] for b in band_names]
                ax.bar(x + offset, lnbs, width, label=apx, alpha=0.88)
            ax.axhline(0.0, color="black", lw=1.0)
            ax.axhline(5.0, color="crimson", ls="--", lw=1.2, label=r"False-Positive Threshold ($\ln B = 5$)")
            ax.set_title(f"{m_key} | {mode}", fontsize=10, fontweight="bold")
            ax.set_xticks(x)
            ax.set_xticklabels(band_names, rotation=18, ha="right", fontsize=8.5)
            if col_j == 0:
                ax.set_ylabel(r"Spurious $\ln \mathcal{B}_{\mathrm{glob}}$ (True $\kappa=0$)", fontsize=9.5)
            ax.legend(fontsize=8)
            ax.grid(axis="y", ls="--", alpha=0.35)

    plt.tight_layout()
    p1 = os.path.join(PLOT_DIR, "1_null_test_bayes_factors_v7.png")
    plt.savefig(p1, dpi=180)
    plt.close(fig)
    plot_paths.append(p1)

    # --- PLOT 2: Null-Test Posteriors P(kappa | Pure GR Data) for IMRPhenomXHM (or primary) ---
    ref_apx = "IMRPhenomXHM" if "IMRPhenomXHM" in valid_approx else valid_approx[-1]
    fig, axes = plt.subplots(len(model_keys), len(NULL_MODES), figsize=(15.5, 9.0), sharex="row")
    for row_i, m_key in enumerate(model_keys):
        for col_j, mode in enumerate(NULL_MODES):
            ax = axes[row_i, col_j]
            for b_lbl in band_names:
                st = all_stats[(mode, m_key, ref_apx, b_lbl)]
                ax.plot(
                    st["kappa_grid"],
                    st["post_pdf"],
                    lw=1.7,
                    label=rf"{b_lbl} ($\ln B={st['global_ln_B']:+.2f}$)",
                )
            ax.axvline(0.0, color="black", ls="--", lw=1.4, label=r"True Injected $\kappa = 0$")
            ax.set_title(f"{m_key} | {mode} ({ref_apx})", fontsize=10, fontweight="bold")
            ax.set_xlabel(r"Recovered $\kappa_{\mathrm{PQG}}$ [rad]", fontsize=9.5)
            if col_j == 0:
                ax.set_ylabel("Posterior Density", fontsize=9.5)
            ax.legend(fontsize=7.5)
            ax.grid(True, ls="--", alpha=0.35)

    plt.tight_layout()
    p2 = os.path.join(PLOT_DIR, "2_null_test_kappa_posteriors_v7.png")
    plt.savefig(p2, dpi=180)
    plt.close(fig)
    plot_paths.append(p2)

    return plot_paths


def write_null_summary(
    all_stats, df_curated, errors, valid_approx, cache_dir, cache_gb, elapsed_sec, plot_paths
):
    lines = []
    lines.append("================================================================================")
    lines.append("  PROJNOWEAN QUANTUM GRAVITY (PQG) — IN-SILICO GR INJECTION NULL-TEST (v7)")
    lines.append(f"  Pipeline ID : {PIPELINE_NAME}")
    lines.append(f"  Generated   : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')} | Runtime: {format_duration(elapsed_sec)}")
    lines.append("================================================================================\n")

    lines.append("1. NULL-TEST DESIGN & FALSIFICATION CRITERIA (v7 TWO-STAGE PIPELINE)")
    lines.append("--------------------------------------------------------------------------------")
    lines.append("  * Ground Truth     : Pure General Relativity (kappa_true = 0.0 rad, zero dispersion)")
    lines.append("  * Injected Jitter  : Random phi_true in [-pi, pi], dt_true in [-4, +4] ms,")
    lines.append("                       dMc_true in [-1.5%, +1.5%], dChi_true in [-0.05, +0.05]")
    lines.append("  * Stage-1 Fit      : Full 2D+fine (dMc/Mc, d_chi) GR pre-calibration active")
    lines.append("  * Mode 1           : REAL_NOISE_GR_INJ (Pure GR injected into signal-free LIGO noise)")
    lines.append("  * Mode 2           : COLORED_GAUSS_GR_INJ (Pure GR injected into stationary Welch-PSD noise)")
    lines.append(f"  * Curated Events   : N = {len(df_curated)} events (matched to v7 catalog parameters & SNRs)")
    lines.append(f"  * Offline Cache    : {cache_dir} ({cache_gb:.2f} GB pre-warmed & reused)")
    lines.append(f"  * Worker Errors    : {len(errors)} failed tasks")
    lines.append("  * Pass Criterion   : 0.0 inside 95% credible interval OR global_ln_B < 5.0\n")

    section_num = 2
    for mode in NULL_MODES:
        for m_key, m_cfg in DISPERSION_MODELS.items():
            lines.append(f"{section_num}. NULL RESULTS — {mode} | {m_key} ({m_cfg['desc']})")
            lines.append("--------------------------------------------------------------------------------")
            section_num += 1
            for apx in valid_approx:
                lines.append(f"  >>> APPROXIMANT: {apx} <<<")
                lines.append(
                    f"  {'Band Label':<22} {'Spur. lnB':>11} {'kappa_med [rad]':>16} {'95% CI [rad]':>25} "
                    f"{'0 in CI?':>9} {'MeanSNR':>8} {'r(S,lnB)':>9} {'Verdict':>13}"
                )
                lines.append("  " + "-" * 121)
                for b_lbl, _, _, _ in FREQUENCY_BANDS:
                    st = all_stats.get((mode, m_key, apx, b_lbl))
                    if st is None:
                        continue
                    zero_str = "YES" if st["zero_inside"] else "NO"
                    verdict = "CLEAN (PASS)" if st["null_passed"] else "BIAS (FAIL)"
                    ci_str = f"[{st['kappa_95'][0]:+.3f}, {st['kappa_95'][1]:+.3f}]"
                    lines.append(
                        f"  {b_lbl:<22} {st['global_ln_B']:>+11.3f} {st['kappa_med']:>+16.4f} {ci_str:>25} "
                        f"{zero_str:>9} {st['mean_whittle_snr']:>8.1f} {st['corr_scaling_lnB']:>+9.3f} {verdict:>13}"
                    )
                lines.append("")

    if errors:
        lines.append(f"{section_num}. EXECUTION WARNINGS / SKIPPED TASKS")
        lines.append("--------------------------------------------------------------------------------")
        for err in errors:
            lines.append(f"  - {err}")
        lines.append("")
        section_num += 1

    lines.append(f"{section_num}. GENERATED NULL-TEST DIAGNOSTIC PLOTS")
    lines.append("--------------------------------------------------------------------------------")
    for p in plot_paths:
        lines.append(f"  -> {p}")
    lines.append("================================================================================")

    with open(SUMMARY_FILENAME, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))

    print(f"[REPORT] v7 Null-test summary written to: {SUMMARY_FILENAME}")


def parse_args():
    detected_cores = os.cpu_count() or 2
    parser = argparse.ArgumentParser(description="Mirror-Symmetric GR Injection Null-Test for PQG v7")
    parser.add_argument("--csv", nargs="+", default=["events.csv"], help="Catalog CSV file(s)")
    parser.add_argument("--target-events", type=int, default=25, help="Number of curated events (default: 25)")
    parser.add_argument("--min-snr", type=float, default=13.0, help="Minimum network SNR (default: 13.0)")
    parser.add_argument("--min-pastro", type=float, default=0.9, help="Minimum p_astro threshold (default: 0.9)")
    parser.add_argument("--workers", type=int, default=detected_cores, help="Multiprocessing worker count (e.g. 2)")
    return parser.parse_args()


def main():
    args = parse_args()
    num_workers = max(1, int(args.workers))
    valid_approx = verify_available_approximants()
    cache_dir, cache_gb = configure_offline_cache(num_workers, valid_approx)

    df_curated = curate_smart_catalog(
        csv_paths=args.csv,
        target_events=args.target_events,
        min_snr=args.min_snr,
        min_pastro=args.min_pastro,
    )
    print(f"[{PIPELINE_NAME}] Loaded {len(df_curated)} curated BBH templates for pure GR (kappa=0) null injection.")

    t_start = time.time()
    prewarm_strain_cache(df_curated)

    tasks = []
    seed_counter = 0
    for mode in NULL_MODES:
        for _, row in df_curated.iterrows():
            row_dict = row.to_dict()
            for apx in valid_approx:
                tasks.append((row_dict, apx, mode, seed_counter))
                seed_counter += 1

    total_tasks = len(tasks)
    print(f"[{PIPELINE_NAME}] Running {total_tasks} mirror-symmetric v7 null-injection tasks on {num_workers} workers...")

    raw_results = []
    ctx = mp.get_context("fork" if "fork" in mp.get_all_start_methods() else "spawn")

    with ctx.Pool(processes=num_workers) as pool:
        iterator = pool.imap_unordered(process_null_task, tasks, chunksize=1)
        if HAS_TQDM:
            pbar = tqdm(
                iterator,
                total=total_tasks,
                desc="v7 Null Test",
                unit="task",
                ncols=100,
                bar_format="{l_bar}{bar}| {n_fmt}/{total_fmt} [{elapsed}<{remaining}, {rate_fmt}]",
            )
            for res in pbar:
                raw_results.append(res)
                if res is not None and "name" in res:
                    pbar.set_postfix_str(f"{res['null_mode'][:9]}:{res['name'][:10]}", refresh=False)
        else:
            for idx, res in enumerate(iterator, 1):
                raw_results.append(res)
                elapsed = time.time() - t_start
                eta = (elapsed / idx) * (total_tasks - idx)
                pct = 100.0 * idx / total_tasks
                bar_len = 30
                filled = int(round(bar_len * idx / total_tasks))
                bar = "#" * filled + "-" * (bar_len - filled)
                sys.stdout.write(
                    f"\r  [{bar}] {idx}/{total_tasks} ({pct:5.1f}%) | Elapsed: {format_duration(elapsed)} | ETA: {format_duration(eta)}"
                )
                sys.stdout.flush()
            print()

    elapsed_sec = time.time() - t_start
    valid_results = [r for r in raw_results if r is not None and "error" not in r]
    errors = [r["error"] for r in raw_results if r is not None and "error" in r]

    all_stats = {}
    for mode in NULL_MODES:
        for m_key in DISPERSION_MODELS:
            for apx in valid_approx:
                for b_lbl, _, _, _ in FREQUENCY_BANDS:
                    all_stats[(mode, m_key, apx, b_lbl)] = aggregate_null_inference(
                        valid_results, mode, m_key, apx, b_lbl
                    )

    plot_paths = generate_null_plots(all_stats, valid_approx)
    write_null_summary(
        all_stats, df_curated, errors, valid_approx, cache_dir, cache_gb, elapsed_sec, plot_paths
    )
    print(f"[{PIPELINE_NAME}] Completed in {format_duration(elapsed_sec)}! Plots saved to ./{PLOT_DIR}/")


if __name__ == "__main__":
    main()