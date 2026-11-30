#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PQG_LVK_v9_NRSur7dq4_FullPro.py
===============================================================================
Full-Physics Numerical Relativity Surrogate (NRSur7dq4) & Precessing Higher-Mode
(IMRPhenomXPHM) Bayesian LVK Pipeline (v9) for Projnowean Quantum Gravity (PQG).

Professional LVK Upgrades Over v8:
  1. Numerical Relativity Surrogate Waveform Engine (NRSur7dq4):
     - Evaluates full 7D precessing, all-multipole (l <= 4) Numerical Relativity
       surrogate waveforms via PyCBC/LALSimulation get_td_waveform(), with
       automatic regime validation (q = m1/m2 <= 4.0 and dynamic safe f_lower
       scaling with M_tot so the ~4300 M surrogate duration limit is never exceeded).
     - Runs side-by-side against precessing IMRPhenomXPHM (and IMRPhenomXHM) on
       identical data segments so NR vs. phenomenological systematics are directly
       quantified.
  2. Full Polarization + Coalescence Time + Residual PN Marginalization:
     - Because precessing/higher-mode waveforms break the simple (+ / x) quadrature
       symmetry, v9 explicitly synthesizes h(f; psi) = cos(2*psi)*H_+(f) + sin(2*psi)*H_x(f)
       and marginalizes over polarization angle psi in [0, pi), sub-sample time
       shift tau in [-15, +15] ms (4x zero-padded IFFT), and residual PN chirp phase.
  3. 3D Intrinsic GR Pre-Calibration (dMc/Mc in [-8%, +8%], d_eta, d_chi) +
     241-Point Fisher-Orthogonalized Dispersion Grid + Single/Multi-Detector Support.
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
os.environ["LAL_DATA_PATH"] = "/home/pqg/gw-env/lib/share/lalsimulation"
os.environ["LAL_DATADIR"] = "/home/pqg/gw-env/lib/share"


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
    from pycbc.waveform import get_td_waveform, get_fd_waveform
except ImportError as e:
    print(f"[FATAL] Missing required gravitational-wave package: {e}")
    sys.exit(1)

try:
    from tqdm import tqdm
    HAS_TQDM = True
except ImportError:
    HAS_TQDM = False

# ==============================================================================
# PIPELINE CONSTANTS & PHYSICAL CONFIGURATION
# ==============================================================================
PIPELINE_NAME = "PQG_LVK_v9_NRSur7dq4_FullPro"
SUMMARY_FILENAME = f"summary_{PIPELINE_NAME}.txt"
PLOT_DIR = f"plots_{PIPELINE_NAME}"
os.makedirs(PLOT_DIR, exist_ok=True)

M_REF_MSUN = 60.0
D_REF_MPC  = 1000.0
MTSUN_S    = 4.925490947641267e-06  # G * M_sun / c^3 in seconds

REQUESTED_APPROXIMANTS = ["NRSur7dq4", "IMRPhenomXPHM", "IMRPhenomXHM"]
PRIMARY_DETECTORS = ["H1", "L1"]

FREQUENCY_BANDS = [
    ("Band1_Low_25_128Hz",   25.0, 128.0,  65.0),
    ("Band2_Mid_30_192Hz",   30.0, 192.0,  90.0),
    ("Band3_High_35_256Hz",  35.0, 256.0, 115.0),
    ("Band4_Wide_20_256Hz",  20.0, 256.0,  85.0),
]

FETCH_WIN      = 32.0    # Total window around t0 [s]
ON_PRE         = 3.5     # On-source start relative to t0 [s]
ON_POST        = 0.5     # On-source end relative to t0 [s] (T_obs = 4.0 s -> df = 0.25 Hz)
PSD_SEG_S      = 2.0     # Welch segment length [s] -> 0.5 Hz resolution
DT_MAX_S       = 0.015   # Coalescence time-shift marginalization window: [-15 ms, +15 ms]
IFFT_PAD_MULT  = 4       # 4x zero-padding -> dt_eff = dt / 4 (~0.061 ms sub-sample grid)

# Polarization marginalization grid (psi in [0, pi) -> 2*psi in [0, 2*pi))
N_PSI_GRID     = 12
PSI_GRID       = np.linspace(0.0, np.pi, N_PSI_GRID, endpoint=False)

# Stage-1 3D Pure-GR (kappa=0) Intrinsic Pre-Calibration Grid
DMC_REL_GRID   = np.linspace(-0.08, 0.08, 33)   # +/- 8% chirp-mass window (0.5% step)
DETA_GRID      = np.array([-0.025, -0.012, 0.0, 0.012])
DCHI_GRID      = np.linspace(-0.15, 0.15, 7)    # +/- 0.15 spin refinement

# Residual Chirp-Mass PN Phase Guard: dPhi_PN = d_alpha * (f / 100 Hz)^(-5/3)
PN_ALPHA_MAX   = 1.20
PN_ALPHA_N     = 13

DISPERSION_MODELS = {
    "ModelA_OrthoQuad_f2": {
        "desc": "NRSur7dq4-Calibrated Orthogonalized Quadratic Dispersion (f^2 _|_ {1, f, f^-5/3})",
        "power": 2.0,
        "k_min": -2.5,
        "k_max":  2.5,
        "k_n":    241,   # Fine grid: dk = 0.02083 rad
    },
    "ModelB_OrthoCubic_f3": {
        "desc": "NRSur7dq4-Calibrated Orthogonalized Cubic LV Dispersion (f^3 _|_ {1, f, f^-5/3})",
        "power": 3.0,
        "k_min": -2.0,
        "k_max":  2.0,
        "k_n":    241,   # Fine grid: dk = 0.01667 rad
    },
}

_MEM_FETCH_CACHE = {}


def format_duration(seconds):
    if seconds < 0 or not np.isfinite(seconds):
        return "--:--"
    m, s = divmod(int(seconds), 60)
    h, m = divmod(m, 60)
    if h > 0:
        return f"{h:d}h {m:02d}m {s:02d}s"
    return f"{m:02d}m {s:02d}s"


def safe_nrsur_f_lower(m1, m2, base_f_lower=20.0):
    """
    Computes the minimum safe starting orbital/GW frequency for NRSur7dq4 so the
    waveform stays within the ~4300 M NR surrogate duration bound:
      f_min_NR ~ 0.0048 / (M_tot * G*M_sun/c^3).
    For M_tot >= 50 M_sun, f_min_NR <= 19.5 Hz (so 20 Hz works directly).
    For lighter BBHs (M_tot ~ 36-49 M_sun), scales f_lower smoothly up to ~27 Hz.
    """
    m_tot = float(m1 + m2)
    f_nr_limit = 0.0052 / max(m_tot * MTSUN_S, 1e-6)
    return float(max(base_f_lower, np.ceil(f_nr_limit * 2.0) / 2.0))


def verify_available_approximants():
    valid_approx = []
    for apx in REQUESTED_APPROXIMANTS:
        try:
            if apx == "NRSur7dq4":
                hp, _ = get_td_waveform(
                    approximant="NRSur7dq4",
                    mass1=45.0,
                    mass2=35.0,
                    spin1z=0.1,
                    spin2z=0.1,
                    delta_t=1.0 / 4096.0,
                    f_lower=20.0,
                )
            else:
                hp, _ = get_fd_waveform(
                    approximant=apx,
                    mass1=45.0,
                    mass2=35.0,
                    spin1z=0.1,
                    spin2z=0.1,
                    delta_f=0.25,
                    f_lower=20.0,
                )
            if len(hp) > 10:
                valid_approx.append(apx)
        except Exception as exc:
            print(f"[INIT][WARN] Approximant {apx} unavailable ({exc}).")
            if apx == "NRSur7dq4":
                print(
                    "[INIT][HINT] To enable NRSur7dq4, ensure NRSur7dq4.h5 is in $LAL_DATA_PATH "
                    "(e.g., wget https://git.ligo.org/lscsoft/lalsuite-extra/-/raw/master/data/lalsimulation/NRSur7dq4.h5)."
                )
    if not valid_approx:
        raise RuntimeError("No valid waveform approximants available in PyCBC/LAL.")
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
    print(f"  [{PIPELINE_NAME}] FULL-PHYSICS NR SURROGATE LVK PIPELINE (v9)")
    print(f"  CPU Cores / Pool : {os.cpu_count()} detected -> {num_workers} parallel workers")
    print(f"  Offline Cache    : {astropy_cache} ({astropy_size_gb:.2f} GB ready)")
    print(f"  Waveform Models  : {', '.join(valid_approx)}")
    print(f"  Polarization Int : {N_PSI_GRID}-angle (h+, hx) marginalization + 4x IFFT time shift")
    print(f"  Dispersion Grid  : k_n = 241 fine points | 3D GR Pre-Calib: +/-8% Mc, d_eta, d_chi")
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
        df.get("network_matched_filter_snr", np.nan), errors="coerce"
    )

    df = df[
        (df["mass_1_source"] >= min_mass)
        & (df["mass_2_source"] >= min_mass)
        & (df["mass_1_source"] <= max_mass)
        & (df["mass_2_source"] <= max_mass)
    ].copy()

    df["total_mass_source"] = df["mass_1_source"] + df["mass_2_source"]
    df["mass_ratio"] = df["mass_2_source"] / df["mass_1_source"]
    # NRSur7dq4 domain of validity requires q = m1/m2 <= 4.0 (i.e. m2/m1 >= 0.25)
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
    items = [(row["name"], float(row["gps"]), det) for _, row in df_curated.iterrows() for det in PRIMARY_DETECTORS]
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


def extract_strain_and_median_psd(det, t0):
    t_start = t0 - FETCH_WIN / 2.0
    t_end   = t0 + FETCH_WIN / 2.0
    h_full = fetch_open_data_resilient(det, t_start, t_end)
    dt = float(h_full.dt.value)
    fs = 1.0 / dt

    off_pre  = sanitize_strain_array(h_full.crop(t0 - 15.5, t0 - 4.0).value, f"{det}_off_pre")
    off_post = sanitize_strain_array(h_full.crop(t0 + 2.0,  t0 + 15.5).value, f"{det}_off_post")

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

    on_seg = h_full.crop(t0 - ON_PRE, t0 + ON_POST)
    y_raw = sanitize_strain_array(on_seg.value, f"{det}_on_source")
    N = len(y_raw)
    T_obs = N * dt
    df = 1.0 / T_obs

    tukey_win = windows.tukey(N, alpha=0.10)
    win_norm = np.sqrt(np.mean(tukey_win ** 2))
    y_tapered = (y_raw * tukey_win) / win_norm

    freqs_fft = np.fft.rfftfreq(N, d=dt)
    Y_fft = np.fft.rfft(y_tapered) * dt
    S_n = psd_interp(freqs_fft)

    return {
        "det": det,
        "dt": dt,
        "fs": fs,
        "N": N,
        "T_obs": T_obs,
        "df": df,
        "t0_offset": ON_PRE,
        "freqs_fft": freqs_fft,
        "Y_fft": Y_fft,
        "S_n": S_n,
        "freqs_psd": freqs_psd,
        "psd_vals": psd_vals,
    }


def generate_gr_polarizations_fd(approximant, det_struct, m1, m2, chi_eff, base_f_lower=20.0):
    """
    Generates both plus (H_+) and cross (H_x) frequency-domain GR polarizations
    aligned to t0_offset inside the 4.0s analysis buffer.
      - For NRSur7dq4: calls time-domain get_td_waveform() with safe dynamic
        f_lower (respecting the ~4300 M NR surrogate duration bound), applies a
        smooth Planck/Tukey inspiral onset taper, aligns the peak merger envelope
        to t0_offset, and transforms via rfft * dt.
      - For FD precessing/HM approximants (IMRPhenomXPHM, IMRPhenomXHM): calls
        get_fd_waveform() directly.
    """
    df = det_struct["df"]
    dt = det_struct["dt"]
    N = det_struct["N"]
    freqs_fft = det_struct["freqs_fft"]
    t0_offset = det_struct["t0_offset"]
    f_max = freqs_fft[-1]

    # Enforce NRSur7dq4 mass-ratio validity q = m1/m2 <= 4.0
    if m1 < m2:
        m1, m2 = m2, m1
    if (m1 / m2) > 3.98:
        m_tot = m1 + m2
        m1 = m_tot * (3.98 / 4.98)
        m2 = m_tot * (1.00 / 4.98)

    s1z = float(np.clip(chi_eff, -0.80, 0.80))
    s2z = float(np.clip(chi_eff, -0.80, 0.80))
    # Small generic in-plane spin seed for precessing models when catalog only gives chi_eff
    s1x = 0.05 if approximant in ("NRSur7dq4", "IMRPhenomXPHM") else 0.0

    if approximant == "NRSur7dq4":
        f_low_nr = safe_nrsur_f_lower(m1, m2, base_f_lower=base_f_lower)
        hp_td, hc_td = get_td_waveform(
            approximant="NRSur7dq4",
            mass1=float(m1),
            mass2=float(m2),
            spin1x=s1x,
            spin1z=s1z,
            spin2z=s2z,
            inclination=0.45,
            delta_t=dt,
            f_lower=f_low_nr,
        )
        hp_raw = np.asarray(hp_td.numpy(), dtype=np.float64)
        hc_raw = np.asarray(hc_td.numpy(), dtype=np.float64)

        # Taper first 10% of TD inspiral to avoid Gibbs ringing on FFT
        n_wf = len(hp_raw)
        if n_wf > 32:
            taper_len = max(8, int(0.10 * n_wf))
            ramp = 0.5 * (1.0 - np.cos(np.pi * np.arange(taper_len) / float(taper_len)))
            hp_raw[:taper_len] *= ramp
            hc_raw[:taper_len] *= ramp

        # Embed into N-sample buffer with merger peak placed at t0_offset
        env = np.hypot(hp_raw, hc_raw)
        peak_idx = int(np.argmax(env))
        target_idx = int(round(t0_offset / dt))

        buf_p = np.zeros(N, dtype=np.float64)
        buf_c = np.zeros(N, dtype=np.float64)
        start_dst = target_idx - peak_idx
        src_start = max(0, -start_dst)
        dst_start = max(0, start_dst)
        copy_len = min(n_wf - src_start, N - dst_start)
        if copy_len > 0:
            buf_p[dst_start : dst_start + copy_len] = hp_raw[src_start : src_start + copy_len]
            buf_c[dst_start : dst_start + copy_len] = hc_raw[src_start : src_start + copy_len]

        Hp_arr = np.fft.rfft(buf_p) * dt
        Hc_arr = np.fft.rfft(buf_c) * dt
        return Hp_arr, Hc_arr

    else:
        hp_fd, hc_fd = get_fd_waveform(
            approximant=approximant,
            mass1=float(m1),
            mass2=float(m2),
            spin1x=s1x,
            spin1z=s1z,
            spin2z=s2z,
            inclination=0.45,
            delta_f=df,
            f_lower=base_f_lower,
            f_final=f_max,
        )
        Hp_arr = np.zeros_like(freqs_fft, dtype=np.complex128)
        Hc_arr = np.zeros_like(freqs_fft, dtype=np.complex128)
        n_copy = min(len(Hp_arr), len(hp_fd))
        Hp_arr[:n_copy] = hp_fd.numpy()[:n_copy]
        Hc_arr[:n_copy] = hc_fd.numpy()[:n_copy]
        phase_shift = np.exp(-2j * np.pi * freqs_fft * t0_offset)
        Hp_arr *= phase_shift
        Hc_arr *= phase_shift
        return Hp_arr, Hc_arr


def synthesize_polarized_template(Hp_arr, Hc_arr, psi):
    return np.cos(2.0 * psi) * Hp_arr + np.sin(2.0 * psi) * Hc_arr


def chirp_mass_from_components(m1, m2):
    return ((m1 * m2) ** 0.6) / ((m1 + m2) ** 0.2)


def components_from_chirp_and_eta(m_chirp, eta):
    # Clamp eta >= 0.16 so mass ratio q = m1/m2 <= 4.0 (strict NRSur7dq4 domain)
    eta_c = float(np.clip(eta, 0.16, 0.25))
    m_tot = m_chirp / (eta_c ** 0.6)
    disc = max(0.0, 1.0 - 4.0 * eta_c)
    root = np.sqrt(disc)
    m1 = 0.5 * m_tot * (1.0 + root)
    m2 = 0.5 * m_tot * (1.0 - root)
    return m1, m2


def calibrate_gr_intrinsic_params_3d(approximant, det_structs, m1_cat, m2_cat, chi_cat):
    """
    STAGE 1 (v9): 3D Pure-GR (kappa == 0) Intrinsic Pre-Calibration with Polarization
    Maximization across (dMc/Mc in [-8%, +8%], d_eta, d_chi in [-0.15, +0.15]).
    """
    active_dets = list(det_structs.keys())
    mc_cat = chirp_mass_from_components(m1_cat, m2_cat)
    eta_cat = float(np.clip((m1_cat * m2_cat) / ((m1_cat + m2_cat) ** 2), 0.16, 0.25))

    det_prep = {}
    for det in active_dets:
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

    psi_probe = np.linspace(0.0, np.pi, 6, endpoint=False)

    def eval_net_snr(m1_try, m2_try, chi_try):
        snr_sq_sum = 0.0
        for det in active_dets:
            ds = det_structs[det]
            w_f, N_pad, shift_idx = det_prep[det]
            Hp, Hc = generate_gr_polarizations_fd(approximant, ds, m1_try, m2_try, chi_try, base_f_lower=20.0)
            best_det_snr_sq = 0.0
            for psi in psi_probe:
                H_try = synthesize_polarized_template(Hp, Hc, psi)
                hh = float(np.sum(w_f * (np.abs(H_try) ** 2))) + 1e-300
                cross = w_f * ds["Y_fft"] * np.conj(H_try)
                z_full = np.fft.irfft(cross, n=N_pad) * N_pad
                peak_z = float(np.max(np.abs(z_full[shift_idx])))
                s2 = (peak_z ** 2) / hh
                if s2 > best_det_snr_sq:
                    best_det_snr_sq = s2
            snr_sq_sum += best_det_snr_sq
        return np.sqrt(snr_sq_sum)

    snr_cat = eval_net_snr(m1_cat, m2_cat, chi_cat)
    best_snr = snr_cat
    best_params = (m1_cat, m2_cat, chi_cat, 0.0, 0.0, 0.0)

    # 1. Coarse 2D scan over (dMc/Mc, d_chi)
    for dmc_rel in DMC_REL_GRID:
        mc_try = mc_cat * (1.0 + dmc_rel)
        m1_try, m2_try = components_from_chirp_and_eta(mc_try, eta_cat)
        if m2_try < 5.0 or m1_try > 240.0:
            continue
        for dchi in DCHI_GRID:
            chi_try = float(np.clip(chi_cat + dchi, -0.80, 0.80))
            snr_try = eval_net_snr(m1_try, m2_try, chi_try)
            if snr_try > best_snr:
                best_snr = snr_try
                best_params = (m1_try, m2_try, chi_try, dmc_rel, 0.0, dchi)

    # 2. Symmetric mass-ratio (eta) refinement
    _, _, chi_b, dmc_b, _, dchi_b = best_params
    for deta in DETA_GRID:
        eta_try = float(np.clip(eta_cat + deta, 0.16, 0.25))
        for dmc_off in (-0.005, 0.0, 0.005):
            dmc_rel = dmc_b + dmc_off
            mc_try = mc_cat * (1.0 + dmc_rel)
            m1_try, m2_try = components_from_chirp_and_eta(mc_try, eta_try)
            if m2_try < 5.0 or m1_try > 240.0:
                continue
            snr_try = eval_net_snr(m1_try, m2_try, chi_b)
            if snr_try > best_snr:
                best_snr = snr_try
                best_params = (m1_try, m2_try, chi_b, dmc_rel, eta_try - eta_cat, dchi_b)

    # 3. Fine 1D refinement around best dMc/Mc (0.1% step)
    _, _, chi_best, dmc_best, deta_best, dchi_best = best_params
    eta_best = float(np.clip(eta_cat + deta_best, 0.16, 0.25))
    fine_dmc = np.linspace(dmc_best - 0.005, dmc_best + 0.005, 11)
    for dmc_rel in fine_dmc:
        mc_try = mc_cat * (1.0 + dmc_rel)
        m1_try, m2_try = components_from_chirp_and_eta(mc_try, eta_best)
        if m2_try < 5.0 or m1_try > 240.0:
            continue
        snr_try = eval_net_snr(m1_try, m2_try, chi_best)
        if snr_try > best_snr:
            best_snr = snr_try
            best_params = (m1_try, m2_try, chi_best, dmc_rel, deta_best, dchi_best)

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


def evaluate_polarized_ortho_whittle(
    det_struct,
    Hp_gr_fft,
    Hc_gr_fft,
    scaling_factor,
    kappa_grid,
    power,
    f_low,
    f_high,
    f_pivot,
):
    """
    STAGE 2 (v9): Jointly marginalizes the Whittle likelihood over:
      - Polarization angle psi in [0, pi) (explicitly handling precessing / HM (+, x) asymmetry),
      - Coalescence time shift tau in [-15 ms, +15 ms] via 4x zero-padded IFFT (~0.061 ms),
      - Residual PN chirp-mass phase offset d_alpha * (f/100)^(-5/3),
    using an event-specific Fisher-orthogonalized PQG dispersion basis.
    """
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

    # Precompute polarization-dependent templates, normalizations, and orthogonal bases
    psi_banks = []
    for psi in PSI_GRID:
        H_psi = synthesize_polarized_template(Hp_gr_fft, Hc_gr_fft, psi)
        fw = w_f * (np.abs(H_psi) ** 2)
        hh = float(np.sum(fw)) + 1e-300
        db = build_orthogonal_dispersion_basis(freqs, band_mask, fw, power=power, f_pivot=f_pivot)
        cb = w_f * D_f * np.conj(H_psi)
        psi_banks.append((np.sqrt(hh), db, cb))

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

    def eval_at_kappa(kappa_val):
        ll_by_psi = np.zeros(N_PSI_GRID)
        best_rms_all = np.inf
        best_snr_all = 0.0

        for p_idx, (sqrt_hh, disp_basis, cross_base) in enumerate(psi_banks):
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
            ll_by_psi[p_idx] = max_la + np.log(max(int_a, 1e-300))

            best_a_idx = int(np.argmax(ll_by_alpha))
            best_t_idx = int(np.argmax(log_L_tau_batch[best_a_idx]))
            snr_cand = float(rho_tau_batch[best_a_idx, best_t_idx])
            if snr_cand > best_snr_all:
                best_snr_all = snr_cand
                best_rms_all = float(
                    np.sqrt(np.maximum(0.0, (dd_inner - rho_sq_batch[best_a_idx, best_t_idx]) / max(1, 2 * n_bins)))
                )

        # Uniform marginalization over polarization angle psi in [0, pi)
        max_lp = float(np.max(ll_by_psi))
        marginal_ll = max_lp + np.log(np.mean(np.exp(ll_by_psi - max_lp)))
        return marginal_ll, best_rms_all, best_snr_all, n_bins

    ll_gr, rms_gr, snr_gr, n_bins = eval_at_kappa(0.0)

    ll_prof = np.zeros(len(kappa_grid))
    rms_prof = np.zeros(len(kappa_grid))
    for i, k_val in enumerate(kappa_grid):
        m_ll, b_rms, _, _ = eval_at_kappa(k_val)
        ll_prof[i] = m_ll
        rms_prof[i] = b_rms

    return ll_gr, rms_gr, snr_gr, ll_prof, rms_prof, n_bins


def process_event_task(args):
    row_dict, approximant = args
    name = row_dict["name"]
    t0 = float(row_dict["gps"])
    m1_cat = float(row_dict["mass_1_source"])
    m2_cat = float(row_dict["mass_2_source"])
    chi_cat = float(row_dict["chi_eff"])
    d_lum = float(row_dict["luminosity_distance"])

    try:
        det_structs = {}
        det_warnings = []
        for det in PRIMARY_DETECTORS:
            try:
                det_structs[det] = extract_strain_and_median_psd(det, t0)
            except Exception as det_exc:
                det_warnings.append(f"{det}:{det_exc}")

        if not det_structs:
            raise RuntimeError("No valid detector data available (" + "; ".join(det_warnings) + ")")

        active_dets = list(det_structs.keys())
        det_tag = "+".join(active_dets)

        # STAGE 1: 3D Pure-GR (kappa == 0) Pre-Calibration
        m1_cal, m2_cal, chi_cal, dmc_rel, deta_best, dchi_best, snr_cat_wf, snr_cal_wf = (
            calibrate_gr_intrinsic_params_3d(approximant, det_structs, m1_cat, m2_cat, chi_cat)
        )
        scaling_factor = compute_pqg_scaling_factor(m1_cal, m2_cal, chi_cal, d_lum)

        H_pol_ffts = {
            det: generate_gr_polarizations_fd(approximant, det_structs[det], m1_cal, m2_cal, chi_cal, base_f_lower=20.0)
            for det in active_dets
        }

        # STAGE 2: Polarization-Marginalized Fine-Grid (k_n = 241) Dispersion Sweep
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

                for det in active_dets:
                    Hp_gr, Hc_gr = H_pol_ffts[det]
                    ll_gr, rms_gr, snr_gr, ll_prof, rms_prof, _ = evaluate_polarized_ortho_whittle(
                        det_structs[det],
                        Hp_gr,
                        Hc_gr,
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

                n_det = float(len(active_dets))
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
                rel_improv_pct = 100.0 * (delta_rms / (comb_rms_GR + 1e-20))

                band_outputs[band_label] = {
                    "kappa_best": kappa_best,
                    "comb_rms_GR": comb_rms_GR,
                    "comb_rms_PQG_best": comb_rms_PQG_prof[idx_best],
                    "delta_rms": delta_rms,
                    "rel_improv_pct": rel_improv_pct,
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

        psd_snapshot = {
            det: (det_structs[det]["freqs_psd"], det_structs[det]["psd_vals"])
            for det in active_dets
        }

        return {
            "name": name,
            "approximant": approximant,
            "det_tag": det_tag,
            "det_warnings": det_warnings,
            "m1_cat": m1_cat,
            "m2_cat": m2_cat,
            "m1_cal": m1_cal,
            "m2_cal": m2_cal,
            "m_tot": m1_cal + m2_cal,
            "chi_cal": chi_cal,
            "dmc_rel_pct": 100.0 * dmc_rel,
            "deta_best": deta_best,
            "dchi_best": dchi_best,
            "snr_cat_wf": snr_cat_wf,
            "snr_cal_wf": snr_cal_wf,
            "d_lum": d_lum,
            "catalog_snr": float(row_dict.get("catalog_snr", np.nan)),
            "scaling_factor": scaling_factor,
            "models": model_outputs,
            "psd_snapshot": psd_snapshot,
        }

    except Exception as exc:
        return {"error": f"{name} ({approximant}): {exc}"}


def aggregate_inference(valid_results, model_key, approximant, band_label):
    sub = [
        r for r in valid_results
        if r.get("approximant") == approximant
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

    kappa_map = float(kappa_grid[int(np.argmax(post_pdf))])
    kappa_med = float(np.interp(0.50, cdf, kappa_grid))
    kappa_lo95 = float(np.interp(0.025, cdf, kappa_grid))
    kappa_hi95 = float(np.interp(0.975, cdf, kappa_grid))

    deltas = np.array([r["models"][model_key]["bands"][band_label]["delta_rms"] for r in sub])
    rel_pcts = np.array([r["models"][model_key]["bands"][band_label]["rel_improv_pct"] for r in sub])
    snrs = np.array([r["models"][model_key]["bands"][band_label]["net_snr_GR"] for r in sub])
    s_vals = np.array([r["scaling_factor"] for r in sub])
    lnb_vals = np.array([r["models"][model_key]["bands"][band_label]["ln_B_event"] for r in sub])

    mean_d = float(np.mean(deltas))
    std_d = float(np.std(deltas, ddof=1)) if len(deltas) > 1 else 0.0
    z_score = mean_d / (std_d / np.sqrt(len(deltas)) + 1e-30)
    p_val = 2.0 * (1.0 - 0.5 * (1.0 + erf(abs(z_score) / sqrt(2.0))))

    corr_s_lnb = float(np.corrcoef(s_vals, lnb_vals)[0, 1]) if len(sub) > 2 else np.nan
    pos_lnb_frac = float(np.mean(lnb_vals > 0.0))

    return {
        "model_key": model_key,
        "approximant": approximant,
        "band_label": band_label,
        "n_events": len(sub),
        "kappa_grid": kappa_grid,
        "post_pdf": post_pdf,
        "global_log_Z_GR": global_log_Z_GR,
        "global_log_Z_PQG": global_log_Z_PQG,
        "global_ln_B": global_ln_B,
        "kappa_map": kappa_map,
        "kappa_med": kappa_med,
        "kappa_95": (kappa_lo95, kappa_hi95),
        "zero_in_ci": (kappa_lo95 <= 0.0 <= kappa_hi95),
        "mean_delta_rms": mean_d,
        "mean_rel_improv_pct": float(np.mean(rel_pcts)),
        "mean_whittle_snr": float(np.mean(snrs)),
        "z_score_rms": z_score,
        "p_val_rms": p_val,
        "corr_scaling_lnB": corr_s_lnb,
        "pos_lnb_frac": pos_lnb_frac,
        "s_vals": s_vals,
        "lnb_vals": lnb_vals,
        "events": sub,
    }


def generate_diagnostic_plots(all_stats, valid_results, valid_approx):
    band_names = [b[0] for b in FREQUENCY_BANDS]
    model_keys = list(DISPERSION_MODELS.keys())
    plot_paths = []

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
    first_apx = valid_approx[0]
    apx_events = [r for r in valid_results if r.get("approximant") == first_apx]

    for idx, det in enumerate(PRIMARY_DETECTORS):
        ax = axes[idx]
        n_det_ev = 0
        for r in apx_events:
            if det in r["psd_snapshot"]:
                fp, pp = r["psd_snapshot"][det]
                m = (fp >= 15.0) & (fp <= 512.0)
                ax.loglog(fp[m], np.sqrt(pp[m]), color="teal", alpha=0.25, lw=1.0)
                n_det_ev += 1
        for _, fl, fh, _ in FREQUENCY_BANDS:
            ax.axvline(fl, ls="--", lw=0.8, alpha=0.55)
            ax.axvline(fh, ls=":", lw=0.8, alpha=0.55)
        ax.set_title(rf"{det} Median-Welch ASD ($N={n_det_ev}$)", fontsize=10.5, fontweight="bold")
        ax.set_xlabel("Frequency [Hz]", fontsize=9.5)
        if idx == 0:
            ax.set_ylabel(r"Strain ASD [$\mathrm{Hz}^{-1/2}$]", fontsize=9.5)
        ax.grid(True, which="both", ls="--", alpha=0.3)

    ax_snr = axes[2]
    snr_raw = [r["snr_cat_wf"] for r in apx_events]
    snr_cal = [r["snr_cal_wf"] for r in apx_events]
    ax_snr.scatter(snr_raw, snr_cal, c="darkorange", alpha=0.85, edgecolors="k", s=52)
    lim_max = max(np.nanmax(snr_raw + snr_cal) * 1.1, 30.0)
    ax_snr.plot([0, lim_max], [0, lim_max], "k--", lw=1.1, label="No Improvement (1:1)")
    ax_snr.set_title(f"Stage-1 3D Calibration ({first_apx})", fontsize=10.5, fontweight="bold")
    ax_snr.set_xlabel("Uncalibrated Catalog-Template GR SNR", fontsize=9.5)
    ax_snr.set_ylabel("3D-Calibrated GR Template SNR (kappa=0)", fontsize=9.5)
    ax_snr.legend(fontsize=8.5)
    ax_snr.grid(True, ls="--", alpha=0.35)

    plt.tight_layout()
    p1 = os.path.join(PLOT_DIR, "1_psd_and_3d_calibration_v9.png")
    plt.savefig(p1, dpi=180)
    plt.close(fig)
    plot_paths.append(p1)

    fig, axes = plt.subplots(2, 2, figsize=(15, 9))
    x = np.arange(len(band_names))
    width = 0.8 / max(1, len(valid_approx))

    for row_i, m_key in enumerate(model_keys):
        for j, apx in enumerate(valid_approx):
            offset = (j - (len(valid_approx) - 1) / 2.0) * width
            lnbs = [all_stats[(m_key, apx, b)]["global_ln_B"] for b in band_names]
            corrs = [all_stats[(m_key, apx, b)]["corr_scaling_lnB"] for b in band_names]
            axes[row_i, 0].bar(x + offset, lnbs, width, label=apx, alpha=0.88)
            axes[row_i, 1].bar(x + offset, corrs, width, label=apx, alpha=0.88)

        axes[row_i, 0].axhline(0.0, color="black", lw=1.0)
        axes[row_i, 0].axhline(5.0, color="crimson", ls="--", lw=1.1, label=r"Detection Threshold ($\ln B = 5$)")
        axes[row_i, 0].set_xticks(x)
        axes[row_i, 0].set_xticklabels(band_names, rotation=18, ha="right", fontsize=8.5)
        axes[row_i, 0].set_ylabel(r"Global $\ln \mathcal{B}_{\mathrm{glob}}$", fontsize=9.5)
        axes[row_i, 0].set_title(f"{m_key}: Global Log Bayes Factor (v9)", fontsize=10.5, fontweight="bold")
        axes[row_i, 0].legend(fontsize=8)
        axes[row_i, 0].grid(axis="y", ls="--", alpha=0.35)

        axes[row_i, 1].axhline(0.5, color="crimson", ls="--", lw=1.2, label="Physical Gate ($r = 0.5$)")
        axes[row_i, 1].axhline(0.0, color="black", lw=0.9)
        axes[row_i, 1].set_xticks(x)
        axes[row_i, 1].set_xticklabels(band_names, rotation=18, ha="right", fontsize=8.5)
        axes[row_i, 1].set_ylabel(r"Correlation $r(S_{\mathrm{PQG}}, \ln \mathcal{B}_i)$", fontsize=9.5)
        axes[row_i, 1].set_title(f"{m_key}: Physical Scaling Gate", fontsize=10.5, fontweight="bold")
        axes[row_i, 1].legend(fontsize=8)
        axes[row_i, 1].grid(axis="y", ls="--", alpha=0.35)

    plt.tight_layout()
    p2 = os.path.join(PLOT_DIR, "2_nrsur_multiband_sweep_v9.png")
    plt.savefig(p2, dpi=180)
    plt.close(fig)
    plot_paths.append(p2)

    n_apx = len(valid_approx)
    fig, axes = plt.subplots(len(model_keys), n_apx, figsize=(5.2 * n_apx, 4.5 * len(model_keys)), squeeze=False)
    for row_i, m_key in enumerate(model_keys):
        for col_j, apx in enumerate(valid_approx):
            ax = axes[row_i, col_j]
            for b_lbl in band_names:
                st = all_stats[(m_key, apx, b_lbl)]
                ax.plot(
                    st["kappa_grid"],
                    st["post_pdf"],
                    lw=1.7,
                    label=rf"{b_lbl} ($\ln B={st['global_ln_B']:+.2f}$)",
                )
            ax.axvline(0.0, color="black", ls="--", lw=1.3, label=r"GR Limit ($\kappa=0$)")
            ax.set_title(f"{m_key} — {apx}", fontsize=10, fontweight="bold")
            ax.set_xlabel(r"Orthogonalized $\kappa_{\mathrm{PQG}}$ [rad]", fontsize=9.5)
            if col_j == 0:
                ax.set_ylabel("Posterior Density", fontsize=9.5)
            ax.legend(fontsize=7.5)
            ax.grid(True, ls="--", alpha=0.35)

    plt.tight_layout()
    p3 = os.path.join(PLOT_DIR, "3_nrsur_kappa_posteriors_v9.png")
    plt.savefig(p3, dpi=180)
    plt.close(fig)
    plot_paths.append(p3)

    fig, axes = plt.subplots(len(model_keys), n_apx, figsize=(5.2 * n_apx, 4.3 * len(model_keys)), squeeze=False)
    for row_i, m_key in enumerate(model_keys):
        for col_j, apx in enumerate(valid_approx):
            ax = axes[row_i, col_j]
            best_b = max(band_names, key=lambda b: all_stats[(m_key, apx, b)]["global_ln_B"])
            st = all_stats[(m_key, apx, best_b)]
            ax.scatter(st["s_vals"], st["lnb_vals"], c="royalblue", alpha=0.8, edgecolors="k", s=50)
            if len(st["s_vals"]) > 2:
                m_fit, c_fit = np.polyfit(st["s_vals"], st["lnb_vals"], 1)
                xs = np.linspace(np.min(st["s_vals"]), np.max(st["s_vals"]), 100)
                ax.plot(xs, m_fit * xs + c_fit, "r--", lw=1.4, label=rf"Fit ($r={st['corr_scaling_lnB']:+.3f}$)")
            ax.axhline(0.0, color="gray", ls=":", lw=1.0)
            ax.set_title(f"{m_key} | {apx} [{best_b}]", fontsize=9.5, fontweight="bold")
            ax.set_xlabel(r"Physical Scaling $S_{\mathrm{PQG}}(M, \chi_{\mathrm{eff}}, D_L)$", fontsize=9)
            if col_j == 0:
                ax.set_ylabel(r"Single-Event $\ln \mathcal{B}_i$", fontsize=9)
            ax.legend(fontsize=8)
            ax.grid(True, ls="--", alpha=0.35)

    plt.tight_layout()
    p4 = os.path.join(PLOT_DIR, "4_scaling_vs_event_lnB_v9.png")
    plt.savefig(p4, dpi=180)
    plt.close(fig)
    plot_paths.append(p4)

    return plot_paths


def write_comprehensive_summary(
    all_stats, df_curated, valid_results, errors, valid_approx, args, cache_dir, cache_gb, elapsed_sec, plot_paths
):
    lines = []
    lines.append("================================================================================")
    lines.append("  PROJNOWEAN QUANTUM GRAVITY (PQG) — NRSur7dq4 FULL-PHYSICS ANALYSIS (v9)")
    lines.append(f"  Pipeline ID : {PIPELINE_NAME}")
    lines.append(f"  Generated   : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')} | Runtime: {format_duration(elapsed_sec)}")
    lines.append("================================================================================\n")

    lines.append("1. ARCHITECTURAL & STATISTICAL ADVANCES IN v9")
    lines.append("--------------------------------------------------------------------------------")
    lines.append(f"  * Waveform Models  : {', '.join(valid_approx)} (NR surrogate + precessing higher modes)")
    lines.append(f"  * Polarization Int : {N_PSI_GRID}-angle (h+, hx) marginalization in [0, pi)")
    lines.append("  * Stage-1 3D Fit   : Pure-GR (kappa=0) dMc/Mc in [-8%, +8%], d_eta, d_chi in [-0.15, +0.15]")
    lines.append("  * Fine Kappa Grid  : k_n = 241 points (dk ~ 0.017 - 0.021 rad)")
    lines.append("  * Detector Mode    : Fault-tolerant H1+L1 with automatic single-detector fallback")
    lines.append("  * Sub-Sample Time  : 4x zero-padded IFFT (~0.061 ms resolution in [-15, +15] ms)")
    lines.append("  * Orthogonal Basis : Fisher-weighted Gram-Schmidt orthogonalization _|_ {1, f, f^-5/3}")
    lines.append(f"  * Curated Subset   : N = {len(df_curated)} stratified BBH events (q <= 4.0, min SNR >= {args.min_snr})")
    lines.append(f"  * Offline Cache    : {cache_dir} ({cache_gb:.2f} GB pre-warmed & reused)")
    lines.append(f"  * Worker Errors    : {len(errors)} failed tasks\n")

    lines.append("2. STAGE-1 3D PURE-GR CALIBRATION TABLE (PRIMARY APPROXIMANT)")
    lines.append("--------------------------------------------------------------------------------")
    first_apx = valid_approx[0]
    cal_map = {r["name"]: r for r in valid_results if r.get("approximant") == first_apx}
    lines.append(
        f"  {'Event Name':<18} {'Dets':<5} {'M1_cat':>7} {'M2_cat':>7} {'M1_cal':>7} {'M2_cal':>7} "
        f"{'dMc[%]':>7} {'dEta':>7} {'dChi':>6} {'SNR_raw':>8} {'SNR_cal':>8} {'S_PQG':>7}"
    )
    lines.append("  " + "-" * 110)
    for _, r in df_curated.iterrows():
        ev = cal_map.get(r["name"])
        if ev is not None:
            lines.append(
                f"  {r['name']:<18} {ev['det_tag']:<5} {ev['m1_cat']:>7.2f} {ev['m2_cat']:>7.2f} "
                f"{ev['m1_cal']:>7.2f} {ev['m2_cal']:>7.2f} {ev['dmc_rel_pct']:>+7.2f} {ev['deta_best']:>+7.4f} "
                f"{ev['dchi_best']:>+6.2f} {ev['snr_cat_wf']:>8.2f} {ev['snr_cal_wf']:>8.2f} {ev['scaling_factor']:>7.3f}"
            )
        else:
            s_pqg = compute_pqg_scaling_factor(
                r["mass_1_source"], r["mass_2_source"], r["chi_eff"], r["luminosity_distance"]
            )
            lines.append(
                f"  {r['name']:<18} {'NONE':<5} {r['mass_1_source']:>7.2f} {r['mass_2_source']:>7.2f} "
                f"{'nan':>7} {'nan':>7} {'nan':>7} {'nan':>7} {'nan':>6} {'nan':>8} {'nan':>8} {s_pqg:>7.3f}"
            )
    lines.append("")

    for m_key, m_cfg in DISPERSION_MODELS.items():
        lines.append(f"3. DISPERSION CHANNEL: {m_key} — {m_cfg['desc']}")
        lines.append("--------------------------------------------------------------------------------")
        for apx in valid_approx:
            lines.append(f"  >>> APPROXIMANT: {apx} <<<")
            lines.append(
                f"  {'Band Label':<22} {'ln B_glob':>11} {'kappa_med [rad]':>16} {'95% CI [rad]':>25} "
                f"{'0 in CI?':>9} {'r(S,lnB)':>9} {'Gate':>6} {'Z_RMS':>7}"
            )
            lines.append("  " + "-" * 112)
            for b_lbl, _, _, _ in FREQUENCY_BANDS:
                st = all_stats.get((m_key, apx, b_lbl))
                if st is None:
                    continue
                zero_in = "YES" if st["zero_in_ci"] else "NO"
                gate = "PASS" if st["corr_scaling_lnB"] > 0.5 else "FAIL"
                ci_str = f"[{st['kappa_95'][0]:+.4f}, {st['kappa_95'][1]:+.4f}]"
                lines.append(
                    f"  {b_lbl:<22} {st['global_ln_B']:>+11.3f} {st['kappa_med']:>+16.4f} {ci_str:>25} "
                    f"{zero_in:>9} {st['corr_scaling_lnB']:>+9.3f} {gate:>6} {st['z_score_rms']:>+7.2f}"
                )
            lines.append("")

    lines.append("4. DETAILED PER-BAND & TOP EVENT BREAKDOWN")
    lines.append("--------------------------------------------------------------------------------")
    for m_key in DISPERSION_MODELS:
        for apx in valid_approx:
            for b_lbl, fl, fh, fp in FREQUENCY_BANDS:
                st = all_stats.get((m_key, apx, b_lbl))
                if st is None:
                    continue
                lines.append(f"  [{m_key} | {apx} | {b_lbl} ({fl:.0f}-{fh:.0f} Hz, pivot={fp:.0f} Hz)]")
                lines.append(
                    f"    Global ln Z_GR = {st['global_log_Z_GR']:.3f} | Global ln Z_PQG = {st['global_log_Z_PQG']:.3f} | "
                    f"ln B_glob = {st['global_ln_B']:+.3f} (N={st['n_events']})"
                )
                lines.append(
                    f"    MAP kappa = {st['kappa_map']:+.4f} rad | Median = {st['kappa_med']:+.4f} rad | "
                    f"Mean GR SNR = {st['mean_whittle_snr']:.2f} | Pos lnB Frac = {100.0*st['pos_lnb_frac']:.1f}%"
                )
                ev_sorted = sorted(
                    st["events"], key=lambda x: x["models"][m_key]["bands"][b_lbl]["ln_B_event"], reverse=True
                )
                top_pos = ", ".join(
                    f"{e['name']}[{e['det_tag']}]({e['models'][m_key]['bands'][b_lbl]['ln_B_event']:+.2f})"
                    for e in ev_sorted[:5]
                )
                top_neg = ", ".join(
                    f"{e['name']}[{e['det_tag']}]({e['models'][m_key]['bands'][b_lbl]['ln_B_event']:+.2f})"
                    for e in ev_sorted[-3:]
                )
                lines.append(f"    Top Supporting Events  : {top_pos}")
                lines.append(f"    Top Disfavoring Events : {top_neg}\n")

    single_det_notes = [
        f"{r['name']} ({r['approximant']}): active={r['det_tag']} (fallback due to {', '.join(r['det_warnings'])})"
        for r in valid_results if r.get("det_warnings")
    ]
    if single_det_notes or errors:
        lines.append("5. DETECTOR FALLBACK NOTICES & EXECUTION WARNINGS")
        lines.append("--------------------------------------------------------------------------------")
        for note in single_det_notes:
            lines.append(f"  [FALLBACK] {note}")
        for err in errors:
            lines.append(f"  [ERROR]    {err}")
        lines.append("")

    lines.append("6. GENERATED DIAGNOSTIC PLOTS")
    lines.append("--------------------------------------------------------------------------------")
    for p in plot_paths:
        lines.append(f"  -> {p}")
    lines.append("================================================================================")

    with open(SUMMARY_FILENAME, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))

    print(f"[REPORT] Comprehensive v9 summary written to: {SUMMARY_FILENAME}")


def parse_args():
    detected_cores = os.cpu_count() or 2
    parser = argparse.ArgumentParser(description="NRSur7dq4 Full-Physics PQG LVK Pipeline v9")
    parser.add_argument("--csv", nargs="+", default=["events.csv"], help="Catalog CSV file(s)")
    parser.add_argument("--target-events", type=int, default=25, help="Number of curated stratified events (default: 25)")
    parser.add_argument("--min-snr", type=float, default=13.0, help="Minimum network SNR for event curation (default: 13.0)")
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
    print(
        f"[{PIPELINE_NAME}] Curated {len(df_curated)} stratified BBH events "
        f"(M_tot: {df_curated['total_mass_source'].min():.1f} - {df_curated['total_mass_source'].max():.1f} M_sun)."
    )

    t_start = time.time()
    prewarm_strain_cache(df_curated)

    tasks = []
    for _, row in df_curated.iterrows():
        row_dict = row.to_dict()
        for apx in valid_approx:
            tasks.append((row_dict, apx))

    total_tasks = len(tasks)
    print(f"[{PIPELINE_NAME}] Launching v9 NRSur7dq4 full-physics analysis across {total_tasks} tasks on {num_workers} workers...")

    raw_results = []
    ctx = mp.get_context("fork" if "fork" in mp.get_all_start_methods() else "spawn")

    with ctx.Pool(processes=num_workers) as pool:
        iterator = pool.imap_unordered(process_event_task, tasks, chunksize=1)
        if HAS_TQDM:
            pbar = tqdm(
                iterator,
                total=total_tasks,
                desc="v9 NRSur7dq4",
                unit="task",
                ncols=100,
                bar_format="{l_bar}{bar}| {n_fmt}/{total_fmt} [{elapsed}<{remaining}, {rate_fmt}]",
            )
            for res in pbar:
                raw_results.append(res)
                if res is not None and "name" in res:
                    pbar.set_postfix_str(f"Last: {res['name'][:11]}({res['approximant'][:9]})", refresh=False)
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
    for m_key in DISPERSION_MODELS:
        for apx in valid_approx:
            for b_lbl, _, _, _ in FREQUENCY_BANDS:
                all_stats[(m_key, apx, b_lbl)] = aggregate_inference(valid_results, m_key, apx, b_lbl)

    plot_paths = generate_diagnostic_plots(all_stats, valid_results, valid_approx)
    write_comprehensive_summary(
        all_stats, df_curated, valid_results, errors, valid_approx, args, cache_dir, cache_gb, elapsed_sec, plot_paths
    )
    print(f"[{PIPELINE_NAME}] Completed in {format_duration(elapsed_sec)}! Plots saved to ./{PLOT_DIR}/")


if __name__ == "__main__":
    main()