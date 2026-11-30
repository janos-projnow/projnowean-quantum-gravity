#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PQG_LVK_v9_NRSur7dq4_NullTest.py
===============================================================================
Strict Pure-GR Software Injection Null-Test Pipeline (v9) for Projnowean
Quantum Gravity (PQG).

Purpose & Scientific Rigor:
  - Identical mathematical, statistical, and computational architecture to
    PQG_LVK_v9_NRSur7dq4_FullPro.py (Stage-1 3D Pure-GR pre-calibration,
    Stage-2 12-angle polarization marginalization, 4x zero-padded IFFT time-shift
    marginalization, residual PN chirp-mass phase marginalization, and 241-point
    Fisher-weighted Gram-Schmidt orthogonalized dispersion grid).
  - Instead of real astrophysical strain segments around catalog GPS triggers,
    this null-test injects synthetic Pure-GR (kappa_true == 0.0) waveforms with
    randomized nuisance parameters (polarization psi_inj, coalescence phase
    phi_c_inj, coalescence time jitter dt_inj, SNR-calibrated luminosity distance,
    and realistic intrinsic parameter scatter) into either:
      (A) Off-source real LIGO H1/L1 noise segments (default: t0 - 64s, preserving
          authentic non-Gaussian detector PSDs, spectral lines, and glitches), or
      (B) Stationary colored Gaussian noise synthesized from the event's median-Welch
          PSD (--noise-mode gaussian).
  - Evaluates false-positive rates, false-alarm Bayes factor distributions,
    95% credible interval coverage of kappa_true = 0, and physical scaling gate
    r(S_PQG, ln B_i) leakage under the null hypothesis.
  - Outputs comprehensive English diagnostic reports (TXT + machine-readable JSON)
    and publication-grade multi-panel verification plots for physicists and AI
    post-analysis.
===============================================================================
"""

import os
import sys
import json

# Enforce single-threaded BLAS/OpenMP per worker to prevent CPU thrashing
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("LAL_DEBUG_LEVEL", "0")
os.environ.setdefault("LAL_DATA_PATH", "/home/pqg/gw-env/lib/share/lalsimulation")
os.environ.setdefault("LAL_DATADIR", "/home/pqg/gw-env/lib/share")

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
# PIPELINE CONSTANTS & PHYSICAL CONFIGURATION (IDENTICAL TO v9 PRODUCTION)
# ==============================================================================
PIPELINE_NAME = "PQG_LVK_v9_NRSur7dq4_NullTest"
SUMMARY_FILENAME = f"summary_{PIPELINE_NAME}.txt"
JSON_FILENAME = f"results_{PIPELINE_NAME}.json"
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

FETCH_WIN      = 32.0    # Total window around off-source anchor [s]
ON_PRE         = 3.5     # On-source start relative to injection t_inj [s]
ON_POST        = 0.5     # On-source end relative to injection t_inj [s] (T_obs = 4.0 s -> df = 0.25 Hz)
PSD_SEG_S      = 2.0     # Welch segment length [s] -> 0.5 Hz resolution
DT_MAX_S       = 0.015   # Coalescence time-shift marginalization window: [-15 ms, +15 ms]
IFFT_PAD_MULT  = 4       # 4x zero-padding -> dt_eff = dt / 4 (~0.061 ms sub-sample grid)
OFFSOURCE_SHIFT_S = -64.0  # Shift away from astrophysical merger trigger for pure background noise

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
    if not valid_approx:
        raise RuntimeError("No valid waveform approximants available in PyCBC/LAL.")
    return valid_approx


def configure_offline_cache(num_workers, valid_approx, args):
    astropy_cache = os.path.expanduser("~/.astropy/cache")
    os.environ["ASTROPY_CACHE_DIR"] = astropy_cache
    os.environ["GWPY_CACHE"] = os.environ.get("GWPY_CACHE", os.path.expanduser("~/.cache/gwpy"))

    astropy_files = glob.glob(os.path.join(astropy_cache, "**", "*"), recursive=True)
    astropy_size_gb = sum(
        os.path.getsize(f) for f in astropy_files if os.path.isfile(f)
    ) / (1024**3)

    print("=========================================================================")
    print(f"  [{PIPELINE_NAME}] STRICT PURE-GR SOFTWARE INJECTION NULL-TEST (v9)")
    print(f"  Injection Truth  : kappa_true = 0.0000 rad (Pure General Relativity)")
    print(f"  Injection Engine : {args.inj_approximant} | Noise Mode: {args.noise_mode}")
    print(f"  Random Seed      : {args.seed} | Off-Source Shift: {OFFSOURCE_SHIFT_S:+.1f} s")
    print(f"  CPU Cores / Pool : {os.cpu_count()} detected -> {num_workers} parallel workers")
    print(f"  Offline Cache    : {astropy_cache} ({astropy_size_gb:.2f} GB ready)")
    print(f"  Recovery Models  : {', '.join(valid_approx)}")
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


def prewarm_offsource_cache(df_curated):
    items = [
        (row["name"], float(row["gps"]) + OFFSOURCE_SHIFT_S, det)
        for _, row in df_curated.iterrows()
        for det in PRIMARY_DETECTORS
    ]
    ok_count = 0
    iterator = tqdm(items, desc="Off-Source Cache", unit="seg", ncols=100) if HAS_TQDM else items
    for _, t_bg, det in iterator:
        try:
            fetch_open_data_resilient(det, t_bg - FETCH_WIN / 2.0, t_bg + FETCH_WIN / 2.0, max_retries=4)
            ok_count += 1
        except Exception:
            pass
    print(f"[{PIPELINE_NAME}] Pre-warmed {ok_count}/{len(items)} off-source background segments.")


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


def synthesize_colored_gaussian_noise(N, dt, psd_interp, rng):
    freqs = np.fft.rfftfreq(N, d=dt)
    psd_vals = psd_interp(freqs)
    sigma_f = np.sqrt(0.25 * N * dt * np.maximum(psd_vals, 1e-52))
    re = rng.normal(0.0, 1.0, size=len(freqs)) * sigma_f
    im = rng.normal(0.0, 1.0, size=len(freqs)) * sigma_f
    im[0] = 0.0
    if N % 2 == 0:
        im[-1] = 0.0
    n_fft = re + 1j * im
    return np.fft.irfft(n_fft, n=N) / dt


def generate_pure_gr_injection_fd(
    inj_approximant,
    freqs_fft,
    dt,
    N,
    t0_offset,
    inj_params,
    det_index,
):
    m1_inj = inj_params["m1_inj"]
    m2_inj = inj_params["m2_inj"]
    s1x_inj = inj_params["s1x_inj"]
    s1y_inj = inj_params["s1y_inj"]
    s1z_inj = inj_params["s1z_inj"]
    s2z_inj = inj_params["s2z_inj"]
    inc_inj = inj_params["inc_inj"]
    psi_inj = inj_params["psi_inj"]
    phi_c_inj = inj_params["phi_c_inj"]
    dt_inj = inj_params["dt_inj"] + (0.0032 * det_index)

    df = 1.0 / (N * dt)
    f_max = freqs_fft[-1]

    if inj_approximant == "NRSur7dq4":
        f_low_nr = safe_nrsur_f_lower(m1_inj, m2_inj, base_f_lower=20.0)
        hp_td, hc_td = get_td_waveform(
            approximant="NRSur7dq4",
            mass1=float(m1_inj),
            mass2=float(m2_inj),
            spin1x=float(s1x_inj),
            spin1y=float(s1y_inj),
            spin1z=float(s1z_inj),
            spin2z=float(s2z_inj),
            inclination=float(inc_inj),
            coa_phase=float(phi_c_inj),
            delta_t=dt,
            f_lower=f_low_nr,
        )
        hp_raw = np.asarray(hp_td.numpy(), dtype=np.float64)
        hc_raw = np.asarray(hc_td.numpy(), dtype=np.float64)

        n_wf = len(hp_raw)
        if n_wf > 32:
            taper_len = max(8, int(0.10 * n_wf))
            ramp = 0.5 * (1.0 - np.cos(np.pi * np.arange(taper_len) / float(taper_len)))
            hp_raw[:taper_len] *= ramp
            hc_raw[:taper_len] *= ramp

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
        time_shift = np.exp(-2j * np.pi * freqs_fft * dt_inj)
        Hp_arr *= time_shift
        Hc_arr *= time_shift
    else:
        hp_fd, hc_fd = get_fd_waveform(
            approximant=inj_approximant,
            mass1=float(m1_inj),
            mass2=float(m2_inj),
            spin1x=float(s1x_inj),
            spin1y=float(s1y_inj),
            spin1z=float(s1z_inj),
            spin2z=float(s2z_inj),
            inclination=float(inc_inj),
            coa_phase=float(phi_c_inj),
            delta_f=df,
            f_lower=20.0,
            f_final=f_max,
        )
        Hp_arr = np.zeros_like(freqs_fft, dtype=np.complex128)
        Hc_arr = np.zeros_like(freqs_fft, dtype=np.complex128)
        n_copy = min(len(Hp_arr), len(hp_fd))
        Hp_arr[:n_copy] = hp_fd.numpy()[:n_copy]
        Hc_arr[:n_copy] = hc_fd.numpy()[:n_copy]
        phase_shift = np.exp(-2j * np.pi * freqs_fft * (t0_offset + dt_inj))
        Hp_arr *= phase_shift
        Hc_arr *= phase_shift

    f_plus = inj_params["f_plus"][det_index]
    f_cross = inj_params["f_cross"][det_index]
    h_det_f = f_plus * (
        np.cos(2.0 * psi_inj) * Hp_arr + np.sin(2.0 * psi_inj) * Hc_arr
    ) + f_cross * (
        -np.sin(2.0 * psi_inj) * Hp_arr + np.cos(2.0 * psi_inj) * Hc_arr
    )
    return h_det_f


def extract_background_and_inject_pure_gr(
    det,
    det_index,
    t0_catalog,
    inj_approximant,
    inj_params,
    noise_mode,
    rng,
):
    t_bg = t0_catalog + OFFSOURCE_SHIFT_S
    t_start = t_bg - FETCH_WIN / 2.0
    t_end   = t_bg + FETCH_WIN / 2.0
    h_full = fetch_open_data_resilient(det, t_start, t_end)
    dt = float(h_full.dt.value)
    fs = 1.0 / dt

    off_pre  = sanitize_strain_array(h_full.crop(t_bg - 15.5, t_bg - 4.0).value, f"{det}_bg_pre")
    off_post = sanitize_strain_array(h_full.crop(t_bg + 2.0,  t_bg + 15.5).value, f"{det}_bg_post")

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

    on_seg = h_full.crop(t_bg - ON_PRE, t_bg + ON_POST)
    y_bg_real = sanitize_strain_array(on_seg.value, f"{det}_bg_on_source")
    N = len(y_bg_real)
    T_obs = N * dt
    df = 1.0 / T_obs
    freqs_fft = np.fft.rfftfreq(N, d=dt)
    S_n = psd_interp(freqs_fft)

    if noise_mode == "gaussian":
        y_noise = synthesize_colored_gaussian_noise(N, dt, psd_interp, rng)
    else:
        y_noise = y_bg_real.copy()

    h_inj_f = generate_pure_gr_injection_fd(
        inj_approximant=inj_approximant,
        freqs_fft=freqs_fft,
        dt=dt,
        N=N,
        t0_offset=ON_PRE,
        inj_params=inj_params,
        det_index=det_index,
    )

    band_snr = (freqs_fft >= 20.0) & (freqs_fft <= 256.0)
    w_f = np.zeros_like(freqs_fft)
    w_f[band_snr] = 4.0 * df / S_n[band_snr]
    opt_snr_unit = float(np.sqrt(np.sum(w_f * (np.abs(h_inj_f) ** 2)))) + 1e-300
    target_det_snr = inj_params["target_det_snrs"][det_index]
    amp_scale = target_det_snr / opt_snr_unit
    h_inj_f_scaled = h_inj_f * amp_scale

    h_inj_td = np.fft.irfft(h_inj_f_scaled, n=N) / dt
    y_raw = y_noise + h_inj_td

    tukey_win = windows.tukey(N, alpha=0.10)
    win_norm = np.sqrt(np.mean(tukey_win ** 2))
    y_tapered = (y_raw * tukey_win) / win_norm

    Y_fft = np.fft.rfft(y_tapered) * dt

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
        "true_opt_snr": target_det_snr,
    }


def generate_gr_polarizations_fd(approximant, det_struct, m1, m2, chi_eff, base_f_lower=20.0):
    df = det_struct["df"]
    dt = det_struct["dt"]
    N = det_struct["N"]
    freqs_fft = det_struct["freqs_fft"]
    t0_offset = det_struct["t0_offset"]
    f_max = freqs_fft[-1]

    if m1 < m2:
        m1, m2 = m2, m1
    if (m1 / m2) > 3.98:
        m_tot = m1 + m2
        m1 = m_tot * (3.98 / 4.98)
        m2 = m_tot * (1.00 / 4.98)

    s1z = float(np.clip(chi_eff, -0.80, 0.80))
    s2z = float(np.clip(chi_eff, -0.80, 0.80))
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

        n_wf = len(hp_raw)
        if n_wf > 32:
            taper_len = max(8, int(0.10 * n_wf))
            ramp = 0.5 * (1.0 - np.cos(np.pi * np.arange(taper_len) / float(taper_len)))
            hp_raw[:taper_len] *= ramp
            hc_raw[:taper_len] *= ramp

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
    eta_c = float(np.clip(eta, 0.16, 0.25))
    m_tot = m_chirp / (eta_c ** 0.6)
    disc = max(0.0, 1.0 - 4.0 * eta_c)
    root = np.sqrt(disc)
    m1 = 0.5 * m_tot * (1.0 + root)
    m2 = 0.5 * m_tot * (1.0 - root)
    return m1, m2


def calibrate_gr_intrinsic_params_3d(approximant, det_structs, m1_cat, m2_cat, chi_cat):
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


def build_deterministic_injection_plan(df_curated, master_seed):
    plan = {}
    for idx, row in df_curated.iterrows():
        rng = np.random.default_rng(master_seed + 10007 * (idx + 1))
        m1_cat = float(row["mass_1_source"])
        m2_cat = float(row["mass_2_source"])
        chi_cat = float(row["chi_eff"])
        cat_snr = float(row.get("catalog_snr", 20.0))
        if not np.isfinite(cat_snr) or cat_snr < 12.0:
            cat_snr = 20.0

        mc_cat = chirp_mass_from_components(m1_cat, m2_cat)
        eta_cat = float(np.clip((m1_cat * m2_cat) / ((m1_cat + m2_cat) ** 2), 0.165, 0.25))
        mc_inj = mc_cat * (1.0 + float(rng.uniform(-0.035, 0.035)))
        eta_inj = float(np.clip(eta_cat + float(rng.uniform(-0.01, 0.01)), 0.165, 0.25))
        m1_inj, m2_inj = components_from_chirp_and_eta(mc_inj, eta_inj)

        s1z_inj = float(np.clip(chi_cat + rng.uniform(-0.08, 0.08), -0.75, 0.75))
        s2z_inj = float(np.clip(chi_cat + rng.uniform(-0.08, 0.08), -0.75, 0.75))
        chi_p = float(rng.uniform(0.0, 0.35))
        phi_spin = float(rng.uniform(0.0, 2.0 * np.pi))
        s1x_inj = chi_p * np.cos(phi_spin)
        s1y_inj = chi_p * np.sin(phi_spin)

        inc_inj = float(np.arccos(rng.uniform(-1.0, 1.0)))
        psi_inj = float(rng.uniform(0.0, np.pi))
        phi_c_inj = float(rng.uniform(0.0, 2.0 * np.pi))
        dt_inj = float(rng.uniform(-0.006, 0.006))

        theta_sky = float(rng.uniform(0.0, np.pi))
        phi_sky = float(rng.uniform(0.0, 2.0 * np.pi))
        fp_h1 = 0.5 * (1.0 + np.cos(theta_sky) ** 2) * np.cos(2.0 * phi_sky)
        fc_h1 = np.cos(theta_sky) * np.sin(2.0 * phi_sky)
        fp_l1 = -0.5 * (1.0 + np.cos(theta_sky) ** 2) * np.cos(2.0 * phi_sky + 0.45)
        fc_l1 = -np.cos(theta_sky) * np.sin(2.0 * phi_sky + 0.45)

        snr_h1 = cat_snr * float(rng.uniform(0.62, 0.78))
        snr_l1 = float(np.sqrt(max(10.0, cat_snr ** 2 - snr_h1 ** 2)))

        plan[row["name"]] = {
            "seed": int(master_seed + 10007 * (idx + 1)),
            "kappa_true": 0.0,
            "m1_inj": float(m1_inj),
            "m2_inj": float(m2_inj),
            "s1x_inj": float(s1x_inj),
            "s1y_inj": float(s1y_inj),
            "s1z_inj": float(s1z_inj),
            "s2z_inj": float(s2z_inj),
            "inc_inj": float(inc_inj),
            "psi_inj": float(psi_inj),
            "phi_c_inj": float(phi_c_inj),
            "dt_inj": float(dt_inj),
            "f_plus": [float(fp_h1), float(fp_l1)],
            "f_cross": [float(fc_h1), float(fc_l1)],
            "target_det_snrs": [float(snr_h1), float(snr_l1)],
            "target_net_snr": float(np.hypot(snr_h1, snr_l1)),
        }
    return plan


def process_null_event_task(args):
    row_dict, approximant, inj_params, inj_approximant, noise_mode = args
    name = row_dict["name"]
    t0 = float(row_dict["gps"])
    m1_cat = float(row_dict["mass_1_source"])
    m2_cat = float(row_dict["mass_2_source"])
    chi_cat = float(row_dict["chi_eff"])
    d_lum = float(row_dict["luminosity_distance"])

    rng = np.random.default_rng(inj_params["seed"] + hash(approximant) % 1000)

    try:
        det_structs = {}
        det_warnings = []
        for d_idx, det in enumerate(PRIMARY_DETECTORS):
            try:
                det_structs[det] = extract_background_and_inject_pure_gr(
                    det=det,
                    det_index=d_idx,
                    t0_catalog=t0,
                    inj_approximant=inj_approximant,
                    inj_params=inj_params,
                    noise_mode=noise_mode,
                    rng=rng,
                )
            except Exception as det_exc:
                det_warnings.append(f"{det}:{det_exc}")

        if not det_structs:
            raise RuntimeError("No valid background detector data available (" + "; ".join(det_warnings) + ")")

        active_dets = list(det_structs.keys())
        det_tag = "+".join(active_dets)

        m1_cal, m2_cal, chi_cal, dmc_rel, deta_best, dchi_best, snr_cat_wf, snr_cal_wf = (
            calibrate_gr_intrinsic_params_3d(approximant, det_structs, m1_cat, m2_cat, chi_cat)
        )
        scaling_factor = compute_pqg_scaling_factor(m1_cal, m2_cal, chi_cal, d_lum)

        H_pol_ffts = {
            det: generate_gr_polarizations_fd(approximant, det_structs[det], m1_cal, m2_cal, chi_cal, base_f_lower=20.0)
            for det in active_dets
        }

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

                norm_ev = simpson(rel_post_k, x=kappa_grid)
                pdf_ev = rel_post_k / (norm_ev + 1e-300)
                cdf_ev = np.cumsum(pdf_ev) * (kappa_grid[1] - kappa_grid[0])
                cdf_ev /= cdf_ev[-1]
                k_med_ev = float(np.interp(0.50, cdf_ev, kappa_grid))
                k_lo95_ev = float(np.interp(0.025, cdf_ev, kappa_grid))
                k_hi95_ev = float(np.interp(0.975, cdf_ev, kappa_grid))

                idx_best = int(np.argmax(log_L_kappa_tot))
                kappa_best = float(kappa_grid[idx_best])
                delta_rms = float(comb_rms_GR - comb_rms_PQG_prof[idx_best])
                rel_improv_pct = float(100.0 * (delta_rms / (comb_rms_GR + 1e-20)))

                band_outputs[band_label] = {
                    "kappa_best": kappa_best,
                    "kappa_med": k_med_ev,
                    "kappa_95": [k_lo95_ev, k_hi95_ev],
                    "zero_in_event_ci": bool(k_lo95_ev <= 0.0 <= k_hi95_ev),
                    "comb_rms_GR": float(comb_rms_GR),
                    "comb_rms_PQG_best": float(comb_rms_PQG_prof[idx_best]),
                    "delta_rms": delta_rms,
                    "rel_improv_pct": rel_improv_pct,
                    "net_snr_GR": float(net_snr_GR),
                    "log_Z_GR": float(log_L_GR_tot),
                    "log_Z_PQG": float(log_Z_PQG),
                    "ln_B_event": float(ln_B_event),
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
            "inj_params": inj_params,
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
            "scaling_factor": scaling_factor,
            "models": model_outputs,
            "psd_snapshot": psd_snapshot,
        }

    except Exception as exc:
        return {"error": f"{name} ({approximant}): {exc}"}


def aggregate_null_inference(valid_results, model_key, approximant, band_label):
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
    ev_zero_cov = np.array([r["models"][model_key]["bands"][band_label]["zero_in_event_ci"] for r in sub])

    mean_d = float(np.mean(deltas))
    std_d = float(np.std(deltas, ddof=1)) if len(deltas) > 1 else 0.0
    z_score = mean_d / (std_d / np.sqrt(len(deltas)) + 1e-30)
    p_val = 2.0 * (1.0 - 0.5 * (1.0 + erf(abs(z_score) / sqrt(2.0))))

    corr_s_lnb = float(np.corrcoef(s_vals, lnb_vals)[0, 1]) if len(sub) > 2 else np.nan
    pos_lnb_frac = float(np.mean(lnb_vals > 0.0))
    false_pos_gt5_frac = float(np.mean(lnb_vals > 5.0))
    event_ci_coverage = float(np.mean(ev_zero_cov))

    null_pass = bool((global_ln_B < 5.0) and (kappa_lo95 <= 0.0 <= kappa_hi95))

    return {
        "model_key": model_key,
        "approximant": approximant,
        "band_label": band_label,
        "n_events": len(sub),
        "kappa_grid": kappa_grid,
        "post_pdf": post_pdf,
        "global_log_Z_GR": float(global_log_Z_GR),
        "global_log_Z_PQG": float(global_log_Z_PQG),
        "global_ln_B": float(global_ln_B),
        "kappa_map": kappa_map,
        "kappa_med": kappa_med,
        "kappa_95": (kappa_lo95, kappa_hi95),
        "zero_in_ci": bool(kappa_lo95 <= 0.0 <= kappa_hi95),
        "null_pass": null_pass,
        "mean_delta_rms": mean_d,
        "mean_rel_improv_pct": float(np.mean(rel_pcts)),
        "mean_whittle_snr": float(np.mean(snrs)),
        "z_score_rms": float(z_score),
        "p_val_rms": float(p_val),
        "corr_scaling_lnB": corr_s_lnb,
        "pos_lnb_frac": pos_lnb_frac,
        "false_pos_gt5_frac": false_pos_gt5_frac,
        "event_ci_coverage": event_ci_coverage,
        "mean_lnB_event": float(np.mean(lnb_vals)),
        "std_lnB_event": float(np.std(lnb_vals, ddof=1)) if len(lnb_vals) > 1 else 0.0,
        "max_lnB_event": float(np.max(lnb_vals)),
        "min_lnB_event": float(np.min(lnb_vals)),
        "s_vals": s_vals,
        "lnb_vals": lnb_vals,
        "events": sub,
    }


def generate_null_diagnostic_plots(all_stats, valid_results, valid_approx):
    band_names = [b[0] for b in FREQUENCY_BANDS]
    model_keys = list(DISPERSION_MODELS.keys())
    plot_paths = []

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.0))
    first_apx = valid_approx[0]
    apx_events = [r for r in valid_results if r.get("approximant") == first_apx]

    for idx, det in enumerate(PRIMARY_DETECTORS):
        ax = axes[idx]
        n_det_ev = 0
        for r in apx_events:
            if det in r["psd_snapshot"]:
                fp, pp = r["psd_snapshot"][det]
                m = (fp >= 15.0) & (fp <= 512.0)
                ax.loglog(fp[m], np.sqrt(pp[m]), color="slateblue", alpha=0.25, lw=1.0)
                n_det_ev += 1
        for _, fl, fh, _ in FREQUENCY_BANDS:
            ax.axvline(fl, ls="--", lw=0.8, alpha=0.5)
            ax.axvline(fh, ls=":", lw=0.8, alpha=0.5)
        ax.set_title(rf"{det} Off-Source Background ASD ($N={n_det_ev}$)", fontsize=10.5, fontweight="bold")
        ax.set_xlabel("Frequency [Hz]", fontsize=9.5)
        if idx == 0:
            ax.set_ylabel(r"Strain ASD [$\mathrm{Hz}^{-1/2}$]", fontsize=9.5)
        ax.grid(True, which="both", ls="--", alpha=0.3)

    ax_snr = axes[2]
    snr_inj = [r["inj_params"]["target_net_snr"] for r in apx_events]
    snr_raw = [r["snr_cat_wf"] for r in apx_events]
    snr_cal = [r["snr_cal_wf"] for r in apx_events]
    ax_snr.scatter(snr_inj, snr_raw, c="gray", alpha=0.65, marker="s", s=40, label="Uncalibrated Catalog Template")
    ax_snr.scatter(snr_inj, snr_cal, c="darkorange", alpha=0.9, edgecolors="k", s=52, label="Stage-1 3D Calibrated (kappa=0)")
    lim_max = max(np.nanmax(snr_inj + snr_cal) * 1.1, 30.0)
    ax_snr.plot([0, lim_max], [0, lim_max], "k--", lw=1.1, label="Ideal Recovery (1:1)")
    ax_snr.set_title(f"Pure-GR Injection SNR Recovery ({first_apx})", fontsize=10.5, fontweight="bold")
    ax_snr.set_xlabel("Injected Pure-GR Network SNR", fontsize=9.5)
    ax_snr.set_ylabel("Recovered GR Template SNR", fontsize=9.5)
    ax_snr.legend(fontsize=8.0)
    ax_snr.grid(True, ls="--", alpha=0.35)

    plt.tight_layout()
    p1 = os.path.join(PLOT_DIR, "1_null_psd_and_gr_snr_recovery_v9.png")
    plt.savefig(p1, dpi=180)
    plt.close(fig)
    plot_paths.append(p1)

    fig, axes = plt.subplots(2, 2, figsize=(15.5, 9.2))
    x = np.arange(len(band_names))
    width = 0.8 / max(1, len(valid_approx))

    for row_i, m_key in enumerate(model_keys):
        for j, apx in enumerate(valid_approx):
            offset = (j - (len(valid_approx) - 1) / 2.0) * width
            lnbs = [all_stats[(m_key, apx, b)]["global_ln_B"] for b in band_names]
            corrs = [all_stats[(m_key, apx, b)]["corr_scaling_lnB"] for b in band_names]
            axes[row_i, 0].bar(x + offset, lnbs, width, label=apx, alpha=0.88)
            axes[row_i, 1].bar(x + offset, corrs, width, label=apx, alpha=0.88)

        axes[row_i, 0].axhline(0.0, color="black", lw=1.0, label=r"Null Ideal ($\ln B = 0$)")
        axes[row_i, 0].axhline(5.0, color="crimson", ls="--", lw=1.2, label=r"False-Positive Threshold ($\ln B = +5$)")
        axes[row_i, 0].set_xticks(x)
        axes[row_i, 0].set_xticklabels(band_names, rotation=18, ha="right", fontsize=8.5)
        axes[row_i, 0].set_ylabel(r"Null Global $\ln \mathcal{B}_{\mathrm{glob}}$", fontsize=9.5)
        axes[row_i, 0].set_title(f"{m_key}: Null-Test Global Log Bayes Factor", fontsize=10.5, fontweight="bold")
        axes[row_i, 0].legend(fontsize=8)
        axes[row_i, 0].grid(axis="y", ls="--", alpha=0.35)

        axes[row_i, 1].axhline(0.5, color="crimson", ls="--", lw=1.2, label="Spurious Gate Threshold ($r = 0.5$)")
        axes[row_i, 1].axhline(0.0, color="black", lw=0.9, label="Null Uncorrelated ($r = 0$)")
        axes[row_i, 1].set_xticks(x)
        axes[row_i, 1].set_xticklabels(band_names, rotation=18, ha="right", fontsize=8.5)
        axes[row_i, 1].set_ylabel(r"Null Leakage $r(S_{\mathrm{PQG}}, \ln \mathcal{B}_i)$", fontsize=9.5)
        axes[row_i, 1].set_title(f"{m_key}: Null Physical Scaling Leakage", fontsize=10.5, fontweight="bold")
        axes[row_i, 1].legend(fontsize=8)
        axes[row_i, 1].grid(axis="y", ls="--", alpha=0.35)

    plt.tight_layout()
    p2 = os.path.join(PLOT_DIR, "2_null_multiband_false_alarm_sweep_v9.png")
    plt.savefig(p2, dpi=180)
    plt.close(fig)
    plot_paths.append(p2)

    n_apx = len(valid_approx)
    fig, axes = plt.subplots(len(model_keys), n_apx, figsize=(5.3 * n_apx, 4.6 * len(model_keys)), squeeze=False)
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
            ax.axvline(0.0, color="black", ls="--", lw=1.5, label=r"Injected Truth ($\kappa_{\mathrm{true}}=0$)")
            ax.set_title(f"NULL: {m_key} — {apx}", fontsize=10, fontweight="bold")
            ax.set_xlabel(r"Recovered $\kappa_{\mathrm{PQG}}$ [rad]", fontsize=9.5)
            if col_j == 0:
                ax.set_ylabel("Global Posterior Density", fontsize=9.5)
            ax.legend(fontsize=7.5)
            ax.grid(True, ls="--", alpha=0.35)

    plt.tight_layout()
    p3 = os.path.join(PLOT_DIR, "3_null_kappa_posteriors_v9.png")
    plt.savefig(p3, dpi=180)
    plt.close(fig)
    plot_paths.append(p3)

    fig, axes = plt.subplots(len(model_keys), n_apx, figsize=(5.3 * n_apx, 4.4 * len(model_keys)), squeeze=False)
    for row_i, m_key in enumerate(model_keys):
        for col_j, apx in enumerate(valid_approx):
            ax = axes[row_i, col_j]
            wide_b = "Band4_Wide_20_256Hz"
            st = all_stats[(m_key, apx, wide_b)]
            ax.scatter(st["s_vals"], st["lnb_vals"], c="mediumseagreen", alpha=0.85, edgecolors="k", s=50)
            if len(st["s_vals"]) > 2:
                m_fit, c_fit = np.polyfit(st["s_vals"], st["lnb_vals"], 1)
                xs = np.linspace(np.min(st["s_vals"]), np.max(st["s_vals"]), 100)
                ax.plot(xs, m_fit * xs + c_fit, "r--", lw=1.4, label=rf"Fit ($r={st['corr_scaling_lnB']:+.3f}$)")
            ax.axhline(0.0, color="black", ls=":", lw=1.1, label=r"Null Baseline ($\ln B_i=0$)")
            ax.axhline(5.0, color="crimson", ls="--", lw=1.0, label="False-Alarm Gate (+5)")
            ax.set_title(f"NULL: {m_key} | {apx} [{wide_b}]", fontsize=9.2, fontweight="bold")
            ax.set_xlabel(r"Physical Scaling $S_{\mathrm{PQG}}(M, \chi_{\mathrm{eff}}, D_L)$", fontsize=9)
            if col_j == 0:
                ax.set_ylabel(r"Single-Event Null $\ln \mathcal{B}_i$", fontsize=9)
            ax.legend(fontsize=7.8)
            ax.grid(True, ls="--", alpha=0.35)

    plt.tight_layout()
    p4 = os.path.join(PLOT_DIR, "4_null_scaling_vs_event_lnB_v9.png")
    plt.savefig(p4, dpi=180)
    plt.close(fig)
    plot_paths.append(p4)

    return plot_paths


def write_null_summary_and_json(
    all_stats,
    df_curated,
    valid_results,
    errors,
    valid_approx,
    args,
    cache_dir,
    cache_gb,
    elapsed_sec,
    plot_paths,
):
    lines = []
    lines.append("================================================================================")
    lines.append("  PROJNOWEAN QUANTUM GRAVITY (PQG) — STRICT PURE-GR NULL-TEST ANALYSIS (v9)")
    lines.append(f"  Pipeline ID      : {PIPELINE_NAME}")
    lines.append(f"  Generated        : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')} | Runtime: {format_duration(elapsed_sec)}")
    lines.append("================================================================================\n")

    lines.append("1. NULL-TEST EXPERIMENTAL DESIGN & FALSIFICATION PROTOCOL")
    lines.append("--------------------------------------------------------------------------------")
    lines.append("  * Null Hypothesis  : kappa_true == 0.0000 rad (Exact General Relativity; zero dispersion)")
    lines.append(f"  * Injection Model  : {args.inj_approximant} (full precessing/HM Pure-GR waveforms)")
    lines.append(f"  * Background Noise : {args.noise_mode} (shifted {OFFSOURCE_SHIFT_S:+.1f} s from catalog GPS triggers)")
    lines.append(f"  * Master RNG Seed  : {args.seed} (deterministic per-event nuisance randomization)")
    lines.append("  * Nuisance Jitter  : dMc/Mc in [-3.5%, +3.5%], d_eta in [-0.01, +0.01], d_chi in [-0.08, +0.08],")
    lines.append("                       chi_p in [0, 0.35], isotropic cos(iota), psi in [0, pi), dt in [-6, +6] ms")
    lines.append(f"  * Recovery Models  : {', '.join(valid_approx)} (identical Stage-1 + Stage-2 v9 pipeline)")
    lines.append(f"  * Curated Subset   : N = {len(df_curated)} stratified BBH events (q <= 4.0, min SNR >= {args.min_snr})")
    lines.append(f"  * Offline Cache    : {cache_dir} ({cache_gb:.2f} GB)")
    lines.append(f"  * Worker Errors    : {len(errors)} failed tasks\n")

    lines.append("2. INJECTED PURE-GR PARAMETERS & STAGE-1 RECOVERY TABLE (PRIMARY APPROXIMANT)")
    lines.append("--------------------------------------------------------------------------------")
    first_apx = valid_approx[0]
    cal_map = {r["name"]: r for r in valid_results if r.get("approximant") == first_apx}
    lines.append(
        f"  {'Event Name':<18} {'Dets':<5} {'M1_inj':>7} {'M2_inj':>7} {'M1_cal':>7} {'M2_cal':>7} "
        f"{'dMc[%]':>7} {'SNR_inj':>8} {'SNR_raw':>8} {'SNR_cal':>8} {'S_PQG':>7}"
    )
    lines.append("  " + "-" * 105)
    for _, r in df_curated.iterrows():
        ev = cal_map.get(r["name"])
        if ev is not None:
            ip = ev["inj_params"]
            lines.append(
                f"  {r['name']:<18} {ev['det_tag']:<5} {ip['m1_inj']:>7.2f} {ip['m2_inj']:>7.2f} "
                f"{ev['m1_cal']:>7.2f} {ev['m2_cal']:>7.2f} {ev['dmc_rel_pct']:>+7.2f} "
                f"{ip['target_net_snr']:>8.2f} {ev['snr_cat_wf']:>8.2f} {ev['snr_cal_wf']:>8.2f} {ev['scaling_factor']:>7.3f}"
            )
        else:
            lines.append(
                f"  {r['name']:<18} {'NONE':<5} {'nan':>7} {'nan':>7} {'nan':>7} {'nan':>7} "
                f"{'nan':>7} {'nan':>8} {'nan':>8} {'nan':>8} {'nan':>7}"
            )
    lines.append("")

    for m_key, m_cfg in DISPERSION_MODELS.items():
        lines.append(f"3. NULL-TEST DISPERSION CHANNEL: {m_key} — {m_cfg['desc']}")
        lines.append("--------------------------------------------------------------------------------")
        for apx in valid_approx:
            lines.append(f"  >>> RECOVERY APPROXIMANT: {apx} <<<")
            lines.append(
                f"  {'Band Label':<22} {'ln B_glob':>11} {'kappa_med [rad]':>16} {'95% CI [rad]':>25} "
                f"{'0 in CI?':>9} {'r(S,lnB)':>9} {'FP>5':>6} {'NullStatus':>11}"
            )
            lines.append("  " + "-" * 116)
            for b_lbl, _, _, _ in FREQUENCY_BANDS:
                st = all_stats.get((m_key, apx, b_lbl))
                if st is None:
                    continue
                zero_in = "YES" if st["zero_in_ci"] else "NO"
                status = "PASS_NULL" if st["null_pass"] else "WARN_BIAS"
                fp_str = f"{100.0*st['false_pos_gt5_frac']:4.1f}%"
                ci_str = f"[{st['kappa_95'][0]:+.4f}, {st['kappa_95'][1]:+.4f}]"
                lines.append(
                    f"  {b_lbl:<22} {st['global_ln_B']:>+11.3f} {st['kappa_med']:>+16.4f} {ci_str:>25} "
                    f"{zero_in:>9} {st['corr_scaling_lnB']:>+9.3f} {fp_str:>6} {status:>11}"
                )
            lines.append("")

    lines.append("4. DETAILED PER-BAND NULL CALIBRATION & EXTREME FALSE-ALARM OUTLIERS")
    lines.append("--------------------------------------------------------------------------------")
    for m_key in DISPERSION_MODELS:
        for apx in valid_approx:
            for b_lbl, fl, fh, fp in FREQUENCY_BANDS:
                st = all_stats.get((m_key, apx, b_lbl))
                if st is None:
                    continue
                lines.append(f"  [NULL | {m_key} | {apx} | {b_lbl} ({fl:.0f}-{fh:.0f} Hz, pivot={fp:.0f} Hz)]")
                lines.append(
                    f"    Global ln Z_GR = {st['global_log_Z_GR']:.3f} | Global ln Z_PQG = {st['global_log_Z_PQG']:.3f} | "
                    f"ln B_glob = {st['global_ln_B']:+.3f} (N={st['n_events']})"
                )
                lines.append(
                    f"    MAP kappa = {st['kappa_map']:+.4f} rad | Median = {st['kappa_med']:+.4f} rad | "
                    f"Event 95% CI Coverage of 0 = {100.0*st['event_ci_coverage']:.1f}% | Z_RMS = {st['z_score_rms']:+.2f}"
                )
                lines.append(
                    f"    Single-Event ln B_i Stats: mean = {st['mean_lnB_event']:+.3f}, std = {st['std_lnB_event']:.3f}, "
                    f"range = [{st['min_lnB_event']:+.2f}, {st['max_lnB_event']:+.2f}], Pos Frac = {100.0*st['pos_lnb_frac']:.1f}%"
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
                lines.append(f"    Highest False-Positive Outliers : {top_pos}")
                lines.append(f"    Strongest GR-Favoring Events    : {top_neg}\n")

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

    lines.append("6. GENERATED DIAGNOSTIC PLOTS & MACHINE-READABLE ARTIFACTS")
    lines.append("--------------------------------------------------------------------------------")
    for p in plot_paths:
        lines.append(f"  -> {p}")
    lines.append(f"  -> {JSON_FILENAME} (full structured telemetry for AI/statistical post-analysis)")
    lines.append("================================================================================")

    with open(SUMMARY_FILENAME, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))

    json_payload = {
        "metadata": {
            "pipeline_id": PIPELINE_NAME,
            "generated_utc": datetime.utcnow().isoformat() + "Z",
            "runtime_seconds": round(elapsed_sec, 2),
            "kappa_true_rad": 0.0,
            "injection_approximant": args.inj_approximant,
            "noise_mode": args.noise_mode,
            "offsource_shift_seconds": OFFSOURCE_SHIFT_S,
            "master_seed": args.seed,
            "recovery_approximants": valid_approx,
            "target_events": len(df_curated),
            "worker_errors": errors,
        },
        "global_band_summaries": {},
        "event_level_records": [],
    }

    for (m_key, apx, b_lbl), st in all_stats.items():
        if st is None:
            continue
        key_str = f"{m_key}__{apx}__{b_lbl}"
        json_payload["global_band_summaries"][key_str] = {
            "model_key": m_key,
            "approximant": apx,
            "band_label": b_lbl,
            "n_events": st["n_events"],
            "global_log_Z_GR": st["global_log_Z_GR"],
            "global_log_Z_PQG": st["global_log_Z_PQG"],
            "global_ln_B": st["global_ln_B"],
            "kappa_map_rad": st["kappa_map"],
            "kappa_med_rad": st["kappa_med"],
            "kappa_95_ci_rad": list(st["kappa_95"]),
            "zero_in_global_ci": st["zero_in_ci"],
            "null_pass": st["null_pass"],
            "corr_scaling_lnB": st["corr_scaling_lnB"],
            "pos_lnb_fraction": st["pos_lnb_frac"],
            "false_positive_gt5_fraction": st["false_pos_gt5_frac"],
            "event_ci_coverage_of_zero": st["event_ci_coverage"],
            "z_score_rms": st["z_score_rms"],
            "p_val_rms": st["p_val_rms"],
            "mean_lnB_event": st["mean_lnB_event"],
            "std_lnB_event": st["std_lnB_event"],
            "min_lnB_event": st["min_lnB_event"],
            "max_lnB_event": st["max_lnB_event"],
        }

    for r in valid_results:
        ev_entry = {
            "name": r["name"],
            "recovery_approximant": r["approximant"],
            "detectors": r["det_tag"],
            "injected_pure_gr_params": r["inj_params"],
            "stage1_calibration": {
                "m1_cat": r["m1_cat"],
                "m2_cat": r["m2_cat"],
                "m1_cal": r["m1_cal"],
                "m2_cal": r["m2_cal"],
                "chi_cal": r["chi_cal"],
                "dmc_rel_pct": r["dmc_rel_pct"],
                "deta_best": r["deta_best"],
                "dchi_best": r["dchi_best"],
                "snr_cat_wf": r["snr_cat_wf"],
                "snr_cal_wf": r["snr_cal_wf"],
                "scaling_factor_S_PQG": r["scaling_factor"],
            },
            "dispersion_bands": {},
        }
        for m_key, m_data in r["models"].items():
            ev_entry["dispersion_bands"][m_key] = {}
            for b_lbl, b_data in m_data["bands"].items():
                ev_entry["dispersion_bands"][m_key][b_lbl] = {
                    k: v for k, v in b_data.items() if k != "log_L_kappa_profile"
                }
        json_payload["event_level_records"].append(ev_entry)

    with open(JSON_FILENAME, "w", encoding="utf-8") as jf:
        json.dump(json_payload, jf, indent=2)

    print(f"[REPORT] Null-test summary written to : {SUMMARY_FILENAME}")
    print(f"[REPORT] Machine-readable JSON written to: {JSON_FILENAME}")


def parse_args():
    detected_cores = os.cpu_count() or 2
    parser = argparse.ArgumentParser(description="Strict Pure-GR Software Injection Null-Test Pipeline (v9)")
    parser.add_argument("--csv", nargs="+", default=["events.csv"], help="Catalog CSV file(s)")
    parser.add_argument("--target-events", type=int, default=25, help="Number of curated stratified events (default: 25)")
    parser.add_argument("--min-snr", type=float, default=13.0, help="Minimum network SNR for event curation (default: 13.0)")
    parser.add_argument("--min-pastro", type=float, default=0.9, help="Minimum p_astro threshold (default: 0.9)")
    parser.add_argument("--workers", type=int, default=detected_cores, help="Multiprocessing worker count")
    parser.add_argument("--seed", type=int, default=20261118, help="Master random seed for Pure-GR injections")
    parser.add_argument(
        "--inj-approximant",
        type=str,
        default="IMRPhenomXPHM",
        choices=["NRSur7dq4", "IMRPhenomXPHM", "IMRPhenomXHM"],
        help="Waveform approximant used to synthesize Pure-GR (kappa=0) injections (default: IMRPhenomXPHM)",
    )
    parser.add_argument(
        "--noise-mode",
        type=str,
        default="offsource",
        choices=["offsource", "gaussian"],
        help="Background noise type: 'offsource' (real LIGO H1/L1 noise -64s from trigger) or 'gaussian' (PSD-colored Gaussian)",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    num_workers = max(1, int(args.workers))
    valid_approx = verify_available_approximants()
    cache_dir, cache_gb = configure_offline_cache(num_workers, valid_approx, args)

    df_curated = curate_smart_catalog(
        csv_paths=args.csv,
        target_events=args.target_events,
        min_snr=args.min_snr,
        min_pastro=args.min_pastro,
    )
    print(
        f"[{PIPELINE_NAME}] Curated {len(df_curated)} stratified BBH archetypes "
        f"(M_tot: {df_curated['total_mass_source'].min():.1f} - {df_curated['total_mass_source'].max():.1f} M_sun)."
    )

    injection_plan = build_deterministic_injection_plan(df_curated, master_seed=args.seed)

    t_start = time.time()
    prewarm_offsource_cache(df_curated)

    tasks = []
    for _, row in df_curated.iterrows():
        row_dict = row.to_dict()
        inj_params = injection_plan[row_dict["name"]]
        for apx in valid_approx:
            tasks.append((row_dict, apx, inj_params, args.inj_approximant, args.noise_mode))

    total_tasks = len(tasks)
    print(f"[{PIPELINE_NAME}] Launching v9 Pure-GR Null-Test across {total_tasks} tasks on {num_workers} workers...")

    raw_results = []
    ctx = mp.get_context("fork" if "fork" in mp.get_all_start_methods() else "spawn")

    with ctx.Pool(processes=num_workers) as pool:
        iterator = pool.imap_unordered(process_null_event_task, tasks, chunksize=1)
        if HAS_TQDM:
            pbar = tqdm(
                iterator,
                total=total_tasks,
                desc="v9 NullTest",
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
                all_stats[(m_key, apx, b_lbl)] = aggregate_null_inference(valid_results, m_key, apx, b_lbl)

    plot_paths = generate_null_diagnostic_plots(all_stats, valid_results, valid_approx)
    write_null_summary_and_json(
        all_stats, df_curated, valid_results, errors, valid_approx, args, cache_dir, cache_gb, elapsed_sec, plot_paths
    )
    print(f"[{PIPELINE_NAME}] Completed in {format_duration(elapsed_sec)}! Plots saved to ./{PLOT_DIR}/")


if __name__ == "__main__":
    main()