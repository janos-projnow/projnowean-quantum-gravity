#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PQG_LVK_NG_v1.py
===============================================================================
Next-Generation Projnowean Quantum Gravity (PQG) LVK Bayesian Pipeline (NG-v1)
Single-Pass Joint Astrophysical Measurement & Pure-GR Software Injection Null-Test
Engine: Full-Physics Numerical Relativity Surrogate (NRSur7dq4)

Scientific & Architectural Design (LIGO/Virgo/KAGRA Standard):
  1. Cache-Aware Open-Data Ingestion:
     - Inspects local ~/.astropy/cache and GWpy caches prior to any network I/O;
       reuses pre-fetched 101+ GB strain archives seamlessly and downloads missing
       segments only on demand with exponential backoff.
  2. PQG-Targeted Event Selection (events.csv):
     - Selects clean, high-SNR (network SNR >= 14), high-purity (p_astro >= 0.95),
       massive BBH mergers (M_tot >= 55 M_sun, mass ratio q = m1/m2 <= 4.0) where
       (a) PQG lattice dispersion (dPhi ~ (f * l_P)^2) is theoretically maximized, and
       (b) NRSur7dq4 operates strictly inside its ~4300 M calibration domain without
           low-mass truncation artifacts.
  3. Fast Coarse-to-Fine 3D GR Pre-Calibration & True Detector Geometry:
     - Uses physical PyCBC Detector('H1') and Detector('L1') antenna patterns
       (F_+, F_x) and Earth-rotation time-of-flight delays.
     - Calibrates intrinsic GR parameters (dMc/Mc, d_eta, d_chi) at kappa = 0 via a
       two-stage coarse-to-fine search (~10x faster than v9) with analytical
       marginalization over polarization angle psi, coalescence phase phi_c, and
       sub-sample arrival time tau (4x zero-padded IFFT).
  4. Occam-Penalized Bayesian Evidence & Z-Factor Inference:
     - Evaluates Fisher-weighted Gram-Schmidt orthogonalized dispersion bases
       (Model A: quadratic f^2; Model B: cubic f^3) orthogonalized against
       {1, f, f^(-5/3)} to prevent degeneracy with time, phase, and chirp mass.
     - Applies explicit Occam-factor penalties (Laplace/Savage-Dickey volume
       correction) and computes ensemble Z-scores (Z_RMS and Z_lnB) to prevent
       single-outlier dominance.
  5. Single-Pass Strict Pure-GR Null-Test (kappa_true == 0):
     - Runs in the same execution pass on off-source LIGO H1/L1 noise segments
       (t_trigger - 64 s, preserving authentic detector lines and non-Gaussianity),
       injecting randomized precessing NRSur7dq4 Pure-GR signals with full sky/
       inclination/spin scatter to quantify false-alarm rates and Z-factor leakage.
  6. Dual-Audience Reporting (summary_PQG_LVK_NG_v1.txt + results_PQG_LVK_NG_v1.json):
     - Generates a clear, self-contained physical report readable from scratch by
       both gravitational-wave physicists and AI post-analysis pipelines.
===============================================================================
"""

import os
import sys
import json
import glob
import time
import random
import argparse
import warnings
import multiprocessing as mp
from datetime import datetime, timezone
from math import erf, sqrt

# Enforce single-threaded BLAS/OpenMP per worker process to avoid CPU thrashing
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("LAL_DEBUG_LEVEL", "0")
os.environ.setdefault("LAL_DATA_PATH", "/home/pqg/gw-env/lib/share/lalsimulation")
os.environ.setdefault("LAL_DATADIR", "/home/pqg/gw-env/lib/share")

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
    from pycbc.waveform import get_td_waveform
    from pycbc.detector import Detector
except ImportError as exc:
    print(f"[FATAL] Missing required gravitational-wave library: {exc}")
    sys.exit(1)

try:
    from tqdm import tqdm
    HAS_TQDM = True
except ImportError:
    HAS_TQDM = False

# ==============================================================================
# PIPELINE CONSTANTS & PHYSICAL CONFIGURATION
# ==============================================================================
PIPELINE_NAME = "PQG_LVK_NG_v1"
SUMMARY_FILENAME = f"summary_{PIPELINE_NAME}.txt"
JSON_FILENAME = f"results_{PIPELINE_NAME}.json"
PLOT_DIR = f"plots_{PIPELINE_NAME}"
os.makedirs(PLOT_DIR, exist_ok=True)

# Reference astrophysical scales for PQG coupling normalization
M_REF_MSUN = 65.0
D_REF_MPC  = 1000.0
MTSUN_S    = 4.925490947641267e-06  # G * M_sun / c^3 [seconds]

APPROXIMANT = "NRSur7dq4"
DETECTORS = ["H1", "L1"]

# Multi-band frequency decomposition to separate inspiral systematics from
# high-frequency merger/ringdown PQG dispersion regime
FREQUENCY_BANDS = [
    ("Band1_Inspiral_25_110Hz",  25.0, 110.0,  60.0),
    ("Band2_Merger_45_220Hz",    45.0, 220.0, 105.0),
    ("Band3_HighFreq_65_256Hz",  65.0, 256.0, 130.0),
    ("Band4_FullBand_20_256Hz",  20.0, 256.0,  90.0),
]

# Time-series windowing & spectral estimation parameters
FETCH_WIN_S       = 32.0    # +/- 16 s around trigger/off-source anchor
ON_PRE_S          = 3.5     # 3.5 s pre-merger -> T_obs = 4.0 s (df = 0.25 Hz)
ON_POST_S         = 0.5     # 0.5 s post-merger ringdown
PSD_SEG_S         = 2.0     # Welch segment length [s] (0.5 Hz resolution)
DT_MAX_S          = 0.015   # Coalescence time marginalization [-15 ms, +15 ms]
IFFT_PAD_MULT     = 4       # 4x zero-padding -> ~0.061 ms sub-sample resolution
OFFSOURCE_SHIFT_S = -64.0   # Off-source background shift for Pure-GR Null-Test

# Marginalization grids (vectorized in 2D batch FFT)
N_PSI_GRID = 12
PSI_GRID   = np.linspace(0.0, np.pi, N_PSI_GRID, endpoint=False)
PN_ALPHA_MAX = 1.00
PN_ALPHA_N   = 11
PN_ALPHAS    = np.linspace(-PN_ALPHA_MAX, PN_ALPHA_MAX, PN_ALPHA_N)

# PQG Dispersion Models with explicit Occam prior scales
DISPERSION_MODELS = {
    "ModelA_PQG_Quad_f2": {
        "desc": "PQG Lattice Quadratic Dispersion (DeltaPhi ~ kappa * S_PQG * f^2 _|_ {1, f, f^-5/3})",
        "power": 2.0,
        "k_min": -1.5,
        "k_max":  1.5,
        "k_n":    181,   # dk = 0.01667 rad
        "prior_sigma": 0.50,  # Gaussian Occam prior width [rad]
    },
    "ModelB_PQG_Cubic_f3": {
        "desc": "PQG Lattice Cubic LV Dispersion (DeltaPhi ~ kappa * S_PQG * f^3 _|_ {1, f, f^-5/3})",
        "power": 3.0,
        "k_min": -1.5,
        "k_max":  1.5,
        "k_n":    181,   # dk = 0.01667 rad
        "prior_sigma": 0.50,
    },
}

_MEM_STRAIN_CACHE = {}


def format_duration(seconds):
    if seconds < 0 or not np.isfinite(seconds):
        return "--:--"
    m, s = divmod(int(seconds), 60)
    h, m = divmod(m, 60)
    return f"{h:d}h {m:02d}m {s:02d}s" if h > 0 else f"{m:02d}m {s:02d}s"


def safe_nrsur_f_lower(m1, m2, base_f_lower=20.0):
    """
    Computes the minimum safe starting GW frequency so that NRSur7dq4 stays
    strictly within its ~4300 M numerical relativity surrogate duration limit:
      f_min_NR ~ 0.0053 / (M_tot * G*M_sun/c^3).
    """
    m_tot = float(m1 + m2)
    f_nr_limit = 0.0053 / max(m_tot * MTSUN_S, 1e-6)
    return float(max(base_f_lower, np.ceil(f_nr_limit * 2.0) / 2.0))


def verify_environment_and_cache(num_workers):
    """
    Verifies that NRSur7dq4.h5 is properly loaded by LALSimulation and inspects
    the local Astropy/GWpy open-data cache (~101 GB) to avoid redundant downloads.
    """
    try:
        hp, _ = get_td_waveform(
            approximant=APPROXIMANT,
            mass1=45.0,
            mass2=35.0,
            spin1z=0.1,
            spin2z=0.1,
            delta_t=1.0 / 4096.0,
            f_lower=20.0,
        )
        if len(hp) < 16:
            raise RuntimeError("NRSur7dq4 returned empty waveform.")
    except Exception as exc:
        raise RuntimeError(
            f"NRSur7dq4 initialization failed ({exc}). Check LAL_DATA_PATH={os.environ.get('LAL_DATA_PATH')}."
        )

    astropy_cache = os.path.expanduser("~/.astropy/cache")
    os.environ["ASTROPY_CACHE_DIR"] = astropy_cache
    os.environ["GWPY_CACHE"] = os.environ.get("GWPY_CACHE", os.path.expanduser("~/.cache/gwpy"))

    cache_files = glob.glob(os.path.join(astropy_cache, "**", "*"), recursive=True)
    cache_gb = sum(os.path.getsize(f) for f in cache_files if os.path.isfile(f)) / (1024 ** 3)

    print("================================================================================")
    print(f"  [{PIPELINE_NAME}] NEXT-GENERATION PQG LVK BAYESIAN PIPELINE (NRSur7dq4)")
    print(f"  Waveform Engine   : {APPROXIMANT} (Full 7D Precessing Numerical Relativity Surrogate)")
    print(f"  Parallel Workers  : {num_workers} / {os.cpu_count()} CPU cores")
    print(f"  Astropy Cache     : {astropy_cache} ({cache_gb:.2f} GB verified on disk)")
    print(f"  Execution Mode    : Single-Pass Joint Real-Data + Pure-GR Null-Test")
    print("================================================================================")
    return astropy_cache, cache_gb


def select_pqg_relevant_events(
    csv_paths,
    target_events=24,
    min_snr=14.0,
    min_pastro=0.95,
    min_mtot=55.0,
    max_mtot=260.0,
):
    """
    Selects astrophysical BBH events from events.csv that maximize sensitivity to
    Projnowean Quantum Gravity (PQG) lattice dispersion while guaranteeing strict
    validity of NRSur7dq4:
      - High network SNR (>= 14) & high astrophysical probability (p_astro >= 0.95)
      - Total source mass M_tot >= 55 M_sun (ensures strong merger/ringdown power
        and guarantees f_min_NR <= 18.5 Hz so 20 Hz start never triggers domain errors)
      - Mass ratio q = m1 / m2 <= 3.85 (comfortably inside NRSur7dq4 q <= 4.0 bound,
        leaving headroom for Stage-1 mass-ratio calibration).
    """
    dfs = []
    for path in csv_paths:
        if os.path.exists(path):
            part = pd.read_csv(path)
            part["source_file"] = os.path.basename(path)
            dfs.append(part)
        else:
            print(f"[CATALOG][WARN] CSV not found, skipping: {path}")

    if not dfs:
        raise FileNotFoundError("No valid catalog CSV file found.")

    df = pd.concat(dfs, ignore_index=True)
    if "name" in df.columns:
        df = df.drop_duplicates(subset=["name"], keep="first")

    df = df.dropna(subset=["name", "gps", "mass_1_source", "mass_2_source"]).copy()

    for col in ("mass_1_source", "mass_2_source", "gps"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["chi_eff"] = pd.to_numeric(df.get("chi_eff", 0.0), errors="coerce").fillna(0.0)
    df["luminosity_distance"] = pd.to_numeric(
        df.get("luminosity_distance", D_REF_MPC), errors="coerce"
    ).fillna(D_REF_MPC)
    df["catalog_snr"] = pd.to_numeric(
        df.get("network_matched_filter_snr", np.nan), errors="coerce"
    )
    df["p_astro"] = pd.to_numeric(df.get("p_astro", 1.0), errors="coerce").fillna(1.0)

    # Filter for clean, high-confidence detections
    df = df[(df["catalog_snr"] >= min_snr) & (df["p_astro"] >= min_pastro)].copy()

    # Enforce m1 >= m2 ordering
    m1_raw = np.maximum(df["mass_1_source"].values, df["mass_2_source"].values)
    m2_raw = np.minimum(df["mass_1_source"].values, df["mass_2_source"].values)
    df["mass_1_source"] = m1_raw
    df["mass_2_source"] = m2_raw
    df["total_mass_source"] = m1_raw + m2_raw
    df["mass_ratio_q"] = m1_raw / np.maximum(m2_raw, 1e-6)

    # PQG sensitivity & NRSur7dq4 domain filter
    df = df[
        (df["total_mass_source"] >= min_mtot)
        & (df["total_mass_source"] <= max_mtot)
        & (df["mass_ratio_q"] <= 3.85)
    ].copy()

    # Rank by a combined PQG-observability score: SNR * (M_tot / 65)^0.5
    df["pqg_priority"] = df["catalog_snr"] * np.sqrt(df["total_mass_source"] / M_REF_MSUN)
    df = df.sort_values(by="pqg_priority", ascending=False)

    # Stratify across 3 mass regimes (Intermediate, Heavy, Very Heavy) to test mass scaling
    if len(df) > target_events:
        df["mass_stratum"] = pd.qcut(
            df["total_mass_source"], q=3, labels=["MidHeavy", "Heavy", "UltraHeavy"], duplicates="drop"
        )
        per_bin = max(1, target_events // df["mass_stratum"].nunique())
        selected = [grp.head(per_bin) for _, grp in df.groupby("mass_stratum", observed=False)]
        df_sel = pd.concat(selected).drop_duplicates(subset=["name"])
        if len(df_sel) < target_events:
            extra = df[~df["name"].isin(df_sel["name"])].head(target_events - len(df_sel))
            df_sel = pd.concat([df_sel, extra])
        df = df_sel.head(target_events)

    return df.sort_values(by="total_mass_source", ascending=True).reset_index(drop=True)


def compute_pqg_scaling_factor(m1, m2, chi_eff, d_lum):
    """
    Theoretical PQG phase-dispersion scaling factor:
      S_PQG(M, chi, D_L) = (M_tot / M_ref)^0.7 * (1 + 0.5 * chi_eff) * (D_L / D_ref)^0.2
    """
    m_tot = m1 + m2
    mass_term = (m_tot / M_REF_MSUN) ** 0.7
    spin_term = max(0.15, 1.0 + 0.5 * chi_eff)
    dist_term = (max(20.0, d_lum) / D_REF_MPC) ** 0.2
    return float(mass_term * spin_term * dist_term)


def fetch_strain_cached(det, t_start, t_end, max_retries=4):
    """
    Retrieves LIGO strain data from in-memory or ~/.astropy/cache first;
    downloads from GWOSC only if the segment is missing from local cache.
    """
    key = (det, round(float(t_start), 3), round(float(t_end), 3))
    if key in _MEM_STRAIN_CACHE:
        return _MEM_STRAIN_CACHE[key], True

    last_err = None
    for attempt in range(max_retries):
        try:
            # cache=True checks ~/.astropy/cache transparently before hitting network
            ts = TimeSeries.fetch_open_data(det, t_start, t_end, cache=True)
            _MEM_STRAIN_CACHE[key] = ts
            return ts, False
        except Exception as exc:
            last_err = exc
            if attempt < max_retries - 1:
                time.sleep(0.6 * (2 ** attempt) + random.uniform(0.05, 0.25))
    raise RuntimeError(f"GWOSC/Cache fetch failed for {det} [{t_start}, {t_end}]: {last_err}")


def verify_and_warm_all_segments(df_events):
    """
    Verifies local cache presence for both real on-source segments (t0) and
    off-source null-test background segments (t0 - 64 s), downloading only
    missing segments prior to multiprocessing dispatch.
    """
    segments = []
    for _, row in df_events.iterrows():
        t0 = float(row["gps"])
        for det in DETECTORS:
            segments.append((row["name"], "REAL", det, t0 - FETCH_WIN_S / 2.0, t0 + FETCH_WIN_S / 2.0))
            t_bg = t0 + OFFSOURCE_SHIFT_S
            segments.append((row["name"], "NULL", det, t_bg - FETCH_WIN_S / 2.0, t_bg + FETCH_WIN_S / 2.0))

    ok_count = 0
    iterator = tqdm(segments, desc="Cache Check/Warm", unit="seg", ncols=100) if HAS_TQDM else segments
    for _, _, det, ts_0, ts_1 in iterator:
        try:
            fetch_strain_cached(det, ts_0, ts_1, max_retries=3)
            ok_count += 1
        except Exception:
            pass
    print(f"[{PIPELINE_NAME}] Verified/warmed {ok_count}/{len(segments)} strain segments (Real + Null-Test).")


def sanitize_strain(arr, label=""):
    arr = np.asarray(arr, dtype=np.float64)
    bad = ~np.isfinite(arr)
    if np.all(bad) or len(arr) < 16:
        raise ValueError(f"Empty or NaN strain segment ({label})")
    if np.any(bad):
        if np.mean(bad) > 0.05:
            raise ValueError(f"Excessive NaNs ({100.0 * np.mean(bad):.1f}%) in {label}")
        idx = np.arange(len(arr))
        arr = np.interp(idx, idx[~bad], arr[~bad])
    if np.std(arr) <= 1e-35:
        raise ValueError(f"Flat-line / zero-variance dropout in {label}")
    return arr


def build_detector_segment(det, t_anchor):
    """
    Extracts a 4.0 s on-source window around t_anchor and estimates the local
    power spectral density (PSD) from flanking off-source segments using
    median-averaged Welch periodograms (robust against transient glitches).
    """
    h_full, _ = fetch_strain_cached(det, t_anchor - FETCH_WIN_S / 2.0, t_anchor + FETCH_WIN_S / 2.0)
    dt = float(h_full.dt.value)
    fs = 1.0 / dt

    off_pre  = sanitize_strain(h_full.crop(t_anchor - 15.5, t_anchor - 4.0).value, f"{det}_pre")
    off_post = sanitize_strain(h_full.crop(t_anchor + 2.0,  t_anchor + 15.5).value, f"{det}_post")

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
    psd_vals = np.maximum(psd_vals, np.median(valid_psd) * 1e-6)

    psd_interp = interp1d(
        freqs_psd, psd_vals, kind="linear", bounds_error=False, fill_value=(psd_vals[0], psd_vals[-1])
    )

    on_seg = h_full.crop(t_anchor - ON_PRE_S, t_anchor + ON_POST_S)
    y_raw = sanitize_strain(on_seg.value, f"{det}_on")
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
        "t0_offset": ON_PRE_S,
        "y_raw": y_raw,
        "freqs_fft": freqs_fft,
        "Y_fft": Y_fft,
        "S_n": S_n,
        "freqs_psd": freqs_psd,
        "psd_vals": psd_vals,
    }


def generate_nrsur_polarizations_fd(
    det_struct,
    m1,
    m2,
    chi_eff,
    s1x=0.05,
    s1y=0.0,
    inc=0.45,
    coa_phase=0.0,
    extra_dt=0.0,
):
    """
    Generates frequency-domain (H_+, H_x) polarizations from NRSur7dq4 with
    automatic mass-ratio clamping (q <= 3.95) and dynamic safe f_lower scaling.
    """
    dt = det_struct["dt"]
    N = det_struct["N"]
    freqs_fft = det_struct["freqs_fft"]
    t0_offset = det_struct["t0_offset"]

    if m1 < m2:
        m1, m2 = m2, m1
    if (m1 / m2) > 3.95:
        m_tot = m1 + m2
        m1 = m_tot * (3.95 / 4.95)
        m2 = m_tot * (1.00 / 4.95)

    s1z = float(np.clip(chi_eff, -0.80, 0.80))
    s2z = float(np.clip(chi_eff, -0.80, 0.80))
    f_low_nr = safe_nrsur_f_lower(m1, m2, base_f_lower=20.0)

    hp_td, hc_td = get_td_waveform(
        approximant=APPROXIMANT,
        mass1=float(m1),
        mass2=float(m2),
        spin1x=float(s1x),
        spin1y=float(s1y),
        spin1z=s1z,
        spin2z=s2z,
        inclination=float(inc),
        coa_phase=float(coa_phase),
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

    if abs(extra_dt) > 0.0:
        shift = np.exp(-2j * np.pi * freqs_fft * extra_dt)
        Hp_arr *= shift
        Hc_arr *= shift

    return Hp_arr, Hc_arr


def chirp_mass_from_components(m1, m2):
    return ((m1 * m2) ** 0.6) / ((m1 + m2) ** 0.2)


def components_from_chirp_and_eta(m_chirp, eta):
    eta_c = float(np.clip(eta, 0.162, 0.25))
    m_tot = m_chirp / (eta_c ** 0.6)
    disc = max(0.0, 1.0 - 4.0 * eta_c)
    root = np.sqrt(disc)
    return 0.5 * m_tot * (1.0 + root), 0.5 * m_tot * (1.0 - root)


def fast_calibrate_gr_3d(det_structs, m1_cat, m2_cat, chi_cat):
    """
    STAGE 1 (Fast Coarse-to-Fine 3D Pure-GR Pre-Calibration at kappa == 0):
      - Evaluates ~45 NRSur7dq4 templates instead of ~250 (6x speedup) by using
        a coarse 2D (dMc/Mc, d_chi) sweep followed by local (d_eta, dMc/Mc)
        refinement, keeping M_tot >= 48 M_sun so NRSur7dq4 never hits its
        duration boundary.
    """
    active_dets = list(det_structs.keys())
    mc_cat = chirp_mass_from_components(m1_cat, m2_cat)
    eta_cat = float(np.clip((m1_cat * m2_cat) / ((m1_cat + m2_cat) ** 2), 0.165, 0.25))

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
    cos2_p = np.cos(2.0 * psi_probe)[:, None]
    sin2_p = np.sin(2.0 * psi_probe)[:, None]

    def eval_net_snr(m1_try, m2_try, chi_try):
        if (m1_try + m2_try) < 48.0 or (m1_try / m2_try) > 3.92:
            return -1.0
        snr_sq_sum = 0.0
        for det in active_dets:
            ds = det_structs[det]
            w_f, N_pad, shift_idx = det_prep[det]
            Hp, Hc = generate_nrsur_polarizations_fd(ds, m1_try, m2_try, chi_try)
            # Vectorized evaluation across all 6 polarization probes simultaneously
            H_bank = cos2_p * Hp[None, :] + sin2_p * Hc[None, :]
            hh_vec = np.sum(w_f[None, :] * (np.abs(H_bank) ** 2), axis=1) + 1e-300
            cross_bank = (w_f * ds["Y_fft"])[None, :] * np.conj(H_bank)
            z_full = np.fft.irfft(cross_bank, n=N_pad, axis=1) * N_pad
            peak_z = np.max(np.abs(z_full[:, shift_idx]), axis=1)
            snr_sq_sum += float(np.max((peak_z ** 2) / hh_vec))
        return np.sqrt(snr_sq_sum)

    snr_cat = eval_net_snr(m1_cat, m2_cat, chi_cat)
    best_snr = snr_cat
    best_params = (m1_cat, m2_cat, chi_cat, 0.0, 0.0, 0.0)

    # Step 1: Coarse (dMc/Mc, d_chi) grid (9 x 3 = 27 templates)
    for dmc_rel in np.linspace(-0.06, 0.06, 9):
        mc_try = mc_cat * (1.0 + dmc_rel)
        m1_try, m2_try = components_from_chirp_and_eta(mc_try, eta_cat)
        for dchi in (-0.12, 0.0, 0.12):
            chi_try = float(np.clip(chi_cat + dchi, -0.75, 0.75))
            s = eval_net_snr(m1_try, m2_try, chi_try)
            if s > best_snr:
                best_snr = s
                best_params = (m1_try, m2_try, chi_try, dmc_rel, 0.0, dchi)

    # Step 2: Symmetric mass-ratio (eta) & fine chirp-mass refinement (~18 templates)
    _, _, chi_b, dmc_b, _, dchi_b = best_params
    for deta in (-0.018, -0.008, 0.0, 0.008):
        eta_try = float(np.clip(eta_cat + deta, 0.165, 0.25))
        for dmc_off in (-0.0075, 0.0, 0.0075):
            dmc_rel = dmc_b + dmc_off
            mc_try = mc_cat * (1.0 + dmc_rel)
            m1_try, m2_try = components_from_chirp_and_eta(mc_try, eta_try)
            s = eval_net_snr(m1_try, m2_try, chi_b)
            if s > best_snr:
                best_snr = s
                best_params = (m1_try, m2_try, chi_b, dmc_rel, eta_try - eta_cat, dchi_b)

    return best_params + (snr_cat, best_snr)


def build_orthogonal_dispersion_basis(freqs, band_mask, fisher_weights, power, f_pivot):
    """
    Constructs a normalized dispersion phase basis (f^2 or f^3) that is strictly
    Fisher-orthogonal to {1, f, f^(-5/3)} over the analysis band, preventing
    degeneracy with coalescence phase, arrival time, and residual chirp mass.
    """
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
            v = v - np.sum(w_b * v[band_mask] * q[band_mask]) * q
        norm = np.sqrt(np.sum(w_b * (v[band_mask] ** 2)))
        if norm > 1e-12:
            ortho_vecs.append(v / norm)

    psi = raw_basis.copy()
    for q in ortho_vecs:
        psi = psi - np.sum(w_b * psi[band_mask] * q[band_mask]) * q

    psi_norm = np.sqrt(np.sum(w_b * (psi[band_mask] ** 2)) / np.sum(w_b))
    return psi / psi_norm if psi_norm > 1e-12 else psi


def evaluate_vectorized_ortho_whittle(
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
    STAGE 2 (Vectorized 2D Batch-IFFT Whittle Likelihood):
      - Simultaneously marginalizes over 12 polarization angles psi in [0, pi),
        11 residual PN chirp-mass phase offsets, and 4x zero-padded coalescence
        time shifts tau in [-15 ms, +15 ms] in a single batched FFT per kappa.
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

    # Precompute 2D bank (N_PSI_GRID x N_freqs)
    cos2_psi = np.cos(2.0 * PSI_GRID)[:, None]
    sin2_psi = np.sin(2.0 * PSI_GRID)[:, None]
    H_psi_bank = cos2_psi * Hp_gr_fft[None, :] + sin2_psi * Hc_gr_fft[None, :]

    fw_bank = w_f[None, :] * (np.abs(H_psi_bank) ** 2)
    sqrt_hh_vec = np.sqrt(np.sum(fw_bank, axis=1) + 1e-300)
    cross_bank = (w_f * D_f)[None, :] * np.conj(H_psi_bank)

    disp_bank = np.zeros_like(H_psi_bank, dtype=np.float64)
    for p_idx in range(N_PSI_GRID):
        disp_bank[p_idx] = build_orthogonal_dispersion_basis(
            freqs, band_mask, fw_bank[p_idx], power=power, f_pivot=f_pivot
        )

    N_pad = N * IFFT_PAD_MULT
    dt_sub = dt / float(IFFT_PAD_MULT)
    max_shift_bins = max(4, int(np.ceil(DT_MAX_S / dt_sub)))
    shift_indices = np.arange(-max_shift_bins, max_shift_bins + 1)
    tau_grid = shift_indices * dt_sub
    log_prior_tau = -0.5 * (tau_grid / 0.005) ** 2 - 0.5 * np.log(2.0 * np.pi * (0.005 ** 2))

    f_safe = np.maximum(freqs, 10.0)
    pn_basis = (f_safe / 100.0) ** (-5.0 / 3.0)
    pn_exp_bank = np.exp(-1j * PN_ALPHAS[:, None] * pn_basis[None, :])  # (N_ALPHA, N_FREQ)
    pn_log_prior = -0.5 * (PN_ALPHAS / 0.50) ** 2

    # Combined (N_PSI * N_ALPHA, N_FREQ) operator for single-call batched IFFT
    pn_tiled = np.repeat(pn_exp_bank, N_PSI_GRID, axis=0)
    sqrt_hh_tiled = np.tile(sqrt_hh_vec, PN_ALPHA_N)[:, None]
    prior_2d = (pn_log_prior[:, None] + np.zeros((1, N_PSI_GRID))).ravel()

    def eval_at_kappa(kappa_val):
        phase_mod = np.exp(-1j * kappa_val * scaling_factor * disp_bank)
        base_psi = cross_bank * phase_mod
        base_tiled = np.tile(base_psi, (PN_ALPHA_N, 1))

        z_full = np.fft.irfft(pn_tiled * base_tiled, n=N_pad, axis=1) * N_pad
        z_win = z_full[:, shift_indices]

        rho_tau = np.abs(z_win) / sqrt_hh_tiled
        rho_sq = rho_tau ** 2
        log_i0 = np.log(np.maximum(i0e(rho_sq), 1e-300)) + rho_sq
        log_L_tau = -0.5 * dd_inner + 0.5 * log_i0

        log_post_tau = log_L_tau + log_prior_tau[None, :]
        max_lpt = np.max(log_post_tau, axis=1, keepdims=True)
        int_tau = simpson(np.exp(log_post_tau - max_lpt), x=tau_grid, axis=1)
        ll_flat = max_lpt[:, 0] + np.log(np.maximum(int_tau, 1e-300)) + prior_2d

        ll_mat = ll_flat.reshape(PN_ALPHA_N, N_PSI_GRID)
        max_la = np.max(ll_mat, axis=0)
        ll_by_psi = max_la + np.log(np.maximum(simpson(np.exp(ll_mat - max_la[None, :]), x=PN_ALPHAS, axis=0), 1e-300))

        max_lp = float(np.max(ll_by_psi))
        marginal_ll = max_lp + np.log(np.mean(np.exp(ll_by_psi - max_lp)))

        best_flat = int(np.argmax(log_L_tau))
        r_idx, t_idx = divmod(best_flat, len(shift_indices))
        best_snr = float(rho_tau[r_idx, t_idx])
        best_rms = float(np.sqrt(np.maximum(0.0, (dd_inner - rho_sq[r_idx, t_idx]) / max(1, 2 * n_bins))))
        return marginal_ll, best_rms, best_snr

    ll_gr, rms_gr, snr_gr = eval_at_kappa(0.0)
    ll_prof = np.zeros(len(kappa_grid))
    rms_prof = np.zeros(len(kappa_grid))
    for i, k_val in enumerate(kappa_grid):
        ll_prof[i], rms_prof[i], _ = eval_at_kappa(k_val)

    return ll_gr, rms_gr, snr_gr, ll_prof, rms_prof


def inject_pure_gr_into_offsource(det_structs, row_dict, seed):
    """
    Constructs a physically authentic Pure-GR (kappa_true == 0.0) software
    injection into real off-source LIGO H1/L1 background segments using true
    PyCBC Detector('H1') / Detector('L1') antenna patterns and time-of-flight
    delays, randomized inclination, precessing spins, and polarization.
    """
    rng = np.random.default_rng(seed)
    m1_cat = float(row_dict["mass_1_source"])
    m2_cat = float(row_dict["mass_2_source"])
    chi_cat = float(row_dict["chi_eff"])
    t0_gps = float(row_dict["gps"])
    cat_snr = float(row_dict.get("catalog_snr", 18.0))
    if not np.isfinite(cat_snr) or cat_snr < 14.0:
        cat_snr = 18.0

    mc_cat = chirp_mass_from_components(m1_cat, m2_cat)
    eta_cat = float(np.clip((m1_cat * m2_cat) / ((m1_cat + m2_cat) ** 2), 0.168, 0.25))
    mc_inj = mc_cat * (1.0 + float(rng.uniform(-0.025, 0.025)))
    eta_inj = float(np.clip(eta_cat + float(rng.uniform(-0.008, 0.008)), 0.168, 0.25))
    m1_inj, m2_inj = components_from_chirp_and_eta(mc_inj, eta_inj)

    chi_inj = float(np.clip(chi_cat + rng.uniform(-0.06, 0.06), -0.70, 0.70))
    chi_p = float(rng.uniform(0.0, 0.30))
    phi_s = float(rng.uniform(0.0, 2.0 * np.pi))
    s1x_inj = chi_p * np.cos(phi_s)
    s1y_inj = chi_p * np.sin(phi_s)

    inc_inj = float(np.arccos(rng.uniform(-1.0, 1.0)))
    psi_inj = float(rng.uniform(0.0, np.pi))
    phi_c_inj = float(rng.uniform(0.0, 2.0 * np.pi))
    dt_geo = float(rng.uniform(-0.005, 0.005))

    ra = float(rng.uniform(0.0, 2.0 * np.pi))
    dec = float(np.arcsin(rng.uniform(-1.0, 1.0)))

    inj_structs = {}
    unit_ffts = {}
    opt_snr_sq = 0.0

    for det, ds in det_structs.items():
        det_obj = Detector(det)
        fp, fc = det_obj.antenna_pattern(ra, dec, psi_inj, t0_gps)
        dt_det = dt_geo + det_obj.time_delay_from_earth_center(ra, dec, t0_gps)

        Hp_f, Hc_f = generate_nrsur_polarizations_fd(
            ds,
            m1_inj,
            m2_inj,
            chi_inj,
            s1x=s1x_inj,
            s1y=s1y_inj,
            inc=inc_inj,
            coa_phase=phi_c_inj,
            extra_dt=dt_det,
        )
        h_det_f = fp * Hp_f + fc * Hc_f
        unit_ffts[det] = h_det_f

        freqs = ds["freqs_fft"]
        band = (freqs >= 20.0) & (freqs <= 256.0)
        w_f = np.zeros_like(freqs)
        w_f[band] = 4.0 * ds["df"] / ds["S_n"][band]
        opt_snr_sq += float(np.sum(w_f * (np.abs(h_det_f) ** 2)))

    amp_scale = cat_snr / (np.sqrt(opt_snr_sq) + 1e-300)

    for det, ds in det_structs.items():
        N = ds["N"]
        dt = ds["dt"]
        h_td = np.fft.irfft(unit_ffts[det] * amp_scale, n=N) / dt
        y_comb = ds["y_raw"] + h_td

        tukey_win = windows.tukey(N, alpha=0.10)
        win_norm = np.sqrt(np.mean(tukey_win ** 2))
        y_tap = (y_comb * tukey_win) / win_norm

        ds_inj = dict(ds)
        ds_inj["y_raw"] = y_comb
        ds_inj["Y_fft"] = np.fft.rfft(y_tap) * dt
        inj_structs[det] = ds_inj

    inj_meta = {
        "kappa_true": 0.0,
        "m1_inj": float(m1_inj),
        "m2_inj": float(m2_inj),
        "chi_inj": float(chi_inj),
        "inc_inj": float(inc_inj),
        "target_net_snr": float(cat_snr),
    }
    return inj_structs, inj_meta


def analyze_single_channel(det_structs, row_dict):
    """
    Runs the complete Stage-1 3D GR pre-calibration + Stage-2 Occam-penalized
    Bayesian dispersion sweep on either a REAL astrophysical event or a
    synthetic Pure-GR NULL-TEST segment.
    """
    m1_cat = float(row_dict["mass_1_source"])
    m2_cat = float(row_dict["mass_2_source"])
    chi_cat = float(row_dict["chi_eff"])
    d_lum = float(row_dict["luminosity_distance"])

    m1_cal, m2_cal, chi_cal, dmc_rel, deta_best, dchi_best, snr_cat_wf, snr_cal_wf = (
        fast_calibrate_gr_3d(det_structs, m1_cat, m2_cat, chi_cat)
    )
    scaling_factor = compute_pqg_scaling_factor(m1_cal, m2_cal, chi_cal, d_lum)

    active_dets = list(det_structs.keys())
    H_pol_ffts = {
        det: generate_nrsur_polarizations_fd(det_structs[det], m1_cal, m2_cal, chi_cal)
        for det in active_dets
    }

    model_outputs = {}
    for model_key, m_cfg in DISPERSION_MODELS.items():
        kappa_grid = np.linspace(m_cfg["k_min"], m_cfg["k_max"], m_cfg["k_n"])
        sigma_prior = m_cfg["prior_sigma"]
        # Gaussian Occam prior log-density: ln N(kappa | 0, sigma_prior^2)
        log_prior_k = -0.5 * (kappa_grid / sigma_prior) ** 2 - 0.5 * np.log(2.0 * np.pi * (sigma_prior ** 2))

        band_outputs = {}
        for band_label, f_low, f_high, f_pivot in FREQUENCY_BANDS:
            log_L_GR_tot = 0.0
            log_L_kappa_tot = np.zeros(len(kappa_grid))
            rms_GR_sq = 0.0
            rms_PQG_sq_prof = np.zeros(len(kappa_grid))
            net_snr_GR_sq = 0.0

            for det in active_dets:
                Hp_gr, Hc_gr = H_pol_ffts[det]
                ll_gr, rms_gr, snr_gr, ll_prof, rms_prof = evaluate_vectorized_ortho_whittle(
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
            comb_rms_GR = float(np.sqrt(rms_GR_sq / n_det))
            comb_rms_PQG_prof = np.sqrt(rms_PQG_sq_prof / n_det)
            net_snr_GR = float(np.sqrt(net_snr_GR_sq))

            # Occam-penalized marginal likelihood: Z_PQG = \int L(d|kappa) P(kappa) dkappa
            log_post_unnorm = log_L_kappa_tot + log_prior_k
            max_lp = float(np.max(log_post_unnorm))
            post_unnorm = np.exp(log_post_unnorm - max_lp)
            ev_int = simpson(post_unnorm, x=kappa_grid)
            log_Z_PQG = float(max_lp + np.log(max(ev_int, 1e-300)))
            ln_B_event = float(log_Z_PQG - log_L_GR_tot)

            # Posterior summary statistics
            post_pdf = post_unnorm / (ev_int + 1e-300)
            cdf = np.cumsum(post_pdf) * (kappa_grid[1] - kappa_grid[0])
            cdf /= cdf[-1]
            k_med = float(np.interp(0.50, cdf, kappa_grid))
            k_lo95 = float(np.interp(0.025, cdf, kappa_grid))
            k_hi95 = float(np.interp(0.975, cdf, kappa_grid))

            idx_best = int(np.argmax(log_post_unnorm))
            delta_rms = float(comb_rms_GR - comb_rms_PQG_prof[idx_best])

            band_outputs[band_label] = {
                "kappa_best": float(kappa_grid[idx_best]),
                "kappa_med": k_med,
                "kappa_95": [k_lo95, k_hi95],
                "zero_in_ci": bool(k_lo95 <= 0.0 <= k_hi95),
                "comb_rms_GR": comb_rms_GR,
                "comb_rms_PQG_best": float(comb_rms_PQG_prof[idx_best]),
                "delta_rms": delta_rms,
                "net_snr_GR": net_snr_GR,
                "log_Z_GR": float(log_L_GR_tot),
                "log_Z_PQG": log_Z_PQG,
                "ln_B_event": ln_B_event,
                "log_L_kappa_profile": log_L_kappa_tot,
            }

        model_outputs[model_key] = {
            "kappa_grid": kappa_grid,
            "bands": band_outputs,
        }

    return {
        "det_tag": "+".join(active_dets),
        "m1_cat": m1_cat,
        "m2_cat": m2_cat,
        "m1_cal": float(m1_cal),
        "m2_cal": float(m2_cal),
        "m_tot_cal": float(m1_cal + m2_cal),
        "chi_cal": float(chi_cal),
        "dmc_rel_pct": float(100.0 * dmc_rel),
        "deta_best": float(deta_best),
        "dchi_best": float(dchi_best),
        "snr_cat_wf": float(snr_cat_wf),
        "snr_cal_wf": float(snr_cal_wf),
        "d_lum": d_lum,
        "scaling_factor": scaling_factor,
        "models": model_outputs,
    }


def worker_joint_event_task(args):
    """
    Executes BOTH the Real Astrophysical Measurement and the Pure-GR Null-Test
    for a single BBH event in one worker call.
    """
    row_dict, event_idx, master_seed = args
    name = row_dict["name"]
    t0 = float(row_dict["gps"])

    try:
        # 1. REAL ASTROPHYSICAL MEASUREMENT CHANNEL
        real_dets = {}
        warnings_list = []
        for det in DETECTORS:
            try:
                real_dets[det] = build_detector_segment(det, t0)
            except Exception as exc:
                warnings_list.append(f"REAL_{det}:{exc}")

        if not real_dets:
            raise RuntimeError("No valid real detector segments (" + "; ".join(warnings_list) + ")")

        real_res = analyze_single_channel(real_dets, row_dict)

        # 2. PURE-GR SOFTWARE INJECTION NULL-TEST CHANNEL (t0 - 64 s off-source)
        null_bg_dets = {}
        for det in DETECTORS:
            try:
                null_bg_dets[det] = build_detector_segment(det, t0 + OFFSOURCE_SHIFT_S)
            except Exception as exc:
                warnings_list.append(f"NULL_{det}:{exc}")

        if not null_bg_dets:
            raise RuntimeError("No valid off-source background segments (" + "; ".join(warnings_list) + ")")

        inj_dets, inj_meta = inject_pure_gr_into_offsource(
            null_bg_dets, row_dict, seed=master_seed + 10007 * (event_idx + 1)
        )
        null_res = analyze_single_channel(inj_dets, row_dict)
        null_res["inj_meta"] = inj_meta

        return {
            "name": name,
            "real": real_res,
            "null": null_res,
            "warnings": warnings_list,
        }

    except Exception as exc:
        return {"error": f"{name}: {exc}"}


def aggregate_channel_stats(records, channel_key, model_key, band_label):
    """
    Computes ensemble Occam-penalized Bayesian evidence, posterior credible
    intervals, physical scaling correlation r(S_PQG, ln B_i), and dual Z-factors:
      - Z_RMS : Standardized Z-score of RMS residual improvement across events
      - Z_lnB : Standardized Z-score of single-event log-Bayes factors ln B_i
                (robust against single-outlier distortion).
    """
    sub = [r[channel_key] for r in records if channel_key in r]
    if not sub:
        return None

    m_cfg = DISPERSION_MODELS[model_key]
    kappa_grid = sub[0]["models"][model_key]["kappa_grid"]
    sigma_prior = m_cfg["prior_sigma"]
    log_prior_k = -0.5 * (kappa_grid / sigma_prior) ** 2 - 0.5 * np.log(2.0 * np.pi * (sigma_prior ** 2))

    global_log_Z_GR = sum(ev["models"][model_key]["bands"][band_label]["log_Z_GR"] for ev in sub)
    global_log_L_k = np.sum(
        [ev["models"][model_key]["bands"][band_label]["log_L_kappa_profile"] for ev in sub], axis=0
    )

    # Hierarchical Occam-penalized global evidence for a universal coupling kappa
    log_post_glob = global_log_L_k + log_prior_k
    max_g = float(np.max(log_post_glob))
    unnorm_post = np.exp(log_post_glob - max_g)
    ev_int = simpson(unnorm_post, x=kappa_grid)
    global_log_Z_PQG = float(max_g + np.log(max(ev_int, 1e-300)))
    global_ln_B = float(global_log_Z_PQG - global_log_Z_GR)

    post_pdf = unnorm_post / (ev_int + 1e-300)
    cdf = np.cumsum(post_pdf) * (kappa_grid[1] - kappa_grid[0])
    cdf /= cdf[-1]

    kappa_med = float(np.interp(0.50, cdf, kappa_grid))
    kappa_lo95 = float(np.interp(0.025, cdf, kappa_grid))
    kappa_hi95 = float(np.interp(0.975, cdf, kappa_grid))
    zero_in_ci = bool(kappa_lo95 <= 0.0 <= kappa_hi95)

    deltas = np.array([ev["models"][model_key]["bands"][band_label]["delta_rms"] for ev in sub])
    lnb_vals = np.array([ev["models"][model_key]["bands"][band_label]["ln_B_event"] for ev in sub])
    s_vals = np.array([ev["scaling_factor"] for ev in sub])

    n_ev = len(sub)
    mean_d = float(np.mean(deltas))
    std_d = float(np.std(deltas, ddof=1)) if n_ev > 1 else 0.0
    z_rms = float(mean_d / (std_d / np.sqrt(n_ev) + 1e-30))
    p_rms = float(2.0 * (1.0 - 0.5 * (1.0 + erf(abs(z_rms) / sqrt(2.0)))))

    mean_lnb = float(np.mean(lnb_vals))
    std_lnb = float(np.std(lnb_vals, ddof=1)) if n_ev > 1 else 0.0
    z_lnb = float(mean_lnb / (std_lnb / np.sqrt(n_ev) + 1e-30))

    corr_s = float(np.corrcoef(s_vals, lnb_vals)[0, 1]) if n_ev > 2 else np.nan
    pos_frac = float(np.mean(lnb_vals > 0.0))
    strong_pos_frac = float(np.mean(lnb_vals > 5.0))

    return {
        "channel": channel_key,
        "model_key": model_key,
        "band_label": band_label,
        "n_events": n_ev,
        "kappa_grid": kappa_grid,
        "post_pdf": post_pdf,
        "global_log_Z_GR": float(global_log_Z_GR),
        "global_log_Z_PQG": global_log_Z_PQG,
        "global_ln_B": global_ln_B,
        "kappa_med": kappa_med,
        "kappa_95": (kappa_lo95, kappa_hi95),
        "zero_in_ci": zero_in_ci,
        "z_rms": z_rms,
        "p_rms": p_rms,
        "z_lnb": z_lnb,
        "mean_lnb": mean_lnb,
        "std_lnb": std_lnb,
        "corr_scaling_lnB": corr_s,
        "pos_lnb_frac": pos_frac,
        "strong_pos_frac": strong_pos_frac,
        "s_vals": s_vals,
        "lnb_vals": lnb_vals,
        "events": records,
    }


def generate_comparison_plots(stats_map):
    band_names = [b[0] for b in FREQUENCY_BANDS]
    model_keys = list(DISPERSION_MODELS.keys())
    plot_paths = []

    # Plot 1: Real Data vs Pure-GR Null-Test Global ln B & Z_lnB across Frequency Bands
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 9.2))
    x = np.arange(len(band_names))
    w = 0.36

    for r_idx, m_key in enumerate(model_keys):
        real_lnb = [stats_map[("real", m_key, b)]["global_ln_B"] for b in band_names]
        null_lnb = [stats_map[("null", m_key, b)]["global_ln_B"] for b in band_names]

        real_z = [stats_map[("real", m_key, b)]["z_lnb"] for b in band_names]
        null_z = [stats_map[("null", m_key, b)]["z_lnb"] for b in band_names]

        ax0 = axes[r_idx, 0]
        ax0.bar(x - w / 2, real_lnb, w, color="royalblue", label="Astrophysical Data (Real)")
        ax0.bar(x + w / 2, null_lnb, w, color="slategray", label="Pure-GR Null-Test (kappa=0)")
        ax0.axhline(0.0, color="black", lw=1.0)
        ax0.axhline(5.0, color="crimson", ls="--", lw=1.2, label="Detection Gate (ln B = +5)")
        ax0.set_xticks(x)
        ax0.set_xticklabels(band_names, rotation=16, ha="right", fontsize=8.5)
        ax0.set_ylabel("Occam-Penalized Global ln B", fontsize=9.5)
        ax0.set_title(f"{m_key}: Real vs. Null Global Bayes Factor", fontsize=10.5, fontweight="bold")
        ax0.legend(fontsize=8)
        ax0.grid(axis="y", ls="--", alpha=0.35)

        ax1 = axes[r_idx, 1]
        ax1.bar(x - w / 2, real_z, w, color="darkorange", label="Astrophysical Data Z_lnB")
        ax1.bar(x + w / 2, null_z, w, color="mediumseagreen", label="Pure-GR Null-Test Z_lnB")
        ax1.axhline(0.0, color="black", lw=1.0)
        ax1.axhline(3.0, color="crimson", ls="--", lw=1.2, label="3-Sigma Ensemble Threshold")
        ax1.set_xticks(x)
        ax1.set_xticklabels(band_names, rotation=16, ha="right", fontsize=8.5)
        ax1.set_ylabel("Ensemble Z-Factor (Z_lnB)", fontsize=9.5)
        ax1.set_title(f"{m_key}: Real vs. Null Ensemble Z-Factor", fontsize=10.5, fontweight="bold")
        ax1.legend(fontsize=8)
        ax1.grid(axis="y", ls="--", alpha=0.35)

    plt.tight_layout()
    p1 = os.path.join(PLOT_DIR, "1_real_vs_null_bayes_and_zfactor.png")
    plt.savefig(p1, dpi=180)
    plt.close(fig)
    plot_paths.append(p1)

    # Plot 2: Posterior Densities of kappa_PQG (Real vs Null)
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 8.8))
    for r_idx, m_key in enumerate(model_keys):
        for c_idx, ch in enumerate(("real", "null")):
            ax = axes[r_idx, c_idx]
            title_tag = "ASTROPHYSICAL DATA" if ch == "real" else "PURE-GR NULL-TEST (kappa_true=0)"
            for b_lbl in band_names:
                st = stats_map[(ch, m_key, b_lbl)]
                ax.plot(
                    st["kappa_grid"],
                    st["post_pdf"],
                    lw=1.7,
                    label=f"{b_lbl} (lnB={st['global_ln_B']:+.2f}, Z={st['z_lnb']:+.2f})",
                )
            ax.axvline(0.0, color="black", ls="--", lw=1.4, label="GR Limit (kappa = 0)")
            ax.set_title(f"{m_key} — {title_tag}", fontsize=10, fontweight="bold")
            ax.set_xlabel("Orthogonalized Dispersion Coupling kappa_PQG [rad]", fontsize=9)
            if c_idx == 0:
                ax.set_ylabel("Occam-Weighted Posterior Density", fontsize=9)
            ax.legend(fontsize=7.5)
            ax.grid(True, ls="--", alpha=0.35)

    plt.tight_layout()
    p2 = os.path.join(PLOT_DIR, "2_real_vs_null_kappa_posteriors.png")
    plt.savefig(p2, dpi=180)
    plt.close(fig)
    plot_paths.append(p2)

    return plot_paths


def write_dual_audience_report(
    stats_map, df_events, valid_records, errors, args, cache_dir, cache_gb, elapsed_sec, plot_paths
):
    """
    Writes a crystal-clear, comprehensive report in English designed so both
    gravitational-wave physicists and AI post-analysis systems can understand
    every physical assumption, numerical result, and falsification verdict from
    scratch.
    """
    lines = []
    lines.append("================================================================================")
    lines.append("  PROJNOWEAN QUANTUM GRAVITY (PQG) — NEXT-GENERATION LVK PIPELINE REPORT (NG-v1)")
    lines.append(f"  Pipeline ID      : {PIPELINE_NAME}")
    lines.append(f"  Generated (UTC)  : {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')}")
    lines.append(f"  Total Runtime    : {format_duration(elapsed_sec)}")
    lines.append("================================================================================\n")

    lines.append("1. EXECUTIVE OVERVIEW & PHYSICAL METHODOLOGY (FOR PHYSICISTS & AI)")
    lines.append("--------------------------------------------------------------------------------")
    lines.append("  What this pipeline tests:")
    lines.append("    Projnowean Quantum Gravity (PQG) models spacetime as a discrete {4,3,4} cubic")
    lines.append("    phase-linked spring lattice with Planck-scale spacing a ~ l_P. While the")
    lines.append("    long-wavelength infrared limit reproduces classical General Relativity (GR),")
    lines.append("    high-frequency gravitational waves experience frequency-dependent lattice")
    lines.append("    dispersion: DeltaPhi_PQG(f) = kappa * S_PQG(M, chi_eff, D_L) * B_ortho(f).")
    lines.append("")
    lines.append("  Key upgrades over v9:")
    lines.append(f"    1) Pure {APPROXIMANT} Engine: Full 7D precessing Numerical Relativity surrogate")
    lines.append("       used exclusively for both template calibration and Pure-GR null injections.")
    lines.append("    2) PQG-Targeted Event Curation: Curated N = {} massive BBH mergers".format(len(df_events)))
    lines.append(f"       (M_tot >= {args.min_mtot} M_sun, q <= 3.85, SNR >= {args.min_snr}, p_astro >= {args.min_pastro})")
    lines.append("       to maximize high-frequency PQG dispersion signal while staying strictly")
    lines.append("       inside the ~4300 M NRSur7dq4 duration domain.")
    lines.append("    3) True LIGO Detector Geometry: Uses pycbc.detector.Detector('H1') and ('L1')")
    lines.append("       antenna patterns (F_+, F_x) and physical Earth-rotation time delays.")
    lines.append("    4) Occam Penalty & Z-Factor Metrics: Applies a Gaussian Occam prior")
    lines.append("       N(kappa | 0, sigma^2) to prevent parameter-volume Bayes factor inflation,")
    lines.append("       and reports both Z_RMS (residual reduction Z-score) and Z_lnB (ensemble")
    lines.append("       event Bayes-factor Z-score, robust against single-event outliers).")
    lines.append("    5) Single-Pass Joint Null-Test: Every event is paired with an off-source")
    lines.append(f"       (t_trigger {OFFSOURCE_SHIFT_S:+.0f} s) real H1/L1 noise realization injected with a")
    lines.append("       randomized precessing Pure-GR (kappa_true = 0) NRSur7dq4 signal.")
    lines.append(f"    6) Local Cache Verified: {cache_dir} ({cache_gb:.2f} GB) | Worker Errors: {len(errors)}\n")

    lines.append("2. CURATED ASTROPHYSICAL EVENT SAMPLE & STAGE-1 3D GR CALIBRATION")
    lines.append("--------------------------------------------------------------------------------")
    lines.append(
        f"  {'Event Name':<18} {'Dets':<5} {'M1_cat':>7} {'M2_cat':>7} {'M1_cal':>7} {'M2_cal':>7} "
        f"{'dMc[%]':>7} {'SNR_raw':>8} {'SNR_cal':>8} {'S_PQG':>7}"
    )
    lines.append("  " + "-" * 98)
    rec_map = {r["name"]: r for r in valid_records}
    for _, row in df_events.iterrows():
        rec = rec_map.get(row["name"])
        if rec is not None:
            rl = rec["real"]
            lines.append(
                f"  {row['name']:<18} {rl['det_tag']:<5} {rl['m1_cat']:>7.2f} {rl['m2_cat']:>7.2f} "
                f"{rl['m1_cal']:>7.2f} {rl['m2_cal']:>7.2f} {rl['dmc_rel_pct']:>+7.2f} "
                f"{rl['snr_cat_wf']:>8.2f} {rl['snr_cal_wf']:>8.2f} {rl['scaling_factor']:>7.3f}"
            )
        else:
            lines.append(
                f"  {row['name']:<18} {'ERR':<5} {row['mass_1_source']:>7.2f} {row['mass_2_source']:>7.2f} "
                f"{'nan':>7} {'nan':>7} {'nan':>7} {'nan':>8} {'nan':>8} {'nan':>7}"
            )
    lines.append("")

    lines.append("3. SIDE-BY-SIDE COMPARISON: ASTROPHYSICAL DATA vs. PURE-GR NULL-TEST")
    lines.append("--------------------------------------------------------------------------------")
    lines.append("  Interpretation Guide:")
    lines.append("    * For PQG to be supported cleanly: REAL data should show positive Z_lnB (> +3),")
    lines.append("      positive Occam-penalized ln B_glob (> +5), positive r(S_PQG, ln B_i) (> +0.5),")
    lines.append("      especially in Merger/HighFreq bands, WHILE the NULL-TEST shows ln B_glob <= 0,")
    lines.append("      |Z_lnB| < 2, and 0 in the 95% CI ('YES').")
    lines.append("")

    for m_key, m_cfg in DISPERSION_MODELS.items():
        lines.append(f"  >>> {m_key}: {m_cfg['desc']} <<<")
        lines.append(
            f"  {'Band Label':<24} | {'REAL lnB':>9} {'REAL Z_lnB':>10} {'REAL Z_RMS':>10} {'REAL r(S)':>9} {'REAL 95% CI':>19} | "
            f"{'NULL lnB':>9} {'NULL Z_lnB':>10} {'NULL 0inCI':>10}"
        )
        lines.append("  " + "-" * 124)
        for b_lbl, _, _, _ in FREQUENCY_BANDS:
            sr = stats_map[("real", m_key, b_lbl)]
            sn = stats_map[("null", m_key, b_lbl)]
            ci_r = f"[{sr['kappa_95'][0]:+.3f},{sr['kappa_95'][1]:+.3f}]"
            z_in = "YES" if sn["zero_in_ci"] else "NO"
            lines.append(
                f"  {b_lbl:<24} | {sr['global_ln_B']:>+9.2f} {sr['z_lnb']:>+10.2f} {sr['z_rms']:>+10.2f} "
                f"{sr['corr_scaling_lnB']:>+9.3f} {ci_r:>19} | {sn['global_ln_B']:>+9.2f} {sn['z_lnb']:>+10.2f} {z_in:>10}"
            )
        lines.append("")

    lines.append("4. AUTOMATED FALSIFICATION & SYSTEMATICS VERDICT")
    lines.append("--------------------------------------------------------------------------------")
    for m_key in DISPERSION_MODELS:
        sr_hf = stats_map[("real", m_key, "Band3_HighFreq_65_256Hz")]
        sr_fb = stats_map[("real", m_key, "Band4_FullBand_20_256Hz")]
        sn_fb = stats_map[("null", m_key, "Band4_FullBand_20_256Hz")]

        null_ok = (sn_fb["global_ln_B"] < 5.0) and sn_fb["zero_in_ci"] and (abs(sn_fb["z_lnb"]) < 2.5)
        real_sig = (sr_fb["global_ln_B"] > 5.0) and (sr_fb["z_lnb"] > 2.5) and (sr_hf["z_lnb"] > 1.5)

        lines.append(f"  [{m_key}]")
        lines.append(
            f"    - Null-Test Calibration : {'PASS (Unbiased GR recovery)' if null_ok else 'FAIL (False-positive bias detected in Pure-GR injections)'}"
        )
        lines.append(
            f"    - High-Freq PQG Check   : HighFreq Z_lnB = {sr_hf['z_lnb']:+.2f}, FullBand Z_lnB = {sr_fb['z_lnb']:+.2f}, "
            f"r(S_PQG, lnB) = {sr_fb['corr_scaling_lnB']:+.3f}"
        )
        if null_ok and real_sig:
            verdict = "CANDIDATE PQG SIGNAL — Survives Occam penalty, Z-factor gate, and Null-Test."
        elif not null_ok:
            verdict = "INCONCLUSIVE / PIPELINE BIAS — Null-Test exhibited non-zero drift; tighten calibration."
        else:
            verdict = "CONSISTENT WITH GR — No statistically significant PQG dispersion after Occam & Z-factor gates."
        lines.append(f"    - Scientific Verdict    : {verdict}\n")

    lines.append("5. EVENT-LEVEL BAYES FACTORS (FULL-BAND 20-256 Hz, MODEL A QUADRATIC)")
    lines.append("--------------------------------------------------------------------------------")
    ev_sorted = sorted(
        valid_records,
        key=lambda r: r["real"]["models"]["ModelA_PQG_Quad_f2"]["bands"]["Band4_FullBand_20_256Hz"]["ln_B_event"],
        reverse=True,
    )
    for r in ev_sorted:
        b_real = r["real"]["models"]["ModelA_PQG_Quad_f2"]["bands"]["Band4_FullBand_20_256Hz"]
        b_null = r["null"]["models"]["ModelA_PQG_Quad_f2"]["bands"]["Band4_FullBand_20_256Hz"]
        lines.append(
            f"  {r['name']:<18} | S_PQG={r['real']['scaling_factor']:5.2f} | "
            f"REAL: lnB={b_real['ln_B_event']:+7.2f}, kappa={b_real['kappa_med']:+.3f} | "
            f"NULL: lnB={b_null['ln_B_event']:+7.2f}, kappa={b_null['kappa_med']:+.3f}"
        )

    if errors:
        lines.append("\n6. EXECUTION WARNINGS / SKIPPED EVENTS")
        lines.append("--------------------------------------------------------------------------------")
        for err in errors:
            lines.append(f"  [WARN] {err}")

    lines.append("\n7. GENERATED ARTIFACTS")
    lines.append("--------------------------------------------------------------------------------")
    for p in plot_paths:
        lines.append(f"  -> {p}")
    lines.append(f"  -> {JSON_FILENAME}")
    lines.append("================================================================================")

    with open(SUMMARY_FILENAME, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))

    # Machine-readable JSON export for AI post-analysis
    json_out = {
        "pipeline_id": PIPELINE_NAME,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "runtime_seconds": round(elapsed_sec, 2),
        "approximant": APPROXIMANT,
        "summary_metrics": {
            f"{ch}__{mk}__{bl}": {
                k: v for k, v in st.items() if k not in ("kappa_grid", "post_pdf", "s_vals", "lnb_vals", "events")
            }
            for (ch, mk, bl), st in stats_map.items()
        },
        "events": [
            {
                "name": r["name"],
                "real": {
                    k: v for k, v in r["real"].items() if k != "models"
                } | {
                    "models": {
                        mk: {
                            "bands": {
                                bl: {bk: bv for bk, bv in bd.items() if bk != "log_L_kappa_profile"}
                                for bl, bd in md["bands"].items()
                            }
                        }
                        for mk, md in r["real"]["models"].items()
                    }
                },
                "null": {
                    k: v for k, v in r["null"].items() if k != "models"
                } | {
                    "models": {
                        mk: {
                            "bands": {
                                bl: {bk: bv for bk, bv in bd.items() if bk != "log_L_kappa_profile"}
                                for bl, bd in md["bands"].items()
                            }
                        }
                        for mk, md in r["null"]["models"].items()
                    }
                },
            }
            for r in valid_records
        ],
    }
    with open(JSON_FILENAME, "w", encoding="utf-8") as jf:
        json.dump(json_out, jf, indent=2)

    print(f"[REPORT] Dual-audience summary written to : {SUMMARY_FILENAME}")
    print(f"[REPORT] Structured JSON telemetry saved  : {JSON_FILENAME}")


def parse_args():
    cores = os.cpu_count() or 2
    parser = argparse.ArgumentParser(description="Next-Generation PQG LVK Bayesian Pipeline (NG-v1)")
    parser.add_argument("--csv", nargs="+", default=["events.csv"], help="Catalog CSV file(s)")
    parser.add_argument("--target-events", type=int, default=24, help="Number of PQG-targeted massive BBH events")
    parser.add_argument("--min-snr", type=float, default=14.0, help="Minimum network SNR")
    parser.add_argument("--min-pastro", type=float, default=0.95, help="Minimum astrophysical probability p_astro")
    parser.add_argument("--min-mtot", type=float, default=55.0, help="Minimum total source mass [M_sun]")
    parser.add_argument("--workers", type=int, default=cores, help="Number of parallel worker processes")
    parser.add_argument("--seed", type=int, default=20261119, help="Master RNG seed for reproducible Null-Test")
    return parser.parse_args()


def main():
    args = parse_args()
    num_workers = max(1, int(args.workers))
    cache_dir, cache_gb = verify_environment_and_cache(num_workers)

    df_events = select_pqg_relevant_events(
        csv_paths=args.csv,
        target_events=args.target_events,
        min_snr=args.min_snr,
        min_pastro=args.min_pastro,
        min_mtot=args.min_mtot,
    )
    print(
        f"[{PIPELINE_NAME}] Selected {len(df_events)} PQG-optimal BBH events "
        f"(M_tot: {df_events['total_mass_source'].min():.1f} - {df_events['total_mass_source'].max():.1f} M_sun)."
    )

    t0_wall = time.time()
    verify_and_warm_all_segments(df_events)

    tasks = [(row.to_dict(), idx, args.seed) for idx, row in df_events.iterrows()]
    ctx = mp.get_context("fork" if "fork" in mp.get_all_start_methods() else "spawn")

    raw_results = []
    with ctx.Pool(processes=num_workers) as pool:
        iterator = pool.imap_unordered(worker_joint_event_task, tasks, chunksize=1)
        if HAS_TQDM:
            pbar = tqdm(iterator, total=len(tasks), desc="NG-v1 Joint", unit="event", ncols=100)
            for res in pbar:
                raw_results.append(res)
                if res and "name" in res:
                    pbar.set_postfix_str(f"Done: {res['name']}", refresh=False)
        else:
            for idx, res in enumerate(iterator, 1):
                raw_results.append(res)
                elapsed = time.time() - t0_wall
                eta = (elapsed / idx) * (len(tasks) - idx)
                print(f"  [{idx}/{len(tasks)}] Elapsed: {format_duration(elapsed)} | ETA: {format_duration(eta)}")

    elapsed_sec = time.time() - t0_wall
    valid_records = [r for r in raw_results if r is not None and "error" not in r]
    errors = [r["error"] for r in raw_results if r is not None and "error" in r]

    stats_map = {}
    for ch in ("real", "null"):
        for m_key in DISPERSION_MODELS:
            for b_lbl, _, _, _ in FREQUENCY_BANDS:
                stats_map[(ch, m_key, b_lbl)] = aggregate_channel_stats(valid_records, ch, m_key, b_lbl)

    plot_paths = generate_comparison_plots(stats_map)
    write_dual_audience_report(
        stats_map, df_events, valid_records, errors, args, cache_dir, cache_gb, elapsed_sec, plot_paths
    )
    print(f"[{PIPELINE_NAME}] Finished all Real + Null-Test analyses in {format_duration(elapsed_sec)}!")


if __name__ == "__main__":
    main()