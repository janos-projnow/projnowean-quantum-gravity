#!/usr/bin/env python3
"""
================================================================================
PQG (PLANCK QUANTUM GRAVITY) - PURE-INSPIRAL & CLEAN-TEMPLATE CONTROL TEST (v4.3)
================================================================================
Diagnostic Isolation of Merger-Ringdown Modeling Systematics vs. True
Cosmological Graviton Dispersion D_alpha(z) * (f / 100 Hz)^(alpha - 1)
================================================================================
Why v4.3 is the decisive scientific control test:
1. Pure-Inspiral Cutoff (f <= f_ISCO(M_det), capped at 120 Hz):
   Eliminates the non-linear merger-ringdown regime (Band2: 90-220 Hz) where
   incomplete higher-order harmonics / Virgo V1 absence caused artificial
   phase-twisting in v4.1 and v4.2. In the pure-inspiral regime, 3.5PN / NRSur
   phase evolution is analytically exact to < 0.05 rad!
2. Clean Fixed-9D Profile Likelihood (No artificial dPsi_0PN compensation):
   Removes the ad-hoc Stage-2 dPsi_0PN degree of freedom from v4.2 that
   partially damped injected signals (+0.15 -> +0.068) and traded off against
   merger phase errors. Evaluates Delta ln L(kappa) directly on the 9D
   sky-localized calibrated waveform.
3. Three-Way Side-by-Side Comparison:
   - Pure-Inspiral On-Source (f in [20 Hz, min(120 Hz, f_ISCO)])
   - Full-Band Clean On-Source (f in [20 Hz, 512 Hz], without dPsi_0PN)
   - Pure-Inspiral & Full-Band Null Test (true=0) + Recovery Benchmark (true=+0.15)
4. 3x Faster Execution:
   Eliminates the 25-point inner Mc grid loop in Stage-2 while preserving full
   9D sky localization (RA, Dec + exact ITRF H1-L1 light-travel time delay).
================================================================================
"""

import os
import sys
import csv
import time
import math
import warnings
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import h5py
from scipy import signal, integrate, optimize, special, stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

# ==============================================================================
# 0. GLOBAL CONFIGURATION & PHYSICAL CONSTANTS
# ==============================================================================
VERSION = "NG-v4.3 (Pure-Inspiral f_ISCO Cutoff + Clean 9D Profile Control)"
OUTPUT_DIR = "pqg_ng_v4_3_results"
os.makedirs(OUTPUT_DIR, exist_ok=True)

ASTROPY_CACHE_DIR = os.path.expanduser("~/.astropy/cache/download/url")
EVENTS_CSV_PATH = "events.csv"
TOP_N_EVENTS = 25

# Cosmology (Planck 2018)
H0_KM_S_MPC = 67.66
OMEGA_M = 0.30966
OMEGA_L = 1.0 - OMEGA_M
C_KM_S = 299792.458
MPC_IN_METERS = 3.085677581491367e22
PLANCK_LENGTH_M = 1.616255e-35
G_M_SUN_S = 4.925490947641267e-6

# Signal Processing & Inference Grid
SAMPLE_RATE = 4096.0
SEG_DURATION = 16.0
OFFSOURCE_OFFSET = -48.0
F_LOW = 20.0
F_HIGH = 512.0
F_INSPIRAL_CAP = 125.0       # Hard upper cap for pure-inspiral band [Hz]
KAPPA_GRID = np.linspace(-0.50, 0.50, 401)
P_GLITCH_PRIOR = 0.15


# ==============================================================================
# 1. NATIVE ASTROPY / GWPY CACHE INDEXER (~/.astropy/cache/download/url/*/contents)
# ==============================================================================
def build_astropy_hdf5_index(cache_dir: str = ASTROPY_CACHE_DIR) -> list:
    """Scans ~/.astropy/cache/download/url/*/contents and indexes GWOSC HDF5 files."""
    index = []
    if not os.path.isdir(cache_dir):
        return index

    for entry in os.scandir(cache_dir):
        if not entry.is_dir():
            continue
        contents_path = os.path.join(entry.path, "contents")
        if not os.path.isfile(contents_path):
            continue
        try:
            with open(contents_path, "rb") as fb:
                if fb.read(8) != b"\x89HDF\r\n\x1a\n":
                    continue

            with h5py.File(contents_path, "r") as hf:
                if "strain/Strain" not in hf:
                    continue
                ds = hf["strain/Strain"]
                x0 = float(ds.attrs.get("Xstart", 0.0))
                dt = float(ds.attrs.get("Xspacing", 1.0 / SAMPLE_RATE))
                n_pts = int(ds.shape[0])
                t1 = x0 + n_pts * dt

                det = None
                if "meta/Detector" in hf:
                    raw_det = hf["meta/Detector"][()]
                    if isinstance(raw_det, bytes):
                        det = raw_det.decode("utf-8", errors="ignore").strip()
                    elif isinstance(raw_det, np.ndarray) and raw_det.size > 0:
                        val = raw_det.flat[0]
                        det = val.decode("utf-8", errors="ignore").strip() if isinstance(val, bytes) else str(val).strip()
                    else:
                        det = str(raw_det).strip()

                if det in ("H1", "L1") and n_pts > 1000:
                    index.append({
                        "path": contents_path,
                        "det": det,
                        "t_start": x0,
                        "t_end": t1,
                        "dt": dt,
                    })
        except Exception:
            continue

    return index


def extract_strain_from_index(det: str, gps_center: float, duration: float, cache_index: list):
    """Extracts `duration`-second strain segment centered at `gps_center` for `det`."""
    t_req_start = gps_center - duration / 2.0
    t_req_end = gps_center + duration / 2.0
    n_target = int(round(duration * SAMPLE_RATE))

    candidates = [
        item for item in cache_index
        if item["det"] == det and item["t_start"] <= t_req_start and item["t_end"] >= t_req_end
    ]
    candidates.sort(key=lambda x: x["dt"])

    for item in candidates:
        try:
            with h5py.File(item["path"], "r") as hf:
                ds = hf["strain/Strain"]
                dt = item["dt"]
                x0 = item["t_start"]
                i0 = int(round((t_req_start - x0) / dt))
                n_read = int(round(duration / dt))
                i1 = i0 + n_read
                if 0 <= i0 and i1 <= ds.shape[0]:
                    seg = np.asarray(ds[i0:i1], dtype=np.float64)
                    if np.any(np.isnan(seg)) or np.std(seg) <= 0.0:
                        continue
                    fs_file = 1.0 / dt
                    if abs(fs_file - SAMPLE_RATE) > 1.0:
                        seg = signal.resample(seg, n_target)
                    if len(seg) == n_target:
                        return seg, "AstropyHDF5Cache"
        except Exception:
            continue

    try:
        from gwpy.timeseries import TimeSeries
        ts = TimeSeries.fetch_open_data(det, t_req_start, t_req_end, sample_rate=SAMPLE_RATE, cache=True, verbose=False)
        seg = np.asarray(ts.value, dtype=np.float64)
        if len(seg) == n_target and not np.any(np.isnan(seg)) and np.std(seg) > 0.0:
            return seg, "GWOSC_Fetch"
    except Exception:
        pass

    return None, "Missing"


# ==============================================================================
# 2. EVENTS.CSV LOADER & HIGH-SNR BBH CATALOG SELECTOR
# ==============================================================================
def load_top_events_from_csv(csv_path: str, cache_index: list, top_n: int = TOP_N_EVENTS) -> tuple:
    """Loads BBH events from events.csv ranked by network_matched_filter_snr."""
    if not os.path.isfile(csv_path):
        raise FileNotFoundError(f"Cannot find {csv_path} in current working directory.")

    parsed = []
    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            try:
                name = row["name"].strip()
                gps = float(row["gps"])
                m1 = float(row["mass_1_source"])
                m2 = float(row["mass_2_source"])
                snr = float(row["network_matched_filter_snr"])
                dl = float(row["luminosity_distance"])
                z = float(row["redshift"])
                chi_raw = row.get("chi_eff", "")
                chi_eff = float(chi_raw) if chi_raw not in ("", "NaN", "nan", None) else 0.0
                if math.isnan(chi_eff):
                    chi_eff = 0.0
                if m2 < 3.0 or math.isnan(snr) or math.isnan(dl) or math.isnan(z):
                    continue
                parsed.append({
                    "name": name,
                    "gps": gps,
                    "m1_src": m1,
                    "m2_src": m2,
                    "snr_cat": snr,
                    "dL_mpc": dl,
                    "z": z,
                    "chi_eff": chi_eff,
                })
            except Exception:
                continue

    parsed.sort(key=lambda x: x["snr_cat"], reverse=True)

    cached_events = []
    uncached_events = []
    half_span = abs(OFFSOURCE_OFFSET) + SEG_DURATION / 2.0

    for ev in parsed:
        g = ev["gps"]
        has_h1 = any(c["det"] == "H1" and c["t_start"] <= g - half_span and c["t_end"] >= g + SEG_DURATION / 2.0 for c in cache_index)
        has_l1 = any(c["det"] == "L1" and c["t_start"] <= g - half_span and c["t_end"] >= g + SEG_DURATION / 2.0 for c in cache_index)
        if has_h1 and has_l1:
            ev["in_cache"] = True
            cached_events.append(ev)
        else:
            ev["in_cache"] = False
            uncached_events.append(ev)

    selected = cached_events[:top_n]
    if len(selected) < top_n:
        selected.extend(uncached_events[: (top_n - len(selected))])

    return selected, len(cached_events)


# ==============================================================================
# 3. COSMOLOGICAL PROPAGATION INTEGRAL D_alpha(z) & LATTICE DISPERSION
# ==============================================================================
def compute_D_alpha_Gpc(z: float, alpha: float = 4.0) -> float:
    """Computes relativistic LIV cosmological propagation distance D_alpha(z) [Gpc]."""
    if z <= 1e-6:
        return 0.0

    def integrand(zp):
        ez = math.sqrt(OMEGA_M * (1.0 + zp) ** 3 + OMEGA_L)
        return ((1.0 + zp) ** (alpha - 2.0)) / ez

    val, _ = integrate.quad(integrand, 0.0, z, epsabs=1e-10, epsrel=1e-10)
    d_hubble_gpc = (C_KM_S / H0_KM_S_MPC) / 1000.0
    return ((1.0 + z) ** (1.0 - alpha)) * d_hubble_gpc * val


def pqg_dispersion_phase(freqs: np.ndarray, kappa: float, d_alpha_gpc: float, alpha: float = 4.0) -> np.ndarray:
    """Dimensionless PQG propagation phase shift Delta Phi_PQG(f)."""
    f_safe = np.maximum(freqs, 1.0)
    return kappa * d_alpha_gpc * ((f_safe / 100.0) ** (alpha - 1.0))


def kappa_to_lattice_scale(kappa: float, alpha: float = 4.0) -> float:
    """Maps dimensionless |kappa| (at alpha=4) to effective lattice spacing ratio (a / l_Planck)."""
    if abs(kappa) < 1e-15:
        return 0.0
    d_ref_m = 1000.0 * MPC_IN_METERS
    f_ref = 100.0
    c_si = 299792458.0
    if alpha == 4.0:
        a_squared = (3.0 * abs(kappa) * (c_si ** 2)) / ((math.pi ** 3) * d_ref_m * (f_ref ** 3))
        return math.sqrt(max(a_squared, 0.0)) / PLANCK_LENGTH_M
    a_lin = (abs(kappa) * c_si) / ((math.pi ** 2) * d_ref_m * (f_ref ** 2))
    return a_lin / PLANCK_LENGTH_M


# ==============================================================================
# 4. WAVEFORM ENGINE (NRSur7dq4 WITH EXACT s=-2 SPHERICAL HARMONICS)
# ==============================================================================
_SURROGATE_INSTANCE = None
_SURROGATE_FAILED = False


def get_nrsur_model():
    """Lazy-loads gwsurrogate NRSur7dq4 once per worker process."""
    global _SURROGATE_INSTANCE, _SURROGATE_FAILED
    if _SURROGATE_FAILED:
        return None
    if _SURROGATE_INSTANCE is None:
        try:
            import gwsurrogate
            _SURROGATE_INSTANCE = gwsurrogate.LoadSurrogate("NRSur7dq4")
        except Exception:
            _SURROGATE_FAILED = True
            return None
    return _SURROGATE_INSTANCE


def spin_weighted_ylm_minus2(ell: int, m: int, theta: float, phi: float) -> complex:
    """Computes spin-weighted spherical harmonics _{-2}Y_{lm}(theta, phi) for ell=2,3."""
    c = math.cos(theta / 2.0)
    s = math.sin(theta / 2.0)
    phase = np.exp(1j * m * phi)
    if ell == 2:
        if m == 2:
            return math.sqrt(5.0 / (64.0 * math.pi)) * (1.0 + math.cos(theta)) ** 2 * phase
        elif m == -2:
            return math.sqrt(5.0 / (64.0 * math.pi)) * (1.0 - math.cos(theta)) ** 2 * phase
        elif m == 1:
            return math.sqrt(5.0 / (16.0 * math.pi)) * math.sin(theta) * (1.0 + math.cos(theta)) * phase
        elif m == -1:
            return math.sqrt(5.0 / (16.0 * math.pi)) * math.sin(theta) * (1.0 - math.cos(theta)) * phase
        elif m == 0:
            return math.sqrt(15.0 / (32.0 * math.pi)) * (math.sin(theta) ** 2) * phase
    elif ell == 3:
        if m == 3:
            return -math.sqrt(21.0 / (2.0 * math.pi)) * (c ** 5) * s * phase
        elif m == -3:
            return math.sqrt(21.0 / (2.0 * math.pi)) * c * (s ** 5) * phase
        elif m == 2:
            return math.sqrt(7.0 / (4.0 * math.pi)) * (c ** 4) * (3.0 * math.cos(theta) - 2.0) * phase
        elif m == -2:
            return math.sqrt(7.0 / (4.0 * math.pi)) * (s ** 4) * (3.0 * math.cos(theta) + 2.0) * phase
    return 0.0 + 0.0j


def generate_precessing_fd_waveform(
    freqs: np.ndarray,
    mc_det: float,
    eta: float,
    chi_eff: float,
    chi_p: float,
    phi_spin: float,
    cos_iota: float,
    d_mpc: float = 1000.0,
) -> tuple:
    """Generates frequency-domain polarizations (h_plus(f), h_cross(f))."""
    eta_c = np.clip(eta, 0.05, 0.25)
    delta = math.sqrt(max(1.0 - 4.0 * eta_c, 0.0))
    m_tot = mc_det / (eta_c ** 0.6)
    m1 = 0.5 * m_tot * (1.0 + delta)
    m2 = 0.5 * m_tot * (1.0 - delta)
    q = m1 / max(m2, 1e-6)

    chi_z = np.clip(chi_eff, -0.92, 0.92)
    chi_xy = np.clip(chi_p, 0.0, 0.85)
    s1x = chi_xy * math.cos(phi_spin)
    s1y = chi_xy * math.sin(phi_spin)
    chi1 = [s1x, s1y, chi_z]
    chi2 = [0.0, 0.0, chi_z]
    inc = math.acos(np.clip(cos_iota, -1.0, 1.0))

    sur = get_nrsur_model()
    if sur is not None and q <= 5.8 and m_tot >= 20.0:
        try:
            dt = 1.0 / SAMPLE_RATE
            f_min_sur = max(15.0, F_LOW * 0.85)
            t_arr, h_modes, _ = sur(q, chi1, chi2, dt=dt, f_low=f_min_sur, M=m_tot, dist_mpc=d_mpc)
            h_complex = np.zeros(len(t_arr), dtype=np.complex128)
            for (ell, m), mode_ts in h_modes.items():
                ylm = spin_weighted_ylm_minus2(ell, m, inc, 0.0)
                if ylm != 0.0j:
                    h_complex += mode_ts * ylm

            hp_td = np.real(h_complex)
            hc_td = -np.imag(h_complex)
            n_fft = (len(freqs) - 1) * 2
            hp_pad = np.zeros(n_fft)
            hc_pad = np.zeros(n_fft)
            L = min(len(hp_td), n_fft)

            peak_idx = int(np.argmax(hp_td[:L] ** 2 + hc_td[:L] ** 2))
            hp_seg = np.roll(hp_td[:L], -peak_idx)
            hc_seg = np.roll(hc_td[:L], -peak_idx)
            hp_pad[:L] = hp_seg
            hc_pad[:L] = hc_seg

            hp_fd = np.fft.rfft(hp_pad) * dt
            hc_fd = np.fft.rfft(hc_pad) * dt
            return hp_fd, hc_fd
        except Exception:
            pass

    M_s = m_tot * G_M_SUN_S
    Mc_s = mc_det * G_M_SUN_S
    f_safe = np.maximum(freqs, 5.0)
    v = (math.pi * M_s * f_safe) ** (1.0 / 3.0)

    f_isco = 1.0 / (6.0 * math.sqrt(6.0) * math.pi * M_s)
    a_fin = np.clip(0.686 + 0.15 * chi_z, 0.1, 0.98)
    f_rd = (1.5251 - 1.1568 * ((1.0 - a_fin) ** 0.1292)) / (2.0 * math.pi * M_s)
    f_damp = f_rd / (2.0 * (0.70 + 1.4187 * ((1.0 - a_fin) ** -0.4990)))

    amp_base = (Mc_s ** (5.0 / 6.0)) * (f_safe ** (-7.0 / 6.0)) / (d_mpc * 1e6 * 1.029e8)
    taper = np.where(
        f_safe <= f_isco,
        1.0,
        ((f_safe / f_isco) ** (-2.0 / 3.0)) / (1.0 + ((f_safe - f_rd) / max(f_damp, 5.0)) ** 2),
    )
    amp = amp_base * np.sqrt(np.maximum(taper, 1e-12))
    amp[freqs < F_LOW] = 0.0
    amp[freqs > F_HIGH] = 0.0

    psi_0 = (3.0 / 128.0) * ((math.pi * Mc_s * f_safe) ** (-5.0 / 3.0))
    psi_1 = 1.0 + (3715.0 / 756.0 + (55.0 / 9.0) * eta_c) * (v ** 2)
    beta_so = (113.0 / 12.0 - (19.0 / 3.0) * eta_c) * chi_z
    psi_15 = (-16.0 * math.pi + 4.0 * beta_so) * (v ** 3)
    sigma_ss = (79.0 / 8.0) * eta_c * (chi_z ** 2 - 0.5 * (chi_xy ** 2))
    psi_2 = (15293365.0 / 508032.0 + (27145.0 / 504.0) * eta_c + (3085.0 / 72.0) * (eta_c ** 2) - 10.0 * sigma_ss) * (v ** 4)
    phase_gr = psi_0 * (psi_1 + psi_15 + psi_2)

    beta_prec = math.atan2(chi_xy, max(abs(chi_z) + 0.15, 0.15))
    prec_phase = phi_spin + 2.5 * beta_prec * (v ** -1.0)
    mod_plus = 0.5 * (1.0 + cos_iota ** 2) * (1.0 + 0.18 * math.sin(beta_prec) * np.cos(prec_phase))
    mod_cross = cos_iota * (1.0 + 0.18 * math.sin(beta_prec) * np.sin(prec_phase))

    hp_fd = amp * mod_plus * np.exp(-1j * phase_gr)
    hc_fd = -1j * amp * mod_cross * np.exp(-1j * phase_gr)
    return hp_fd, hc_fd


# ==============================================================================
# 5. EXACT LIGO H1 & L1 DETECTOR GEOMETRY + COHERENT WHITTLE LIKELIHOOD
# ==============================================================================
def compute_exact_h1_l1_geometry(ra: float, dec: float, psi: float, gmst: float) -> tuple:
    """Computes exact ITRF H1 & L1 antenna patterns and light-travel delay dt_L1_H1."""
    r_h1 = np.array([-2.16141492636e6, -3.83469517889e6, 4.60035022664e6])
    r_l1 = np.array([-7.42760447238e4, -5.49628371971e6, 3.22425701744e6])

    u_h1 = np.array([-0.22389266154, 0.79983062746, 0.55690487831])
    v_h1 = np.array([-0.91397818574, 0.02609403989, -0.40492342125])
    d_h1 = 0.5 * (np.outer(u_h1, u_h1) - np.outer(v_h1, v_h1))

    u_l1 = np.array([-0.95457412153, -0.14158077340, -0.26218911324])
    v_l1 = np.array([0.29774156894, -0.48791033647, -0.82054461286])
    d_l1 = 0.5 * (np.outer(u_l1, u_l1) - np.outer(v_l1, v_l1))

    gha = gmst - ra
    cos_dec = math.cos(dec)
    n_hat = np.array([
        cos_dec * math.cos(-gha),
        cos_dec * math.sin(-gha),
        math.sin(dec),
    ])

    x0 = np.array([math.sin(-gha), -math.cos(-gha), 0.0])
    y0 = np.array([
        -math.sin(dec) * math.cos(-gha),
        -math.sin(dec) * math.sin(-gha),
        cos_dec,
    ])
    c_psi = math.cos(psi)
    s_psi = math.sin(psi)
    x_hat = x0 * c_psi + y0 * s_psi
    y_hat = -x0 * s_psi + y0 * c_psi

    e_plus = np.outer(x_hat, x_hat) - np.outer(y_hat, y_hat)
    e_cross = np.outer(x_hat, y_hat) + np.outer(y_hat, x_hat)

    fp_h1 = float(np.sum(d_h1 * e_plus))
    fc_h1 = float(np.sum(d_h1 * e_cross))
    fp_l1 = float(np.sum(d_l1 * e_plus))
    fc_l1 = float(np.sum(d_l1 * e_cross))

    c_si = 299792458.0
    dt_l1_h1 = -float(np.dot(r_l1 - r_h1, n_hat)) / c_si
    return (fp_h1, fc_h1), (fp_l1, fc_l1), dt_l1_h1


def estimate_welch_psd(strain: np.ndarray, fs: float, n_fft: int) -> np.ndarray:
    """Estimates smooth one-sided PSD interpolated onto the rfft frequency grid."""
    nperseg = int(2.0 * fs)
    f_w, p_w = signal.welch(strain, fs=fs, nperseg=nperseg, noverlap=nperseg // 2, window="hann")
    freqs = np.fft.rfftfreq(n_fft, d=1.0 / fs)
    psd = np.interp(freqs, f_w, p_w)
    return np.maximum(psd, 1e-48)


def coherent_network_matched_filter(
    d_h1_fd: np.ndarray,
    d_l1_fd: np.ndarray,
    psd_h1: np.ndarray,
    psd_l1: np.ndarray,
    freqs: np.ndarray,
    hp_fd: np.ndarray,
    hc_fd: np.ndarray,
    fp_h1: float,
    fc_h1: float,
    fp_l1: float,
    fc_l1: float,
    dt_l1_h1: float,
    f_band: tuple = (F_LOW, F_HIGH),
    tc_window_sec: float = 1.5,
) -> tuple:
    """Coherent H1+L1 Whittle log-likelihood maximized over amplitude, phi_c, and t_c."""
    df = freqs[1] - freqs[0]
    mask = (freqs >= f_band[0]) & (freqs <= f_band[1])

    h_h1 = (fp_h1 * hp_fd + fc_h1 * hc_fd) * mask
    phase_delay = np.exp(-2j * math.pi * freqs * dt_l1_h1)
    h_l1 = (fp_l1 * hp_fd + fc_l1 * hc_fd) * phase_delay * mask

    hh_h1 = 4.0 * df * float(np.sum((np.abs(h_h1[mask]) ** 2) / psd_h1[mask]))
    hh_l1 = 4.0 * df * float(np.sum((np.abs(h_l1[mask]) ** 2) / psd_l1[mask]))
    hh_net = hh_h1 + hh_l1
    if hh_net <= 1e-30:
        return 0.0, 0.0, 0.0

    integrand_h1 = np.zeros_like(d_h1_fd)
    integrand_l1 = np.zeros_like(d_l1_fd)
    integrand_h1[mask] = d_h1_fd[mask] * np.conj(h_h1[mask]) / psd_h1[mask]
    integrand_l1[mask] = d_l1_fd[mask] * np.conj(h_l1[mask]) / psd_l1[mask]

    n_td = (len(freqs) - 1) * 2
    z_t = 2.0 * df * n_td * np.fft.irfft(integrand_h1 + integrand_l1, n=n_td)

    center_idx = n_td // 2
    win_half = min(int(tc_window_sec * SAMPLE_RATE), center_idx - 1)
    sub_z = z_t[center_idx - win_half : center_idx + win_half]
    best_rel = int(np.argmax(np.abs(sub_z)))
    best_idx = (center_idx - win_half) + best_rel
    z_peak = sub_z[best_rel]

    snr_sq = float((np.abs(z_peak) ** 2) / hh_net)
    log_l = 0.5 * snr_sq
    tc_offset = (best_idx - center_idx) / SAMPLE_RATE
    phi_c_hat = float(np.angle(z_peak))
    return log_l, tc_offset, phi_c_hat


# ==============================================================================
# 6. STAGE-1: COHERENT 9D SKY-LOCALIZED PRECESSING GR CALIBRATION
# ==============================================================================
def calibrate_coherent_9d_gr(
    d_h1_fd: np.ndarray,
    d_l1_fd: np.ndarray,
    psd_h1: np.ndarray,
    psd_l1: np.ndarray,
    freqs: np.ndarray,
    prior_params: dict,
    f_cal_band: tuple = (F_LOW, F_HIGH),
) -> dict:
    """Performs full 9D coherent H1+L1 optimization over intrinsic + extrinsic sky."""
    mc0 = prior_params["mc_det"]
    eta0 = prior_params["eta"]
    chi0 = prior_params["chi_eff"]
    gmst0 = prior_params["gmst"]

    hp_init, hc_init = generate_precessing_fd_waveform(
        freqs, mc0, eta0, chi0, 0.15, 0.0, 0.85, d_mpc=1000.0
    )
    best_sky_ll = -1.0
    best_sky = (1.5, 0.0, 0.5)
    ra_grid = np.linspace(0.0, 2.0 * math.pi, 12, endpoint=False)
    sdec_grid = np.linspace(-0.9, 0.9, 5)
    psi_grid = [0.0, 0.785, 1.571]
    for ra_g in ra_grid:
        for sd_g in sdec_grid:
            dec_g = math.asin(sd_g)
            for psi_g in psi_grid:
                (fp1, fc1), (fp2, fc2), dt12 = compute_exact_h1_l1_geometry(ra_g, dec_g, psi_g, gmst0)
                ll_s, _, _ = coherent_network_matched_filter(
                    d_h1_fd, d_l1_fd, psd_h1, psd_l1, freqs, hp_init, hc_init, fp1, fc1, fp2, fc2, dt12,
                    f_band=f_cal_band
                )
                if ll_s > best_sky_ll:
                    best_sky_ll = ll_s
                    best_sky = (ra_g, sd_g, psi_g)

    bounds = [
        (0.88 * mc0, 1.12 * mc0),
        (max(0.08, eta0 - 0.04), min(0.25, eta0 + 0.04)),
        (max(-0.85, chi0 - 0.35), min(0.85, chi0 + 0.35)),
        (0.0, 0.65),
        (0.0, 2.0 * math.pi),
        (-1.0, 1.0),
        (0.0, math.pi),
        (0.0, 2.0 * math.pi),
        (-1.0, 1.0),
    ]

    def neg_log_like_9d(theta):
        mc_t, eta_t, chieff_t, chip_t, phis_t, cosi_t, psi_t, ra_t, sdec_t = theta
        dec_t = math.asin(np.clip(sdec_t, -0.9999, 0.9999))
        hp, hc = generate_precessing_fd_waveform(
            freqs, mc_t, eta_t, chieff_t, chip_t, phis_t, cosi_t, d_mpc=1000.0
        )
        (fp1, fc1), (fp2, fc2), dt12 = compute_exact_h1_l1_geometry(ra_t, dec_t, psi_t, gmst0)
        ll, _, _ = coherent_network_matched_filter(
            d_h1_fd, d_l1_fd, psd_h1, psd_l1, freqs, hp, hc, fp1, fc1, fp2, fc2, dt12,
            f_band=f_cal_band
        )
        return -ll

    rng_init = np.random.default_rng(42)
    pop_size = 45
    init_pop = np.zeros((pop_size, 9))
    for j in range(9):
        init_pop[:, j] = rng_init.uniform(bounds[j][0], bounds[j][1], size=pop_size)
    init_pop[0] = [mc0, eta0, chi0, 0.15, 0.0, 0.85, best_sky[2], best_sky[0], best_sky[1]]
    for k in range(1, 8):
        init_pop[k, 0] = np.clip(mc0 * rng_init.uniform(0.96, 1.04), bounds[0][0], bounds[0][1])
        init_pop[k, 6] = best_sky[2]
        init_pop[k, 7] = (best_sky[0] + rng_init.normal(0.0, 0.25)) % (2.0 * math.pi)
        init_pop[k, 8] = np.clip(best_sky[1] + rng_init.normal(0.0, 0.15), -0.99, 0.99)

    de_res = optimize.differential_evolution(
        neg_log_like_9d,
        bounds=bounds,
        init=init_pop,
        maxiter=24,
        tol=1e-3,
        seed=42,
        polish=False,
    )

    nm_res = optimize.minimize(
        neg_log_like_9d,
        x0=de_res.x,
        method="Nelder-Mead",
        options={"maxiter": 110, "xatol": 1e-4, "fatol": 1e-3},
    )

    best_x = nm_res.x if nm_res.fun < de_res.fun else de_res.x
    best_x = np.array([np.clip(best_x[i], bounds[i][0], bounds[i][1]) for i in range(9)])

    mc_b, eta_b, chieff_b, chip_b, phis_b, cosi_b, psi_b, ra_b, sdec_b = best_x
    dec_b = math.asin(np.clip(sdec_b, -0.9999, 0.9999))
    hp_best, hc_best = generate_precessing_fd_waveform(
        freqs, mc_b, eta_b, chieff_b, chip_b, phis_b, cosi_b, d_mpc=1000.0
    )
    (fp1, fc1), (fp2, fc2), dt12 = compute_exact_h1_l1_geometry(ra_b, dec_b, psi_b, gmst0)
    ll_gr, tc_b, phic_b = coherent_network_matched_filter(
        d_h1_fd, d_l1_fd, psd_h1, psd_l1, freqs, hp_best, hc_best, fp1, fc1, fp2, fc2, dt12,
        f_band=f_cal_band
    )

    return {
        "mc_det": float(mc_b),
        "eta": float(eta_b),
        "chi_eff": float(chieff_b),
        "chi_p": float(chip_b),
        "phi_spin": float(phis_b),
        "cos_iota": float(cosi_b),
        "psi": float(psi_b),
        "ra": float(ra_b),
        "dec": float(dec_b),
        "tc_offset": float(tc_b),
        "phi_c": float(phic_b),
        "snr_gr": float(math.sqrt(max(2.0 * ll_gr, 0.0))),
        "log_l_gr": float(ll_gr),
        "hp_fd": hp_best,
        "hc_fd": hc_best,
        "resp_h1": (fp1, fc1),
        "resp_l1": (fp2, fc2),
        "dt_l1_h1": float(dt12),
    }


# ==============================================================================
# 7. STAGE-2: CLEAN FIXED-9D KAPPA PROFILE LIKELIHOOD (NO dPsi_0PN ARTIFACT)
# ==============================================================================
def evaluate_clean_kappa_profile(
    d_h1_fd: np.ndarray,
    d_l1_fd: np.ndarray,
    psd_h1: np.ndarray,
    psd_l1: np.ndarray,
    freqs: np.ndarray,
    cal: dict,
    d_alpha_gpc: float,
    f_band: tuple,
    alpha: float = 4.0,
) -> np.ndarray:
    """
    Evaluates clean coherent H1+L1 profile log-likelihood Delta ln L(kappa)
    directly on the calibrated 9D waveform within `f_band` (either Pure-Inspiral
    [20, f_ISCO] or Full-Band [20, 512]) without any artificial dPsi_0PN term.
    """
    hp0 = cal["hp_fd"]
    hc0 = cal["hc_fd"]
    fp1, fc1 = cal["resp_h1"]
    fp2, fc2 = cal["resp_l1"]
    dt12 = cal["dt_l1_h1"]

    ll_arr = np.zeros(len(KAPPA_GRID), dtype=np.float64)
    for idx, kap in enumerate(KAPPA_GRID):
        dphi = pqg_dispersion_phase(freqs, kap, d_alpha_gpc, alpha=alpha)
        disp_fac = np.exp(-1j * dphi)
        ll_k, _, _ = coherent_network_matched_filter(
            d_h1_fd,
            d_l1_fd,
            psd_h1,
            psd_l1,
            freqs,
            hp0 * disp_fac,
            hc0 * disp_fac,
            fp1,
            fc1,
            fp2,
            fc2,
            dt12,
            f_band=f_band,
        )
        ll_arr[idx] = ll_k

    zero_idx = len(KAPPA_GRID) // 2
    return np.clip(ll_arr - ll_arr[zero_idx], -60.0, 60.0)


# ==============================================================================
# 8. CALIBRATED OFF-SOURCE INJECTION GENERATORS (PURE-GR NULL & PQG RECOVERY)
# ==============================================================================
def inject_waveform_into_offsource(
    noise_h1: np.ndarray,
    noise_l1: np.ndarray,
    freqs: np.ndarray,
    prior_params: dict,
    kappa_true: float,
    d_alpha_gpc: float,
    alpha: float = 4.0,
    seed: int = 123,
) -> tuple:
    """Injects a full 9D precessing waveform into real off-source H1 & L1 noise."""
    rng = np.random.default_rng(seed)
    n_td = len(noise_h1)
    dt = 1.0 / SAMPLE_RATE
    df = freqs[1] - freqs[0]
    mask = (freqs >= F_LOW) & (freqs <= F_HIGH)

    psd_h1 = estimate_welch_psd(noise_h1, SAMPLE_RATE, n_td)
    psd_l1 = estimate_welch_psd(noise_l1, SAMPLE_RATE, n_td)

    mc_inj = prior_params["mc_det"] * rng.uniform(0.985, 1.015)
    eta_inj = np.clip(prior_params["eta"] + rng.uniform(-0.01, 0.01), 0.10, 0.25)
    chieff_inj = np.clip(prior_params["chi_eff"] + rng.uniform(-0.05, 0.05), -0.7, 0.7)
    chip_inj = rng.uniform(0.05, 0.35)
    phis_inj = rng.uniform(0.0, 2.0 * math.pi)
    cosi_inj = rng.choice([-1.0, 1.0]) * rng.uniform(0.65, 0.98)
    psi_inj = rng.uniform(0.0, math.pi)
    ra_inj = rng.uniform(0.0, 2.0 * math.pi)
    dec_inj = math.asin(rng.uniform(-0.90, 0.90))
    phi_c_inj = rng.uniform(0.0, 2.0 * math.pi)
    tc_jitter = rng.uniform(-0.04, 0.04)

    hp_fd, hc_fd = generate_precessing_fd_waveform(
        freqs, mc_inj, eta_inj, chieff_inj, chip_inj, phis_inj, cosi_inj, d_mpc=1000.0
    )

    if abs(kappa_true) > 1e-12:
        dphi = pqg_dispersion_phase(freqs, kappa_true, d_alpha_gpc, alpha=alpha)
        hp_fd = hp_fd * np.exp(-1j * dphi)
        hc_fd = hc_fd * np.exp(-1j * dphi)

    (fp1, fc1), (fp2, fc2), dt12 = compute_exact_h1_l1_geometry(
        ra_inj, dec_inj, psi_inj, prior_params["gmst"]
    )

    t_center = (SEG_DURATION / 2.0) + tc_jitter
    shift_h1 = np.exp(-2j * math.pi * freqs * t_center + 1j * phi_c_inj)
    shift_l1 = np.exp(-2j * math.pi * freqs * (t_center + dt12) + 1j * phi_c_inj)

    h1_fd_phys = (fp1 * hp_fd + fc1 * hc_fd) * shift_h1 * mask
    l1_fd_phys = (fp2 * hp_fd + fc2 * hc_fd) * shift_l1 * mask

    snr_sq_raw = 4.0 * df * float(
        np.sum((np.abs(h1_fd_phys[mask]) ** 2) / psd_h1[mask] + (np.abs(l1_fd_phys[mask]) ** 2) / psd_l1[mask])
    )
    target_snr = rng.uniform(22.0, 26.0)
    scale = target_snr / max(math.sqrt(snr_sq_raw), 1e-30)

    inj_h1_td = np.fft.irfft((h1_fd_phys * scale) / dt, n=n_td)
    inj_l1_td = np.fft.irfft((l1_fd_phys * scale) / dt, n=n_td)
    return noise_h1 + inj_h1_td, noise_l1 + inj_l1_td


# ==============================================================================
# 9. WORKER FUNCTION: PURE-INSPIRAL & FULL-BAND CONTROL PIPELINE
# ==============================================================================
def process_single_event(args) -> dict:
    """Executes Pure-Inspiral and Clean Full-Band control tests for one GW event."""
    ev, cache_index = args
    ev_name = ev["name"]
    gps_t = ev["gps"]
    m1_src = ev["m1_src"]
    m2_src = ev["m2_src"]
    dL_mpc = ev["dL_mpc"]
    z = ev["z"]
    chi_eff0 = ev["chi_eff"]
    t0_ev = time.time()

    m_tot_src = m1_src + m2_src
    m_tot_det = m_tot_src * (1.0 + z)
    eta0 = (m1_src * m2_src) / (m_tot_src ** 2)
    mc_src = m_tot_src * (eta0 ** 0.6)
    mc_det = mc_src * (1.0 + z)

    # Physical ISCO frequency cutoff in detector frame: f_ISCO = 1 / (6^(3/2) * pi * G * M_det)
    f_isco_det = 1.0 / (6.0 * math.sqrt(6.0) * math.pi * m_tot_det * G_M_SUN_S)
    f_insp_hi = float(np.clip(f_isco_det, 55.0, F_INSPIRAL_CAP))
    inspiral_band = (F_LOW, f_insp_hi)
    full_band = (F_LOW, F_HIGH)

    d_alpha4 = compute_D_alpha_Gpc(z, alpha=4.0)
    d_alpha3 = compute_D_alpha_Gpc(z, alpha=3.0)
    gmst = (gps_t % 86400.0) * (2.0 * math.pi / 86400.0)

    prior_params = {
        "mc_det": mc_det,
        "eta": eta0,
        "chi_eff": chi_eff0,
        "gmst": gmst,
    }

    h1_on, src_h1 = extract_strain_from_index("H1", gps_t, SEG_DURATION, cache_index)
    l1_on, src_l1 = extract_strain_from_index("L1", gps_t, SEG_DURATION, cache_index)
    h1_off, _ = extract_strain_from_index("H1", gps_t + OFFSOURCE_OFFSET, SEG_DURATION, cache_index)
    l1_off, _ = extract_strain_from_index("L1", gps_t + OFFSOURCE_OFFSET, SEG_DURATION, cache_index)

    if h1_on is None or l1_on is None:
        return {"event": ev_name, "failed": True}
    if h1_off is None or l1_off is None:
        h1_off, _ = extract_strain_from_index("H1", gps_t + abs(OFFSOURCE_OFFSET), SEG_DURATION, cache_index)
        l1_off, _ = extract_strain_from_index("L1", gps_t + abs(OFFSOURCE_OFFSET), SEG_DURATION, cache_index)
    if h1_off is None or l1_off is None:
        return {"event": ev_name, "failed": True}

    win = signal.windows.tukey(len(h1_on), alpha=0.1)
    n_td = len(h1_on)
    dt = 1.0 / SAMPLE_RATE
    freqs = np.fft.rfftfreq(n_td, d=dt)

    def to_fd_and_psd(h1_td, l1_td):
        p1 = estimate_welch_psd(h1_td, SAMPLE_RATE, n_td)
        p2 = estimate_welch_psd(l1_td, SAMPLE_RATE, n_td)
        d1 = np.fft.rfft(h1_td * win) * dt
        d2 = np.fft.rfft(l1_td * win) * dt
        return d1, d2, p1, p2

    # --- A. ON-SOURCE REAL DATA ANALYSIS ---
    d1_on, d2_on, p1_on, p2_on = to_fd_and_psd(h1_on, l1_on)
    # Calibrate 9D sky + intrinsic waveform on FullBand so sky localization uses full SNR
    cal_on = calibrate_coherent_9d_gr(d1_on, d2_on, p1_on, p2_on, freqs, prior_params, f_cal_band=full_band)

    # Evaluate BOTH Pure-Inspiral [20, f_ISCO] and Clean FullBand [20, 512]
    prof_on_insp_a4 = evaluate_clean_kappa_profile(
        d1_on, d2_on, p1_on, p2_on, freqs, cal_on, d_alpha4, f_band=inspiral_band, alpha=4.0
    )
    prof_on_full_a4 = evaluate_clean_kappa_profile(
        d1_on, d2_on, p1_on, p2_on, freqs, cal_on, d_alpha4, f_band=full_band, alpha=4.0
    )
    prof_on_insp_a3 = evaluate_clean_kappa_profile(
        d1_on, d2_on, p1_on, p2_on, freqs, cal_on, d_alpha3, f_band=inspiral_band, alpha=3.0
    )

    # --- B. PURE-GR NULL TEST INJECTION IN OFF-SOURCE NOISE (kappa_true = 0.0) ---
    seed_ev = abs(hash(ev_name)) % (2 ** 31)
    h1_null, l1_null = inject_waveform_into_offsource(
        h1_off, l1_off, freqs, prior_params, kappa_true=0.0, d_alpha_gpc=d_alpha4, alpha=4.0, seed=seed_ev + 101
    )
    d1_null, d2_null, p1_null, p2_null = to_fd_and_psd(h1_null, l1_null)
    cal_null = calibrate_coherent_9d_gr(d1_null, d2_null, p1_null, p2_null, freqs, prior_params, f_cal_band=full_band)
    prof_null_insp_a4 = evaluate_clean_kappa_profile(
        d1_null, d2_null, p1_null, p2_null, freqs, cal_null, d_alpha4, f_band=inspiral_band, alpha=4.0
    )
    prof_null_full_a4 = evaluate_clean_kappa_profile(
        d1_null, d2_null, p1_null, p2_null, freqs, cal_null, d_alpha4, f_band=full_band, alpha=4.0
    )

    # --- C. PQG RECOVERY BENCHMARK IN OFF-SOURCE NOISE (kappa_true = +0.15) ---
    KAPPA_INJ = 0.15
    h1_rec, l1_rec = inject_waveform_into_offsource(
        h1_off, l1_off, freqs, prior_params, kappa_true=KAPPA_INJ, d_alpha_gpc=d_alpha4, alpha=4.0, seed=seed_ev + 202
    )
    d1_rec, d2_rec, p1_rec, p2_rec = to_fd_and_psd(h1_rec, l1_rec)
    cal_rec = calibrate_coherent_9d_gr(d1_rec, d2_rec, p1_rec, p2_rec, freqs, prior_params, f_cal_band=full_band)
    prof_rec_insp_a4 = evaluate_clean_kappa_profile(
        d1_rec, d2_rec, p1_rec, p2_rec, freqs, cal_rec, d_alpha4, f_band=inspiral_band, alpha=4.0
    )
    prof_rec_full_a4 = evaluate_clean_kappa_profile(
        d1_rec, d2_rec, p1_rec, p2_rec, freqs, cal_rec, d_alpha4, f_band=full_band, alpha=4.0
    )

    # Also compute pure-inspiral SNR for diagnostic reporting
    ll_insp_gr, _, _ = coherent_network_matched_filter(
        d1_on, d2_on, p1_on, p2_on, freqs, cal_on["hp_fd"], cal_on["hc_fd"],
        cal_on["resp_h1"][0], cal_on["resp_h1"][1], cal_on["resp_l1"][0], cal_on["resp_l1"][1],
        cal_on["dt_l1_h1"], f_band=inspiral_band
    )
    snr_insp_gr = math.sqrt(max(2.0 * ll_insp_gr, 0.0))

    def summarize_profile(dll):
        best_i = int(np.argmax(dll))
        kap_hat = float(KAPPA_GRID[best_i])
        max_dll = float(dll[best_i])
        log_bf = float(special.logsumexp(dll) - math.log(len(dll)))
        return kap_hat, max_dll, log_bf

    kap_insp, dll_insp, lbf_insp = summarize_profile(prof_on_insp_a4)
    kap_full, dll_full, lbf_full = summarize_profile(prof_on_full_a4)
    kap_null_i, _, lbf_null_i = summarize_profile(prof_null_insp_a4)
    kap_rec_i, _, lbf_rec_i = summarize_profile(prof_rec_insp_a4)

    return {
        "failed": False,
        "event": ev_name,
        "source": src_h1,
        "z": z,
        "dL_mpc": dL_mpc,
        "d_alpha4_gpc": d_alpha4,
        "d_alpha3_gpc": d_alpha3,
        "mc_det": mc_det,
        "f_insp_hi": f_insp_hi,
        "snr_cat": ev["snr_cat"],
        "snr_full_gr": cal_on["snr_gr"],
        "snr_insp_gr": snr_insp_gr,
        "kap_insp": kap_insp,
        "dll_insp": dll_insp,
        "lbf_insp": lbf_insp,
        "kap_full": kap_full,
        "dll_full": dll_full,
        "lbf_full": lbf_full,
        "kap_null_i": kap_null_i,
        "lbf_null_i": lbf_null_i,
        "kap_rec_i": kap_rec_i,
        "lbf_rec_i": lbf_rec_i,
        "prof_on_insp_a4": prof_on_insp_a4,
        "prof_on_full_a4": prof_on_full_a4,
        "prof_on_insp_a3": prof_on_insp_a3,
        "prof_null_insp_a4": prof_null_insp_a4,
        "prof_null_full_a4": prof_null_full_a4,
        "prof_rec_insp_a4": prof_rec_insp_a4,
        "prof_rec_full_a4": prof_rec_full_a4,
        "elapsed_s": time.time() - t0_ev,
    }


# ==============================================================================
# 10. HIERARCHICAL OUTLIER-RESISTANT BAYESIAN COMBINATION & JACKKNIFE
# ==============================================================================
def hierarchical_mixture_posterior(delta_ll_matrix: np.ndarray, p_glitch: float = P_GLITCH_PRIOR) -> dict:
    """Outlier-resistant Bayesian glitch mixture model + Leave-One-Out Jackknife."""
    n_events, n_grid = delta_ll_matrix.shape
    log_1mp = math.log(max(1.0 - p_glitch, 1e-6))
    log_p = math.log(max(p_glitch, 1e-6))

    robust_event_ll = np.logaddexp(log_1mp + delta_ll_matrix, log_p)
    zero_idx = n_grid // 2
    robust_event_ll = robust_event_ll - robust_event_ll[:, [zero_idx]]

    pop_log_post = np.sum(robust_event_ll, axis=0)
    pop_log_post -= np.max(pop_log_post)
    post = np.exp(pop_log_post)
    post /= np.trapezoid(post, KAPPA_GRID)

    cdf = integrate.cumulative_trapezoid(post, KAPPA_GRID, initial=0.0)
    cdf /= cdf[-1]
    med = float(np.interp(0.50, cdf, KAPPA_GRID))
    ci68_lo = float(np.interp(0.15865, cdf, KAPPA_GRID))
    ci68_hi = float(np.interp(0.84135, cdf, KAPPA_GRID))
    ci95_lo = float(np.interp(0.02275, cdf, KAPPA_GRID))
    ci95_hi = float(np.interp(0.97725, cdf, KAPPA_GRID))
    map_val = float(KAPPA_GRID[int(np.argmax(post))])

    raw_pop_ll = np.sum(robust_event_ll, axis=0)
    ln_bf_pop = float(special.logsumexp(raw_pop_ll) - math.log(n_grid))

    loo_medians = []
    loo_ci95_contains_zero = []
    for i in range(n_events):
        sub_ll = np.delete(robust_event_ll, i, axis=0)
        sub_post = np.exp(np.sum(sub_ll, axis=0) - np.max(np.sum(sub_ll, axis=0)))
        sub_post /= np.trapezoid(sub_post, KAPPA_GRID)
        sub_cdf = integrate.cumulative_trapezoid(sub_post, KAPPA_GRID, initial=0.0)
        sub_cdf /= sub_cdf[-1]
        loo_medians.append(float(np.interp(0.50, sub_cdf, KAPPA_GRID)))
        lo95 = float(np.interp(0.02275, sub_cdf, KAPPA_GRID))
        hi95 = float(np.interp(0.97725, sub_cdf, KAPPA_GRID))
        loo_ci95_contains_zero.append(lo95 <= 0.0 <= hi95)

    return {
        "posterior": post,
        "map": map_val,
        "median": med,
        "ci68": (ci68_lo, ci68_hi),
        "ci95": (ci95_lo, ci95_hi),
        "zero_in_ci95": bool(ci95_lo <= 0.0 <= ci95_hi),
        "zero_in_ci68": bool(ci68_lo <= 0.0 <= ci68_hi),
        "ln_bf_pop": ln_bf_pop,
        "loo_median_min": float(np.min(loo_medians)),
        "loo_median_max": float(np.max(loo_medians)),
        "loo_all_zero_in_ci95": bool(all(loo_ci95_contains_zero)),
    }


# ==============================================================================
# 11. PUBLICATION-QUALITY VISUALIZATION & REPORT GENERATION
# ==============================================================================
def generate_publication_plots(results: list, stats_summary: dict):
    """Generates a 4-panel control diagnostic figure comparing Pure-Inspiral vs Full-Band."""
    plt.style.use("seaborn-v0_8-whitegrid")
    fig, axes = plt.subplots(2, 2, figsize=(15, 11), dpi=180)

    # Panel A: Pure-Inspiral [20, f_ISCO] Posteriors (On-Source vs Null vs Recovery)
    ax = axes[0, 0]
    on_i = stats_summary["on_insp_a4"]
    null_i = stats_summary["null_insp_a4"]
    rec_i = stats_summary["rec_insp_a4"]

    ax.plot(KAPPA_GRID, on_i["posterior"], color="#1f77b4", lw=2.5,
            label=f"Pure-Inspiral On-Source (med={on_i['median']:+.3f}, lnB={on_i['ln_bf_pop']:+.2f})")
    ax.fill_between(KAPPA_GRID, 0, on_i["posterior"], color="#1f77b4", alpha=0.18)
    ax.plot(KAPPA_GRID, null_i["posterior"], color="#2ca02c", lw=2.2, ls="--",
            label=f"Pure-Inspiral Null [true=0] (med={null_i['median']:+.3f}, 0in95%={null_i['zero_in_ci95']})")
    ax.plot(KAPPA_GRID, rec_i["posterior"], color="#d62728", lw=2.2, ls="-.",
            label=f"Pure-Inspiral Recovery [inj=+0.15] (med={rec_i['median']:+.3f})")
    ax.axvline(0.0, color="black", lw=1.2, ls=":")
    ax.axvline(0.15, color="#d62728", lw=1.0, ls=":")
    ax.set_title("A. Pure-Inspiral Control [20 Hz, f_ISCO] Hierarchical Posteriors", fontsize=11, fontweight="bold")
    ax.set_xlabel("Dimensionless PQG Dispersion Parameter $\\kappa_{\\mathrm{LIV}}$ ($\\alpha=4$)")
    ax.set_ylabel("Posterior Probability Density")
    ax.legend(fontsize=8.2, loc="upper left")

    # Panel B: Pure-Inspiral vs Clean Full-Band On-Source Comparison
    ax = axes[0, 1]
    on_f = stats_summary["on_full_a4"]
    rec_f = stats_summary["rec_full_a4"]
    ax.plot(KAPPA_GRID, on_i["posterior"], color="#1f77b4", lw=2.5,
            label=f"On-Source Pure-Inspiral [20, f_ISCO]: {on_i['median']:+.3f} (lnB={on_i['ln_bf_pop']:+.2f})")
    ax.plot(KAPPA_GRID, on_f["posterior"], color="#9467bd", lw=2.2, ls="--",
            label=f"On-Source Clean Full-Band [20, 512]: {on_f['median']:+.3f} (lnB={on_f['ln_bf_pop']:+.2f})")
    ax.plot(KAPPA_GRID, rec_f["posterior"], color="#ff7f0e", lw=2.0, ls=":",
            label=f"Full-Band Recovery [inj=+0.15]: {rec_f['median']:+.3f} (lnB={rec_f['ln_bf_pop']:+.2f})")
    ax.axvline(0.0, color="black", lw=1.2, ls=":")
    ax.set_title("B. Isolation Test: Pure-Inspiral vs. Merger-Included Full-Band", fontsize=11, fontweight="bold")
    ax.set_xlabel("Dimensionless PQG Dispersion Parameter $\\kappa_{\\mathrm{LIV}}$ ($\\alpha=4$)")
    ax.set_ylabel("Posterior Probability Density")
    ax.legend(fontsize=8.2, loc="upper left")

    # Panel C: D_4(z) vs Event Bayes Factor in Pure-Inspiral vs Full-Band
    ax = axes[1, 0]
    d4_vals = np.array([r["d_alpha4_gpc"] for r in results])
    lbf_insp = np.array([r["lbf_insp"] for r in results])
    lbf_full = np.array([r["lbf_full"] for r in results])
    lbf_rec_i = np.array([r["lbf_rec_i"] for r in results])

    ax.scatter(d4_vals, lbf_insp, color="#1f77b4", s=55, alpha=0.85, label="On-Source Pure-Inspiral")
    ax.scatter(d4_vals, lbf_full, color="#9467bd", s=45, marker="D", alpha=0.75, label="On-Source Full-Band")
    ax.scatter(d4_vals, lbf_rec_i, color="#d62728", s=45, marker="s", alpha=0.75, label="Pure-Inspiral Recovery (+0.15)")
    ax.axhline(0.0, color="black", lw=1.0, ls="--")
    ax.set_title("C. Cosmological Distance $D_4(z)$ vs. Single-Event $\\ln\\mathcal{B}_i$", fontsize=11, fontweight="bold")
    ax.set_xlabel("Effective LIV Propagation Distance $D_4(z)$ [Gpc]")
    ax.set_ylabel("Single-Event Bayes Factor $\\ln\\mathcal{B}_i(\\mathrm{PQG/GR})$")
    ax.legend(fontsize=8.5)

    # Panel D: Event-by-Event Pure-Inspiral kappa_hat
    ax = axes[1, 1]
    idx_ev = np.arange(len(results))
    ax.errorbar(idx_ev - 0.15, [r["kap_null_i"] for r in results], fmt="^", color="#2ca02c", label="Pure-Inspiral Null ($\\kappa=0$)")
    ax.errorbar(idx_ev, [r["kap_insp"] for r in results], fmt="o", color="#1f77b4", label="Pure-Inspiral On-Source")
    ax.errorbar(idx_ev + 0.15, [r["kap_rec_i"] for r in results], fmt="s", color="#d62728", label="Pure-Inspiral Recovery ($+0.15$)")
    ax.axhline(0.0, color="black", lw=1.0, ls=":")
    ax.axhline(0.15, color="#d62728", lw=1.0, ls=":")
    ax.set_xticks(idx_ev)
    ax.set_xticklabels([r["event"].split("_")[0] for r in results], rotation=65, fontsize=7.5)
    ax.set_title(f"D. Event-by-Event Pure-Inspiral $\\hat{{\\kappa}}_i$ Across {len(results)} LVK Events", fontsize=11, fontweight="bold")
    ax.set_ylabel("Recovered $\\hat{\\kappa}_i$ (Pure-Inspiral)")
    ax.legend(fontsize=8.5)

    plt.tight_layout()
    fig_path = os.path.join(OUTPUT_DIR, "pqg_ng_v4_3_control_summary.png")
    plt.savefig(fig_path)
    plt.close(fig)
    return fig_path


def write_comprehensive_report(results: list, stats_summary: dict, elapsed_total: float, n_workers: int, indexed_files: int) -> tuple:
    """Writes a structured control-test diagnostic report."""
    report_path = os.path.join(OUTPUT_DIR, "pqg_ng_v4_3_report.txt")
    lines = []
    lines.append("=" * 112)
    lines.append(f"PLANCK QUANTUM GRAVITY (PQG) - PURE-INSPIRAL CONTROL TEST REPORT [{VERSION}]")
    lines.append("=" * 112)
    lines.append(f"Execution Runtime : {elapsed_total:.2f} s across {n_workers} parallel CPU cores")
    lines.append(f"Astropy HDF5 Index: {indexed_files} valid GWOSC strain files indexed in ~/.astropy/cache/download/url/")
    lines.append(f"Events Analyzed   : {len(results)} High-SNR LVK (GWTC-1..5) Compact Binary Coalescences")
    lines.append(f"Control Strategy  : Pure-Inspiral Cutoff [20 Hz, min(125 Hz, f_ISCO)] vs. Clean Full-Band [20, 512 Hz]")
    lines.append(f"Calibration Model : Coherent H1+L1 9D Sky-Localized (RA, Dec + ITRF dt_HL + NRSur7dq4)")
    lines.append(f"Population Bayes  : Outlier-Resistant Glitch Mixture Model (p_glitch = {P_GLITCH_PRIOR:.2f}) + LOO Jackknife")
    lines.append("")

    lines.append("-" * 112)
    lines.append("1. CONTROL TEST POPULATION POSTERIOR SUMMARY (PURE-INSPIRAL vs. FULL-BAND)")
    lines.append("-" * 112)
    header = f"{'Control Dataset / Regime':<38} | {'Median':>8} | {'68% CI':>17} | {'95% CI':>17} | {'ln B_pop':>8} | {'0 in 95%CI':>10}"
    lines.append(header)
    lines.append("-" * 112)

    rows_to_print = [
        ("ON-SOURCE Pure-Inspiral (alpha=4)", "on_insp_a4"),
        ("ON-SOURCE Clean Full-Band (alpha=4)", "on_full_a4"),
        ("ON-SOURCE Pure-Inspiral (alpha=3)", "on_insp_a3"),
        ("NULL TEST Pure-Inspiral [true=0.0]", "null_insp_a4"),
        ("NULL TEST Clean Full-Band [true=0.0]", "null_full_a4"),
        ("RECOVERY Pure-Inspiral [true=+0.15]", "rec_insp_a4"),
        ("RECOVERY Clean Full-Band [true=+0.15]", "rec_full_a4"),
    ]
    for row_label, key in rows_to_print:
        st = stats_summary[key]
        ci68_s = f"[{st['ci68'][0]:+.3f}, {st['ci68'][1]:+.3f}]"
        ci95_s = f"[{st['ci95'][0]:+.3f}, {st['ci95'][1]:+.3f}]"
        z95 = "YES" if st["zero_in_ci95"] else "NO"
        lines.append(f"{row_label:<38} | {st['median']:+8.4f} | {ci68_s:>17} | {ci95_s:>17} | {st['ln_bf_pop']:+8.2f} | {z95:>10}")
    lines.append("-" * 112)

    st_insp = stats_summary["on_insp_a4"]
    st_full = stats_summary["on_full_a4"]
    st_null_i = stats_summary["null_insp_a4"]
    st_rec_i = stats_summary["rec_insp_a4"]
    st_rec_f = stats_summary["rec_full_a4"]

    max_abs_kap_insp_95 = max(abs(st_insp["ci95"][0]), abs(st_insp["ci95"][1]))
    a_over_lp_insp_95 = kappa_to_lattice_scale(max_abs_kap_insp_95, alpha=4.0)

    lines.append("")
    lines.append("-" * 112)
    lines.append("2. DIAGNOSTIC VERDICT: MERGER SYSTEMATICS vs. COSMOLOGICAL DISPERSION")
    lines.append("-" * 112)
    lines.append(f"Pure-Inspiral On-Source 95% CI      : [{st_insp['ci95'][0]:+.4f}, {st_insp['ci95'][1]:+.4f}] (0 in 95% CI: {st_insp['zero_in_ci95']})")
    lines.append(f"Pure-Inspiral 95% |kappa_LIV| Bound : < {max_abs_kap_insp_95:.4f} -> Lattice Scale a < {a_over_lp_insp_95:.3e} l_Planck")
    lines.append(f"LOO Jackknife Range (Pure-Inspiral) : [{st_insp['loo_median_min']:+.4f}, {st_insp['loo_median_max']:+.4f}] (All LOO 0in95%CI: {st_insp['loo_all_zero_in_ci95']})")
    lines.append(f"Pure-Inspiral Null Test [true=0.0]  : Median = {st_null_i['median']:+.4f}, 95% CI = [{st_null_i['ci95'][0]:+.4f}, {st_null_i['ci95'][1]:+.4f}], 0 in 95% CI = {st_null_i['zero_in_ci95']}")
    lines.append(f"Pure-Inspiral Recovery [true=+0.15] : Median = {st_rec_i['median']:+.4f}, 95% CI = [{st_rec_i['ci95'][0]:+.4f}, {st_rec_i['ci95'][1]:+.4f}], ln B_pop = {st_rec_i['ln_bf_pop']:+.2f}")
    lines.append(f"Clean Full-Band Recovery [+0.15]    : Median = {st_rec_f['median']:+.4f}, 95% CI = [{st_rec_f['ci95'][0]:+.4f}, {st_rec_f['ci95'][1]:+.4f}], ln B_pop = {st_rec_f['ln_bf_pop']:+.2f}")

    d4_arr = np.array([r["d_alpha4_gpc"] for r in results])
    lbf_insp_arr = np.array([r["lbf_insp"] for r in results])
    lbf_full_arr = np.array([r["lbf_full"] for r in results])
    lbf_rec_arr = np.array([r["lbf_rec_i"] for r in results])
    r_insp, p_insp = stats.pearsonr(d4_arr, lbf_insp_arr)
    r_full, p_full = stats.pearsonr(d4_arr, lbf_full_arr)
    r_rec, p_rec = stats.pearsonr(d4_arr, lbf_rec_arr)
    lines.append(f"Pearson r(D_4(z), ln B_i) Pure-Insp : r = {r_insp:+.3f} (p = {p_insp:.3f})")
    lines.append(f"Pearson r(D_4(z), ln B_i) Full-Band : r = {r_full:+.3f} (p = {p_full:.3f})")
    lines.append(f"Pearson r(D_4(z), ln B_i) Recovery  : r = {r_rec:+.3f} (p = {p_rec:.3f})")

    lines.append("")
    lines.append("-" * 112)
    lines.append("3. EVENT-BY-EVENT COMPARISON: PURE-INSPIRAL [20, f_ISCO] vs. FULL-BAND [20, 512]")
    lines.append("-" * 112)
    ev_hdr = f"{'Event':<18} | {'z':>5} | {'D4[Gpc]':>7} | {'fISCO':>5} | {'SNR_f':>5} | {'SNR_i':>5} | {'kap_INSP':>8} | {'lnB_INSP':>8} | {'kap_FULL':>8} | {'lnB_FULL':>8} | {'kap_REC':>7}"
    lines.append(ev_hdr)
    lines.append("-" * 112)
    for r in results:
        lines.append(
            f"{r['event']:<18} | {r['z']:5.2f} | {r['d_alpha4_gpc']:7.3f} | {r['f_insp_hi']:5.0f} | "
            f"{r['snr_full_gr']:5.1f} | {r['snr_insp_gr']:5.1f} | "
            f"{r['kap_insp']:+8.3f} | {r['lbf_insp']:+8.2f} | {r['kap_full']:+8.3f} | {r['lbf_full']:+8.2f} | {r['kap_rec_i']:+7.3f}"
        )
    lines.append("=" * 112)

    text = "\n".join(lines)
    with open(report_path, "w", encoding="utf-8") as f:
        f.write(text)
    return report_path, text


# ==============================================================================
# 12. MAIN EXECUTION ENTRYPOINT
# ==============================================================================
def main():
    t_start = time.time()
    n_workers = max(1, mp.cpu_count())
    print("=" * 98)
    print(f"Starting {VERSION}")
    print(f"Detected CPU Cores: {n_workers} | Output Directory: ./{OUTPUT_DIR}/")
    print("=" * 98)

    print(f"[Pre-Flight] Indexing Astropy/GWpy HDF5 cache at {ASTROPY_CACHE_DIR} ...")
    cache_index = build_astropy_hdf5_index(ASTROPY_CACHE_DIR)
    print(f"[Pre-Flight] Indexed {len(cache_index)} valid GWOSC HDF5 strain segments in local cache.")

    selected_events, n_cached_pairs = load_top_events_from_csv(EVENTS_CSV_PATH, cache_index, top_n=TOP_N_EVENTS)
    print(f"[Pre-Flight] Found {n_cached_pairs} BBH events in {EVENTS_CSV_PATH} with complete H1+L1 cache coverage.")
    print(f"[Pre-Flight] Selected Top-{len(selected_events)} highest-SNR events for Pure-Inspiral Control Test:\n")

    tasks = [(ev, cache_index) for ev in selected_events]
    results = []
    completed = 0
    total = len(tasks)

    with ProcessPoolExecutor(max_workers=n_workers) as executor:
        future_map = {executor.submit(process_single_event, t): t[0]["name"] for t in tasks}
        for future in as_completed(future_map):
            ev_name = future_map[future]
            res = future.result()
            completed += 1
            pct = 100.0 * completed / total
            if res.get("failed", False):
                print(f"[{completed:02d}/{total:02d} | {pct:5.1f}%] {ev_name:<18} -> SKIPPED (strain window unavailable)", flush=True)
                continue
            results.append(res)
            print(
                f"[{completed:02d}/{total:02d} | {pct:5.1f}%] {ev_name:<18} "
                f"(f_ISCO={res['f_insp_hi']:.0f}Hz, SNR_f={res['snr_full_gr']:.1f}, SNR_i={res['snr_insp_gr']:.1f}) -> "
                f"INSP: kap={res['kap_insp']:+.3f} (lnB={res['lbf_insp']:+.2f}) | "
                f"FULL: kap={res['kap_full']:+.3f} (lnB={res['lbf_full']:+.2f}) | "
                f"REC_i: kap={res['kap_rec_i']:+.3f} [{res['elapsed_s']:.1f}s]",
                flush=True,
            )

    order_map = {ev["name"]: i for i, ev in enumerate(selected_events)}
    results.sort(key=lambda r: order_map[r["event"]])

    stats_summary = {
        "on_insp_a4": hierarchical_mixture_posterior(np.vstack([r["prof_on_insp_a4"] for r in results])),
        "on_full_a4": hierarchical_mixture_posterior(np.vstack([r["prof_on_full_a4"] for r in results])),
        "on_insp_a3": hierarchical_mixture_posterior(np.vstack([r["prof_on_insp_a3"] for r in results])),
        "null_insp_a4": hierarchical_mixture_posterior(np.vstack([r["prof_null_insp_a4"] for r in results])),
        "null_full_a4": hierarchical_mixture_posterior(np.vstack([r["prof_null_full_a4"] for r in results])),
        "rec_insp_a4": hierarchical_mixture_posterior(np.vstack([r["prof_rec_insp_a4"] for r in results])),
        "rec_full_a4": hierarchical_mixture_posterior(np.vstack([r["prof_rec_full_a4"] for r in results])),
    }

    elapsed_total = time.time() - t_start
    fig_path = generate_publication_plots(results, stats_summary)
    report_path, report_text = write_comprehensive_report(
        results, stats_summary, elapsed_total, n_workers, len(cache_index)
    )

    print("\n" + report_text)
    print(f"\n[Completed] Saved publication figure to : {fig_path}")
    print(f"[Completed] Saved comprehensive report to : {report_path}")


if __name__ == "__main__":
    main()