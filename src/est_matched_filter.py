"""Estimator C: Continuum-detrended matched-filter cross-correlation + LOBO estimator.

Completely non-parametric with respect to clouds, hazes, stellar TLSE, and instrument
offsets: removes a smooth weighted polynomial continuum per instrument segment from
both data and HITRAN2020 log-opacity templates, runs a simultaneous non-negative
generalized least-squares matched filter, calibrates against empirical circular-shift
null permutations, and runs Leave-One-Band-Out (LOBO) band-masking diagnostics.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import nnls

from data_io import SpectrumDataset
from opacities import SPECIES_ORDER, OpacityTable

# Major near-IR molecular bands (um) for Leave-One-Band-Out (LOBO)
LOBO_BANDS: List[Tuple[str, float, float]] = [
    ("1.1-1.5um", 1.10, 1.50),
    ("1.6-2.1um", 1.60, 2.10),
    ("2.1-2.6um", 2.10, 2.60),
    ("3.1-3.6um", 3.10, 3.60),
    ("4.1-4.6um", 4.10, 4.60),
]


@dataclass
class EstimatorCResult:
    species_raw_snr: Dict[str, float]
    species_cal_snr: Dict[str, float]
    species_emp_pval: Dict[str, float]
    species_lobo_min_snr: Dict[str, float]
    species_lobo_worst_band: Dict[str, str]
    pair_ch4_co2_cal_snr: float


def _detrend_segment(wl: np.ndarray, y: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Subtract weighted low-order polynomial continuum from a single segment."""
    n = len(wl)
    if n < 4:
        return y - np.sum(w * y) / max(np.sum(w), 1e-30)
    span = float(np.max(wl) - np.min(wl))
    if n >= 20 and span >= 1.2:
        deg = 2
    elif n >= 8 and span >= 0.4:
        deg = 1
    else:
        deg = 0
    x = (wl - np.mean(wl)) / max(0.5 * span, 1e-6)
    vander = np.vander(x, N=deg + 1)
    sw = np.sqrt(w)
    coef, _, _, _ = np.linalg.lstsq(vander * sw[:, None], y * sw, rcond=None)
    return y - vander @ coef


def _build_detrended_templates(
    ds: SpectrumDataset,
    opac: OpacityTable,
    mask: np.ndarray | None = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (y_det, err, T_mat[N, n_species]) after per-segment continuum detrending."""
    if mask is None:
        mask = np.ones(len(ds.wl_um), dtype=bool)
    wl = ds.wl_um[mask]
    y = ds.depth[mask]
    err = ds.depth_err[mask]
    seg = ds.seg_id[mask]

    xsecs = opac.get_cross_sections(ds.planet.t_eq_k, 0.01, wl_target_um=wl)
    # Effective transmission template is log(sigma) floored at 3.5 dex below peak
    # (only bands rising above the cloud/CIA continuum contribute to transmission features)
    raw_t = np.empty((len(wl), len(SPECIES_ORDER)), dtype=np.float64)
    for j, sp in enumerate(SPECIES_ORDER):
        ls = np.log10(np.maximum(xsecs[sp], 1e-35))
        peak = float(np.max(ls)) if len(ls) > 0 else -30.0
        raw_t[:, j] = np.maximum(ls, peak - 3.5)

    y_det = np.empty_like(y)
    t_det = np.empty_like(raw_t)
    for k in np.unique(seg):
        mk = seg == k
        wk = 1.0 / (err[mk] ** 2)
        y_det[mk] = _detrend_segment(wl[mk], y[mk], wk)
        for j in range(len(SPECIES_ORDER)):
            t_det[mk, j] = _detrend_segment(wl[mk], raw_t[mk, j], wk)

    # Normalize each template column to unit weighted L2 norm if nonzero
    sw = 1.0 / err
    for j in range(len(SPECIES_ORDER)):
        norm = float(np.linalg.norm(t_det[:, j] * sw))
        if norm > 1e-12:
            t_det[:, j] /= norm
        else:
            t_det[:, j] = 0.0
    return y_det, err, t_det


def _matched_filter_snrs(
    y_det: np.ndarray, err: np.ndarray, t_det: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute non-negative GLS drop-one-species matched-filter SNR and fit residuals."""
    sw = 1.0 / err
    yw = y_det * sw
    aw = t_det * sw[:, None]
    n_sp = aw.shape[1]

    coef_full, _ = nnls(aw, yw)
    resid_det = y_det - t_det @ coef_full
    chi2_full = float(np.sum((yw - aw @ coef_full) ** 2))
    snrs = np.zeros(n_sp, dtype=np.float64)
    for j in range(n_sp):
        if coef_full[j] <= 1e-12 or np.linalg.norm(aw[:, j]) < 1e-12:
            snrs[j] = 0.0
            continue
        cols = [c for c in range(n_sp) if c != j]
        coef_sub, _ = nnls(aw[:, cols], yw)
        chi2_sub = float(np.sum((yw - aw[:, cols] @ coef_sub) ** 2))
        dc2 = max(0.0, chi2_sub - chi2_full)
        snrs[j] = float(np.sqrt(dc2))
    return snrs, resid_det


def run_estimator_c(
    ds: SpectrumDataset,
    opac: OpacityTable,
    species_to_test: Sequence[str] = SPECIES_ORDER,
    n_perm: int = 200,
    seed: int = 42,
) -> EstimatorCResult:
    """Run Estimator C: matched-filter cross-correlation + empirical residual null + LOBO."""
    rng = np.random.default_rng(seed)
    y_det, err, t_det = _build_detrended_templates(ds, opac)
    raw_snrs, resid_det = _matched_filter_snrs(y_det, err, t_det)

    # Empirical null calibration on FIT RESIDUALS (not raw signal!) via per-segment
    # circular wavelength shifts, Winsorizing isolated >5*MAD unmodeled-line spikes
    # (e.g. optical Na/K doublets) so they do not teleport into unrelated IR bands.
    perm_snrs = np.zeros((n_perm, len(SPECIES_ORDER)), dtype=np.float64)
    unique_segs = np.unique(ds.seg_id)
    r_clean = resid_det.copy()
    for k in unique_segs:
        mk = ds.seg_id == k
        zk = resid_det[mk] / err[mk]
        mad = max(1.0, 1.4826 * float(np.median(np.abs(zk - np.median(zk)))))
        r_clean[mk] = np.clip(zk, -4.0 * mad, 4.0 * mad) * err[mk]

    for p in range(n_perm):
        r_perm = np.empty_like(r_clean)
        for k in unique_segs:
            mk = ds.seg_id == k
            rk = r_clean[mk]
            nk = len(rk)
            if nk > 4:
                shift = int(rng.integers(2, max(3, nk - 2)))
                rk = np.roll(rk, shift)
            seg_sign = float(rng.choice([-1.0, 1.0]))
            r_perm[mk] = rk * seg_sign
        perm_snrs[p], _ = _matched_filter_snrs(r_perm, err, t_det)

    # Empirical calibration: compare against residual-null RMS
    raw_dict: Dict[str, float] = {}
    cal_dict: Dict[str, float] = {}
    pval_dict: Dict[str, float] = {}
    lobo_min_dict: Dict[str, float] = {}
    lobo_band_dict: Dict[str, str] = {}

    # Compute LOBO SNRs across all bands that overlap the dataset
    band_snrs: Dict[str, np.ndarray] = {}
    for bname, blo, bhi in LOBO_BANDS:
        in_band = (ds.wl_um >= blo) & (ds.wl_um <= bhi)
        if np.sum(in_band) >= 2 and np.sum(~in_band) >= 10:
            yb, eb, tb = _build_detrended_templates(ds, opac, mask=~in_band)
            band_snrs[bname], _ = _matched_filter_snrs(yb, eb, tb)

    for j, sp in enumerate(SPECIES_ORDER):
        if sp not in species_to_test:
            continue
        r_snr = float(raw_snrs[j])
        null_rms = float(np.sqrt(max(2.0 * np.mean(perm_snrs[:, j] ** 2), 1.0)))
        c_snr = r_snr / max(1.0, null_rms)
        p_emp = float((1 + np.sum(perm_snrs[:, j] >= r_snr)) / (n_perm + 1))

        raw_dict[sp] = r_snr
        cal_dict[sp] = c_snr
        pval_dict[sp] = p_emp

        if band_snrs:
            worst_b = min(band_snrs.keys(), key=lambda b: float(band_snrs[b][j]))
            lobo_min_dict[sp] = float(band_snrs[worst_b][j]) / max(1.0, null_rms)
            lobo_band_dict[sp] = worst_b
        else:
            lobo_min_dict[sp] = c_snr
            lobo_band_dict[sp] = "none"

    pair_cal = float(min(cal_dict.get("CH4", 0.0), cal_dict.get("CO2", 0.0)))
    return EstimatorCResult(
        species_raw_snr=raw_dict,
        species_cal_snr=cal_dict,
        species_emp_pval=pval_dict,
        species_lobo_min_snr=lobo_min_dict,
        species_lobo_worst_band=lobo_band_dict,
        pair_ch4_co2_cal_snr=pair_cal,
    )
