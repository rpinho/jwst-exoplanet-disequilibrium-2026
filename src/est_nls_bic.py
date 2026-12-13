"""Estimator A: Semi-analytic isothermal/gray-cloud/haze forward model + bounded NLS/BIC.

Performs multi-start bounded Trust-Region Reflective nonlinear least squares
(`scipy.optimize.least_squares`) with self-consistent mean molecular weight and
per-instrument offsets (NO stellar TLSE contamination term, by design, so Estimator A
serves as the classical no-TLSE baseline compared against TLSE-aware Estimator B).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import least_squares
from scipy.special import erfcinv
from scipy.stats import chi2 as chi2_dist

from data_io import SpectrumDataset
from forward_model import DatasetOpacityCache, forward_transmission_depth
from opacities import SPECIES_ORDER, OpacityTable


@dataclass
class NLSFitResult:
    chi2: float
    dof: int
    bic: float
    params: Dict[str, float]
    model_depth: np.ndarray


@dataclass
class EstimatorAResult:
    full_fit: NLSFitResult
    flat_chi2: float
    species_delta_chi2: Dict[str, float]
    species_delta_bic: Dict[str, float]
    species_sigma: Dict[str, float]
    pair_ch4_co2_sigma: float          # min(sigma_CH4, sigma_CO2)
    pair_ch4_co2_joint_sigma: float    # 2-dof Wilks conversion for drop(CH4+CO2) vs full
    pair_ch4_co2_delta_bic: float


def _chi2_to_sigma(delta_chi2: float, df: int = 1) -> float:
    if delta_chi2 <= 0.0:
        return 0.0
    if df == 1:
        return float(np.sqrt(delta_chi2))
    pval = float(chi2_dist.sf(delta_chi2, df=df))
    if pval <= 1e-300:
        return float(np.sqrt(delta_chi2))
    return float(np.sqrt(2.0) * erfcinv(pval))


def fit_nls_model(
    ds: SpectrumDataset,
    opac: OpacityTable,
    active_species: Sequence[str] = SPECIES_ORDER,
    init_override: Dict[str, float] | None = None,
    n_starts: int = 3,
    max_nfev: int = 180,
    cache: DatasetOpacityCache | None = None,
) -> NLSFitResult:
    """Fit bounded NLS transmission model for a specified subset of active molecules."""
    if cache is None:
        cache = DatasetOpacityCache(opac, ds.wl_um, ds.planet.t_s_k)
    n_seg_off = max(0, len(ds.seg_names) - 1)
    t_eq = ds.planet.t_eq_k
    t_lo = max(150.0, 0.5 * t_eq)
    t_hi = min(1800.0, 1.8 * t_eq)

    # Parameter vector layout:
    # [r0_scale, temp_k, log10_p_cloud, log10_haze_amp, haze_slope, *log10_vmrs, *seg_offsets]
    lo = [0.85, t_lo, -6.0, -4.0, -8.0] + [-10.0] * len(active_species) + [-0.002] * n_seg_off
    hi = [1.15, t_hi, 1.0, 4.0, 0.0] + [-0.3] * len(active_species) + [0.002] * n_seg_off
    lo_arr = np.asarray(lo, dtype=np.float64)
    hi_arr = np.asarray(hi, dtype=np.float64)

    # Estimate initial r0_scale from median transit depth
    med_depth = float(np.median(ds.depth[ds.seg_id == 0]))
    r0_guess = float(np.clip(np.sqrt(max(med_depth, 1e-7) / ds.planet.nominal_depth), 0.88, 1.12))

    # Estimate initial segment offsets from median differences
    off_guesses = []
    for k in range(1, n_seg_off + 1):
        mk = ds.seg_id == k
        if np.any(mk):
            off_guesses.append(float(np.clip(np.median(ds.depth[mk]) - med_depth, -0.0015, 0.0015)))
        else:
            off_guesses.append(0.0)

    sp_indices = [SPECIES_ORDER.index(sp) for sp in active_species]

    def _unpack(x: np.ndarray) -> Tuple[float, float, float, float, float, Dict[str, float], np.ndarray]:
        r0_s, temp_k, lp_c, lh_a, h_sl = x[0], x[1], x[2], x[3], x[4]
        vmrs = {sp: -12.0 for sp in SPECIES_ORDER}
        for i, sp in enumerate(active_species):
            vmrs[sp] = float(x[5 + i])
        offs = x[5 + len(active_species) :] if n_seg_off > 0 else np.empty(0, dtype=np.float64)
        return float(r0_s), float(temp_k), float(lp_c), float(lh_a), float(h_sl), vmrs, offs

    def _residuals(x: np.ndarray) -> np.ndarray:
        vmr_vec = np.full(len(SPECIES_ORDER), -12.0, dtype=np.float64)
        for i, sp_i in enumerate(sp_indices):
            vmr_vec[sp_i] = float(x[5 + i])
        offs = x[5 + len(active_species) :] if n_seg_off > 0 else None
        mod = cache.forward_depth(
            ds.planet,
            log10_vmr_vec=vmr_vec,
            temp_k=float(x[1]),
            log10_p_cloud_bar=float(x[2]),
            r0_scale=float(x[0]),
            mu_bg=2.3,
            log10_haze_amp=float(x[3]),
            haze_slope=float(x[4]),
            seg_id=ds.seg_id,
            seg_offsets=offs,
        )
        return (mod - ds.depth) / ds.depth_err

    # Deterministic multi-start initializations (clear, moderate cloud, high VMR)
    starts: List[np.ndarray] = []
    if init_override is not None:
        x0 = [
            init_override.get("r0_scale", r0_guess),
            init_override.get("temp_k", t_eq),
            init_override.get("log10_p_cloud", -1.0),
            init_override.get("log10_haze_amp", -3.0),
            init_override.get("haze_slope", -4.0),
        ]
        x0 += [init_override.get(f"log10_{sp}", -5.0) for sp in active_species]
        x0 += [init_override.get(f"offset_{k}", off_guesses[k - 1]) for k in range(1, n_seg_off + 1)]
        starts.append(np.clip(np.asarray(x0, dtype=np.float64), lo_arr + 1e-6, hi_arr - 1e-6))

    presets = [
        (r0_guess, np.clip(t_eq, t_lo + 1, t_hi - 1), -0.5, -3.5, -4.0, -3.5),
        (r0_guess, np.clip(0.85 * t_eq, t_lo + 1, t_hi - 1), -2.5, -1.0, -4.0, -5.5),
        (r0_guess, np.clip(1.15 * t_eq, t_lo + 1, t_hi - 1), 0.2, -3.8, -2.0, -2.5),
    ]
    for pr in presets:
        if len(starts) >= n_starts:
            break
        x0 = [pr[0], pr[1], pr[2], pr[3], pr[4]] + [pr[5]] * len(active_species) + off_guesses
        starts.append(np.clip(np.asarray(x0, dtype=np.float64), lo_arr + 1e-6, hi_arr - 1e-6))

    best_res = None
    best_chi2 = np.inf
    for x0 in starts:
        res = least_squares(
            _residuals,
            x0,
            bounds=(lo_arr, hi_arr),
            method="trf",
            max_nfev=max_nfev,
            ftol=1e-6,
            xtol=1e-6,
        )
        c2 = float(np.sum(res.fun ** 2))
        if c2 < best_chi2:
            best_chi2 = c2
            best_res = res

    assert best_res is not None
    r0_s, temp_k, lp_c, lh_a, h_sl, vmrs, offs = _unpack(best_res.x)
    model_depth = ds.depth + best_res.fun * ds.depth_err
    k_params = len(best_res.x)
    n_pts = len(ds.wl_um)
    bic = best_chi2 + k_params * float(np.log(max(n_pts, 1)))

    params_dict: Dict[str, float] = {
        "r0_scale": r0_s,
        "temp_k": temp_k,
        "log10_p_cloud": lp_c,
        "log10_haze_amp": lh_a,
        "haze_slope": h_sl,
    }
    for sp in active_species:
        params_dict[f"log10_{sp}"] = vmrs[sp]
    for k, off in enumerate(offs, start=1):
        params_dict[f"offset_{k}"] = float(off)

    return NLSFitResult(
        chi2=best_chi2,
        dof=max(1, n_pts - k_params),
        bic=bic,
        params=params_dict,
        model_depth=model_depth,
    )


def run_estimator_a(
    ds: SpectrumDataset,
    opac: OpacityTable,
    species_to_test: Sequence[str] = SPECIES_ORDER,
    n_starts: int = 3,
    max_nfev: int = 160,
) -> EstimatorAResult:
    """Run Estimator A (full model + nested drop-one-species + drop-pair + flat null)."""
    full = fit_nls_model(ds, opac, active_species=SPECIES_ORDER, n_starts=n_starts, max_nfev=max_nfev)
    flat = fit_nls_model(
        ds, opac, active_species=(), init_override=full.params, n_starts=max(2, n_starts - 1), max_nfev=max_nfev
    )

    chi2_red = max(1.0, full.chi2 / max(full.dof, 1))
    d_chi2: Dict[str, float] = {}
    d_bic: Dict[str, float] = {}
    sigmas: Dict[str, float] = {}

    for sp in species_to_test:
        sub = [s for s in SPECIES_ORDER if s != sp]
        drop_fit = fit_nls_model(
            ds, opac, active_species=sub, init_override=full.params, n_starts=max(2, n_starts - 1), max_nfev=max_nfev
        )
        dc2 = max(0.0, drop_fit.chi2 - full.chi2)
        d_chi2[sp] = dc2
        d_bic[sp] = (drop_fit.chi2 - full.chi2) / chi2_red - float(np.log(max(len(ds.wl_um), 1)))
        sigmas[sp] = _chi2_to_sigma(dc2 / chi2_red, df=1)

    # Drop CH4 + CO2 simultaneously
    sub_pair = [s for s in SPECIES_ORDER if s not in ("CH4", "CO2")]
    drop_pair = fit_nls_model(
        ds, opac, active_species=sub_pair, init_override=full.params, n_starts=max(2, n_starts - 1), max_nfev=max_nfev
    )
    dc2_pair = max(0.0, drop_pair.chi2 - full.chi2)
    pair_joint_sigma = _chi2_to_sigma(dc2_pair / chi2_red, df=2)
    pair_min_sigma = min(sigmas.get("CH4", 0.0), sigmas.get("CO2", 0.0))

    return EstimatorAResult(
        full_fit=full,
        flat_chi2=flat.chi2,
        species_delta_chi2=d_chi2,
        species_delta_bic=d_bic,
        species_sigma=sigmas,
        pair_ch4_co2_sigma=pair_min_sigma,
        pair_ch4_co2_joint_sigma=pair_joint_sigma,
        pair_ch4_co2_delta_bic=dc2_pair / chi2_red - 2.0 * float(np.log(max(len(ds.wl_um), 1))),
    )
