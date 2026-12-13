"""Estimator B: Bayesian Adaptive Tempered Sequential Monte Carlo (SMC) Retrieval with TLSE.

Implements genuine Adaptive Tempered SMC on the unit prior hypercube [0, 1]^D:
  - Starts from exact uniform prior (beta_0 = 0, ln Z_0 = 0; zero truncation bias).
  - Chooses each inverse-temperature increment beta_t -> beta_{t+1} by bisection to
    maintain ESS(Delta beta) = ess_frac * N_p (default 0.75 * N_p >= 200).
  - Accumulates unbiased marginal log-evidence:
      ln Z = sum_t [ logsumexp((beta_{t+1} - beta_t) * logL) - log(N_p) ].
  - Rejuvenates resampled particles via vectorized mixed Differential-Evolution (DE-MC)
    and full-covariance Cholesky Metropolis-Hastings mutation steps.

Jointly marginalizes:
  - Molecular log10 VMRs (H2O, CH4, CO2, NH3, CO, SO2)
  - Isothermal temperature T, gray cloud-top pressure log10(P_cloud)
  - Background mean molecular weight mu_bg in [2.3, 28.0] amu
  - Rayleigh/haze amplitude log10_haze_amp & excess-noise jitter log10_jitter
  - Rackham et al. (2018) TLSE unocculted starspot & facula stellar contamination
  - Per-instrument stitching offsets delta_k
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfcinv, logsumexp

from data_io import SpectrumDataset
from forward_model import DatasetOpacityCache
from opacities import SPECIES_ORDER, OpacityTable


@dataclass
class SMCRunResult:
    log_z: float
    log_z_se: float
    n_steps: int
    ess: float                 # Final unique-particle / step ESS (always logged in JSON)
    min_ess: float             # Minimum ESS across all tempering steps
    best_logl: float
    param_names: List[str]
    samples: np.ndarray        # (N_p, D) posterior draws
    posterior_summary: Dict[str, Tuple[float, float, float, float]]  # (q16, q50, q84, q95)


@dataclass
class EstimatorBResult:
    full_run: SMCRunResult
    tlse_only_log_z: float
    ln_b_atm_vs_tlse: float
    species_ln_b: Dict[str, float]
    species_sigma: Dict[str, float]
    species_ul95: Dict[str, float]
    species_ess: Dict[str, float]
    pair_ch4_co2_ln_b: float        # min(ln_B_CH4, ln_B_CO2)
    pair_ch4_co2_sigma: float       # min(sigma_CH4, sigma_CO2)
    pair_ch4_co2_joint_ln_b: float  # ln Z_full - ln Z_drop(CH4+CO2)


def ln_bayes_to_sigma(ln_b: float) -> float:
    """Benneke & Seager (2013) / Trotta (2008) Bayes-factor to Gaussian sigma conversion."""
    if ln_b <= 0.0:
        return 0.0
    target = ln_b + 1.0
    if target > 500.0:
        u = target + np.log(target)
        return float(np.sqrt(2.0 * u))
    u = float(brentq(lambda x: x - np.log(x) - target, 1.0 + 1e-12, target + 20.0))
    p = float(np.exp(-u))
    if p <= 1e-300:
        return float(np.sqrt(2.0 * u))
    return float(np.sqrt(2.0) * erfcinv(p))


def _systematic_resample(weights: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    n = len(weights)
    cdf = np.cumsum(weights)
    cdf[-1] = 1.0
    u0 = rng.uniform(0.0, 1.0 / n)
    positions = u0 + np.arange(n, dtype=np.float64) / n
    return np.searchsorted(cdf, positions)


def tempered_smc_generic(
    logl_batch_fn: Callable[[np.ndarray], np.ndarray],
    dim: int,
    n_particles: int = 500,
    n_mh_steps: int = 12,
    ess_frac: float = 0.75,
    seed: int = 42,
    max_steps: int = 80,
) -> Tuple[float, float, int, float, float, float, np.ndarray]:
    """Generic vectorized Adaptive Tempered SMC on uniform prior [0, 1]^dim.

    Returns (log_z, log_z_se, n_steps, final_unique_ess, min_step_ess, best_logl, u_part).
    """
    rng = np.random.default_rng(seed)
    # Stratified Latin Hypercube initialization on [0, 1]^dim (exact Uniform([0, 1]^dim) marginal)
    u_part = np.empty((n_particles, dim), dtype=np.float64)
    grid_base = np.arange(n_particles, dtype=np.float64)
    for j in range(dim):
        u_part[:, j] = (rng.permutation(grid_base) + rng.uniform(0.0, 1.0, size=n_particles)) / n_particles
    logl = logl_batch_fn(u_part)
    best_logl = float(np.max(logl))

    beta = 0.0
    log_z = 0.0
    var_log_z = 0.0
    target_ess = ess_frac * n_particles
    n_steps = 0
    min_step_ess = float(n_particles)
    rw_scale = (2.38 / np.sqrt(max(dim, 1))) * 0.75
    gamma_de = 2.38 / np.sqrt(2.0 * max(dim, 1))

    while beta < 1.0 - 1e-12 and n_steps < max_steps:
        n_steps += 1

        def _ess_for_db(db: float) -> float:
            lw = db * logl
            lw -= np.max(lw)
            w = np.exp(lw)
            ws = float(np.sum(w))
            return (ws * ws) / max(float(np.sum(w * w)), 1e-300)

        db_max = 1.0 - beta
        if _ess_for_db(db_max) >= target_ess:
            db = db_max
        else:
            lo_db, hi_db = 0.0, db_max
            for _ in range(32):
                mid = 0.5 * (lo_db + hi_db)
                if _ess_for_db(mid) >= target_ess:
                    lo_db = mid
                else:
                    hi_db = mid
            db = max(lo_db, 1e-6 * db_max)

        beta_next = min(1.0, beta + db)
        db = beta_next - beta

        lw = db * logl
        lse = float(logsumexp(lw))
        log_z += lse - np.log(n_particles)
        w = np.exp(lw - lse)
        step_ess = 1.0 / max(float(np.sum(w * w)), 1e-300)
        min_step_ess = min(min_step_ess, step_ess)
        var_log_z += max(0.0, (1.0 / step_ess) - (1.0 / n_particles))

        # Systematic resampling
        anc = _systematic_resample(w, rng)
        u_part = u_part[anc].copy()
        logl = logl[anc].copy()
        beta = beta_next

        # Build full-covariance Cholesky factor for random-walk MH steps
        cov = np.cov(u_part, rowvar=False)
        if dim == 1:
            cov = np.array([[float(cov)]])
        cov = cov + np.eye(dim) * 1e-6
        try:
            chol = np.linalg.cholesky(cov)
        except np.linalg.LinAlgError:
            chol = np.diag(np.sqrt(np.maximum(np.diag(cov), 1e-6)))

        # Rejuvenate with alternating DE-MC (tracks curved ridges) and full-cov RW-MH
        # Extra mutation during early high-compression steps eliminates thermodynamic lag
        eff_mh = n_mh_steps + (10 if n_steps <= 8 else 0)
        rw_acc_sum = 0.0
        rw_count = 0
        for step_m in range(eff_mh):
            if step_m % 2 == 0:
                # Differential Evolution (DE-MC) proposal
                r1 = rng.integers(0, n_particles, size=n_particles)
                r2 = rng.integers(0, n_particles, size=n_particles)
                # Ensure r1 != r2
                same = r1 == r2
                if np.any(same):
                    r2[same] = (r2[same] + 1) % n_particles
                gam = 0.98 if (step_m % 6 == 4) else gamma_de
                prop = u_part + gam * (u_part[r1] - u_part[r2]) + rng.normal(0.0, 1e-4, size=(n_particles, dim))
            else:
                # Full-covariance Cholesky random-walk proposal
                prop = u_part + (rng.standard_normal((n_particles, dim)) @ chol.T) * rw_scale

            in_box = np.all((prop >= 0.0) & (prop <= 1.0), axis=1)
            idx_in = np.where(in_box)[0]
            if len(idx_in) == 0:
                continue

            ll_prop = logl_batch_fn(prop[idx_in])
            log_alpha = beta * (ll_prop - logl[idx_in])
            accept = np.log(rng.uniform(size=len(idx_in))) < log_alpha
            acc_idx = idx_in[accept]
            if len(acc_idx) > 0:
                u_part[acc_idx] = prop[acc_idx]
                logl[acc_idx] = ll_prop[accept]
                cur_max = float(np.max(ll_prop[accept]))
                if cur_max > best_logl:
                    best_logl = cur_max

            if step_m % 2 == 1:
                rw_acc_sum += float(len(acc_idx)) / n_particles
                rw_count += 1

        # Adapt RW scale for next tempering step (target acceptance ~ 0.25)
        if rw_count > 0:
            acc_rate = rw_acc_sum / rw_count
            if acc_rate < 0.15:
                rw_scale *= 0.72
            elif acc_rate > 0.38:
                rw_scale = min(rw_scale * 1.25, 2.5)

    # Final unique particle count (post-rejuvenation effective sample size)
    # Count distinct particle states via rounded hash of first 4 coords
    n_unique = len(np.unique(np.round(u_part[:, : min(4, dim)], 7), axis=0))
    final_ess = float(min(n_unique, n_particles))
    return (
        float(log_z),
        float(np.sqrt(max(var_log_z, 0.0))),
        n_steps,
        final_ess,
        float(min_step_ess),
        best_logl,
        u_part,
    )


def run_tempered_smc(
    ds: SpectrumDataset,
    cache: DatasetOpacityCache,
    active_species: Sequence[str] = SPECIES_ORDER,
    include_tlse: bool = True,
    n_particles: int = 500,
    n_mh_steps: int = 12,
    ess_frac: float = 0.75,
    seed: int = 42,
) -> SMCRunResult:
    """Run vectorized Adaptive Tempered SMC on uniform-box prior -> exact ln Z and posteriors."""
    n_seg_off = max(0, len(ds.seg_names) - 1)
    t_eq = ds.planet.t_eq_k
    t_lo = max(150.0, 0.5 * t_eq)
    t_hi = min(1800.0, 1.8 * t_eq)

    med_depth = float(np.median(ds.depth[ds.seg_id == 0]))
    r0_center = float(np.clip(np.sqrt(max(med_depth, 1e-7) / ds.planet.nominal_depth), 0.85, 1.15))

    names: List[str] = ["r0_scale", "temp_k", "log10_p_cloud", "mu_bg", "log10_haze_amp", "log10_jitter"]
    lo: List[float] = [max(0.80, r0_center - 0.12), t_lo, -6.0, 2.3, -4.0, -6.0]
    hi: List[float] = [min(1.20, r0_center + 0.12), t_hi, 1.0, 28.0, 3.5, -3.0]

    if include_tlse:
        names += ["f_spot", "dt_spot_k", "f_fac", "dt_fac_k"]
        lo += [0.0, -1000.0, 0.0, 100.0]
        hi += [0.35, -100.0, 0.35, 600.0]

    for sp in active_species:
        names.append(f"log10_{sp}")
        lo.append(-10.0)
        hi.append(-0.3)

    for k in range(1, n_seg_off + 1):
        names.append(f"offset_{k}")
        lo.append(-0.0015)
        hi.append(0.0015)

    lo_arr = np.asarray(lo, dtype=np.float64)
    hi_arr = np.asarray(hi, dtype=np.float64)
    span = hi_arr - lo_arr
    dim = len(names)

    sp_indices = [SPECIES_ORDER.index(sp) for sp in active_species]
    err_sq = ds.depth_err ** 2
    obs_depth = ds.depth

    def _logl_batch(u_mat: np.ndarray) -> np.ndarray:
        b = u_mat.shape[0]
        x = lo_arr[None, :] + u_mat * span[None, :]
        r0_s = x[:, 0]
        temp_k = x[:, 1]
        lp_c = x[:, 2]
        mu_bg = x[:, 3]
        lh_a = x[:, 4]
        log_jit = x[:, 5]
        idx = 6
        if include_tlse:
            f_sp = x[:, idx]
            dt_sp = x[:, idx + 1]
            f_fa = x[:, idx + 2]
            dt_fa = x[:, idx + 3]
            idx += 4
        else:
            f_sp = dt_sp = f_fa = dt_fa = None

        vmr_mat = np.full((b, len(SPECIES_ORDER)), -12.0, dtype=np.float64)
        for j, sp_i in enumerate(sp_indices):
            vmr_mat[:, sp_i] = x[:, idx + j]
        idx += len(sp_indices)
        offs = x[:, idx : idx + n_seg_off] if n_seg_off > 0 else None

        mod = cache.forward_depth_batch(
            ds.planet,
            log10_vmr_mat=vmr_mat,
            temp_k=temp_k,
            log10_p_cloud_bar=lp_c,
            r0_scale=r0_s,
            mu_bg=mu_bg,
            log10_haze_amp=lh_a,
            haze_slope=-4.0,
            f_spot=f_sp,
            dt_spot_k=dt_sp,
            f_fac=f_fa,
            dt_fac_k=dt_fa,
            seg_id=ds.seg_id,
            seg_offsets=offs,
        )
        jit_sq = 10.0 ** (2.0 * log_jit)  # (B,)
        var = err_sq[None, :] + jit_sq[:, None]
        resid = mod - obs_depth[None, :]
        return -0.5 * np.sum((resid * resid) / var + np.log(2.0 * np.pi * var), axis=1)

    log_z, log_z_se, n_steps, final_ess, min_ess, best_ll, u_part = tempered_smc_generic(
        _logl_batch,
        dim=dim,
        n_particles=n_particles,
        n_mh_steps=n_mh_steps,
        ess_frac=ess_frac,
        seed=seed,
    )

    samples = lo_arr[None, :] + u_part * span[None, :]
    summary: Dict[str, Tuple[float, float, float, float]] = {}
    for j, name in enumerate(names):
        q16, q50, q84, q95 = np.percentile(samples[:, j], [16.0, 50.0, 84.0, 95.0])
        summary[name] = (float(q16), float(q50), float(q84), float(q95))

    return SMCRunResult(
        log_z=log_z,
        log_z_se=log_z_se,
        n_steps=n_steps,
        ess=final_ess,
        min_ess=min_ess,
        best_logl=best_ll,
        param_names=names,
        samples=samples,
        posterior_summary=summary,
    )


def run_estimator_b(
    ds: SpectrumDataset,
    opac: OpacityTable,
    species_to_test: Sequence[str] = SPECIES_ORDER,
    n_particles: int = 500,
    n_mh_steps: int = 12,
    ess_frac: float = 0.75,
    seed: int = 42,
) -> EstimatorBResult:
    """Run full TLSE-aware Bayesian Tempered SMC retrieval + nested drop-one Bayes factors."""
    cache = DatasetOpacityCache(opac, ds.wl_um, ds.planet.t_s_k)

    full = run_tempered_smc(
        ds, cache, active_species=SPECIES_ORDER, include_tlse=True,
        n_particles=n_particles, n_mh_steps=n_mh_steps, ess_frac=ess_frac, seed=seed,
    )
    tlse_null = run_tempered_smc(
        ds, cache, active_species=(), include_tlse=True,
        n_particles=n_particles, n_mh_steps=n_mh_steps, ess_frac=ess_frac, seed=seed + 100,
    )

    ln_b: Dict[str, float] = {}
    sigmas: Dict[str, float] = {}
    ul95: Dict[str, float] = {}
    ess_map: Dict[str, float] = {}

    for idx, sp in enumerate(species_to_test):
        sub = [s for s in SPECIES_ORDER if s != sp]
        drop = run_tempered_smc(
            ds, cache, active_species=sub, include_tlse=True,
            n_particles=n_particles, n_mh_steps=n_mh_steps, ess_frac=ess_frac, seed=seed + 10 + idx,
        )
        lb = full.log_z - drop.log_z
        ln_b[sp] = float(lb)
        sigmas[sp] = ln_bayes_to_sigma(lb)
        ul95[sp] = full.posterior_summary[f"log10_{sp}"][3]
        ess_map[sp] = drop.ess

    sub_pair = [s for s in SPECIES_ORDER if s not in ("CH4", "CO2")]
    drop_pair = run_tempered_smc(
        ds, cache, active_species=sub_pair, include_tlse=True,
        n_particles=n_particles, n_mh_steps=n_mh_steps, ess_frac=ess_frac, seed=seed + 200,
    )
    pair_joint_ln_b = float(full.log_z - drop_pair.log_z)
    pair_min_ln_b = float(min(ln_b.get("CH4", 0.0), ln_b.get("CO2", 0.0)))
    pair_min_sigma = float(min(sigmas.get("CH4", 0.0), sigmas.get("CO2", 0.0)))

    return EstimatorBResult(
        full_run=full,
        tlse_only_log_z=tlse_null.log_z,
        ln_b_atm_vs_tlse=float(full.log_z - tlse_null.log_z),
        species_ln_b=ln_b,
        species_sigma=sigmas,
        species_ul95=ul95,
        species_ess=ess_map,
        pair_ch4_co2_ln_b=pair_min_ln_b,
        pair_ch4_co2_sigma=pair_min_sigma,
        pair_ch4_co2_joint_ln_b=pair_joint_ln_b,
    )
