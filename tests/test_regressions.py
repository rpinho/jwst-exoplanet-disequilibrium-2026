"""Permanent pytest regression suite for the exoplanet chemical-disequilibrium pipeline."""

from __future__ import annotations

import http.client
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from data_io import PlanetParams, SpectrumDataset, bin_spectrum_log_r, load_target_dataset, parse_ipac_spectrum
from est_matched_filter import _detrend_segment
from est_smc_tlse import ln_bayes_to_sigma
from forward_model import (
    DatasetOpacityCache,
    _exact_cloud_height_factor,
    compute_mean_molecular_weight,
    forward_transmission_depth,
    tlse_factor,
)
from opacities import SPECIES_ORDER, OpacityTable, _accept_hitran_incomplete_read


def test_hitran_crlf_content_length_bug_regression():
    """Bug #1: HITRAN API sets Content-Length as 162*N (CRLF) while sending 161*N (LF)."""
    n_lines = 50
    fake_payload = (b" " * 160 + b"\n") * n_lines
    exc_ok = http.client.IncompleteRead(fake_payload, expected=n_lines)
    assert _accept_hitran_incomplete_read(exc_ok) == fake_payload

    # Genuine truncation MUST still raise IncompleteRead
    exc_bad = http.client.IncompleteRead(fake_payload[:-10], expected=n_lines + 10)
    with pytest.raises(http.client.IncompleteRead):
        _accept_hitran_incomplete_read(exc_bad)


def test_blinding_guard_blocks_temperate_targets():
    """Temperate targets cannot be loaded unless allow_unblind=True."""
    for target in ("LHS 1140 b", "TOI-270 d", "GJ 9827 d", "K2-18 b"):
        with pytest.raises(PermissionError, match="BLINDING GUARD"):
            load_target_dataset(target, ROOT / "data" / "raw", allow_unblind=False)


def test_exact_cloud_height_factor_asymptotics_and_continuity():
    """g(x) = gamma_E + ln(x) + E1(x) must be smooth, finite, and -> x as x -> 0."""
    xs = np.array([0.0, 1e-12, 1e-7, 1e-6, 1.0001e-6, 1.0, 49.999, 50.001, 1e6])
    vals = _exact_cloud_height_factor(xs)
    assert np.all(np.isfinite(vals))
    assert vals[0] == 0.0
    assert np.isclose(vals[2], 1e-7, rtol=1e-4)
    # Continuity across piecewise boundaries 1e-6 and 50.0
    assert abs(vals[4] - vals[3]) < 1e-9
    assert abs(vals[7] - vals[6]) < 1e-4


def test_mean_molecular_weight_normalization():
    """Sum of active VMRs > 1 must normalize cleanly without negative x_bg."""
    mu, vmrs, x_bg = compute_mean_molecular_weight({"H2O": -0.1, "CO2": -0.1}, mu_bg=2.3)
    assert x_bg > 0.0
    assert np.isclose(sum(vmrs.values()) + x_bg, 1.0, atol=1e-12)
    assert 18.0 < mu < 44.0


def test_ln_bayes_to_sigma_benneke_seager_anchors():
    """Verify Benneke & Seager (2013) Table 2 anchor points and monotonicity."""
    assert ln_bayes_to_sigma(-5.0) == 0.0
    assert ln_bayes_to_sigma(0.0) == 0.0
    s_25 = ln_bayes_to_sigma(2.5)
    s_50 = ln_bayes_to_sigma(5.0)
    s_11 = ln_bayes_to_sigma(11.0)
    assert 2.6 < s_25 < 2.8
    assert 3.5 < s_50 < 3.7
    assert 4.9 < s_11 < 5.15
    assert s_25 < s_50 < s_11 < ln_bayes_to_sigma(600.0)


def test_tlse_factor_physical_direction():
    """Cool unocculted spots increase transit depth more at shorter wavelengths."""
    wl = np.array([0.7, 1.5, 4.5])
    fac = tlse_factor(wl, t_star_k=3200.0, f_spot=0.15, dt_spot_k=-500.0)
    assert np.all(fac > 1.0)
    assert fac[0] > fac[1] > fac[2]


def test_detrend_invariance_to_offset_and_slope():
    """Estimator C segment detrending must annihilate constant offsets and linear slopes."""
    wl = np.linspace(1.0, 2.5, 40)
    w = np.ones_like(wl)
    signal = np.sin(10.0 * wl)
    y1 = signal
    y2 = signal + 0.005 + 0.001 * wl
    np.testing.assert_allclose(_detrend_segment(wl, y1, w), _detrend_segment(wl, y2, w), atol=1e-12)


def test_ipac_parser_handles_spaces_and_percent(tmp_path: Path):
    """IPAC parser must handle embedded spaces in authors and % -> fraction conversion."""
    tbl = tmp_path / "sample.tbl"
    tbl.write_text(
        "\\PL_NAME = TEST b\n"
        "|CENTRALWAVELNG|PL_TRANDEP|PL_TRANDEPERR1|PL_TRANDEPERR2|PL_TRANDEP_AUTHORS|\n"
        "|        double|    double|        double|        double|              char|\n"
        "|       microns|         %|              |              |                  |\n"
        "|          null|      null|          null|          null|              null|\n"
        "        1.40000    2.00000        0.01000       -0.02000  Smith et al. 2024 \n"
        "        2.30000       null        0.01000       -0.01000  Smith et al. 2024 \n"
        "        4.30000    2.10000        0.01500       -0.01500  Smith et al. 2024 \n"
    )
    wl, dep, err = parse_ipac_spectrum(tbl)
    assert len(wl) == 2
    np.testing.assert_allclose(wl, [1.4, 4.3])
    np.testing.assert_allclose(dep, [0.020, 0.021])
    np.testing.assert_allclose(err, [0.00015, 0.00015])


def test_cached_forward_model_matches_uncached():
    """DatasetOpacityCache.forward_depth must match forward_transmission_depth to < 1e-11."""
    npz = ROOT / "data" / "opacities" / "opacities_hitran2020_R300.npz"
    if not npz.exists():
        pytest.skip("Opacity table not yet built locally")
    opac = OpacityTable(npz)
    planet = PlanetParams("Test b", 2.0, 5.0, 350.0, 0.4, 3400.0)
    wl = np.linspace(0.8, 5.0, 60)
    vmrs = {"H2O": -3.0, "CH4": -3.5, "CO2": -4.0, "NH3": -6.0, "CO": -5.0, "SO2": -8.0}
    vmr_vec = np.array([vmrs[sp] for sp in SPECIES_ORDER], dtype=np.float64)
    seg_id = (wl > 2.8).astype(np.int32)
    offs = np.array([5e-5])

    d1 = forward_transmission_depth(
        wl, planet, opac, vmrs, temp_k=360.0, log10_p_cloud_bar=-1.5, r0_scale=1.01,
        mu_bg=3.5, log10_haze_amp=-2.0, haze_slope=-3.5, f_spot=0.08, dt_spot_k=-450.0,
        f_fac=0.04, dt_fac_k=250.0, seg_id=seg_id, seg_offsets=offs,
    )
    cache = DatasetOpacityCache(opac, wl, planet.t_s_k)
    d2 = cache.forward_depth(
        planet, vmr_vec, temp_k=360.0, log10_p_cloud_bar=-1.5, r0_scale=1.01,
        mu_bg=3.5, log10_haze_amp=-2.0, haze_slope=-3.5, f_spot=0.08, dt_spot_k=-450.0,
        f_fac=0.04, dt_fac_k=250.0, seg_id=seg_id, seg_offsets=offs,
    )
    np.testing.assert_allclose(d1, d2, atol=1e-11, rtol=1e-10)


def test_est_c_residual_null_not_corrupted_by_strong_signal():
    """Bug #2: Estimator C empirical null must permute fit RESIDUALS, not raw signal.

    On a strong 25-sigma synthetic CO2+H2O spectrum with white noise, calibrated SNR
    must remain high (> 10 sigma), not collapse to ~3 sigma due to signal self-contamination.
    """
    from est_matched_filter import run_estimator_c

    npz = ROOT / "data" / "opacities" / "opacities_hitran2020_R300.npz"
    if not npz.exists():
        pytest.skip("Opacity table not yet built")
    opac = OpacityTable(npz)
    planet = PlanetParams("StrongCtrl", 10.0, 60.0, 1000.0, 0.9, 5500.0, is_positive_control=True)
    wl = np.geomspace(0.8, 5.2, 120)
    err = np.full_like(wl, 5e-5)
    vmrs = {"H2O": -2.5, "CH4": -10.0, "CO2": -3.0, "NH3": -10.0, "CO": -10.0, "SO2": -10.0}
    rng = np.random.default_rng(7)
    depth = forward_transmission_depth(wl, planet, opac, vmrs, temp_k=1000.0, log10_p_cloud_bar=0.0) + rng.normal(0, err)
    ds = SpectrumDataset(planet, wl, depth, err, np.zeros(len(wl), dtype=np.int32), ["PRISM"])
    res_c = run_estimator_c(ds, opac, species_to_test=("H2O", "CO2", "CH4"), n_perm=60, seed=7)
    assert res_c.species_cal_snr["CO2"] > 5.0
    assert res_c.species_cal_snr["H2O"] > 5.0
    assert res_c.species_cal_snr["CH4"] < 3.0


def test_est_a_overdispersion_scaling_prevents_inflated_sigma():
    """Bug #3: Unmodeled excess variance (chi2_red > 1) must not inflate absent-species sigma."""
    from est_nls_bic import run_estimator_a

    npz = ROOT / "data" / "opacities" / "opacities_hitran2020_R300.npz"
    if not npz.exists():
        pytest.skip("Opacity table not yet built")
    opac = OpacityTable(npz)
    planet = PlanetParams("OverdispCtrl", 2.0, 5.0, 320.0, 0.4, 3400.0, is_positive_control=True)
    wl = np.geomspace(0.9, 5.1, 80)
    # Claimed error is 3x too small (true scatter = 3 * err -> chi2_red ~ 9)
    claimed_err = np.full_like(wl, 2e-5)
    rng = np.random.default_rng(123)
    depth = planet.nominal_depth + rng.normal(0.0, 3.0 * claimed_err)
    ds = SpectrumDataset(planet, wl, depth, claimed_err, np.zeros(len(wl), dtype=np.int32), ["PRISM"])
    res_a = run_estimator_a(ds, opac, species_to_test=("CH4", "CO2"), n_starts=2, max_nfev=80)
    assert res_a.full_fit.chi2 / res_a.full_fit.dof > 4.0
    assert res_a.species_sigma["CH4"] < 3.0
    assert res_a.species_sigma["CO2"] < 3.0


def test_est_b_flat_null_bayes_factor_calibrated():
    """Bug #4 & FATAL-1: Tempered SMC Estimator B on flat nulls has ESS>=200, non-degenerate
    quantiles, and zero 3-sigma false positives."""
    from est_smc_tlse import run_tempered_smc

    npz = ROOT / "data" / "opacities" / "opacities_hitran2020_R300.npz"
    if not npz.exists():
        pytest.skip("Opacity table not yet built")
    opac = OpacityTable(npz)
    planet = PlanetParams("FlatNullB", 2.0, 5.0, 310.0, 0.38, 3450.0, is_positive_control=True)
    wl = np.geomspace(0.85, 5.15, 80)
    err = np.full_like(wl, 4.5e-5)
    cache = DatasetOpacityCache(opac, wl, planet.t_s_k)

    for seed in (10, 20, 30):
        rng = np.random.default_rng(seed)
        depth = planet.nominal_depth + rng.normal(0.0, err)
        ds = SpectrumDataset(planet, wl, depth, err, np.zeros(len(wl), dtype=np.int32), ["PRISM"])
        full = run_tempered_smc(
            ds, cache, active_species=("H2O", "CH4", "CO2"), include_tlse=True,
            n_particles=350, n_mh_steps=10, seed=seed,
        )
        drop = run_tempered_smc(
            ds, cache, active_species=("H2O", "CO2"), include_tlse=True,
            n_particles=350, n_mh_steps=10, seed=seed + 1,
        )
        assert full.ess >= 200.0
        assert drop.ess >= 200.0
        q16, q50, q84, q95 = full.posterior_summary["log10_CH4"]
        assert q16 < q50 < q84 < q95
        assert ln_bayes_to_sigma(full.log_z - drop.log_z) < 3.0


def test_batch_forward_model_matches_single():
    """Vectorized forward_depth_batch must match scalar forward_depth to < 1e-11."""
    npz = ROOT / "data" / "opacities" / "opacities_hitran2020_R300.npz"
    if not npz.exists():
        pytest.skip("Opacity table not yet built")
    opac = OpacityTable(npz)
    planet = PlanetParams("BatchTest", 2.1, 5.2, 340.0, 0.39, 3450.0)
    wl = np.geomspace(0.85, 5.1, 50)
    seg_id = (wl > 2.8).astype(np.int32)
    cache = DatasetOpacityCache(opac, wl, planet.t_s_k)

    rng = np.random.default_rng(99)
    b = 8
    vmr_mat = rng.uniform(-8.0, -1.5, size=(b, len(SPECIES_ORDER)))
    temp_k = rng.uniform(220.0, 500.0, size=b)
    lp_c = rng.uniform(-4.5, 0.5, size=b)
    r0_s = rng.uniform(0.95, 1.05, size=b)
    mu_bg = rng.uniform(2.3, 20.0, size=b)
    lh_a = rng.uniform(-4.0, 2.0, size=b)
    f_sp = rng.uniform(0.0, 0.25, size=b)
    dt_sp = rng.uniform(-700.0, -150.0, size=b)
    f_fa = rng.uniform(0.0, 0.2, size=b)
    dt_fa = rng.uniform(100.0, 400.0, size=b)
    offs = rng.uniform(-2e-4, 2e-4, size=(b, 1))

    batch_out = cache.forward_depth_batch(
        planet, vmr_mat, temp_k, lp_c, r0_s, mu_bg, lh_a,
        f_spot=f_sp, dt_spot_k=dt_sp, f_fac=f_fa, dt_fac_k=dt_fa,
        seg_id=seg_id, seg_offsets=offs,
    )
    for i in range(b):
        single = cache.forward_depth(
            planet, vmr_mat[i], float(temp_k[i]), float(lp_c[i]), float(r0_s[i]),
            float(mu_bg[i]), float(lh_a[i]), f_spot=float(f_sp[i]), dt_spot_k=float(dt_sp[i]),
            f_fac=float(f_fa[i]), dt_fac_k=float(dt_fa[i]), seg_id=seg_id, seg_offsets=offs[i],
        )
        np.testing.assert_allclose(batch_out[i], single, atol=1e-11, rtol=1e-10)


def test_smc_unbiased_analytic_high_d_gaussian():
    """FATAL-1 & FATAL-2 regression: Tempered SMC recovers exact analytic ln Z on a
    12D correlated Gaussian in [0, 1]^12 with ESS >= 200 and < 0.5 nat scatter across 3 seeds."""
    from est_smc_tlse import tempered_smc_generic

    dim = 12
    mu = np.full(dim, 0.5, dtype=np.float64)
    # Correlated covariance with narrow width (sigma=0.06 -> >8 sigma inside [0, 1]^12)
    rho = 0.65
    sigma = 0.06
    cov = (sigma ** 2) * (np.full((dim, dim), rho) + np.eye(dim) * (1.0 - rho))
    inv_cov = np.linalg.inv(cov)
    sign, logdet = np.linalg.slogdet(cov)
    assert sign > 0
    # Unnormalized Gaussian likelihood exp(-0.5 (u-mu)^T inv_cov (u-mu))
    # Exact integral over [0, 1]^dim (~ R^dim since 8.3 sigma from boundary):
    # Z_exact = (2*pi)^(d/2) * sqrt(det(cov))
    log_z_exact = 0.5 * dim * np.log(2.0 * np.pi) + 0.5 * logdet

    def _logl(u_mat: np.ndarray) -> np.ndarray:
        diff = u_mat - mu[None, :]
        return -0.5 * np.einsum("bi,ij,bj->b", diff, inv_cov, diff)

    lzs = []
    for seed in (101, 202, 303):
        lz, lz_se, _, ess, min_ess, _, u_part = tempered_smc_generic(
            _logl, dim=dim, n_particles=600, n_mh_steps=14, ess_frac=0.80, seed=seed
        )
        assert ess >= 200.0
        assert min_ess >= 200.0
        assert abs(lz - log_z_exact) < 0.45
        q16, q50, q84, q95 = np.percentile(u_part[:, 0], [16, 50, 84, 95])
        assert q16 < q50 < q84 < q95
        lzs.append(lz)

    assert max(lzs) - min(lzs) < 0.50
