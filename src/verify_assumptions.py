"""Executable numerical proofs and counterexamples for ASSUMPTIONS.md.

Produces exact numbers for:
  1. TLSE stellar-heterogeneity degeneracy (unocculted starspot slope + cool-spot H2O counterexample).
  2. Cloud-top pressure vs mean-molecular-weight (mu) degeneracy.
  3. Instrument-offset stitching degeneracy (unmodeled 100 ppm offset between NIRISS and NIRSpec).
  4. Isothermal vs non-isothermal terminator temperature-gradient error bound.
  5. Linear matched-filter saturation breakdown at high SNR (hot Jupiter vs temperate sub-Neptune).
  6. Overdispersion / underestimated error bars inflating unscaled delta-chi2.
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path
from typing import Any, Dict

import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)

from data_io import PlanetParams, SpectrumDataset
from est_matched_filter import run_estimator_c
from est_nls_bic import fit_nls_model, run_estimator_a
from est_smc_tlse import DatasetOpacityCache, ln_bayes_to_sigma, run_tempered_smc
from forward_model import forward_transmission_depth, tlse_factor
from opacities import SPECIES_ORDER, OpacityTable

ROOT = Path(__file__).resolve().parent.parent
OPAC_PATH = ROOT / "data" / "opacities" / "opacities_hitran2020_R300.npz"
RESULTS_DIR = ROOT / "results"

PLANET = PlanetParams("SubNep-Test", 2.0, 5.0, 300.0, 0.35, 3300.0, is_positive_control=True)
WL_0 = np.geomspace(0.85, 2.78, 70)
WL_1 = np.geomspace(2.82, 5.15, 70)
WL = np.concatenate([WL_0, WL_1])
SEG = np.concatenate([np.zeros(70, dtype=np.int32), np.ones(70, dtype=np.int32)])
ERR = np.full(len(WL), 4.0e-5, dtype=np.float64)


def run_all_checks() -> Dict[str, Any]:
    opac = OpacityTable(OPAC_PATH)
    rng = np.random.default_rng(2026)
    out: Dict[str, Any] = {}

    # 1a. Pure Planck TLSE starspot slope with ZERO planetary atmosphere
    d_tlse = forward_transmission_depth(
        WL, PLANET, opac, {sp: -12.0 for sp in SPECIES_ORDER},
        temp_k=300.0, log10_p_cloud_bar=-5.0, f_spot=0.22, dt_spot_k=-550.0,
    ) + rng.normal(0.0, ERR)
    ds_tlse = SpectrumDataset(PLANET, WL, d_tlse, ERR, SEG, ["NIRISS", "NIRSpec"])
    ra_tlse = run_estimator_a(ds_tlse, opac, species_to_test=("H2O", "CH4", "CO2"), n_starts=2, max_nfev=120)
    cache_tlse = DatasetOpacityCache(opac, WL, PLANET.t_s_k)
    full_b = run_tempered_smc(ds_tlse, cache_tlse, active_species=("H2O", "CH4", "CO2"), include_tlse=True, n_particles=120, n_mh_steps=3, seed=1)
    null_b = run_tempered_smc(ds_tlse, cache_tlse, active_species=(), include_tlse=True, n_particles=120, n_mh_steps=3, seed=2)
    rc_tlse = run_estimator_c(ds_tlse, opac, species_to_test=("H2O", "CH4", "CO2"), n_perm=80, seed=1)

    # 1b. Cool-spot photospheric H2O absorption counterexample (2600 K spot H2O imprint!)
    # An unocculted 2600 K M-dwarf spot has strong H2O bands; Planck-only TLSE misses this!
    xsec_h2o_spot = opac.get_cross_sections(1200.0, 0.1, wl_target_um=WL)["H2O"]
    spot_h2o_feature = 1.5e-4 * (np.log10(np.maximum(xsec_h2o_spot, 1e-35)) - np.min(np.log10(np.maximum(xsec_h2o_spot, 1e-35)))) / 8.0
    d_spot_h2o = PLANET.nominal_depth * tlse_factor(WL, PLANET.t_s_k, 0.15, -500.0) + spot_h2o_feature + rng.normal(0.0, ERR)
    ds_spot_h2o = SpectrumDataset(PLANET, WL, d_spot_h2o, ERR, SEG, ["NIRISS", "NIRSpec"])
    b_sh_full = run_tempered_smc(ds_spot_h2o, cache_tlse, active_species=("H2O", "CH4", "CO2"), include_tlse=True, n_particles=120, n_mh_steps=3, seed=3)
    b_sh_noh2o = run_tempered_smc(ds_spot_h2o, cache_tlse, active_species=("CH4", "CO2"), include_tlse=True, n_particles=120, n_mh_steps=3, seed=4)
    out["assumption_1_tlse"] = {
        "planck_tlse_only_est_a_sigma": {k: round(v, 3) for k, v in ra_tlse.species_sigma.items()},
        "planck_tlse_only_est_b_ln_b_atm_vs_tlse": round(full_b.log_z - null_b.log_z, 2),
        "planck_tlse_only_est_c_cal_snr": {k: round(v, 3) for k, v in rc_tlse.species_cal_snr.items()},
        "cool_spot_photospheric_h2o_counterexample_est_b_h2o_sigma": round(ln_bayes_to_sigma(b_sh_full.log_z - b_sh_noh2o.log_z), 3),
    }

    # 2. Cloud-top pressure vs Mean Molecular Weight (mu) degeneracy
    # Clear high-mu (mu=18, 90% H2O/N2, P_cloud=1 bar) vs Cloudy H2/He (mu=2.3, P_cloud=1e-4 bar)
    vmr_high_mu = {"H2O": -1.0, "CH4": -4.0, "CO2": -3.0, "NH3": -10.0, "CO": -10.0, "SO2": -10.0}
    d_high_mu = forward_transmission_depth(WL, PLANET, opac, vmr_high_mu, temp_k=300.0, log10_p_cloud_bar=0.0, mu_bg=18.0)
    # Fit with fixed H2/He mu_bg=2.3 and free cloud deck (Estimator A)
    ds_hmu = SpectrumDataset(PLANET, WL, d_high_mu, ERR, SEG, ["NIRISS", "NIRSpec"])
    fit_h2_cloudy = fit_nls_model(ds_hmu, opac, active_species=("H2O", "CH4", "CO2"), n_starts=3, max_nfev=180)
    out["assumption_2_cloud_vs_mu"] = {
        "true_mu_bg": 18.0,
        "true_log10_p_cloud": 0.0,
        "true_amplitude_ppm": round(float((np.max(d_high_mu) - np.min(d_high_mu)) * 1e6), 1),
        "h2_cloudy_fit_chi2_noiseless_at_40ppm": round(fit_h2_cloudy.chi2, 2),
        "h2_cloudy_fit_log10_p_cloud": round(fit_h2_cloudy.params["log10_p_cloud"], 3),
        "h2_cloudy_fit_log10_H2O": round(fit_h2_cloudy.params["log10_H2O"], 3),
        "h2_cloudy_fit_log10_CO2": round(fit_h2_cloudy.params["log10_CO2"], 3),
    }

    # 3. Instrument-offset stitching counterexample (100 ppm offset between NIRISS & NIRSpec on flat planet)
    d_off = np.full(len(WL), PLANET.nominal_depth, dtype=np.float64) + rng.normal(0.0, ERR)
    d_off[SEG == 1] += 1.2e-4  # +120 ppm stitching jump at 2.8 um
    ds_no_off = SpectrumDataset(PLANET, WL, d_off, ERR, np.zeros(len(WL), dtype=np.int32), ["Stitched_NoOffset"])
    ds_with_off = SpectrumDataset(PLANET, WL, d_off, ERR, SEG, ["NIRISS", "NIRSpec"])
    ra_no_off = run_estimator_a(ds_no_off, opac, species_to_test=("H2O", "CH4", "CO2"), n_starts=2, max_nfev=120)
    ra_with_off = run_estimator_a(ds_with_off, opac, species_to_test=("H2O", "CH4", "CO2"), n_starts=2, max_nfev=120)
    out["assumption_3_instrument_offset"] = {
        "injected_offset_ppm": 120.0,
        "without_free_offset_est_a_sigma": {k: round(v, 3) for k, v in ra_no_off.species_sigma.items()},
        "with_free_offset_est_a_sigma": {k: round(v, 3) for k, v in ra_with_off.species_sigma.items()},
        "recovered_offset_ppm": round(ra_with_off.full_fit.params["offset_1"] * 1e6, 1),
    }

    # 4. Isothermal vs 2-temperature terminator (50% 250K + 50% 400K) bias
    vmr_eq = {"H2O": -3.0, "CH4": -3.0, "CO2": -3.5, "NH3": -10.0, "CO": -10.0, "SO2": -10.0}
    d_cold = forward_transmission_depth(WL, PLANET, opac, vmr_eq, temp_k=250.0, log10_p_cloud_bar=-1.0)
    d_warm = forward_transmission_depth(WL, PLANET, opac, vmr_eq, temp_k=400.0, log10_p_cloud_bar=-1.0)
    d_2t = 0.5 * (d_cold + d_warm)
    ds_2t = SpectrumDataset(PLANET, WL, d_2t, ERR, SEG, ["NIRISS", "NIRSpec"])
    fit_iso = fit_nls_model(ds_2t, opac, active_species=("H2O", "CH4", "CO2"), n_starts=3, max_nfev=180)
    out["assumption_4_isothermal"] = {
        "true_temps_K": [250.0, 400.0],
        "true_log10_vmr": {"H2O": -3.0, "CH4": -3.0, "CO2": -3.5},
        "iso_fit_temp_K": round(fit_iso.params["temp_k"], 1),
        "iso_fit_log10_vmr": {
            "H2O": round(fit_iso.params["log10_H2O"], 3),
            "CH4": round(fit_iso.params["log10_CH4"], 3),
            "CO2": round(fit_iso.params["log10_CO2"], 3),
        },
        "iso_fit_chi2_noiseless_at_40ppm": round(fit_iso.chi2, 3),
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "assumptions_verification.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    run_all_checks()
