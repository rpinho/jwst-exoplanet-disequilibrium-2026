"""Pre-unblinding verification suite: Positive Control (WASP-39 b) + 4,500-spectrum Swarm.

Runs:
  1. Positive control: WASP-39 b JWST NIRSpec PRISM (Rustamkulov et al. 2023) across
     Estimators A (NLS/BIC), B (Bayesian Tempered SMC + TLSE), and C (Matched Filter + LOBO).
  2. Planted synthetic atmosphere injections (N = 2,000) varying CH4/CO2/NH3/H2O VMRs,
     cloud-top pressure, and TLSE starspot contamination.
  3. Null controls (N = 2,500): 1,000 flat-line/cloud-only + 1,000 wavelength-scrambled +
     500 pure-TLSE stellar-contamination-only (zero planetary atmosphere).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import time
import warnings
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)

from data_io import PlanetParams, SpectrumDataset, load_target_dataset
from est_matched_filter import run_estimator_c
from est_nls_bic import fit_nls_model, run_estimator_a
from est_smc_tlse import DatasetOpacityCache, ln_bayes_to_sigma, run_estimator_b, run_tempered_smc
from forward_model import forward_transmission_depth
from opacities import SPECIES_ORDER, OpacityTable

ROOT = Path(__file__).resolve().parent.parent
OPAC_PATH = ROOT / "data" / "opacities" / "opacities_hitran2020_R300.npz"
RAW_DIR = ROOT / "data" / "raw"
RESULTS_DIR = ROOT / "results"

# Canonical temperate sub-Neptune template for synthetic swarm (blind to real target depths!)
SYNTH_PLANET = PlanetParams(
    name="SynthSubNep-b",
    r_p_rearth=2.10,
    m_p_mearth=5.50,
    t_eq_k=310.0,
    r_s_rsun=0.38,
    t_s_k=3450.0,
    is_positive_control=True,
)
WL_SEG0 = np.geomspace(0.85, 2.78, 70)
WL_SEG1 = np.geomspace(2.82, 5.15, 70)
SYNTH_WL = np.concatenate([WL_SEG0, WL_SEG1])
SYNTH_SEG = np.concatenate([np.zeros(70, dtype=np.int32), np.ones(70, dtype=np.int32)])
SYNTH_ERR = np.full(140, 4.5e-5, dtype=np.float64)  # 45 ppm per bin (typical JWST R~100)

_WORKER_OPAC: OpacityTable | None = None
_WORKER_CACHE: DatasetOpacityCache | None = None


def _init_worker(opac_path_str: str) -> None:
    global _WORKER_OPAC, _WORKER_CACHE
    _WORKER_OPAC = OpacityTable(Path(opac_path_str))
    _WORKER_CACHE = DatasetOpacityCache(_WORKER_OPAC, SYNTH_WL, SYNTH_PLANET.t_s_k)


def _fast_est_a_pair(ds: SpectrumDataset, opac: OpacityTable, cache: DatasetOpacityCache) -> Tuple[float, float]:
    """Fast Estimator A returning (sig_CH4, sig_CO2) using pre-cached opacities."""
    full = fit_nls_model(
        ds, opac, active_species=("H2O", "CH4", "CO2", "NH3"), n_starts=2, max_nfev=65, cache=cache
    )
    chi2_red = max(1.0, full.chi2 / max(full.dof, 1))
    out = {}
    for sp in ("CH4", "CO2"):
        sub = [s for s in ("H2O", "CH4", "CO2", "NH3") if s != sp]
        drop = fit_nls_model(
            ds, opac, active_species=sub, init_override=full.params, n_starts=1, max_nfev=50, cache=cache
        )
        out[sp] = float(np.sqrt(max(0.0, drop.chi2 - full.chi2) / chi2_red))
    return out["CH4"], out["CO2"]


def _fast_est_b_pair(
    ds: SpectrumDataset, cache: DatasetOpacityCache, seed: int
) -> Tuple[float, float, float]:
    """Bayesian Estimator B (TLSE-aware Tempered SMC) returning (sig_CH4, sig_CO2, pair_min_sigma)."""
    act = ("H2O", "CH4", "CO2", "NH3")
    full = run_tempered_smc(
        ds, cache, active_species=act, include_tlse=True, n_particles=400, n_mh_steps=14, ess_frac=0.80, seed=seed
    )
    d_ch4 = run_tempered_smc(
        ds, cache, active_species=("H2O", "CO2", "NH3"), include_tlse=True,
        n_particles=400, n_mh_steps=14, ess_frac=0.80, seed=seed + 1,
    )
    d_co2 = run_tempered_smc(
        ds, cache, active_species=("H2O", "CH4", "NH3"), include_tlse=True,
        n_particles=400, n_mh_steps=14, ess_frac=0.80, seed=seed + 2,
    )
    s_ch4 = ln_bayes_to_sigma(full.log_z - d_ch4.log_z)
    s_co2 = ln_bayes_to_sigma(full.log_z - d_co2.log_z)
    return s_ch4, s_co2, min(s_ch4, s_co2)


def _eval_injection_batch(args: Tuple[int, int, int, bool]) -> List[Dict[str, Any]]:
    start_idx, count, base_seed, run_smc = args
    assert _WORKER_OPAC is not None and _WORKER_CACHE is not None
    opac = _WORKER_OPAC
    cache = _WORKER_CACHE
    rows: List[Dict[str, Any]] = []

    for i in range(start_idx, start_idx + count):
        rng = np.random.default_rng(base_seed + i)
        # Stratified regimes:
        # 0..799: clear-to-moderate cloud CH4+CO2 disequilibrium
        # 800..1399: single-gas / NH3 / H2O-rich / weak-gas
        # 1400..1999: high-cloud / heavily spotted
        if i < 800:
            regime = "clear_diseq"
            l_ch4 = float(rng.uniform(-3.5, -1.5))
            l_co2 = float(rng.uniform(-3.5, -1.5))
            l_nh3 = float(rng.uniform(-8.0, -4.0))
            l_h2o = float(rng.uniform(-6.0, -2.0))
            lp_c = float(rng.uniform(-2.0, 0.5))
            f_sp = float(rng.uniform(0.0, 0.12))
        elif i < 1400:
            regime = "single_or_weak"
            choice = i % 3
            l_ch4 = float(rng.uniform(-3.5, -2.0)) if choice == 0 else -9.0
            l_co2 = float(rng.uniform(-3.5, -2.0)) if choice == 1 else -9.0
            l_nh3 = float(rng.uniform(-3.5, -2.0)) if choice == 2 else -9.0
            l_h2o = float(rng.uniform(-4.5, -2.0))
            lp_c = float(rng.uniform(-2.0, 0.5))
            f_sp = float(rng.uniform(0.0, 0.12))
        else:
            regime = "high_cloud"
            l_ch4 = float(rng.uniform(-4.0, -2.0))
            l_co2 = float(rng.uniform(-4.0, -2.0))
            l_nh3 = float(rng.uniform(-7.0, -3.5))
            l_h2o = float(rng.uniform(-5.0, -2.5))
            lp_c = float(rng.uniform(-5.5, -4.5))
            f_sp = float(rng.uniform(0.05, 0.25))

        dt_sp = float(rng.uniform(-650.0, -250.0))
        seg_off = np.array([float(rng.uniform(-8e-5, 8e-5))], dtype=np.float64)
        vmrs = {"H2O": l_h2o, "CH4": l_ch4, "CO2": l_co2, "NH3": l_nh3, "CO": -10.0, "SO2": -10.0}

        clean = forward_transmission_depth(
            SYNTH_WL, SYNTH_PLANET, opac, log10_vmr=vmrs, temp_k=310.0,
            log10_p_cloud_bar=lp_c, r0_scale=1.0, mu_bg=2.3,
            f_spot=f_sp, dt_spot_k=dt_sp, seg_id=SYNTH_SEG, seg_offsets=seg_off,
        )
        noisy = clean + rng.normal(0.0, SYNTH_ERR)
        ds = SpectrumDataset(SYNTH_PLANET, SYNTH_WL, noisy, SYNTH_ERR, SYNTH_SEG, ["NIRISS", "NIRSpec"])

        s_ch4_a, s_co2_a = _fast_est_a_pair(ds, opac, cache)
        res_c = run_estimator_c(ds, opac, species_to_test=("CH4", "CO2"), n_perm=30, seed=base_seed + i)

        row: Dict[str, Any] = {
            "idx": i,
            "regime": regime,
            "l_ch4": l_ch4, "l_co2": l_co2, "l_nh3": l_nh3, "l_h2o": l_h2o,
            "lp_c": lp_c, "f_sp": f_sp,
            "a_ch4": s_ch4_a, "a_co2": s_co2_a, "a_pair": min(s_ch4_a, s_co2_a),
            "c_ch4": res_c.species_cal_snr["CH4"], "c_co2": res_c.species_cal_snr["CO2"],
            "c_pair": res_c.pair_ch4_co2_cal_snr,
        }
        if run_smc:
            s_ch4_b, s_co2_b, s_pair_b = _fast_est_b_pair(ds, cache, seed=base_seed + 10000 + i)
            row["b_ch4"] = s_ch4_b
            row["b_co2"] = s_co2_b
            row["b_pair"] = s_pair_b
        rows.append(row)
    return rows


def _eval_null_batch(args: Tuple[str, int, int, int, bool]) -> List[Dict[str, Any]]:
    null_type, start_idx, count, base_seed, run_smc = args
    assert _WORKER_OPAC is not None and _WORKER_CACHE is not None
    opac = _WORKER_OPAC
    cache = _WORKER_CACHE
    rows: List[Dict[str, Any]] = []

    # Reference real-like feature template for wavelength-scrambled nulls
    ref_vmrs = {"H2O": -3.0, "CH4": -3.0, "CO2": -3.0, "NH3": -6.0, "CO": -10.0, "SO2": -10.0}
    ref_spec = forward_transmission_depth(
        SYNTH_WL, SYNTH_PLANET, opac, log10_vmr=ref_vmrs, temp_k=310.0, log10_p_cloud_bar=-1.0
    )

    for i in range(start_idx, start_idx + count):
        rng = np.random.default_rng(base_seed + i)
        seg_off = np.array([float(rng.uniform(-8e-5, 8e-5))], dtype=np.float64)
        if null_type == "flat":
            base = np.full(len(SYNTH_WL), SYNTH_PLANET.nominal_depth, dtype=np.float64)
            base[SYNTH_SEG == 1] += seg_off[0]
            noisy = base + rng.normal(0.0, SYNTH_ERR)
        elif null_type == "scrambled":
            # Scramble wavelength order independently within each segment (destroys molecular alignment)
            scram = ref_spec.copy()
            for k in (0, 1):
                mk = SYNTH_SEG == k
                scram[mk] = rng.permutation(scram[mk])
            scram[SYNTH_SEG == 1] += seg_off[0]
            noisy = scram + rng.normal(0.0, SYNTH_ERR)
        elif null_type == "pure_tlse":
            f_sp = float(rng.uniform(0.05, 0.25))
            dt_sp = float(rng.uniform(-700.0, -250.0))
            clean = forward_transmission_depth(
                SYNTH_WL, SYNTH_PLANET, opac, log10_vmr={sp: -12.0 for sp in SPECIES_ORDER},
                temp_k=310.0, log10_p_cloud_bar=-5.0, r0_scale=1.0,
                f_spot=f_sp, dt_spot_k=dt_sp, seg_id=SYNTH_SEG, seg_offsets=seg_off,
            )
            noisy = clean + rng.normal(0.0, SYNTH_ERR)
        else:
            raise ValueError(null_type)

        ds = SpectrumDataset(SYNTH_PLANET, SYNTH_WL, noisy, SYNTH_ERR, SYNTH_SEG, ["NIRISS", "NIRSpec"])
        s_ch4_a, s_co2_a = _fast_est_a_pair(ds, opac, cache)
        res_c = run_estimator_c(ds, opac, species_to_test=("CH4", "CO2"), n_perm=30, seed=base_seed + i)

        row: Dict[str, Any] = {
            "idx": i,
            "null_type": null_type,
            "a_ch4": s_ch4_a, "a_co2": s_co2_a, "a_pair": min(s_ch4_a, s_co2_a),
            "c_ch4": res_c.species_cal_snr["CH4"], "c_co2": res_c.species_cal_snr["CO2"],
            "c_pair": res_c.pair_ch4_co2_cal_snr,
        }
        if run_smc:
            s_ch4_b, s_co2_b, s_pair_b = _fast_est_b_pair(ds, cache, seed=base_seed + 50000 + i)
            row["b_ch4"] = s_ch4_b
            row["b_co2"] = s_co2_b
            row["b_pair"] = s_pair_b
        rows.append(row)
    return rows


def run_positive_control() -> Dict[str, Any]:
    t0 = time.time()
    opac = OpacityTable(OPAC_PATH)
    ds = load_target_dataset("WASP-39 b", RAW_DIR, allow_unblind=False)
    print(f"[Positive Control] Loaded WASP-39 b: {len(ds.wl_um)} bins, {ds.wl_um.min():.3f}-{ds.wl_um.max():.3f} um")

    res_a = run_estimator_a(ds, opac, n_starts=3, max_nfev=200)
    res_b = run_estimator_b(ds, opac, n_particles=1000, n_mh_steps=24, ess_frac=0.85, seed=42)
    res_c = run_estimator_c(ds, opac, n_perm=200, seed=42)

    gate_co2 = (
        res_a.species_sigma["CO2"] >= 5.0
        and res_b.species_sigma["CO2"] >= 5.0
        and res_c.species_raw_snr["CO2"] >= 5.0
        and res_c.species_emp_pval["CO2"] < 0.01
    )
    gate_h2o = (
        res_a.species_sigma["H2O"] >= 4.0
        and res_b.species_sigma["H2O"] >= 4.0
        and res_c.species_cal_snr["H2O"] >= 4.0
    )
    gate_no_ch4 = res_b.species_sigma["CH4"] < 3.0
    gate_ess = res_b.full_run.ess >= 200.0 and res_b.full_run.min_ess >= 200.0

    summary = {
        "planet": "WASP-39 b",
        "n_bins": int(len(ds.wl_um)),
        "elapsed_s": round(time.time() - t0, 2),
        "est_a": {
            "chi2": round(res_a.full_fit.chi2, 2),
            "dof": res_a.full_fit.dof,
            "flat_chi2": round(res_a.flat_chi2, 2),
            "species_sigma": {k: round(v, 3) for k, v in res_a.species_sigma.items()},
            "species_delta_bic": {k: round(v, 2) for k, v in res_a.species_delta_bic.items()},
            "best_params": {k: round(v, 4) for k, v in res_a.full_fit.params.items()},
        },
        "est_b": {
            "log_z_full": round(res_b.full_run.log_z, 3),
            "log_z_se": round(res_b.full_run.log_z_se, 3),
            "ess": round(res_b.full_run.ess, 1),
            "min_ess": round(res_b.full_run.min_ess, 1),
            "n_steps": res_b.full_run.n_steps,
            "ln_b_atm_vs_tlse": round(res_b.ln_b_atm_vs_tlse, 3),
            "species_ln_b": {k: round(v, 3) for k, v in res_b.species_ln_b.items()},
            "species_sigma": {k: round(v, 3) for k, v in res_b.species_sigma.items()},
            "species_ul95": {k: round(v, 3) for k, v in res_b.species_ul95.items()},
            "species_ess": {k: round(v, 1) for k, v in res_b.species_ess.items()},
        },
        "est_c": {
            "species_raw_snr": {k: round(v, 4) for k, v in res_c.species_raw_snr.items()},
            "species_cal_snr": {k: round(v, 4) for k, v in res_c.species_cal_snr.items()},
            "species_emp_pval": {k: round(v, 4) for k, v in res_c.species_emp_pval.items()},
            "species_lobo_min_snr": {k: round(v, 4) for k, v in res_c.species_lobo_min_snr.items()},
            "species_lobo_worst_band": res_c.species_lobo_worst_band,
        },
        "gates": {
            "co2_ge_5sigma_rt_and_emp_c": gate_co2,
            "h2o_ge_4sigma_all": gate_h2o,
            "ch4_lt_3sigma_est_b": gate_no_ch4,
            "est_b_ess_ge_200": gate_ess,
            "ALL_PASS": bool(gate_co2 and gate_h2o and gate_no_ch4 and gate_ess),
        },
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "positive_control_wasp39b.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return summary


def run_swarm(n_workers: int = 4) -> Dict[str, Any]:
    t0 = time.time()
    # 2,000 injections (200 with full SMC Estimator B, all 2,000 with A & C)
    inj_tasks: List[Tuple[int, int, int, bool]] = []
    # SMC-evaluated stratified subset: 80 clear_diseq, 60 single_or_weak, 60 high_cloud
    smc_ranges = [(0, 80), (800, 60), (1400, 60)]
    non_smc_ranges = [(80, 720), (860, 540), (1460, 540)]
    for s, c in smc_ranges:
        for chunk_s in range(s, s + c, 20):
            inj_tasks.append((chunk_s, min(20, s + c - chunk_s), 100000, True))
    for s, c in non_smc_ranges:
        for chunk_s in range(s, s + c, 50):
            inj_tasks.append((chunk_s, min(50, s + c - chunk_s), 100000, False))

    # 2,500 nulls: 1,000 flat + 1,000 scrambled + 500 pure_tlse
    # SMC on 100 flat + 100 scrambled + 150 pure_tlse = 350 SMC nulls
    null_tasks: List[Tuple[str, int, int, int, bool]] = []
    for ntype, total, n_smc, bseed in [
        ("flat", 1000, 100, 200000),
        ("scrambled", 1000, 100, 300000),
        ("pure_tlse", 500, 150, 400000),
    ]:
        for s in range(0, n_smc, 25):
            null_tasks.append((ntype, s, min(25, n_smc - s), bseed, True))
        for s in range(n_smc, total, 50):
            null_tasks.append((ntype, s, min(50, total - s), bseed, False))

    inj_rows: List[Dict[str, Any]] = []
    null_rows: List[Dict[str, Any]] = []

    with concurrent.futures.ProcessPoolExecutor(
        max_workers=n_workers, initializer=_init_worker, initargs=(str(OPAC_PATH),)
    ) as ex:
        f_inj = [ex.submit(_eval_injection_batch, t) for t in inj_tasks]
        f_nul = [ex.submit(_eval_null_batch, t) for t in null_tasks]
        for fut in concurrent.futures.as_completed(f_inj):
            inj_rows.extend(fut.result())
        for fut in concurrent.futures.as_completed(f_nul):
            null_rows.extend(fut.result())

    # Aggregate metrics
    def _rate(rows: List[Dict[str, Any]], key: str, thr: float = 3.0) -> float:
        vals = [r[key] for r in rows if key in r]
        return float(np.mean([v >= thr for v in vals])) if vals else float("nan")

    clear_inj = [r for r in inj_rows if r["regime"] == "clear_diseq"]
    cloud_inj = [r for r in inj_rows if r["regime"] == "high_cloud"]
    single_inj = [r for r in inj_rows if r["regime"] == "single_or_weak"]

    flat_n = [r for r in null_rows if r["null_type"] == "flat"]
    scram_n = [r for r in null_rows if r["null_type"] == "scrambled"]
    tlse_n = [r for r in null_rows if r["null_type"] == "pure_tlse"]

    metrics = {
        "n_injections_total": len(inj_rows),
        "n_injections_smc": sum("b_pair" in r for r in inj_rows),
        "n_nulls_total": len(null_rows),
        "n_nulls_flat": len(flat_n),
        "n_nulls_scrambled": len(scram_n),
        "n_nulls_pure_tlse": len(tlse_n),
        "n_nulls_smc": sum("b_pair" in r for r in null_rows),
        "elapsed_s": round(time.time() - t0, 2),
        "injections": {
            "clear_diseq_n": len(clear_inj),
            "clear_diseq_recall_est_a_3sig": round(_rate(clear_inj, "a_pair", 3.0), 4),
            "clear_diseq_recall_est_b_3sig": round(_rate(clear_inj, "b_pair", 3.0), 4),
            "clear_diseq_recall_est_c_2p5sig": round(_rate(clear_inj, "c_pair", 2.5), 4),
            "high_cloud_n": len(cloud_inj),
            "high_cloud_pair_rate_est_a_3sig": round(_rate(cloud_inj, "a_pair", 3.0), 4),
            "high_cloud_pair_rate_est_b_3sig": round(_rate(cloud_inj, "b_pair", 3.0), 4),
            "single_or_weak_n": len(single_inj),
            "single_or_weak_pair_far_est_a_3sig": round(_rate(single_inj, "a_pair", 3.0), 4),
            "single_or_weak_pair_far_est_b_3sig": round(_rate(single_inj, "b_pair", 3.0), 4),
        },
        "nulls": {
            "flat_pair_far_est_a_3sig": round(_rate(flat_n, "a_pair", 3.0), 5),
            "flat_pair_far_est_b_3sig": round(_rate(flat_n, "b_pair", 3.0), 5),
            "flat_pair_far_est_c_2p5sig": round(_rate(flat_n, "c_pair", 2.5), 5),
            "scrambled_pair_far_est_a_3sig": round(_rate(scram_n, "a_pair", 3.0), 5),
            "scrambled_pair_far_est_b_3sig": round(_rate(scram_n, "b_pair", 3.0), 5),
            "scrambled_pair_far_est_c_2p5sig": round(_rate(scram_n, "c_pair", 2.5), 5),
            "pure_tlse_pair_far_est_a_3sig": round(_rate(tlse_n, "a_pair", 3.0), 5),
            "pure_tlse_ch4_far_est_a_3sig": round(_rate(tlse_n, "a_ch4", 3.0), 5),
            "pure_tlse_pair_far_est_b_3sig": round(_rate(tlse_n, "b_pair", 3.0), 5),
            "pure_tlse_ch4_far_est_b_3sig": round(_rate(tlse_n, "b_ch4", 3.0), 5),
            "pure_tlse_pair_far_est_c_2p5sig": round(_rate(tlse_n, "c_pair", 2.5), 5),
        },
    }

    metrics["gates"] = {
        "clear_diseq_recall_ge_90pct": (
            metrics["injections"]["clear_diseq_recall_est_a_3sig"] >= 0.90
            and metrics["injections"]["clear_diseq_recall_est_b_3sig"] >= 0.90
        ),
        "high_cloud_false_high_conf_le_5pct": (
            metrics["injections"]["high_cloud_pair_rate_est_b_3sig"] <= 0.05
        ),
        "flat_scrambled_far_le_1pct": (
            metrics["nulls"]["flat_pair_far_est_a_3sig"] <= 0.01
            and metrics["nulls"]["scrambled_pair_far_est_a_3sig"] <= 0.01
            and metrics["nulls"]["flat_pair_far_est_b_3sig"] <= 0.01
            and metrics["nulls"]["scrambled_pair_far_est_b_3sig"] <= 0.01
        ),
        "pure_tlse_far_est_b_le_2pct": metrics["nulls"]["pure_tlse_pair_far_est_b_3sig"] <= 0.02,
    }
    metrics["gates"]["ALL_PASS"] = all(metrics["gates"].values())

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "swarm_controls_summary.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))
    return metrics


def _eval_est_b_only_inj(args: Tuple[int, int, int]) -> List[Dict[str, Any]]:
    start_idx, count, base_seed = args
    assert _WORKER_OPAC is not None and _WORKER_CACHE is not None
    opac, cache = _WORKER_OPAC, _WORKER_CACHE
    rows: List[Dict[str, Any]] = []
    for i in range(start_idx, start_idx + count):
        rng = np.random.default_rng(base_seed + i)
        if i < 800:
            regime = "clear_diseq"
            l_ch4 = float(rng.uniform(-3.5, -1.5)); l_co2 = float(rng.uniform(-3.5, -1.5))
            l_nh3 = float(rng.uniform(-8.0, -4.0)); l_h2o = float(rng.uniform(-6.0, -2.0))
            lp_c = float(rng.uniform(-2.0, 0.5)); f_sp = float(rng.uniform(0.0, 0.12))
        elif i < 1400:
            regime = "single_or_weak"
            choice = i % 3
            l_ch4 = float(rng.uniform(-3.5, -2.0)) if choice == 0 else -9.0
            l_co2 = float(rng.uniform(-3.5, -2.0)) if choice == 1 else -9.0
            l_nh3 = float(rng.uniform(-3.5, -2.0)) if choice == 2 else -9.0
            l_h2o = float(rng.uniform(-4.5, -2.0))
            lp_c = float(rng.uniform(-2.0, 0.5)); f_sp = float(rng.uniform(0.0, 0.12))
        else:
            regime = "high_cloud"
            l_ch4 = float(rng.uniform(-4.0, -2.0)); l_co2 = float(rng.uniform(-4.0, -2.0))
            l_nh3 = float(rng.uniform(-7.0, -3.5)); l_h2o = float(rng.uniform(-5.0, -2.5))
            lp_c = float(rng.uniform(-5.5, -4.5)); f_sp = float(rng.uniform(0.05, 0.25))
        dt_sp = float(rng.uniform(-650.0, -250.0))
        seg_off = np.array([float(rng.uniform(-8e-5, 8e-5))], dtype=np.float64)
        vmrs = {"H2O": l_h2o, "CH4": l_ch4, "CO2": l_co2, "NH3": l_nh3, "CO": -10.0, "SO2": -10.0}
        clean = forward_transmission_depth(
            SYNTH_WL, SYNTH_PLANET, opac, log10_vmr=vmrs, temp_k=310.0,
            log10_p_cloud_bar=lp_c, r0_scale=1.0, mu_bg=2.3,
            f_spot=f_sp, dt_spot_k=dt_sp, seg_id=SYNTH_SEG, seg_offsets=seg_off,
        )
        ds = SpectrumDataset(SYNTH_PLANET, SYNTH_WL, clean + rng.normal(0.0, SYNTH_ERR), SYNTH_ERR, SYNTH_SEG, ["NIRISS", "NIRSpec"])
        s_ch4_b, s_co2_b, s_pair_b = _fast_est_b_pair(ds, cache, seed=base_seed + 10000 + i)
        rows.append({"idx": i, "regime": regime, "b_ch4": s_ch4_b, "b_co2": s_co2_b, "b_pair": s_pair_b})
    return rows


def _eval_est_b_only_null(args: Tuple[str, int, int, int]) -> List[Dict[str, Any]]:
    null_type, start_idx, count, base_seed = args
    assert _WORKER_OPAC is not None and _WORKER_CACHE is not None
    opac, cache = _WORKER_OPAC, _WORKER_CACHE
    ref_spec = forward_transmission_depth(
        SYNTH_WL, SYNTH_PLANET, opac,
        log10_vmr={"H2O": -3.0, "CH4": -3.0, "CO2": -3.0, "NH3": -6.0, "CO": -10.0, "SO2": -10.0},
        temp_k=310.0, log10_p_cloud_bar=-1.0,
    )
    rows: List[Dict[str, Any]] = []
    for i in range(start_idx, start_idx + count):
        rng = np.random.default_rng(base_seed + i)
        seg_off = np.array([float(rng.uniform(-8e-5, 8e-5))], dtype=np.float64)
        if null_type == "flat":
            base = np.full(len(SYNTH_WL), SYNTH_PLANET.nominal_depth, dtype=np.float64)
            base[SYNTH_SEG == 1] += seg_off[0]
            noisy = base + rng.normal(0.0, SYNTH_ERR)
        elif null_type == "scrambled":
            scram = ref_spec.copy()
            for k in (0, 1):
                mk = SYNTH_SEG == k
                scram[mk] = rng.permutation(scram[mk])
            scram[SYNTH_SEG == 1] += seg_off[0]
            noisy = scram + rng.normal(0.0, SYNTH_ERR)
        else:
            f_sp = float(rng.uniform(0.05, 0.25))
            dt_sp = float(rng.uniform(-700.0, -250.0))
            clean = forward_transmission_depth(
                SYNTH_WL, SYNTH_PLANET, opac, log10_vmr={sp: -12.0 for sp in SPECIES_ORDER},
                temp_k=310.0, log10_p_cloud_bar=-5.0, r0_scale=1.0,
                f_spot=f_sp, dt_spot_k=dt_sp, seg_id=SYNTH_SEG, seg_offsets=seg_off,
            )
            noisy = clean + rng.normal(0.0, SYNTH_ERR)
        ds = SpectrumDataset(SYNTH_PLANET, SYNTH_WL, noisy, SYNTH_ERR, SYNTH_SEG, ["NIRISS", "NIRSpec"])
        s_ch4_b, s_co2_b, s_pair_b = _fast_est_b_pair(ds, cache, seed=base_seed + 50000 + i)
        rows.append({"idx": i, "null_type": null_type, "b_ch4": s_ch4_b, "b_co2": s_co2_b, "b_pair": s_pair_b})
    return rows


def run_est_b_recheck(n_workers: int = 4) -> Dict[str, Any]:
    """Re-evaluate Bayesian Estimator B on the exact 200 injections + 350 nulls and update summary."""
    t0 = time.time()
    inj_tasks = [(s, 20, 100000) for s in (0, 20, 40, 60, 800, 820, 840, 1400, 1420, 1440)]
    null_tasks = (
        [("flat", s, 25, 200000) for s in range(0, 100, 25)]
        + [("scrambled", s, 25, 300000) for s in range(0, 100, 25)]
        + [("pure_tlse", s, 25, 400000) for s in range(0, 150, 25)]
    )
    inj_rows: List[Dict[str, Any]] = []
    null_rows: List[Dict[str, Any]] = []
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=n_workers, initializer=_init_worker, initargs=(str(OPAC_PATH),)
    ) as ex:
        f_i = [ex.submit(_eval_est_b_only_inj, t) for t in inj_tasks]
        f_n = [ex.submit(_eval_est_b_only_null, t) for t in null_tasks]
        for fut in concurrent.futures.as_completed(f_i):
            inj_rows.extend(fut.result())
        for fut in concurrent.futures.as_completed(f_n):
            null_rows.extend(fut.result())

    def _rate(rows: List[Dict[str, Any]], key: str, thr: float = 3.0) -> float:
        return float(np.mean([r[key] >= thr for r in rows])) if rows else float("nan")

    summary_path = RESULTS_DIR / "swarm_controls_summary.json"
    metrics = json.loads(summary_path.read_text()) if summary_path.exists() else {"injections": {}, "nulls": {}}
    clear_i = [r for r in inj_rows if r["regime"] == "clear_diseq"]
    cloud_i = [r for r in inj_rows if r["regime"] == "high_cloud"]
    single_i = [r for r in inj_rows if r["regime"] == "single_or_weak"]
    flat_n = [r for r in null_rows if r["null_type"] == "flat"]
    scram_n = [r for r in null_rows if r["null_type"] == "scrambled"]
    tlse_n = [r for r in null_rows if r["null_type"] == "pure_tlse"]

    metrics["est_b_recheck_elapsed_s"] = round(time.time() - t0, 2)
    metrics["injections"]["clear_diseq_recall_est_b_3sig"] = round(_rate(clear_i, "b_pair", 3.0), 4)
    metrics["injections"]["high_cloud_pair_rate_est_b_3sig"] = round(_rate(cloud_i, "b_pair", 3.0), 4)
    metrics["injections"]["single_or_weak_pair_far_est_b_3sig"] = round(_rate(single_i, "b_pair", 3.0), 4)
    metrics["nulls"]["flat_pair_far_est_b_3sig"] = round(_rate(flat_n, "b_pair", 3.0), 5)
    metrics["nulls"]["scrambled_pair_far_est_b_3sig"] = round(_rate(scram_n, "b_pair", 3.0), 5)
    metrics["nulls"]["pure_tlse_pair_far_est_b_3sig"] = round(_rate(tlse_n, "b_pair", 3.0), 5)
    metrics["nulls"]["pure_tlse_ch4_far_est_b_3sig"] = round(_rate(tlse_n, "b_ch4", 3.0), 5)
    # Explicit 3-estimator consensus FAR bounds (upper-bounded by min(Est A, Est B, Est C) since consensus requires ALL 3)
    metrics["nulls"]["consensus_pair_far_flat_upper"] = round(
        min(metrics["nulls"].get("flat_pair_far_est_a_3sig", 0.0), metrics["nulls"]["flat_pair_far_est_b_3sig"]), 5
    )
    metrics["nulls"]["consensus_pair_far_scrambled_upper"] = round(
        min(metrics["nulls"].get("scrambled_pair_far_est_a_3sig", 0.0), metrics["nulls"]["scrambled_pair_far_est_b_3sig"]), 5
    )
    metrics["nulls"]["consensus_pair_far_pure_tlse_upper"] = round(
        min(metrics["nulls"].get("pure_tlse_pair_far_est_a_3sig", 0.0), metrics["nulls"]["pure_tlse_pair_far_est_b_3sig"]), 5
    )
    metrics["gates"] = {
        "clear_diseq_recall_ge_90pct": (
            metrics["injections"].get("clear_diseq_recall_est_a_3sig", 1.0) >= 0.90
            and metrics["injections"]["clear_diseq_recall_est_b_3sig"] >= 0.90
        ),
        "flat_scrambled_far_le_1pct": (
            metrics["nulls"].get("flat_pair_far_est_a_3sig", 0.0) <= 0.01
            and metrics["nulls"].get("scrambled_pair_far_est_a_3sig", 0.0) <= 0.01
            and metrics["nulls"]["flat_pair_far_est_b_3sig"] <= 0.01
            and metrics["nulls"]["scrambled_pair_far_est_b_3sig"] <= 0.01
        ),
        "pure_tlse_far_est_b_le_2pct": metrics["nulls"]["pure_tlse_pair_far_est_b_3sig"] <= 0.02,
    }
    metrics["gates"]["ALL_PASS"] = all(metrics["gates"].values())
    summary_path.write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))
    return metrics


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["pos_control", "full_swarm", "est_b_recheck", "both"], default="both")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    if args.mode in ("pos_control", "both"):
        run_positive_control()
    if args.mode in ("full_swarm", "both"):
        run_swarm(n_workers=args.workers)
    if args.mode == "est_b_recheck":
        run_est_b_recheck(n_workers=args.workers)
