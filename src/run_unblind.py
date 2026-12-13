"""Unblinded multi-model chemical-disequilibrium analysis of temperate sub-Neptunes & super-Earths.

MUST ONLY BE RUN AFTER:
  1. FREEZE.md is committed to git.
  2. Positive control (WASP-39 b) and >=4,500 synthetic injection/null swarm controls pass.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import time
import warnings
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)

from data_io import load_target_dataset
from est_matched_filter import run_estimator_c
from est_nls_bic import run_estimator_a
from est_smc_tlse import run_estimator_b
from opacities import SPECIES_ORDER, OpacityTable

ROOT = Path(__file__).resolve().parent.parent
OPAC_PATH = ROOT / "data" / "opacities" / "opacities_hitran2020_R300.npz"
RAW_DIR = ROOT / "data" / "raw"
RESULTS_DIR = ROOT / "results"

TEMPERATE_TARGETS = [
    "LHS 1140 b",
    "TOI-270 d",
    "TOI-270 d (Felix25 G395H)",
    "GJ 9827 d",
    "K2-18 b",
]


def _classify_species(sig_a: float, sig_b: float, sig_c: float, lobo_min: float, sp: str) -> str:
    if sig_a >= 3.0 and sig_b >= 3.0 and sig_c >= 2.5:
        # Multi-band species (H2O, CH4) should also show some LOBO support
        if sp in ("H2O", "CH4") and lobo_min < 1.5:
            return "SINGLE-BAND / OUTLIER-DRIVEN"
        return "ROBUST DETECTION"
    if sig_a >= 3.0 and sig_b < 3.0:
        return "TLSE-OR-CONTINUUM-DEGENERATE / INCONCLUSIVE"
    if sig_b >= 3.0 and sig_c < 2.5:
        return "MODEL-DEPENDENT / WEAK IN MATCHED-FILTER"
    return "NON-DETECTION / UPPER LIMIT"


def analyze_single_target(
    target_key: str, n_particles: int = 1000, n_mh_steps: int = 24, ess_frac: float = 0.85
) -> Dict[str, Any]:
    t0 = time.time()
    opac = OpacityTable(OPAC_PATH)
    ds = load_target_dataset(target_key, RAW_DIR, allow_unblind=True)

    res_a = run_estimator_a(ds, opac, n_starts=3, max_nfev=200)
    res_b = run_estimator_b(
        ds, opac, n_particles=n_particles, n_mh_steps=n_mh_steps, ess_frac=ess_frac, seed=42
    )
    res_c = run_estimator_c(ds, opac, n_perm=200, seed=42)

    verdicts: Dict[str, str] = {}
    for sp in SPECIES_ORDER:
        verdicts[sp] = _classify_species(
            res_a.species_sigma[sp],
            res_b.species_sigma[sp],
            res_c.species_cal_snr[sp],
            res_c.species_lobo_min_snr[sp],
            sp,
        )

    pair_robust = (verdicts["CH4"] == "ROBUST DETECTION" and verdicts["CO2"] == "ROBUST DETECTION")
    pair_bayes_strong = (res_b.pair_ch4_co2_ln_b >= 5.0)
    if pair_robust:
        diseq_status = "ROBUST CH4+CO2 DISEQUILIBRIUM PAIR"
    elif verdicts["CH4"] == "ROBUST DETECTION" and res_b.species_sigma["CO2"] >= 2.5:
        diseq_status = "CH4 ROBUST + TENTATIVE CO2 (PAIR BELOW ROBUST GATE)"
    elif verdicts["CO2"] == "ROBUST DETECTION" and res_b.species_sigma["CH4"] >= 2.5:
        diseq_status = "CO2 ROBUST + TENTATIVE CH4 (PAIR BELOW ROBUST GATE)"
    elif pair_bayes_strong:
        diseq_status = "BAYESIAN PAIR FAVORED (CHECK ESTIMATOR C / LOBO)"
    else:
        diseq_status = "NO ROBUST CH4+CO2 DISEQUILIBRIUM PAIR"

    post = res_b.full_run.posterior_summary
    post_clean = {k: [round(x, 4) for x in v] for k, v in post.items()}

    return {
        "target_key": target_key,
        "planet": ds.planet.name,
        "segments": ds.seg_names,
        "n_bins": int(len(ds.wl_um)),
        "wl_range_um": [round(float(ds.wl_um.min()), 4), round(float(ds.wl_um.max()), 4)],
        "elapsed_s": round(time.time() - t0, 2),
        "est_a": {
            "chi2": round(res_a.full_fit.chi2, 2),
            "dof": res_a.full_fit.dof,
            "chi2_red": round(res_a.full_fit.chi2 / max(res_a.full_fit.dof, 1), 3),
            "flat_chi2": round(res_a.flat_chi2, 2),
            "species_sigma": {k: round(v, 3) for k, v in res_a.species_sigma.items()},
            "species_delta_bic": {k: round(v, 2) for k, v in res_a.species_delta_bic.items()},
            "pair_ch4_co2_sigma": round(res_a.pair_ch4_co2_sigma, 3),
            "pair_ch4_co2_joint_sigma": round(res_a.pair_ch4_co2_joint_sigma, 3),
            "pair_ch4_co2_delta_bic": round(res_a.pair_ch4_co2_delta_bic, 2),
        },
        "est_b": {
            "log_z_full": round(res_b.full_run.log_z, 3),
            "log_z_se": round(res_b.full_run.log_z_se, 3),
            "ess": round(res_b.full_run.ess, 1),
            "min_ess": round(res_b.full_run.min_ess, 1),
            "n_steps": res_b.full_run.n_steps,
            "tlse_only_log_z": round(res_b.tlse_only_log_z, 3),
            "ln_b_atm_vs_tlse": round(res_b.ln_b_atm_vs_tlse, 3),
            "species_ln_b": {k: round(v, 3) for k, v in res_b.species_ln_b.items()},
            "species_sigma": {k: round(v, 3) for k, v in res_b.species_sigma.items()},
            "species_ul95_log10_vmr": {k: round(v, 3) for k, v in res_b.species_ul95.items()},
            "species_ess": {k: round(v, 1) for k, v in res_b.species_ess.items()},
            "pair_ch4_co2_ln_b": round(res_b.pair_ch4_co2_ln_b, 3),
            "pair_ch4_co2_sigma": round(res_b.pair_ch4_co2_sigma, 3),
            "pair_ch4_co2_joint_ln_b": round(res_b.pair_ch4_co2_joint_ln_b, 3),
            "posterior_q16_q50_q84_q95": post_clean,
        },
        "est_c": {
            "species_raw_snr": {k: round(v, 4) for k, v in res_c.species_raw_snr.items()},
            "species_cal_snr": {k: round(v, 4) for k, v in res_c.species_cal_snr.items()},
            "species_emp_pval": {k: round(v, 4) for k, v in res_c.species_emp_pval.items()},
            "species_lobo_min_snr": {k: round(v, 4) for k, v in res_c.species_lobo_min_snr.items()},
            "species_lobo_worst_band": res_c.species_lobo_worst_band,
            "pair_ch4_co2_cal_snr": round(res_c.pair_ch4_co2_cal_snr, 4),
        },
        "verdicts": verdicts,
        "diseq_status": diseq_status,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--n-particles", type=int, default=1000)
    ap.add_argument("--n-mh-steps", type=int, default=24)
    ap.add_argument("--ess-frac", type=float, default=0.85)
    ap.add_argument("--targets", nargs="*", default=TEMPERATE_TARGETS)
    args = ap.parse_args()

    # Pre-download all raw spectra serially first (avoids concurrent Firefly session init)
    for tk in args.targets:
        load_target_dataset(tk, RAW_DIR, allow_unblind=True)

    results: Dict[str, Any] = {}
    if args.workers <= 1 or len(args.targets) == 1:
        for tk in args.targets:
            results[tk] = analyze_single_target(tk, args.n_particles, args.n_mh_steps, args.ess_frac)
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(args.workers, len(args.targets))) as ex:
            futs = {
                ex.submit(analyze_single_target, tk, args.n_particles, args.n_mh_steps, args.ess_frac): tk
                for tk in args.targets
            }
            for fut in concurrent.futures.as_completed(futs):
                tk = futs[fut]
                results[tk] = fut.result()

    # Preserve canonical target ordering
    ordered = {tk: results[tk] for tk in args.targets}
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "unblinded_temperate_results.json"
    out_path.write_text(json.dumps(ordered, indent=2) + "\n")
    print(f"Wrote unblinded results to {out_path}")
    for tk, r in ordered.items():
        print(
            f"  {tk:26s} | n={r['n_bins']:3d} | lnB(atm/TLSE)={r['est_b']['ln_b_atm_vs_tlse']:+6.2f} | "
            f"CH4(A/B/C)={r['est_a']['species_sigma']['CH4']:.2f}/{r['est_b']['species_sigma']['CH4']:.2f}/{r['est_c']['species_cal_snr']['CH4']:.2f} | "
            f"CO2(A/B/C)={r['est_a']['species_sigma']['CO2']:.2f}/{r['est_b']['species_sigma']['CO2']:.2f}/{r['est_c']['species_cal_snr']['CO2']:.2f} | "
            f"H2O(A/B/C)={r['est_a']['species_sigma']['H2O']:.2f}/{r['est_b']['species_sigma']['H2O']:.2f}/{r['est_c']['species_cal_snr']['H2O']:.2f} | "
            f"{r['diseq_status']}"
        )


if __name__ == "__main__":
    main()
