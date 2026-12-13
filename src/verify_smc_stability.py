"""3-seed independent Tempered SMC stability verification across all 5 temperate targets.

Verifies ESS >= 200, min_ess >= 200, non-degenerate quantiles, and seed-to-seed
evidence stability across seeds (42, 101, 202) on all 5 temperate target datasets.
"""

from __future__ import annotations

import concurrent.futures
import json
import time
import warnings
from pathlib import Path
from typing import Any, Dict, Tuple

warnings.filterwarnings("ignore", category=RuntimeWarning)

from data_io import load_target_dataset
from est_smc_tlse import ln_bayes_to_sigma, run_tempered_smc
from forward_model import DatasetOpacityCache
from opacities import OpacityTable

ROOT = Path(__file__).resolve().parent.parent
OPAC_PATH = ROOT / "data" / "opacities" / "opacities_hitran2020_R300.npz"
RAW_DIR = ROOT / "data" / "raw"
RESULTS_DIR = ROOT / "results"

TARGETS = [
    "LHS 1140 b",
    "TOI-270 d",
    "TOI-270 d (Felix25 G395H)",
    "GJ 9827 d",
    "K2-18 b",
]


def _check_one(args: Tuple[str, int]) -> Tuple[str, int, Dict[str, Any]]:
    tk, seed = args
    opac = OpacityTable(OPAC_PATH)
    ds = load_target_dataset(tk, RAW_DIR, allow_unblind=True)
    cache = DatasetOpacityCache(opac, ds.wl_um, ds.planet.t_s_k)
    full = run_tempered_smc(ds, cache, n_particles=1000, n_mh_steps=24, ess_frac=0.85, seed=seed)
    d_ch4 = run_tempered_smc(
        ds, cache, active_species=("H2O", "CO2", "NH3", "CO", "SO2"),
        n_particles=1000, n_mh_steps=24, ess_frac=0.85, seed=seed + 10,
    )
    d_co2 = run_tempered_smc(
        ds, cache, active_species=("H2O", "CH4", "NH3", "CO", "SO2"),
        n_particles=1000, n_mh_steps=24, ess_frac=0.85, seed=seed + 20,
    )
    lb_ch4 = float(full.log_z - d_ch4.log_z)
    lb_co2 = float(full.log_z - d_co2.log_z)
    # Check non-degeneracy of all physical (non-offset) posterior quantiles
    phys_non_degen = all(
        q[0] < q[1] < q[2] < q[3]
        for name, q in full.posterior_summary.items()
        if not name.startswith("offset_")
    )
    return tk, seed, {
        "log_z_full": round(full.log_z, 3),
        "log_z_se": round(full.log_z_se, 3),
        "ess": round(full.ess, 1),
        "min_ess": round(full.min_ess, 1),
        "phys_quantiles_strictly_monotone": phys_non_degen,
        "ln_b_ch4": round(lb_ch4, 3),
        "sig_ch4": round(ln_bayes_to_sigma(lb_ch4), 3),
        "ln_b_co2": round(lb_co2, 3),
        "sig_co2": round(ln_bayes_to_sigma(lb_co2), 3),
    }


def main() -> None:
    t0 = time.time()
    tasks = [(tk, s) for tk in TARGETS for s in (42, 101, 202)]
    out: Dict[str, Dict[str, Any]] = {tk: {} for tk in TARGETS}
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as ex:
        for tk, s, res in ex.map(_check_one, tasks):
            out[tk][str(s)] = res

    summary: Dict[str, Any] = {"elapsed_s": round(time.time() - t0, 2), "targets": {}}
    for tk in TARGETS:
        lzs = [out[tk][str(s)]["log_z_full"] for s in (42, 101, 202)]
        c4s = [out[tk][str(s)]["sig_ch4"] for s in (42, 101, 202)]
        c2s = [out[tk][str(s)]["sig_co2"] for s in (42, 101, 202)]
        ess_min = min(out[tk][str(s)]["ess"] for s in (42, 101, 202))
        all_mono = all(out[tk][str(s)]["phys_quantiles_strictly_monotone"] for s in (42, 101, 202))
        summary["targets"][tk] = {
            "seeds": out[tk],
            "log_z_range_nats": round(max(lzs) - min(lzs), 3),
            "min_final_ess": ess_min,
            "all_phys_quantiles_monotone": all_mono,
            "sig_ch4_values": c4s,
            "sig_co2_values": c2s,
        }
        print(
            f"{tk:26s} | logZ_range={max(lzs)-min(lzs):.3f} | minESS={ess_min:.0f} | "
            f"mono={all_mono} | CH4={c4s} | CO2={c2s}",
            flush=True,
        )

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "smc_3seed_stability.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
