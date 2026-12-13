# REFEREE_R2.md — Independent CLEAN_ROOM R2 Verification Report

**Audited Repository:** `jwst-exoplanet-disequilibrium-2026` (working lane `alien_exoplanet_diseq`)  
**Audited Commit:** `7a9144d` (`R2 revision: vectorized Adaptive Tempered SMC (ESS>=989, 0.000% null FAR, ALL_PASS controls, 3-seed stability, 14/14 pytest)`)  
**Audit Date (UTC):** 2026-12-13  

## VERDICT: ACCEPT

**Summary:** Every single **FATAL (3/3)** and **MINOR (5/5)** item from `REFEREE_R1.md` has been rigorously resolved in code, verified by executable regression tests, and reproduced independently. Replacing single-shot diagonal importance sampling with genuine vectorized Adaptive Tempered SMC (`src/est_smc_tlse.py`) not only eliminated the R1 weight collapse (`ESS = 1–10` -> **`989–1,000 / 1,000`**) and `z_trunc` bias, but also uncovered a genuine scientific correction: **`TOI-270 d (Felix25 G395H)`** is now consistently recovered across all 3 estimators and all 3 SMC seeds as a reduction-dependent, abiotic high-$\mu$ `CH4 + CO2` pair (`3.08–3.77σ` `CO2` in Est B), while `LHS 1140 b`, `TOI-270 d (HM24)`, `GJ 9827 d`, and `K2-18 b` remain free of robust `CH4 + CO2` pairs with physically sensible, strictly monotone posterior quantiles.

---

## R1 Resolution Audit (Exact Independent Receipts)

### FATAL-1 & FATAL-2 (RESOLVED)
- **Algorithmic Audit (`src/est_smc_tlse.py:86-227`):** Verified genuine Adaptive Tempered SMC on `[0, 1]^D` starting from exact uniform Latin Hypercube prior ($\beta_0 = 0, \ln\mathcal{Z}_0 = 0$; zero `z_trunc` normalization), adaptive $\Delta\beta$ bisection maintaining `min_ess = 850.0` (`ess_frac = 0.85` at `N = 1000`), exact Del Moral/Chopin incremental evidence `logsumexp(db * logl) - log(N)`, systematic resampling, and alternating DE-MC + full-covariance Cholesky RW-MH mutation with exact uniform-box boundary rejection.
- **Analytic & Regression Verification:** Independent run of `python -m pytest -v` passed **14/14 in `2.43s`**, including `test_batch_forward_model_matches_single` (`< 1e-11`) and `test_smc_unbiased_analytic_high_d_gaussian` (12D correlated Gaussian exact $\ln\mathcal{Z}$ recovery with `ESS >= 200` and `< 0.5 nat` scatter).
- **Posterior Non-Degeneracy:** Audited all 5 targets in `results/unblinded_temperate_results.json`:
  - `ESS = 989.0–1000.0 / 1000`, `min_ess = 850.0` on every target (`LHS 1140 b: 992`, `TOI-270 d HM24: 997`, `TOI-270 d Felix25: 1000`, `GJ 9827 d: 1000`, `K2-18 b: 989`).
  - **100% strictly monotone (`q16 < q50 < q84 < q95`)** across every physical parameter on all 5 targets (`non_mono_phys = []`). `K2-18 b` `UL95 NH3` is now a physically meaningful `-3.947` (vs the R1 single-particle artifact `-7.228`).
- **3-Seed Stability (`results/smc_3seed_stability.json`):** Zero headline verdict flips across seeds `(42, 101, 202)` on all 5 targets (`K2-18 b` `logZ_range = 0.185 nats`, `GJ 9827 d` `0.173 nats`, `TOI-270 d HM24` `0.323 nats`; remaining `1.11–1.45 nat` spread on 18D–19D `LHS 1140 b` / `TOI-270 d Felix25` is candidly disclosed in `GRIEF.md` §1).

### FATAL-3 (RESOLVED)
- **Pre-Unblinding Gates (`ALL_PASS: true`):**
  - `results/positive_control_wasp39b.json`: **`ALL_PASS: true`**, `ESS = 1000.0`, `min_ess = 850.0`, `log_z_se = 0.076`, `CO2 = 12.959σ`, `H2O = 8.034σ`, `CO = 3.174σ`, `SO2 = 3.172σ`, `CH4 = 0.000σ`, `NH3 = 0.000σ`.
  - `results/swarm_controls_summary.json`: **`ALL_PASS: true`**, clear `CH4 + CO2` recall = `100.0%` (Est A), `100.0%` (Est B), `99.25%` (Est C); Est B standalone FAR = **`0.000%` flat / `0.000%` scrambled / `0.000%` pure-TLSE** (0/100, 0/100, 0/150; pure-TLSE `CH4` FAR = `0.000%`); consensus pair FAR upper bounds = `0.000%` across all 2,500 nulls.
- **Exact Independent Reproducibility Check:** Independently re-ran `run_tempered_smc` on `K2-18 b` (`N=1000, MH=24, ess_frac=0.85, seed=42`, runtime `3.8s`):
  - `log_z_full`: rerun `1462.385` vs saved `1462.385` (exact match to 3 decimals, raw diff `+0.000263`).
  - `log_z_se`: `0.066` vs `0.066`; `ess`: `989.0` vs `989.0`; `min_ess`: `850.0` vs `850.0`; `n_steps`: `25` vs `25`.
  - `UL95 CH4`: `-0.452` vs `-0.452`; `UL95 NH3`: `-3.947` vs `-3.947`.

### MINOR 1–5 (ALL RESOLVED)
1. Explicit `consensus_pair_far_{flat,scrambled,pure_tlse}_upper` fields added to `results/swarm_controls_summary.json`.
2. Dated pre-unblinding and R2 addenda recorded in `FREEZE.md` §6.
3. 4-decimal `est_c` SNRs logged (`K2-18 b` `CH4 = 2.4995σ`, cleanly explaining the `< 2.5` boundary).
4. Arithmetic $R=300$ bin-averaging Jensen's inequality bias and fixed `3333 cm^-1` broadening reference disclosed in `ASSUMPTIONS.md` §7.
5. `pyproject.toml` added (`numpy`, `scipy`, `pytest`, `pythonpath = ["src"]`); `14/14` pytest passes cleanly.

---

## Final Assessment
All fatal statistical, numerical, and reproducibility defects from R1 are eliminated. The science interpretation in `STATUS.md` and `GRIEF.md` (including the reduction-dependence and abiotic high-$\mu$ supercritical-envelope caveats on `TOI-270 d (Felix25 G395H)`) is conservative, honest, and fully supported by the verified outputs. **VERDICT: ACCEPT.**
