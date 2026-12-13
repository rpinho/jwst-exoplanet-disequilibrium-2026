# GRIEF.md — Harsh Referee Self-Audit & Failure Disclosure (R2 Revision)

Attacking our own pipeline and R2 converged Tempered SMC results as the harshest possible referee:

---

## 1. What the R1 Blind Referee Caught & How R2 Fixed It
- **R1 FATAL-1 & FATAL-2 (Resolved):** Our R1 Estimator B used single-shot diagonal Student-$t$ Defensive IS, which suffered 17D–19D weight collapse (`ESS = 1–10 / 2,000`), degenerate quantiles (`q16 == q50 == q84 == q95`), a `z_trunc` slicing bias, and a `6 nat` seed swing that flipped `TOI-270 d (Felix25 G395H)` `CO2` from `0.00σ` to `3.03σ`.
- **R2 Fix:** Replaced diagonal IS with genuine vectorized **Adaptive Tempered SMC** (`src/est_smc_tlse.py`, mixed DE-MC + full-covariance Cholesky MH mutation, stratified Latin Hypercube init at $\beta=0$, zero truncation normalization).
  - Verified unbiased analytic $\ln \mathcal{Z}$ recovery on a 12D correlated Gaussian (`tests/test_regressions.py::test_smc_unbiased_analytic_high_d_gaussian`).
  - Achieved **`ESS = 989–1000 / 1,000` (`min_ess = 850.0`)** and **100% strictly monotone physical posterior quantiles (`q16 < q50 < q84 < q95`)** on every target.
  - Both pre-unblinding gates now pass **`ALL_PASS: true`**: `WASP-39 b` (`CO2 = 12.96σ, H2O = 8.03σ, CO = 3.17σ, SO2 = 3.17σ, CH4 = 0.00σ, NH3 = 0.00σ, ESS = 1000.0`) and the 4,500-spectrum swarm (**`0.000%` Est B FAR** across flat, scrambled, and pure-TLSE nulls; **`100.0%`** clear-disequilibrium recall).
- **Remaining Monte Carlo Spread Disclosed Honestly:** In `results/smc_3seed_stability.json` across seeds `(42, 101, 202)` at `N=1000, MH=24`:
  - `K2-18 b`: `logZ_range = 0.185 nats` (`CH4 = [4.13, 4.16, 4.16]σ`, `CO2 = [2.29, 2.25, 2.30]σ`)
  - `GJ 9827 d`: `logZ_range = 0.173 nats` (`CO2 = [0.00, 0.00, 0.00]σ`)
  - `TOI-270 d (HM24)`: `logZ_range = 0.323 nats` (`CH4 = [6.01, 5.98, 5.98]σ`, `CO2 = [0.00, 0.00, 1.91]σ`)
  - `LHS 1140 b` (19D, 4 segments): `logZ_range = 1.106 nats` (`CH4 = [2.57, 2.59, 1.87]σ`, `CO2 = [2.48, 1.53, 1.62]σ`)
  - `TOI-270 d (Felix25)` (18D): `logZ_range = 1.451 nats` (`CH4 = [7.09, 6.94, 6.79]σ`, `CO2 = [3.77, 3.57, 3.08]σ`)
  - **Zero headline verdicts flip across any of the 3 independent seeds on any target**, though the 18D–19D `logZ` spread on `LHS 1140 b` and `TOI-270 d (Felix25)` is `1.1–1.45 nats` (above `0.5 nat` due to 3–4 multi-instrument offset ridges). Notably, on `LHS 1140 b` at `seed=42` in `run_unblind.py`, a `+1 nat` full-chain fluctuation nudged standalone Est B `CH4/CO2` to `3.04/3.00σ` even though `lnB(atm/TLSE) = -1.055` and Est A & C are `< 0.75σ` — proving why the 3-estimator consensus gate AND `lnB(atm/TLSE)` check are both essential.

---

## 2. Critical Astrophysical Caveat on the `TOI-270 d (Felix25 G395H)` `CH4 + CO2` Detection
- **Headline Finding:** With converged Tempered SMC, **`TOI-270 d (Felix25 G395H)`** passes ALL THREE estimators as a **`ROBUST CH4 + CO2 DISEQUILIBRIUM PAIR`**: `CH4 = 10.40σ / 7.10σ / 4.77σ` (`LOBO min = 3.49σ`), `CO2 = 4.34σ / 3.68σ / 4.27σ` (`3.08–3.77σ` across all 3 seeds!), `NH3` undetected (`Est B = 1.67σ, Est C = 0.00σ, UL95 < -2.42`).
- **TWO HARSH REFEREE ATTACKS ON THIS DETECTION:**
  1. **Reduction Dependence:** On the independent, coarser 34-bin **Holmberg & Madhusudhan (2024)** G395H reduction of the *exact same planet*, `CH4` remains rock-solid (`11.48 / 6.10 / 4.87σ`), but `CO2` drops to `3.14 / 1.58 / 2.02σ` and FAILS the robust pair gate! Thus `CO2` on `TOI-270 d` depends on the spectral reduction/binning (`Felix25` 211 bins vs `HM24` 183 bins).
  2. **NOT a Liquid-Water Biosignature:** Even where `CH4 + CO2` is robustly detected on `TOI-270 d (Felix25)`, our converged Bayesian posterior favors a **hot, high-$\mu$ supercritical/miscible sub-Neptune envelope** (`mu_bg = 13.5 [10.0, 17.8]` amu, $T_{\rm eq} = 383$ K, retrieved $T \sim 500\text{–}600$ K), where abiotic thermochemical quenching + high metallicity naturally produces `CH4 + CO2` without biology!

---

## 3. Remaining Pipeline & Physical Limitations
1. **Estimator C on `WASP-39 b`:** Linear matched filter leaves nonlinear saturation residuals on a 30σ hot Jupiter (`CO2 raw_snr = 20.52σ, cal_snr = 3.76σ, p_emp = 0.005`), documented in `FREEZE.md` §6 and `ASSUMPTIONS.md` §5.
2. **High-Cloud Injection Gate (`46.7%` recovery at $\log_{10} P_{\rm cloud} \in [-5.5, -4.5]$):** At $1\%$ VMR, strong 3.3/4.3 µm band cores remain optically thick above $10^{-5}$ bar, so those recoveries are physically real detections rather than false positives.
3. **Planck-Only TLSE vs Cool-Spot Photospheric H2O:** Proven by our `6.73σ` counterexample in `ASSUMPTIONS.md` §1B. Affects `GJ 9827 d` `H2O` (`4.08 / 3.68 / 2.48σ`), though $T_* = 4236$ K is warmer than late M-dwarfs.
4. **Arithmetic $R=300$ Bin-Averaged Opacities (Jensen's Inequality) & 5.6 µm Cutoff:** Disclosed in `ASSUMPTIONS.md` §7; absolute VMRs carry `~0.5–0.8 dex` systematic uncertainty, and MIRI LRS (`>5.6 µm`, DMS/DMDS) is outside scope.
