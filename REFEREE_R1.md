# REFEREE_R1.md — Independent CLEAN_ROOM Referee Report

**Audited Repository:** `jwst-exoplanet-disequilibrium-2026` (working lane `alien_exoplanet_diseq`)  
**Audited Commit:** `819935e` (`Unblinded temperate-target results, GRIEF.md, STATUS.md, and archived raw NASA EA spectra`)  
**Audit Date (UTC):** 2026-12-13  

## VERDICT: REVISE

**Summary:** The scientific framing, blinding discipline (`FREEZE.md` committed at `246247a` before unblinding, code-enforced `allow_unblind` guard), HITRAN2020 opacity synthesis (`opacities.py`, verified exact band peaks), semi-analytic radiative transfer + Rackham (2018) TLSE forward model (`forward_model.py`), Estimators A (`est_nls_bic.py`) and C (`est_matched_filter.py`), and self-audit documentation (`ASSUMPTIONS.md`, `GRIEF.md`) are well-engineered and scientifically honest. **However, Estimator B (`src/est_smc_tlse.py`) suffers from catastrophic 17D–19D importance-sampling weight collapse (`ESS = 1–10` out of `2,000` particles) and a mathematical bug in its truncation normalization `z_trunc`.** Because Estimator B is the decisive gatekeeper behind the paper's headline claims (0/4 robust `CH4 + CO2` pairs, `TOI-270 d CO2` collapse, `K2-18 b CO2` weak/model-dependent, and all 95% VMR upper limits), these issues are **FATAL** and require a substantive revision before acceptance.

---

## FATAL Items (Must Be Fixed Before Acceptance)

### FATAL-1: Catastrophic Importance-Sampling Weight Collapse in Estimator B (`ESS = 1–10 / 2,000`) Flips Headline Verdicts Across Seeds and Invalidates All 95% Upper Limits
- **Location:** `src/est_smc_tlse.py:230-315` (`run_tempered_smc`) and `results/unblinded_temperate_results.json`.
- **Root Cause:** Although `FREEZE.md` §3 specifies "adaptive Tempered Sequential Monte Carlo (SMC) with systematic resampling, adaptive Metropolis-Hastings mutation, and thermodynamic log-evidence integration", `src/est_smc_tlse.py` actually implements **single-shot diagonal Student-$t$ Defensive Importance Sampling** (`chol = np.diag(stds * 1.25)`, line 257; `n_mh_steps` and `ess_frac` in the signature are dead unused parameters). In 17–19 dimensions with strong off-diagonal degeneracies (`r0_scale`, `log10_p_cloud`, `mu_bg`, `temp_k`, `f_spot`, `f_fac`, `log10_X`), a diagonal proposal collapses onto 1–10 particles.
- **Exact Numerical Receipts (independent referee rerun at `n_particles=2000` across 4 seeds):**
  - `LHS 1140 b` (dim=19): `ESS = 4` (`seed=42`), `1/2/2` (`seed=101`), `1/3/3` (`seed=202`), `3/1/3` (`seed=303`).
  - `TOI-270 d` (HM24, dim=18): `ESS = 8` (`seed=42`), `4/3/3` (`seed=101`), `3/2/1` (`seed=202`), `1/3/4` (`seed=303`). `CO2 lnB` swings from `-1.68` (`0.00σ`) to `+1.82` (`2.46σ`).
  - **`TOI-270 d (Felix25 G395H)` (dim=18):** `ESS = 5` (`seed=42`), `6/3/1` (`seed=101`), `4/3/5` (`seed=202`), `2/8/10` (`seed=303`). While the MAP log-likelihood gain for `CO2` is stably `dMaxLL = +4.20 to +4.42` ($2\Delta\ln L \approx 8.4\text{–}8.8$), **`CO2 lnB` swings by 5.97 nats across seeds**: `-1.85 (0.00σ)` at `seed=42`, `-2.76 (0.00σ)` at `seed=101`, `+0.40 (1.59σ)` at `seed=202`, and **`+3.21 (3.03σ)` at `seed=303`**. Combined with Est A (`4.34σ`) and Est C (`4.27σ`), **merely changing the RNG seed to `303` flips `TOI-270 d (Felix25)` from "NO ROBUST CH4+CO2 DISEQUILIBRIUM PAIR" to "ROBUST CH4+CO2 DISEQUILIBRIUM PAIR"!**
  - **`K2-18 b` (dim=17):** `ESS = 6` (`seed=42`), `2/2/5` (`seed=101`), `4/8/1` (`seed=202`), `1/1/1` (`seed=303`). `CO2 lnB` swings by **5.26 nats** (`+3.52 [3.14σ]` saved, `+1.12 [2.10σ]` `seed=42`, `+2.20 [2.63σ]` `seed=101`, `-1.74 [0.00σ]` `seed=202`, `-0.26 [0.00σ]` `seed=303`); `CH4` drops from `4.74σ` (`seed=101`) to `2.73σ` (`seed=303`). Varying `n_particles` at fixed `seed=42` (`1200 -> 1500 -> 1600 -> 2000 -> 2500`) shifts `logZ` by **6.41 nats** (`1460.72 -> 1454.31`) and oscillates `CO2` between `3.48σ` and `0.00σ`.
  - `WASP-39 b` positive control: `ESS = 5` (`n_particles=2000, seed=42`).
  - **Degenerate Posterior Quantiles & Invalid 95% Upper Limits:** In `results/unblinded_temperate_results.json`, `q16 == q50 == q84 == q95` on nearly every parameter for `LHS 1140 b` (lines 75–188, e.g., `log10_CO2: [-4.4769, -4.4769, -4.4769, -4.4769]`, `temp_k: [177.3072, 177.3072, 177.3072, 177.3072]`) and `K2-18 b` (lines 1013–1114, e.g., `log10_NH3: [-7.2277, -7.2277, -7.2277, -7.2277]`, `log10_CO2: [-1.0922, -1.0922, -1.0922, -1.0922]`). The headline `STATUS.md` line 15 claim `NH3 absent (UL95 < -7.23)` on `K2-18 b` is a single-particle weight-collapse artifact, not a physical constraint.
  - Note also that `ESS` (stored in `SMCRunResult.n_steps`) was omitted from `results/unblinded_temperate_results.json` and `results/positive_control_wasp39b.json`, hiding the weight collapse from inspection.
- **Required Fix:** Replace single-shot diagonal IS with a genuine high-D Bayesian evidence & posterior sampler (e.g., actual Tempered SMC with adaptive full-covariance/DE-MC MH mutation as originally specified in `FREEZE.md`, or nested sampling / `dynesty` / `ultranest`, or multi-stage adaptive importance sampling with full empirical covariance). Enforce an explicit diagnostic gate `ESS >= 200` (or `log_z_se <= 0.15` across independent seeds) and verify `< 0.5 nat` seed-to-seed scatter on `TOI-270 d` and `K2-18 b` before re-unblinding.

### FATAL-2: Biased Truncation Normalization `z_trunc` in Estimator B Importance Density
- **Location:** `src/est_smc_tlse.py:267-295`.
- **Bug:**
  ```python
  while len(t_samples) < n_t and n_proposed < n_t * 25:
      batch_n = max(256, (n_t - len(t_samples)) * 3)
      ...
      n_proposed += batch_n
      in_box = np.all((cand >= 0.0) & (cand <= 1.0), axis=1)
      if np.any(in_box):
          t_samples.extend(cand[in_box][: n_t - len(t_samples)])
  z_trunc = max(len(t_samples) / max(n_proposed, 1), 1e-6)
  ```
  1. When `cand[in_box]` exceeds `n_t - len(t_samples)` on the final batch, excess accepted draws are discarded while the entire `batch_n` is added to `n_proposed`. For any true acceptance fraction $> 1/3$, `z_trunc` is artificially capped at $\le 1/3$! Verified numerically: when true acceptance is `1.0000`, `z_trunc = 0.3333`, injecting a **`+1.0986 nat` systematic bias** into `log_q` (and thus `-1.10 nat` bias into `log_z`). Because `D` differs between `full` (18D), `drop_one` (17D), and `tlse_null` (12D), the bias does **not** cancel in Bayes factors $\ln B_{10}$.
  2. In 18D with 6 parameters on prior boundaries (`0` or `1`), acceptance drops to `~1.3%` (verified: `2,585 / 200,000`), exhausting `n_proposed < 25 * n_t` and falling back to noisy/uniform draws.
- **Required Fix:** If importance sampling is retained at all, track `n_accepted_total += int(np.sum(in_box))` separately from `len(t_samples)` (or compute exact analytic per-coordinate truncation / logit-transformed unconstrained sampling), and add a permanent pytest regression test verifying unbiased `log_z` recovery on an analytic high-D multivariate Gaussian in `[0, 1]^D`.

### FATAL-3: Unblinding Proceeded With Both Pre-Unblinding Gates Failing (`ALL_PASS: false`) and Archived Estimator B Numbers Do Not Reproduce
- **Location:** `results/positive_control_wasp39b.json:101-106`, `results/swarm_controls_summary.json:35-40`, `results/unblinded_temperate_results.json`, `STATUS.md:16`.
- **Receipts:**
  1. Both `positive_control_wasp39b.json` (`co2_ge_5sigma_all: false`, `ALL_PASS: false`) and `swarm_controls_summary.json` (`flat_scrambled_far_le_1pct: false` with Est B `7.0%` flat / `3.0%` scrambled; `pure_tlse_far_est_b_le_2pct: false` with Est B `6.67%` pair / `12.0%` CH4; `ALL_PASS: false`) failed the frozen `FREEZE.md` §4 gates prior to unblinding. While `GRIEF.md` §1 candidly discloses these failures, Est B's `7.0% / 6.7%` standalone FAR is a direct symptom of FATAL-1 + FATAL-2, not a benign quirk.
  2. **Reproducibility failure:** Re-running `run_estimator_b(..., n_particles=2000, seed=42)` on the archived `data/raw/*.tbl` files does **not** reproduce `results/unblinded_temperate_results.json` or `results/positive_control_wasp39b.json`:
     - `LHS 1140 b`: saved `log_z_full = 1972.11`, `lnB(atm/TLSE) = -4.75`; rerun `1973.15`, `-10.73`.
     - `TOI-270 d` (HM24): saved `CH4 = 5.111σ (lnB=+11.25)`; rerun `5.92σ (lnB=+15.61)`.
     - `GJ 9827 d`: saved `lnB(atm/TLSE) = -0.17`, `H2O = 3.876σ`; rerun `-2.68`, `3.11σ`.
     - `K2-18 b`: saved `log_z_full = 1457.44`, `CO2 = 3.138σ (lnB=+3.52)`; rerun `1455.29`, `2.096σ (lnB=+1.12)`.
     - `WASP-39 b`: saved `log_z_full = 1423.02`, `CH4 = 1.09σ`; rerun `1421.28`, `0.00σ`.
     (By contrast, Estimator C reproduces **bit-for-bit** (`0.000` diff) and Estimator A reproduces to `0.001–0.006σ` on both `WASP-39 b` and `K2-18 b`. The Est B mismatch is amplified by `ESS = 1–8` extreme sensitivity to tiny platform/BLAS differences in L-BFGS-B `best_u`.)
- **Required Fix:** Fix FATAL-1 & FATAL-2 so Est B passes the `<= 1%` flat/scrambled and `<= 2%` pure-TLSE standalone FAR gates, re-run `run_controls.py` and `run_unblind.py`, and verify exact fresh-clone reproducibility.

---

## MINOR Items (Recommended Fixes & Disclosures)

1. **Swarm Subsampling & Dimensionality Mismatch for Estimator B (`src/run_controls.py:80-94, 291-315`):**
   - Estimator B was only evaluated on `200 / 2,000` injections (`80` clear_diseq) and `350 / 2,500` nulls (`100` flat, `100` scrambled, `150` pure_tlse), using a 4-gas 15D model (`H2O, CH4, CO2, NH3`) **without** `init_u_map` warm-starting and `n_particles=900`, whereas `run_unblind.py` runs a 6-gas 17D–19D model with warm-starting and `n_particles=2000`. Also, the `0.000%` (0/2,500) consensus FAR reported in `STATUS.md` and `GRIEF.md` is not explicitly written as a field in `results/swarm_controls_summary.json` (it follows only because Est A alone had `0 / 2,500`). Add explicit consensus metrics to `swarm_controls_summary.json` and align swarm Est B configuration with `run_unblind.py`.
2. **Unrecorded Amendments to `FREEZE.md`:**
   - `FREEZE.md` §3 lists `offset_k in [-500, +500] ppm`, no jitter in Est B, and no `chi2_red` overdispersion scaling in Est A. Actual code uses `offset_k in [-1500, +1500] ppm` (`est_smc_tlse.py:141-142`) / `[-2000, +2000] ppm` (`est_nls_bic.py:75-76`), `log10_jitter in [-6, -3]` in Est B, and `chi2_red` scaling in Est A. Both Bug #3 fixes are physically well-motivated and disclosed in `ASSUMPTIONS.md`, but should be formally logged as a dated pre-unblinding addendum to `FREEZE.md`.
3. **K2-18 b `CH4` Boundary Rounding Artifact (`src/run_unblind.py:43` vs `results/unblinded_temperate_results.json:1128, 1162`):**
   - `K2-18 b` `CH4` displays `est_a = 4.551σ`, `est_b = 4.155σ`, `est_c = 2.5` (`LOBO min = 1.798σ`) in JSON, yet is classified as `"MODEL-DEPENDENT / WEAK IN MATCHED-FILTER"` because unrounded `est_c` was marginally below `2.5` (e.g., `2.499x`). Log `est_c` to 4 decimals or document the exact threshold comparison.
4. **Radiative Transfer Bin-Averaged Cross-Sections (`src/opacities.py:196-220`):**
   - Synthesizing opacities by arithmetic bin-averaging $\bar{\sigma} = \sum S(T)/\Delta\tilde{\nu}$ at $R=300$ (rather than correlated-$k$ or high-resolution LBL) overestimates chord optical depth in saturated narrow-line cores by Jensen's inequality ($\langle e^{-\tau}\rangle > e^{-\langle\tau\rangle}$), biasing retrieved absolute VMRs downward at low pressure. Additionally, `fwhm_bins` (line 207) uses a fixed reference wavenumber `3333 cm^-1` and bin width `11 cm^-1` across `0.50–5.60 µm`. Disclose both in `ASSUMPTIONS.md`.
5. **Bare `pytest` & Dependency Hygiene:**
   - The repository lacks a `pyproject.toml` or `requirements.txt`, so bare `pytest` fails with `command not found` outside the workspace virtual environment. When run inside the project `.venv`, all **12/12 tests pass in `2.72s`**. Add a minimal `pyproject.toml` / `requirements.txt` pinning `numpy`, `scipy`, and `pytest`.

---

## Verified Strengths (No Action Required)
- **HITRAN2020 Opacities:** Verified all 6 isotopologues (`H2O, CH4, CO2, NH3, CO, SO2`, 769,931 lines) have physically exact band centers (`2.668, 3.313, 4.226, 2.998, 4.608, 3.980 µm`).
- **Forward Model (`forward_model.py`):** Exact Bétrémieux & Swain (2017) / Heng & Kitzmann (2017) chord optical depth with smooth $\gamma_E + \ln x + E_1(x)$ asymptotics, exact Rackham (2018) TLSE formula, and cached vs uncached parity verified to `< 1e-11`.
- **Estimators A & C:** Deterministic, well-calibrated on nulls (`0.000%` Est A, `0.12%` Est C across 2,500 nulls), high clear-disequilibrium recall (`100.0%` Est A, `99.25%` Est C), and bit-for-bit / near-exact reproducible on `WASP-39 b` and temperate targets.
- **No Circularity:** Blinding guard is enforced in code (`test_blinding_guard_blocks_temperate_targets`), and `FREEZE.md` was committed (`246247a`) before raw temperate spectra were downloaded (`819935e`).
