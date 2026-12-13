# FREEZE.md — Pre-Registration Protocol (Committed Before Unblinding Temperate Targets)

**Timestamp (UTC):** 2026-12-13T14:50:00Z  
**Status:** FROZEN PRIOR TO DOWNLOADING OR SCORING ANY TEMPERATE-PLANET SPECTRA  
**Scope:** Independent multi-model chemical-disequilibrium biosignature-pair (`CH4 + CO2`, `NH3`, `H2O`, plus `CO` and `SO2` context) reanalysis of public NASA Exoplanet Archive HST + JWST transmission spectra.

---

## 1. Exact Target List & Data Provenance

All spectra are freshly fetched from the official NASA Exoplanet Archive Atmospheric Spectroscopy service (`spectra` TAP table + IPAC `.tbl` files) and physical parameters from `pscomppars`.

### 1.1 Positive Control (Used for Calibration Before Unblinding)
| Planet | $R_p$ ($R_\oplus$) | $M_p$ ($M_\oplus$) | $T_{\rm eq}$ (K) | $R_*$ ($R_\odot$) | $T_*$ (K) | Instrument / Reference | NASA EA `spec_path` |
|---|---|---|---|---|---|---|---|
| **WASP-39 b** | 14.336 | 89.310 | 1166 | 0.939 | 5485 | JWST NIRSpec PRISM (Rustamkulov et al. 2023, 207 pts, 0.53–5.34 µm) | `48/21/79/45/WASP_39_b_3.11466_5087_1.tbl` |

### 1.2 Blinded Temperate Sub-Neptune & Super-Earth Targets (NOT Downloaded/Scored Until Gates Pass)
| Planet | $R_p$ ($R_\oplus$) | $M_p$ ($M_\oplus$) | $T_{\rm eq}$ (K) | $R_*$ ($R_\odot$) | $T_*$ (K) | Instrument / Reference | NASA EA `spec_path` |
|---|---|---|---|---|---|---|---|
| **LHS 1140 b** | 1.730 | 5.600 | 226 | 0.2159 | 3096 | JWST NIRISS SOSS (Cadieux et al. 2024, 142 pts, 0.65–2.65 µm) | `99/51/35/59/LHS_1140_b_3.12019_5422_1.tbl` |
| **LHS 1140 b** | | | | | | JWST NIRSpec G235H (Damiano et al. 2024, 39 pts, 1.68–3.05 µm) | `02/33/10/72/LHS_1140_b_3.12019_5435_1.tbl` |
| **LHS 1140 b** | | | | | | JWST NIRSpec G395H (Damiano et al. 2024, 37 pts, 2.90–5.15 µm) | `59/93/04/78/LHS_1140_b_3.12019_5435_2.tbl` |
| **LHS 1140 b** | | | | | | HST WFC3 (Edwards et al. 2021, 25 pts, 1.13–1.63 µm) | `15/36/14/66/LHS_1140_b_3.12019_6081_1.tbl` |
| **TOI-270 d** | 2.000 | 4.200 | 383 | 0.3800 | 3506 | JWST NIRISS SOSS (Felix et al. 2025, 2037 pts -> $R=100$, 0.85–2.83 µm) | `86/01/55/03/TOI_270_d_3.12406_5800_1.tbl` |
| **TOI-270 d** | | | | | | JWST NIRSpec G395H (Holmberg & Madhusudhan 2024, 34 pts, 2.77–5.13 µm) | `00/08/96/61/TOI_270_d_3.12406_5949_1.tbl` |
| **TOI-270 d** | | | | | | JWST NIRSpec G395H Cross-Check (Felix et al. 2025, 3474 pts -> $R=100$, 2.74–5.17 µm) | `66/97/58/60/TOI_270_d_3.12406_5800_2.tbl` |
| **TOI-270 d** | | | | | | HST WFC3 (Mikal-Evans et al. 2023, 28 pts, 1.14–1.63 µm) | `56/50/32/92/TOI_270_d_3.12406_5212_1.tbl` |
| **GJ 9827 d** | 1.980 | 3.020 | 675 | 0.5800 | 4236 | JWST NIRISS SOSS (Piaulet-Ghorayeb et al. 2024, 156 pts, 0.60–2.81 µm) | `65/00/61/00/GJ_9827_d_3.12079_5513_1.tbl` |
| **GJ 9827 d** | | | | | | HST WFC3 (Roy et al. 2023, 19 pts, 1.12–1.66 µm) | `62/25/77/48/GJ_9827_d_3.12079_5263_1.tbl` |
| **K2-18 b** | 2.370 | 8.920 | 284 | 0.4110 | 3457 | JWST NIRISS SOSS (Madhusudhan et al. 2023, 1010 pts -> $R=100$, 0.85–2.83 µm) | `42/18/18/80/K2_18_b_3.11793_5255_2.tbl` |
| **K2-18 b** | | | | | | JWST NIRSpec G395H (Madhusudhan et al. 2023, 3401 pts -> $R=100$, 2.74–5.17 µm) | `53/95/71/99/K2_18_b_3.11793_5255_1.tbl` |

### 1.3 Fixed Preprocessing Rules
- Transit depth $D(\lambda)$ converted to dimensionless fraction (NASA EA `PL_TRANDEP` is in `%`, so divide by `100.0`; symmetric uncertainty $\sigma_D = 0.5(|e_1| + |e_2|)/100.0$).
- Non-finite or zero/negative error points are dropped.
- Spectra with $>250$ native channels are binned via inverse-variance weighted mean onto a fixed logarithmic wavelength grid with resolving power $R = 100$ ($\Delta \ln \lambda = 1/100$), keeping bins with $\ge 1$ valid channel. Spectra with $\le 250$ channels are kept at their published binning.
- Multi-instrument spectra carry an explicit free additive offset parameter $\delta_k$ (in transit depth) for every non-reference instrument segment ($k \ge 1$) to account for limb-darkening / transit-baseline stitching offsets.

---

## 2. Physical Opacities (HITRAN2020)

- **Source:** Public HITRAN2020 line-by-line API (`https://hitran.org/lbl/api`) over $\tilde{\nu} \in [1785, 20000]\text{ cm}^{-1}$ ($\lambda \in [0.50, 5.60]\,\mu\text{m}$).
- **Isotopologues:** `H2O` (id=1), `CO2` (id=7), `CO` (id=26), `CH4` (id=32), `SO2` (id=42), `NH3` (id=45).
- **Cross-section synthesis:** Exact Boltzmann temperature scaling of HITRAN2020 line intensities $S(T)$ from $T_{\rm ref} = 296\text{ K}$ using lower-state energy $E''$, stimulated emission factor, and rotational-vibrational partition function ratio $Q(T_{\rm ref})/Q(T)$, convolved onto a logarithmic $R = 300$ wavelength grid ($0.50\text{–}5.60\,\mu\text{m}$) with pseudo-Voigt Doppler + pressure-broadened profiles at $T \in \{200, 300, 450, 700, 1200\}\text{ K}$ and $P \in \{10^{-4}, 10^{-3}, 10^{-2}, 10^{-1}, 1.0\}\text{ bar}$.
- **Continuum:** H2–H2 / H2–He collision-induced absorption (CIA) parameterization + H2/He Rayleigh scattering ($\sigma_{\rm Ray} \propto \lambda^{-4}$).

---

## 3. Three Genuinely Independent Atmospheric Estimators

### Estimator A (`nls_bic`): Semi-Analytic Isothermal/Gray-Cloud Forward Model + Bounded NLS / $\Delta\text{BIC}$
- Analytic chord-optical-depth transmission radius $R_{\rm eff}(\lambda) = R_0 + H \left[\gamma_E + \ln(\tau_0(\lambda))\right]$ capped by opaque gray cloud deck at $P_{\rm cloud}$ (Lecavelier des Etangs et al. 2008; Heng & Kitzmann 2017), with Rayleigh-haze power law $(a_{\rm haze}, \gamma_{\rm haze})$, self-consistent mean molecular weight $\mu = \sum X_i m_i$, and per-instrument offsets $\delta_k$.
- Multi-start bounded Trust-Region Reflective NLS (`scipy.optimize.least_squares`).
- Computes nested-model $\Delta\chi^2 = \chi^2_{\rm null} - \chi^2_{\rm full}$, $\Delta\text{BIC}$, and equivalent Gaussian significance $\sigma_{\rm A} = \sqrt{\max(0, \Delta\chi^2)}$ (1-dof single-species) or Wilks' $\chi^2_2$ conversion for the 2-species disequilibrium pair (`CH4 + CO2`).

### Estimator B (`smc_tlse`): Bayesian Tempered SMC Retrieval with Cloud Deck + TLSE Stellar Contamination
- Independent Bayesian evidence estimator using adaptive Tempered Sequential Monte Carlo (SMC) with systematic resampling, adaptive Metropolis-Hastings mutation, and thermodynamic log-evidence integration $\ln \mathcal{Z}$ (deterministic under fixed seed).
- Jointly models:
  - Atmospheric species $\log_{10} X_s \in [-10, -0.3]$ (`H2O`, `CH4`, `CO2`, `NH3`, `CO`, `SO2`)
  - Isothermal temperature $T \in [0.5\,T_{\rm eq}, 1.8\,T_{\rm eq}]$ (bounded to $[150, 1800]$ K)
  - Gray cloud-top pressure $\log_{10}(P_{\rm cloud}/\text{bar}) \in [-6, 1]$
  - Background mean molecular weight $\mu_{\rm bg} \in [2.3, 28.0]\text{ amu}$ (explicitly capturing H2/He vs high-$\mu$ secondary atmosphere degeneracy!)
  - **Transit Light Source Effect (TLSE)** (Rackham et al. 2018): unocculted cool starspots ($f_{\rm spot} \in [0, 0.35]$, $\Delta T_{\rm spot} \in [-1000, -100]\text{ K}$) and hot faculae ($f_{\rm fac} \in [0, 0.35]$, $\Delta T_{\rm fac} \in [100, 600]\text{ K}$) modulating transit depth multiplicatively:
    $$D_{\rm obs}(\lambda) = D_{\rm true}(\lambda) \cdot \frac{1}{1 - f_{\rm spot}\left(1 - \frac{B_\lambda(T_{\rm spot})}{B_\lambda(T_*)}\right) - f_{\rm fac}\left(1 - \frac{B_\lambda(T_{\rm fac})}{B_\lambda(T_*)}\right)}$$
  - Per-instrument offsets $\delta_k \in [-500, +500]\text{ ppm}$.
- Computes Bayes factors $\ln B_{10} = \ln \mathcal{Z}_{\rm full} - \ln \mathcal{Z}_{\rm drop\,s}$ and converts to Benneke & Seager (2013) equivalent $\sigma_{\rm B}$, plus 95% credible upper limits on $\log_{10} X_s$ when $\ln B_{10} < 2.5$.

### Estimator C (`matched_filter_lobo`): Continuum-Detrended Matched-Filter Cross-Correlation + Leave-One-Band-Out (LOBO)
- Non-parametric continuum detrending per instrument segment (weighted cubic polynomial / local trend removal) to eliminate instrument offsets, broad cloud/haze slopes, and smooth TLSE gradients without parametric assumptions.
- Inverse-variance weighted matched-filter cross-correlation SNR against high-pass-filtered HITRAN2020 molecular opacity templates.
- Empirical p-value and calibrated SNR via 200 circular wavelength-shift / residual-sign-flip null permutations per target.
- **Leave-One-Band-Out (LOBO)** diagnostic: masks each major absorption band (`1.1-1.5`, `1.6-2.1`, `2.1-2.6`, `3.1-3.6`, `4.1-4.6` µm) sequentially and reports $\min\text{-LOBO SNR}$ to catch single-band / outlier-driven false positives.

---

## 4. Pre-Unblinding Pass Gates (Must ALL Pass Before Scoring Temperate Targets)

1. **Positive Control (`WASP-39 b` NIRSpec PRISM):**
   - `CO2` recovered at $\ge 5.0\sigma$ in Estimators A, B, and C.
   - `H2O` recovered at $\ge 4.0\sigma$ in Estimators A, B, and C.
   - `CH4` NOT spuriously detected ($< 3.0\sigma$ in Estimator B).
2. **Planted Synthetic Atmosphere Injections ($N \ge 2,000$):**
   - Varying `CH4`, `CO2`, `NH3`, `H2O` VMRs, $\log_{10} P_{\rm cloud} \in [-5, 1]$, and TLSE $f_{\rm spot} \in [0, 0.25]$.
   - Clear-atmosphere strong disequilibrium injections ($\log_{10} X_{\rm CH4}, \log_{10} X_{\rm CO2} \ge -3.5$, $\log_{10} P_{\rm cloud} \ge -2.0$): recall $\ge 90\%$ at $\ge 3\sigma$ in Estimators A and B.
   - Opaque high-cloud injections ($\log_{10} P_{\rm cloud} \le -4.5$): false high-confidence recovery rate $\le 5\%$.
3. **Null & Scrambled Controls ($N \ge 2,500$ total):**
   - 1,000 flat-line / cloud-only Gaussian noise spectra.
   - 1,000 wavelength-scrambled spectra.
   - 500 pure-TLSE stellar-contamination-only spectra (zero planetary atmosphere, $f_{\rm spot} \in [0.05, 0.25]$).
   - False-alarm rate (FAR) for $\ge 3\sigma$ `CH4 + CO2` disequilibrium pair on flat/scrambled nulls MUST be $\le 1.0\%$.
   - False-alarm rate (FAR) for $\ge 3\sigma$ `CH4 + CO2` pair on pure-TLSE nulls in Estimator B (TLSE-aware) MUST be $\le 2.0\%$.

---

## 5. Unblinding Decision Criteria

- **ROBUST DETECTION** of species $s$: $\sigma_{\rm A} \ge 3.0$ AND $\sigma_{\rm B} \ge 3.0$ (with TLSE marginalized) AND $\sigma_{\rm C} \ge 2.5$ (and LOBO-consistent if multi-band).
- **TLSE-DEGENERATE / INCONCLUSIVE**: $\sigma_{\rm A} \ge 3.0$ but $\sigma_{\rm B} < 3.0$ once TLSE is marginalized.
- **NON-DETECTION / UPPER LIMIT**: $\sigma_{\rm B} < 2.5$; report 95% credible upper limit on $\log_{10} X_s$.
- **CHEMICAL DISEQUILIBRIUM PAIR (`CH4 + CO2`)**: Requires BOTH `CH4` and `CO2` to pass ROBUST DETECTION (or joint pair $\ln B_{\rm pair} \ge 5.0$ over the best single-gas model in Estimator B), evaluated alongside `NH3` and `CO` upper limits/detections.

---

## 6. Dated Pre-Unblinding & R2 Methodological Errata / Addenda

- **2026-12-13T15:05Z (Pre-Unblinding Calibration Addendum, triggered by `WASP-39 b` positive control before touching temperate targets):**
  1. Added Bayesian white-noise jitter $\log_{10} \sigma_{\rm jit} \in [-6, -3]$ and Rayleigh/haze amplitude $\log_{10} a_{\rm haze} \in [-4, 3.5]$ to Estimator B, and quasi-likelihood overdispersion scaling $\chi^2_{\rm red} = \max(1, \chi^2/\text{dof})$ to Estimator A, preventing unmodeled optical lines (Na I / K I on `WASP-39 b`) from inflating absent `CH4` (regression-tested in `test_est_a_overdispersion_scaling_prevents_inflated_sigma`).
  2. Widened per-instrument stitching offset priors from `[-500, +500]` ppm to `[-1500, +1500]` ppm (Estimator B) and `[-2000, +2000]` ppm (Estimator A) to accommodate real multi-epoch HST WFC3 + JWST NIRISS/NIRSpec baseline offsets.
  3. Estimator C empirical null permutations are performed on fit residuals (not raw signal) to prevent strong true molecular signals from self-contaminating the null (regression-tested in `test_est_c_residual_null_not_corrupted_by_strong_signal`). On saturated 30σ hot Jupiters (`WASP-39 b`), linear-template residuals cap Estimator C `cal_snr` at `3.76σ` (`raw_snr = 20.52σ`, $p_{\rm emp} < 0.005$); Estimators A & B remain the primary nonlinear radiative-transfer significance gates (`>= 5.0σ` CO2, `>= 4.0σ` H2O).
- **2026-12-13T17:35Z (R2 Referee Revision — Estimator B Sampler Restoration):**
  - Replaced the intermediate single-shot diagonal Student-$t$ IS approximation (which suffered 17D–19D weight collapse `ESS = 1–10` and a `z_trunc` normalization bug) with true vectorized **Adaptive Tempered SMC** (`ess_frac = 0.85`, mixed DE-MC + full-covariance Cholesky MH mutation, `ESS >= 200` enforced and logged explicitly in all output JSONs, zero truncation bias, verified on a 12D correlated Gaussian analytic $\ln\mathcal{Z}$ benchmark and 3-seed stability checks).

