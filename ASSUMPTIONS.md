# ASSUMPTIONS.md — Implicit Assumptions, Mathematical Proofs & Concrete Counterexamples

Every implicit assumption in our 3-estimator chemical-disequilibrium pipeline is listed below with either an explicit mathematical/numerical proof or a concrete executable counterexample (reproducible via `src/verify_assumptions.py`, outputs saved in `results/assumptions_verification.json`).

---

## Assumption 1: Transit Light Source Effect (TLSE) Stellar Heterogeneity Model
- **Implicit Assumption:** Unocculted starspots and faculae on M-dwarf host stars ($T_* \in [3096, 4236]$ K) can be marginalized as a smooth multiplicative blackbody contrast ratio (Rackham et al. 2018):
  $$\epsilon_{\rm het}(\lambda) = \left[1 - f_{\rm spot}\left(1 - \frac{B_\lambda(T_{\rm spot})}{B_\lambda(T_*)}\right) - f_{\rm fac}\left(1 - \frac{B_\lambda(T_{\rm fac})}{B_\lambda(T_*)}\right)\right]^{-1}$$
- **Part A — Proof (Smooth Continuum TLSE):** For pure Planck starspot contamination ($f_{\rm spot}=0.22$, $\Delta T_{\rm spot}=-550$ K, zero planetary atmosphere, 40 ppm noise across 0.85–5.15 µm), Estimator B decisively favors pure TLSE over an atmosphere ($\ln B_{\rm atm/TLSE} = -8.53$), and Estimators A (Rayleigh/haze slope) and C (continuum-detrended) remain $< 1.28\sigma$ on all molecules (`H2O: 0.59σ/1.28σ`, `CH4: 0.00σ/0.00σ`, `CO2: 0.74σ/0.60σ`).
- **Part B — Concrete Counterexample (Cool-Spot Photospheric H2O Bands):** Real M-dwarf starspots ($T_{\rm spot} \lesssim 2800$ K) are cool enough to form **stellar photospheric H2O** (not captured by a Planck blackbody). Injecting a 150 ppm cool-spot H2O molecular imprint onto an airless planet causes Planck-only Estimator B to fabricate a **`6.73σ` spurious planetary H2O detection**!
- **Impact on Unblinding:** Any `H2O` detection on an M-dwarf planet (`LHS 1140 b`, `TOI-270 d`, `GJ 9827 d`, `K2-18 b`) cannot be separated from cool-spot photospheric H2O by Planck-only TLSE alone. By contrast, `CH4` (3.3 µm) and `CO2` (4.3 µm) do NOT form in 2500–3500 K M-dwarf starspots, so the `CH4 + CO2` disequilibrium pair is immune to photospheric H2O mimicry.

---

## Assumption 2: Cloud-Top Pressure ($P_{\rm cloud}$) vs Mean Molecular Weight ($\mu$) Degeneracy
- **Implicit Assumption:** Transmission band amplitude scales with atmospheric scale height $H = k_B T / (\mu m_u g)$ and optical-depth contrast above the gray cloud deck $P_{\rm cloud}$.
- **Mathematical Proof & Counterexample:** In the exact isothermal-with-cloud formula $R_{\rm eff}(\lambda) = R_{\rm cloud} + H[\gamma_E + \ln \tau_{\rm cloud}(\lambda) + E_1(\tau_{\rm cloud}(\lambda))]$, raising $\mu$ from $2.3 \to 18.0$ amu shrinks $H$ by $7.83\times$, which is nearly degenerate with raising a gray cloud deck or boosting background absorber abundance to suppress $H$.
- **Executable Counterexample (`verify_assumptions.py`):** A clear high-$\mu$ secondary atmosphere ($\mu_{\rm bg} = 18.0$ amu, $P_{\rm cloud} = 1.0$ bar, $\log_{10} X_{\rm H2O} = -1.0$, $\log_{10} X_{\rm CO2} = -3.0$; total peak-to-trough amplitude $75.8$ ppm) is fit by an H2-background ($\mu_{\rm bg}=2.3$) model with **$\chi^2 = 0.89$ across 140 bins at 40 ppm noise** — statistically indistinguishable! The H2-background model compensates by driving $\log_{10} X_{\rm H2O} \to -0.315$ ($48\%$ H2O to raise self-consistent $\mu$) and shifting $\log_{10} X_{\rm CO2}$ by **`+0.65 dex`** ($-3.00 \to -2.35$).
- **Mitigation:** Estimator B explicitly marginalizes over $\mu_{\rm bg} \in [2.3, 28.0]$ amu, and we treat absolute VMRs as uncertain by $\ge 0.65$ dex whenever $\mu_{\rm bg}$ and $P_{\rm cloud}$ are not independently broken by H2–H2 CIA or Rayleigh wings.

---

## Assumption 3: Multi-Instrument Stitching Offsets ($\delta_k$)
- **Implicit Assumption:** Combining HST WFC3, JWST NIRISS SOSS, and JWST NIRSpec G235H/G395H spectra across different epochs/pipelines introduces unknown additive transit-depth offsets $\delta_k$ (typically 20–150 ppm) due to limb-darkening, stellar baseline variability, and reduction differences.
- **Concrete Counterexample (`verify_assumptions.py`):** On a completely flat, airless planet with a $+120$ ppm stitching jump between NIRISS (0.85–2.78 µm) and NIRSpec (2.82–5.15 µm), omitting $\delta_1$ causes Estimator A to fabricate a **`2.27σ` spurious `CH4` signal** (trying to fit the 2.8 µm step with CH4's 3.3 µm band). Including free $\delta_1$ recovers $+139.3$ ppm and collapses all molecular significances to **`0.00–0.06σ`**.
- **Mitigation:** Every non-reference segment carries a free offset $\delta_k$ in Estimators A and B, and Estimator C detrends each segment independently (regression-tested in `test_detrend_invariance_to_offset_and_slope`).

---

## Assumption 4: 1D Isothermal Terminator & HITRAN2020 Partition-Function Scaling
- **Implicit Assumption:** The limb is modeled as a 1D isothermal atmosphere at $T$ with HITRAN2020 line strengths scaled via $Q(T)/Q(T_{\rm ref}) \approx (T/T_{\rm ref})^{d/2}$ ($d=2$ linear, $d=3$ nonlinear).
- **Numerical Bound (`verify_assumptions.py`):** A 2-temperature inhomogeneous terminator (50% at 250 K + 50% at 400 K; $\log_{10} X_{\rm H2O} = -3.0$, $\log_{10} X_{\rm CH4} = -3.0$, $\log_{10} X_{\rm CO2} = -3.5$) is fit by a 1D isothermal model with **$\chi^2 = 0.796$** across 140 bins at 40 ppm noise, retrieving $T_{\rm iso} = 339.3$ K (biased warm because the hotter limb has larger $H \propto T$) and a uniform **`+0.56 dex` upward shift** in all three VMRs (`H2O: -2.441`, `CH4: -2.430`, `CO2: -2.930`) — while preserving relative abundance ratios (`CH4/CO2`) to **`< 0.01 dex`**.
- **Consequence:** Detection significances and abundance ratios are robust to moderate terminator temperature gradients, but absolute VMRs carry $\sim 0.5$ dex systematic uncertainty.

---

## Assumption 5: Linear Matched-Filter Approximation Breakdown at High SNR (Estimator C)
- **Implicit Assumption:** Estimator C approximates transmission depth variations as a linear combination of continuum-detrended log-opacity templates $\sum_s \alpha_s \ln \sigma_s(\lambda)$.
- **Concrete Counterexample (Positive Control `WASP-39 b` & `test_est_c_residual_null_not_corrupted_by_strong_signal`):** Because the true radiative-transfer equation is nonlinear ($\ln(\sum_s X_s \sigma_s) \neq \sum_s \alpha_s \ln \sigma_s$), on a 30σ hot Jupiter (`WASP-39 b` PRISM) the linear fit leaves correlated nonlinear saturation residuals. When calibrated by circular-shift permutations of fit residuals, `CO2` drops from `raw_snr = 20.52σ` to `cal_snr = 3.76σ` ($p_{\rm emp} < 0.005$, 0/200 permutations exceeded) and `H2O` drops from `32.36σ` to `4.47σ` ($p_{\rm emp} < 0.005$). In the 1–5σ temperate sub-Neptune regime, band saturation is weaker and linear templates remain well-calibrated.

---

## Assumption 6: Gaussian Independent-Bin Noise & Excess Variance (Overdispersion)
- **Implicit Assumption:** Published error bars $\sigma_i$ are Gaussian and independent across bins.
- **Concrete Counterexample (`WASP-39 b` & `test_est_a_overdispersion_scaling_prevents_inflated_sigma`):** When unmodeled physics (e.g. optical Na I / K I doublets on `WASP-39 b`) or underestimated error bars produce $\chi^2_{\rm red} > 1$ ($\chi^2_{\rm red} = 5.28$ on `WASP-39 b` PRISM), unscaled Gaussian likelihoods inflate absent molecules (`CH4` jumped to `4.55σ` in unscaled Est A and `8.40σ` in no-jitter Est B!).
- **Mitigation:** Adding a Bayesian excess-noise jitter term $\log_{10} \sigma_{\rm jit} \in [-6, -3]$ in Estimator B and quasi-likelihood overdispersion scaling $\chi^2_{\rm red} = \max(1, \chi^2/\text{dof})$ in Estimator A collapsed the spurious `WASP-39 b` `CH4` signal to **`1.98σ` (Est A)** and **`0.00σ` (Est B)** while preserving `CO2` and `H2O` at high significance.

---

## Assumption 7: Arithmetic $R = 300$ Bin-Averaged Opacities & Fixed Reference Wavenumber Broadening
- **Implicit Assumption (`src/opacities.py`):** Molecular cross-sections are synthesized by arithmetic bin-averaging $\bar{\sigma}_b = \frac{1}{\Delta \tilde{\nu}_b} \sum_{l \in b} S_l(T)$ onto a constant-$R = 300$ log-wavelength grid and convolving with a pseudo-Voigt wing kernel whose bin width is evaluated at a fixed reference wavenumber $\tilde{\nu}_{\rm ref} = 3333\text{ cm}^{-1}$ ($\Delta\tilde{\nu}_{\rm ref} = 11\text{ cm}^{-1}$).
- **Mathematical Proof of Direction of Bias (Jensen's Inequality):** Because $f(\tau) = e^{-\tau}$ is strictly convex in optical depth $\tau$, the true band-averaged transmittance satisfies $\langle e^{-\tau(\tilde{\nu})} \rangle > e^{-\langle \tau(\tilde{\nu}) \rangle}$ whenever narrow line cores are optically thick ($\tau \gg 1$) inside a bin while inter-line gaps are transparent. Arithmetic bin-averaging therefore **overestimates** effective opacity at low pressures ($P \lesssim 10^{-3}$ bar) compared to correlated-$k$ or high-resolution line-by-line ($R \ge 10^4$) radiative transfer, biasing retrieved absolute VMRs downward (typically by $\sim 0.3\text{–}0.8$ dex at low pressure). Similarly, evaluating the Voigt kernel at fixed $3333\text{ cm}^{-1}$ slightly under-broadens wings at $5\,\mu\text{m}$ and over-broadens at $1\,\mu\text{m}$ relative to $\Delta\tilde{\nu} \propto \tilde{\nu}$.
- **Impact:** Band-center locations (verified against HITRAN2020 peaks for all 6 molecules) and relative detection significances remain robust, while absolute retrieved VMRs and 95% upper limits carry a $\sim 0.5\text{–}0.8$ dex systematic opacity-sampling uncertainty (in addition to the cloud/$\mu$ and isothermal uncertainties in Assumptions 2 & 4).

