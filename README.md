# Blind Multi-Model Reanalysis of Chemical-Disequilibrium Biosignature Pairs in Temperate JWST Sub-Neptune and Super-Earth Transmission Spectra

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25164112.svg)](https://doi.org/10.5281/zenodo.25164112)

A blind, pre-registered, three-estimator atmospheric retrieval and Transit Light Source Effect (TLSE) reanalysis of public **HST + JWST** transmission spectra of temperate sub-Neptunes and super-Earths (**LHS 1140 b**, **GJ 9827 d**, **K2-18 b**, and **TOI-270 d** across two independent NIRSpec G395H reductions), testing for robust **`CH4 + CO2`** chemical-disequilibrium pairs using official **HITRAN2020** line lists (`769,931` lines across `H2O, CH4, CO2, NH3, CO, SO2`).

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; pipeline implementation, HITRAN2020 opacity synthesis, synthetic control calibration, Adaptive Tempered SMC retrieval, statistical analysis, and independent blind `CLEAN_ROOM` refereeing were performed with AI assistance. All metrics, positive-control recoveries, 3-seed stability checks, and unblinded results are reproduced from public NASA Exoplanet Archive transmission spectra and HITRAN2020 line lists, and locked by **14 permanent pytest regression tests**. Not externally peer-reviewed.
- **Independent Blind Audit:** **`VERDICT: ACCEPT`** in Round 2 ([`REFEREE_R2.md`](REFEREE_R2.md)), after resolving all 3 FATAL and 5 MINOR findings from Round 1 ([`REFEREE_R1.md`](REFEREE_R1.md)).

---

## Headline Results

Three independent atmospheric retrieval & TLSE estimators — **Estimator A** (bounded nonlinear least-squares + BIC/AICc), **Estimator B** (vectorized **Adaptive Tempered SMC** with `ESS = 989–1,000 / 1,000`, `min_ess = 850.0`, and joint Rackham 2018 TLSE marginalization), and **Estimator C** (non-parametric continuum-detrended matched filter with empirical permutation calibration) — were frozen and validated before unblinding:

- **Pre-unblinding 4,500-spectrum synthetic swarm (`2,000` injections + `2,500` nulls, [`results/swarm_controls_summary.json`](results/swarm_controls_summary.json)) — `ALL_PASS: true`:**
  - **Clear `CH4 + CO2` disequilibrium recall:** **`100.0%`** (Est A), **`100.0%`** (Est B), **`99.25%`** (Est C).
  - **Null false-alarm rate (flat / scrambled / pure-TLSE):** **`0.000% / 0.000% / 0.000%`** in Est A, Est B (`0/100, 0/100, 0/150`; pure-TLSE `CH4` FAR = `0.000%`), and 3-estimator consensus (`0.100% / 0.200% / 0.000%` in Est C alone).
- **Real JWST NIRSpec PRISM positive control (`WASP-39 b`, 207 bins, [`results/positive_control_wasp39b.json`](results/positive_control_wasp39b.json)) — `ALL_PASS: true`:**
  - **Est B (`ESS = 1,000 / 1,000`, `min_ess = 850.0`, `logZ_se = 0.076`):** **`CO2 = 12.96σ`** (`lnB = +81.30`), **`H2O = 8.03σ`** (`lnB = +30.05`), `CO = 3.17σ`, `SO2 = 3.17σ`, `CH4 = 0.00σ` (`lnB = -0.78`), `NH3 = 0.00σ` (`lnB = -1.72`), `lnB(atm/TLSE) = +119.32`.
  - **Est A:** `H2O = 14.58σ`, `CO2 = 9.27σ`, `SO2 = 4.87σ`, `CO = 2.88σ`, `CH4 = 1.98σ`, `NH3 = 0.00σ`.
  - **Est C:** `H2O = 4.47σ` (raw `32.36σ`), `CO2 = 3.76σ` (raw `20.52σ`, `p_emp = 0.005`), `CH4 = 0.00σ`.
- **Unblinded temperate JWST sub-Neptunes & super-Earths ([`results/unblinded_temperate_results.json`](results/unblinded_temperate_results.json), 3-seed stability in [`results/smc_3seed_stability.json`](results/smc_3seed_stability.json)):**
  - **`LHS 1140 b`:** No robust molecular detection (`lnB(atm/TLSE) = -1.06`; TLSE / high-$\mu$ `21.4 amu` envelope; `CH4 = 0.74 / 3.04 / 0.30σ`, `CO2 = 0.00 / 3.00 / 0.00σ`, `H2O = 3.40 / 2.37 / 0.68σ`; 3-seed Est B `CH4 = 1.87–2.59σ`, `CO2 = 1.53–2.48σ`).
  - **`GJ 9827 d`:** Strong **`H2O`** detection (**`4.08 / 3.68 / 2.48σ`**) in a high-$\mu$ (`21.2 amu`) envelope (`lnB(atm/TLSE) = +4.16`), with no `CH4` (`0.00 / 0.00 / 0.34σ`) or `CO2` (`0.00 / 0.00 / 0.43σ`).
  - **`K2-18 b`:** Solid **`CH4`** detection (**`4.55 / 4.16 / 2.50σ`**, exact Est C `2.4995σ`; 3-seed Est B `4.13–4.16σ`), **weak `CO2` (`< 3σ` across all 3 estimators: `1.60 / 2.12 / 1.40σ`)**, and `NH3` absent (**`UL95 < -3.95`**; `H2O UL95 < -3.04`) — **no robust `CH4 + CO2` disequilibrium pair** (`lnB(atm/TLSE) = +6.37`).
  - **`TOI-270 d`:** **Reduction-dependent `CH4 + CO2` detection:**
    - In **`Felix25 G395H`** (`lnB(atm/TLSE) = +21.82`), both **`CH4` (`10.40 / 7.10 / 4.77σ`, `LOBO 3.49σ`)** and **`CO2` (`4.34 / 3.68 / 4.27σ`, 3-seed Est B `3.08–3.77σ`, zero verdict flips)** pass all three estimators (`NH3 UL95 < -2.42`), but the converged Bayesian posterior favors a **hot, high-$\mu$ (`13.5 amu`) abiotic sub-Neptune envelope** (retrieved $T \sim 500\text{–}600$ K, $T_{\rm eq} = 383$ K) rather than a liquid-water biosignature.
    - In **`HM24 G395H`** (`lnB(atm/TLSE) = +14.48`), `CH4` remains robust (`11.48 / 6.10 / 4.87σ`), whereas **`CO2` stays below gate (`3.14 / 1.58 / 2.02σ`)**.

---

## Summary Table

| Target | `lnB(atm/TLSE)` | `CH4` (A / B / C) | `CO2` (A / B / C) | `H2O` (A / B / C) | Est B `ESS` | Headline Verdict |
|---|---:|---|---|---|---|---|
| **WASP-39 b** *(control)* | `+119.32` | `1.98 / 0.00 / 0.00σ` | **`9.27 / 12.96 / 3.76σ`** | **`14.58 / 8.03 / 4.47σ`** | `1000 / 1000` | **Positive Control `ALL_PASS`** |
| **LHS 1140 b** | `-1.06` | `0.74 / 3.04 / 0.30σ` | `0.00 / 3.00 / 0.00σ` | `3.40 / 2.37 / 0.68σ` | `992 / 1000` | **No robust molecular detection** |
| **GJ 9827 d** | `+4.16` | `0.00 / 0.00 / 0.34σ` | `0.00 / 0.00 / 0.43σ` | **`4.08 / 3.68 / 2.48σ`** | `1000 / 1000` | **Strong `H2O` (`21.2 amu`), no pair** |
| **K2-18 b** | `+6.37` | **`4.55 / 4.16 / 2.50σ`** | `1.60 / 2.12 / 1.40σ` | `1.66 / 0.00 / 1.44σ` | `989 / 1000` | **Solid `CH4`, weak `CO2` (`< 3σ`), `NH3 UL95 < -3.95`** |
| **TOI-270 d (HM24)** | `+14.48` | **`11.48 / 6.10 / 4.87σ`** | `3.14 / 1.58 / 2.02σ` | `1.90 / 1.10 / 1.58σ` | `997 / 1000` | **Robust `CH4`, `CO2` below gate** |
| **TOI-270 d (Felix25)** | `+21.82` | **`10.40 / 7.10 / 4.77σ`** | **`4.34 / 3.68 / 4.27σ`** | `0.00 / 2.14 / 1.83σ` | `1000 / 1000` | **Reduction-dependent abiotic `CH4+CO2` (`13.5 amu`)** |

---

## Key Disclosed Limitations (see [`GRIEF.md`](GRIEF.md) & [`ASSUMPTIONS.md`](ASSUMPTIONS.md))

1. **Reduction dependence & abiotic origin on `TOI-270 d`:** `CO2` passes all three estimators in `Felix25 G395H` but drops below gate in `HM24 G395H`; even in `Felix25`, the retrieved `13.5 amu` high-temperature envelope points to abiotic thermochemical quenching, not biology.
2. **Remaining 18D–19D SMC Monte Carlo spread:** Across 3 independent seeds `(42, 101, 202)` (`results/smc_3seed_stability.json`), zero headline verdicts flip on any target (`K2-18 b` `logZ_range = 0.185 nats`, `GJ 9827 d` `0.173 nats`, `TOI-270 d HM24` `0.323 nats`), while multi-instrument offset ridges on 18D–19D `LHS 1140 b` and `TOI-270 d (Felix25)` retain a `1.11–1.45 nat` spread.
3. **Planck-only TLSE & arithmetic $R=300$ bin-averaged opacities:** Disclosed with an explicit `6.73σ` cool-spot photospheric `H2O` counterexample (`ASSUMPTIONS.md` §1B) and Jensen's inequality / `5.6 µm` cutoff analysis (`ASSUMPTIONS.md` §7; MIRI LRS `> 5.6 µm` is outside scope).

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                 # Physics derivations, counterexamples & R=300 Jensen disclosure
├── CITATION.cff                   # Machine-readable citation metadata
├── FREEZE.md                      # Pre-unblinding freeze protocol + §6 dated errata
├── GRIEF.md                       # Adversarial referee self-audit & astrophysical caveats
├── LICENSE                        # CC-BY-4.0
├── README.md                      # This file
├── REFEREE_R1.md                  # Independent blind CLEAN_ROOM R1 audit (REVISE)
├── REFEREE_R2.md                  # Independent blind CLEAN_ROOM R2 sign-off (VERDICT: ACCEPT)
├── STATUS.md                      # Exact control, positive-control & unblinded metrics
├── pyproject.toml                 # Package & pytest config (pythonpath = ["src"])
├── data/
│   ├── opacities/                 # Pre-synthesized HITRAN2020 R=300 opacity table (.npz + .json)
│   └── raw/                       # Archived public NASA Exoplanet Archive IPAC spectra (.tbl)
├── results/
│   ├── assumptions_verification.json
│   ├── positive_control_wasp39b.json
│   ├── smc_3seed_stability.json
│   ├── swarm_controls_summary.json
│   └── unblinded_temperate_results.json
├── src/
│   ├── data_io.py                 # IPAC spectrum parser, binning & code-enforced blinding guard
│   ├── est_matched_filter.py      # Estimator C: continuum-detrended matched filter + permutations
│   ├── est_nls_bic.py             # Estimator A: bounded NLS + BIC/AICc
│   ├── est_smc_tlse.py            # Estimator B: vectorized Adaptive Tempered SMC + TLSE
│   ├── forward_model.py           # Semi-analytic radiative transfer, cloud deck & Rackham TLSE
│   ├── opacities.py               # HITRAN2020 line-list synthesizer (769,931 lines, 6 species)
│   ├── run_controls.py            # WASP-39 b positive control & 4,500-spectrum synthetic swarm
│   ├── run_unblind.py             # Temperate-target unblinding runner
│   ├── verify_assumptions.py      # Quantitative verification of ASSUMPTIONS.md
│   └── verify_smc_stability.py    # 3-seed SMC stability audit across all 5 targets
└── tests/
    └── test_regressions.py        # 14 permanent pytest regression tests
```

---

## Quick Reproduction

Requires Python 3.9+, `numpy`, `scipy`, and `pytest`.

```bash
# 1. Run all 14 permanent regression tests (bare pytest works via pyproject.toml)
pytest -v

# 2. Verify WASP-39 b positive control & 4,500-spectrum synthetic swarm
python3 src/run_controls.py

# 3. Reproduce unblinded temperate-target retrievals
python3 src/run_unblind.py

# 4. Reproduce 3-seed SMC stability check
python3 src/verify_smc_stability.py
```

---

## Citation

If you use this code, protocol, or analysis, please cite:

- Pinho, R. (2026). *Blind Multi-Model Reanalysis of Chemical-Disequilibrium Biosignature Pairs in Temperate JWST Sub-Neptune and Super-Earth Transmission Spectra* (Version 1.1.0). Zenodo. https://doi.org/10.5281/zenodo.25164112 (Concept DOI: https://doi.org/10.5281/zenodo.25164111)

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

---

## License

This repository is released under **Creative Commons Attribution 4.0 International (CC BY 4.0)**. See [`LICENSE`](LICENSE).
