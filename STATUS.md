# STATUS.md — Blind Exoplanet Chemical-Disequilibrium Lane (R2 Converged Tempered SMC)

- **2026-12-13T14:50Z**: Initialized clean-room git repo and committed `FREEZE.md` (`246247a`) BEFORE downloading or scoring any temperate-planet spectra.
- **2026-12-13T15:00Z**: Synthesized `opacities_hitran2020_R300.npz` (`sha256: 8ce6e27aae85ed9e6200775785e79ce38d4040b466a48c96c451e86d1b1fceb4`) from 769,931 official HITRAN2020 lines (`H2O, CH4, CO2, NH3, CO, SO2`).
- **2026-12-13T17:32Z–18:47Z (R2 Referee Revision — All 3 FATAL + 5 MINOR Items Resolved):**
  - Replaced single-shot diagonal IS in `src/est_smc_tlse.py` with true vectorized **Adaptive Tempered SMC** (`DatasetOpacityCache.forward_depth_batch`, mixed DE-MC + full-covariance Cholesky MH mutation, stratified Latin Hypercube init at $\beta=0$, zero truncation normalization).
  - Added `pyproject.toml`, `FREEZE.md` §6 dated errata, `ASSUMPTIONS.md` §7 ($R=300$ Jensen's inequality), 4-decimal `est_c` logging, explicit `ess`/`min_ess` logging, and 2 new permanent pytest regressions (`14/14 PASSED` in 9.80s, including unbiased 12D correlated Gaussian $\ln\mathcal{Z}$ benchmark).
  - **Positive Control (`WASP-39 b` NIRSpec PRISM, 207 bins) — `ALL_PASS: true`**:
    - Est A: `H2O=14.58σ, CO2=9.27σ, SO2=4.87σ, CO=2.88σ, CH4=1.98σ, NH3=0.00σ`.
    - Est B (`ESS=1000.0/1000, minESS=850.0, logZ_se=0.076`): `CO2=12.96σ (lnB=+81.30), H2O=8.03σ (lnB=+30.05), CO=3.17σ, SO2=3.17σ, CH4=0.00σ (lnB=-0.78), NH3=0.00σ (lnB=-1.72), lnB(atm/TLSE)=+119.32`.
    - Est C: `H2O=4.47σ (raw 32.36σ), CO2=3.76σ (raw 20.52σ, p_emp=0.005), CH4=0.00σ`.
  - **4,500-Spectrum Swarm (`2,000` injections + `2,500` nulls) — `ALL_PASS: true`**:
    - Clear `CH4+CO2` recall: Est A = `100.0%`, Est B = `100.0%`, Est C = `99.25%`.
    - Flat / Scrambled / Pure-TLSE pair FAR: Est A = `0.000% / 0.000% / 0.000%`, Est B = **`0.000% / 0.000% / 0.000%`** (`0/100, 0/100, 0/150`; pure-TLSE CH4 FAR = `0.000%`), Est C = `0.100% / 0.200% / 0.000%`, Consensus = **`0.000% / 0.000% / 0.000%`**.
  - **R2 Re-Unblinding (`results/unblinded_temperate_results.json`, `ESS = 989–1000 / 1,000`, `minESS = 850.0`, 100% strictly monotone physical quantiles) & 3-Seed Stability (`results/smc_3seed_stability.json`)**:
    - `LHS 1140 b`: `lnB(atm/TLSE) = -1.055`, `CH4(A/B/C) = 0.74/3.04/0.30` (3-seed B: `1.87–2.59σ`), `CO2 = 0.00/3.00/0.00` (3-seed B: `1.53–2.48σ`), `H2O = 3.40/2.37/0.68` -> **NO ROBUST DETECTION (TLSE / high-$\mu$ `21.4 amu`)**.
    - `TOI-270 d` (HM24 G395H): `lnB(atm/TLSE) = +14.48`, `CH4 = 11.48/6.10/4.87σ` (3-seed B: `5.98–6.01σ`), `CO2 = 3.14/1.58/2.02σ` (3-seed B: `0.00–1.91σ`, `logZ_range = 0.323 nats`) -> **ROBUST `CH4`, NO ROBUST `CO2` PAIR**.
    - **`TOI-270 d (Felix25 G395H)`**: `lnB(atm/TLSE) = +21.82`, **`CH4 = 10.40/7.10/4.77σ`** (`LOBO 3.49σ`, 3-seed B: `6.79–7.09σ`), **`CO2 = 4.34/3.68/4.27σ`** (3-seed B: **`3.08–3.77σ`**, zero verdict flip!), `NH3` absent (`UL95 < -2.42`) -> **ROBUST `CH4+CO2` DISEQUILIBRIUM PAIR (reduction-dependent vs HM24; hot high-$\mu$ `13.5 amu` abiotic sub-Neptune envelope)**.
    - `GJ 9827 d`: `lnB(atm/TLSE) = +4.16`, `H2O = 4.08/3.68/2.48σ` (high-$\mu$ `21.2 amu`), `CH4 = 0.00/0.00/0.34σ`, `CO2 = 0.00/0.00/0.43σ` (`logZ_range = 0.173 nats`) -> **Strong `H2O` candidate, no `CH4+CO2`**.
    - `K2-18 b`: `lnB(atm/TLSE) = +6.37`, `CH4 = 4.55/4.16/2.4995σ` (3-seed B: `4.13–4.16σ`, `logZ_range = 0.185 nats`), `CO2 = 1.60/2.12/1.397σ` (3-seed B: `2.25–2.30σ`), `NH3 = 0.00/0.00/0.00σ` (`UL95 < -3.95`), `H2O = 1.66/0.00/1.44σ` (`UL95 < -3.04`) -> **Solid `CH4`, weak `CO2` (<3σ in ALL 3 estimators), NO ROBUST `CH4+CO2` PAIR**.
