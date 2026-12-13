"""Physical semi-analytic transmission spectrum forward model + Rackham (2018) TLSE.

Implements the exact isothermal hydrostatic chord-optical-depth transmission formula
with an opaque gray cloud deck (Bétrémieux & Swain 2017; Heng & Kitzmann 2017),
self-consistent mean molecular weight, Rayleigh/haze scattering, per-instrument
stitching offsets, and Rackham et al. (2018) unocculted starspot/facula TLSE.
"""

from __future__ import annotations

from typing import Dict, Optional

import numpy as np
from scipy.special import exp1

from data_io import PlanetParams
from opacities import HITRAN_SPECIES, SPECIES_ORDER, OpacityTable

K_B_CGS = 1.380649e-16      # erg / K
AMU_G = 1.6605390666e-24    # g
H_PLANCK_CGS = 6.62607015e-27
C_LIGHT_CGS = 2.99792458e10
GAMMA_EULER = 0.5772156649015329
P_REF_BAR = 0.01            # 10 mbar reference pressure


def planck_lambda(wl_um: np.ndarray, temp_k: float) -> np.ndarray:
    """Blackbody spectral radiance B_lambda(T) up to an overall constant (cancels in ratios)."""
    wl_cm = np.asarray(wl_um, dtype=np.float64) * 1e-4
    x = (H_PLANCK_CGS * C_LIGHT_CGS) / (wl_cm * K_B_CGS * max(temp_k, 100.0))
    x = np.clip(x, 1e-6, 700.0)
    return (wl_cm ** -5) / np.expm1(x)


def tlse_factor(
    wl_um: np.ndarray,
    t_star_k: float,
    f_spot: float = 0.0,
    dt_spot_k: float = -400.0,
    f_fac: float = 0.0,
    dt_fac_k: float = 200.0,
) -> np.ndarray:
    """Rackham et al. (2018) multiplicative Transit Light Source Effect contamination factor."""
    if f_spot <= 0.0 and f_fac <= 0.0:
        return np.ones_like(wl_um, dtype=np.float64)
    b_phot = planck_lambda(wl_um, t_star_k)
    denom = np.ones_like(wl_um, dtype=np.float64)
    if f_spot > 0.0:
        t_spot = max(1500.0, t_star_k + dt_spot_k)
        denom -= f_spot * (1.0 - planck_lambda(wl_um, t_spot) / b_phot)
    if f_fac > 0.0:
        t_fac = min(8000.0, t_star_k + dt_fac_k)
        denom -= f_fac * (1.0 - planck_lambda(wl_um, t_fac) / b_phot)
    return 1.0 / np.maximum(denom, 0.25)


def _exact_cloud_height_factor(tau_cloud: np.ndarray) -> np.ndarray:
    """Compute g(x) = gamma_E + ln(x) + E_1(x) smoothly and stably for all x >= 0."""
    x = np.maximum(tau_cloud, 0.0)
    out = np.empty_like(x, dtype=np.float64)
    small = x < 1e-6
    large = x > 50.0
    mid = (~small) & (~large)
    if np.any(small):
        xs = x[small]
        out[small] = xs - 0.25 * xs * xs
    if np.any(large):
        out[large] = GAMMA_EULER + np.log(x[large])
    if np.any(mid):
        xm = x[mid]
        out[mid] = GAMMA_EULER + np.log(xm) + exp1(xm)
    return out


def compute_mean_molecular_weight(
    log10_vmr: Dict[str, float], mu_bg: float = 2.3
) -> tuple[float, Dict[str, float], float]:
    """Return (mu_amu, normalized_vmr_dict, x_bg) ensuring sum(X_i) <= 1."""
    raw = {sp: 10.0 ** float(log10_vmr.get(sp, -12.0)) for sp in SPECIES_ORDER}
    total_active = sum(raw.values())
    if total_active > 0.999:
        scale = 0.999 / total_active
        vmrs = {sp: v * scale for sp, v in raw.items()}
        x_bg = 0.001
    else:
        vmrs = raw
        x_bg = 1.0 - total_active
    mu = x_bg * mu_bg + sum(vmrs[sp] * float(HITRAN_SPECIES[sp]["mass_amu"]) for sp in SPECIES_ORDER)
    return float(mu), vmrs, float(x_bg)


def forward_transmission_depth(
    wl_um: np.ndarray,
    planet: PlanetParams,
    opac: OpacityTable,
    log10_vmr: Dict[str, float],
    temp_k: float,
    log10_p_cloud_bar: float = 0.0,
    r0_scale: float = 1.0,
    mu_bg: float = 2.3,
    log10_haze_amp: float = -4.0,
    haze_slope: float = -4.0,
    f_spot: float = 0.0,
    dt_spot_k: float = -400.0,
    f_fac: float = 0.0,
    dt_fac_k: float = 200.0,
    seg_id: Optional[np.ndarray] = None,
    seg_offsets: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Compute observed transit depth D_obs(lambda) = (R_eff/R_s)^2 * TLSE + segment_offset."""
    mu, vmrs, x_bg = compute_mean_molecular_weight(log10_vmr, mu_bg=mu_bg)
    g_cgs = planet.gravity_cgs
    r0_cm = planet.r_p_cm * r0_scale
    h_cm = (K_B_CGS * max(temp_k, 100.0)) / (mu * AMU_G * g_cgs)

    p_cloud_bar = 10.0 ** float(log10_p_cloud_bar)
    p_eff_bar = min(P_REF_BAR, p_cloud_bar)

    xsecs = opac.get_cross_sections(temp_k, p_eff_bar, wl_target_um=wl_um)
    sig_h2 = opac.get_continuum_h2(temp_k, p_eff_bar, wl_target_um=wl_um)

    # Total cross-section per atmospheric molecule (cm^2)
    # Note: H2 continuum applies only to the H2/He fraction (~1 if mu_bg ~ 2.3, suppressed if high-mu)
    h2_frac = x_bg * float(np.clip((18.0 - mu_bg) / (18.0 - 2.3), 0.0, 1.0))
    sigma_tot = h2_frac * sig_h2
    for sp in SPECIES_ORDER:
        if vmrs[sp] > 1e-11:
            sigma_tot = sigma_tot + vmrs[sp] * xsecs[sp]

    # Power-law Rayleigh / photochemical haze scattering
    if log10_haze_amp > -3.99:
        sig_haze = (10.0 ** float(log10_haze_amp)) * 2.5e-27 * (wl_um / 0.35) ** float(haze_slope)
        sigma_tot = sigma_tot + sig_haze

    # Chord optical depth at cloud deck pressure
    p_cloud_cgs = p_cloud_bar * 1e6
    geom = np.sqrt(2.0 * np.pi * r0_cm / max(h_cm, 1e3))
    tau_cloud = (p_cloud_cgs / (mu * AMU_G * g_cgs)) * geom * sigma_tot

    r_cloud_cm = r0_cm - h_cm * np.log(p_cloud_bar / P_REF_BAR)
    r_eff_cm = r_cloud_cm + h_cm * _exact_cloud_height_factor(tau_cloud)
    depth = (r_eff_cm / planet.r_s_cm) ** 2

    # Apply Rackham (2018) TLSE stellar contamination
    if f_spot > 0.0 or f_fac > 0.0:
        depth = depth * tlse_factor(wl_um, planet.t_s_k, f_spot, dt_spot_k, f_fac, dt_fac_k)

    # Apply additive per-instrument stitching offsets (segment 0 is reference, offset=0)
    if seg_id is not None and seg_offsets is not None and len(seg_offsets) > 0:
        depth = depth.copy()
        for k, off in enumerate(seg_offsets, start=1):
            depth[seg_id == k] += off

    return depth


class DatasetOpacityCache:
    """Pre-interpolated (T, logP) opacity cube on a fixed dataset wavelength grid.

    Eliminates per-call wavelength interpolation in tight SMC / NLS loops while
    producing identical cross-sections to OpacityTable.get_cross_sections().
    """

    def __init__(self, opac: OpacityTable, wl_um: np.ndarray, t_star_k: float):
        self.wl_um = np.asarray(wl_um, dtype=np.float64)
        self.t_grid = opac.t_grid
        self.logp_grid = opac.logp_grid
        n_t, n_p = len(self.t_grid), len(self.logp_grid)
        n_wl = len(self.wl_um)
        self.log_sigmas = np.empty((len(SPECIES_ORDER), n_t, n_p, n_wl), dtype=np.float64)
        for s_idx, sp in enumerate(SPECIES_ORDER):
            src = opac.sigmas[sp]
            for it in range(n_t):
                for ip in range(n_p):
                    self.log_sigmas[s_idx, it, ip] = np.interp(self.wl_um, opac.wl_um, src[it, ip])

        self.rayleigh_h2 = np.interp(self.wl_um, opac.wl_um, opac._rayleigh_h2)
        self.cia_band = np.interp(self.wl_um, opac.wl_um, opac._cia_band)
        self.haze_base = 2.5e-27 * (self.wl_um / 0.35)
        self.wl_ratio_035 = self.wl_um / 0.35
        self.b_phot = planck_lambda(self.wl_um, t_star_k)
        self.t_star_k = float(t_star_k)

    def forward_depth(
        self,
        planet: PlanetParams,
        log10_vmr_vec: np.ndarray,  # shape (6,) in SPECIES_ORDER
        temp_k: float,
        log10_p_cloud_bar: float,
        r0_scale: float,
        mu_bg: float = 2.3,
        log10_haze_amp: float = -4.0,
        haze_slope: float = -4.0,
        f_spot: float = 0.0,
        dt_spot_k: float = -400.0,
        f_fac: float = 0.0,
        dt_fac_k: float = 200.0,
        seg_id: Optional[np.ndarray] = None,
        seg_offsets: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        vmrs = 10.0 ** log10_vmr_vec
        tot_act = float(np.sum(vmrs))
        if tot_act > 0.999:
            vmrs = vmrs * (0.999 / tot_act)
            x_bg = 0.001
        else:
            x_bg = 1.0 - tot_act
        masses = np.array([HITRAN_SPECIES[sp]["mass_amu"] for sp in SPECIES_ORDER], dtype=np.float64)
        mu = x_bg * mu_bg + float(np.dot(vmrs, masses))

        g_cgs = planet.gravity_cgs
        r0_cm = planet.r_p_cm * r0_scale
        h_cm = (K_B_CGS * max(temp_k, 100.0)) / (mu * AMU_G * g_cgs)

        p_cloud_bar = 10.0 ** float(log10_p_cloud_bar)
        p_eff_bar = min(P_REF_BAR, p_cloud_bar)

        t_c = float(np.clip(temp_k, self.t_grid[0], self.t_grid[-1]))
        lp_c = float(np.clip(np.log10(max(p_eff_bar, 1e-8)), self.logp_grid[0], self.logp_grid[-1]))
        it = max(0, min(int(np.searchsorted(self.t_grid, t_c) - 1), len(self.t_grid) - 2))
        wt = (t_c - self.t_grid[it]) / (self.t_grid[it + 1] - self.t_grid[it])
        ip = max(0, min(int(np.searchsorted(self.logp_grid, lp_c) - 1), len(self.logp_grid) - 2))
        wp = (lp_c - self.logp_grid[ip]) / (self.logp_grid[ip + 1] - self.logp_grid[ip])

        log_s = (
            (1.0 - wt) * (1.0 - wp) * self.log_sigmas[:, it, ip, :]
            + wt * (1.0 - wp) * self.log_sigmas[:, it + 1, ip, :]
            + (1.0 - wt) * wp * self.log_sigmas[:, it, ip + 1, :]
            + wt * wp * self.log_sigmas[:, it + 1, ip + 1, :]
        )
        # H2 continuum
        n_cm3 = (p_eff_bar * 1e6) / (K_B_CGS * max(temp_k, 100.0))
        sig_h2 = self.rayleigh_h2 + self.cia_band * n_cm3 * (300.0 / max(temp_k, 100.0)) ** 0.5
        h2_frac = x_bg * float(np.clip((18.0 - mu_bg) / (18.0 - 2.3), 0.0, 1.0))

        sigma_tot = h2_frac * sig_h2 + np.dot(vmrs, 10.0 ** log_s)
        if log10_haze_amp > -3.99:
            sigma_tot = sigma_tot + (10.0 ** float(log10_haze_amp)) * 2.5e-27 * (self.wl_ratio_035 ** float(haze_slope))

        p_cloud_cgs = p_cloud_bar * 1e6
        geom = np.sqrt(2.0 * np.pi * r0_cm / max(h_cm, 1e3))
        tau_cloud = (p_cloud_cgs / (mu * AMU_G * g_cgs)) * geom * sigma_tot

        r_cloud_cm = r0_cm - h_cm * np.log(p_cloud_bar / P_REF_BAR)
        r_eff_cm = r_cloud_cm + h_cm * _exact_cloud_height_factor(tau_cloud)
        depth = (r_eff_cm / planet.r_s_cm) ** 2

        if f_spot > 0.0 or f_fac > 0.0:
            denom = np.ones_like(self.wl_um)
            if f_spot > 0.0:
                t_spot = max(1500.0, self.t_star_k + dt_spot_k)
                denom -= f_spot * (1.0 - planck_lambda(self.wl_um, t_spot) / self.b_phot)
            if f_fac > 0.0:
                t_fac = min(8000.0, self.t_star_k + dt_fac_k)
                denom -= f_fac * (1.0 - planck_lambda(self.wl_um, t_fac) / self.b_phot)
            depth = depth / np.maximum(denom, 0.25)

        if seg_id is not None and seg_offsets is not None and len(seg_offsets) > 0:
            depth = depth.copy()
            for k, off in enumerate(seg_offsets, start=1):
                depth[seg_id == k] += off

        return depth

    def forward_depth_batch(
        self,
        planet: PlanetParams,
        log10_vmr_mat: np.ndarray,    # (B, 6)
        temp_k: np.ndarray,           # (B,)
        log10_p_cloud_bar: np.ndarray,# (B,)
        r0_scale: np.ndarray,         # (B,)
        mu_bg: np.ndarray,            # (B,)
        log10_haze_amp: np.ndarray,   # (B,)
        haze_slope: float = -4.0,
        f_spot: Optional[np.ndarray] = None,     # (B,)
        dt_spot_k: Optional[np.ndarray] = None,  # (B,)
        f_fac: Optional[np.ndarray] = None,      # (B,)
        dt_fac_k: Optional[np.ndarray] = None,   # (B,)
        seg_id: Optional[np.ndarray] = None,
        seg_offsets: Optional[np.ndarray] = None,# (B, K-1)
    ) -> np.ndarray:
        """Vectorized batch forward model returning depths of shape (B, N_wl)."""
        b_size = log10_vmr_mat.shape[0]
        vmrs = 10.0 ** log10_vmr_mat  # (B, 6)
        tot_act = np.sum(vmrs, axis=1)  # (B,)
        over = tot_act > 0.999
        if np.any(over):
            vmrs[over] *= (0.999 / tot_act[over])[:, None]
            x_bg = np.where(over, 0.001, 1.0 - tot_act)
        else:
            x_bg = 1.0 - tot_act

        masses = np.array([HITRAN_SPECIES[sp]["mass_amu"] for sp in SPECIES_ORDER], dtype=np.float64)
        mu = x_bg * mu_bg + vmrs @ masses  # (B,)

        g_cgs = planet.gravity_cgs
        r0_cm = planet.r_p_cm * r0_scale  # (B,)
        t_safe = np.maximum(temp_k, 100.0)
        h_cm = (K_B_CGS * t_safe) / (mu * AMU_G * g_cgs)  # (B,)

        p_cloud_bar = 10.0 ** log10_p_cloud_bar  # (B,)
        p_eff_bar = np.minimum(P_REF_BAR, p_cloud_bar)  # (B,)

        # Bilinear (T, logP) interpolation across batch
        t_c = np.clip(temp_k, self.t_grid[0], self.t_grid[-1])
        lp_c = np.clip(np.log10(np.maximum(p_eff_bar, 1e-8)), self.logp_grid[0], self.logp_grid[-1])
        it = np.clip(np.searchsorted(self.t_grid, t_c) - 1, 0, len(self.t_grid) - 2)
        wt = ((t_c - self.t_grid[it]) / (self.t_grid[it + 1] - self.t_grid[it]))[:, None, None]  # (B, 1, 1)
        ip = np.clip(np.searchsorted(self.logp_grid, lp_c) - 1, 0, len(self.logp_grid) - 2)
        wp = ((lp_c - self.logp_grid[ip]) / (self.logp_grid[ip + 1] - self.logp_grid[ip]))[:, None, None]

        # log_sigmas shape: (6, n_t, n_p, n_wl) -> index (:, it, ip, :) gives (6, B, n_wl) -> transpose (B, 6, n_wl)
        ls00 = np.transpose(self.log_sigmas[:, it, ip, :], (1, 0, 2))
        ls10 = np.transpose(self.log_sigmas[:, it + 1, ip, :], (1, 0, 2))
        ls01 = np.transpose(self.log_sigmas[:, it, ip + 1, :], (1, 0, 2))
        ls11 = np.transpose(self.log_sigmas[:, it + 1, ip + 1, :], (1, 0, 2))
        log_s = (1.0 - wt) * (1.0 - wp) * ls00 + wt * (1.0 - wp) * ls10 + (1.0 - wt) * wp * ls01 + wt * wp * ls11

        # Active species cross-section: sum_s vmrs[b, s] * 10**log_s[b, s, w]
        sigma_tot = np.einsum("bs,bsw->bw", vmrs, 10.0 ** log_s)

        # H2 continuum (Rayleigh + CIA)
        n_cm3 = (p_eff_bar * 1e6) / (K_B_CGS * t_safe)  # (B,)
        cia_scale = n_cm3 * np.sqrt(300.0 / t_safe)  # (B,)
        sig_h2 = self.rayleigh_h2[None, :] + cia_scale[:, None] * self.cia_band[None, :]
        h2_frac = x_bg * np.clip((18.0 - mu_bg) / (18.0 - 2.3), 0.0, 1.0)
        sigma_tot = sigma_tot + h2_frac[:, None] * sig_h2

        # Haze scattering
        haze_mask = log10_haze_amp > -3.99
        if np.any(haze_mask):
            haze_wl = 2.5e-27 * (self.wl_ratio_035 ** float(haze_slope))
            sigma_tot[haze_mask] += (10.0 ** log10_haze_amp[haze_mask])[:, None] * haze_wl[None, :]

        p_cloud_cgs = p_cloud_bar * 1e6
        geom = np.sqrt(2.0 * np.pi * r0_cm / np.maximum(h_cm, 1e3))
        tau_cloud = ((p_cloud_cgs / (mu * AMU_G * g_cgs)) * geom)[:, None] * sigma_tot

        r_cloud_cm = r0_cm - h_cm * np.log(p_cloud_bar / P_REF_BAR)
        r_eff_cm = r_cloud_cm[:, None] + h_cm[:, None] * _exact_cloud_height_factor(tau_cloud)
        depth = (r_eff_cm / planet.r_s_cm) ** 2  # (B, N_wl)

        # Vectorized Rackham (2018) TLSE
        if f_spot is not None and f_fac is not None:
            wl_cm = self.wl_um * 1e-4
            hc_k = (H_PLANCK_CGS * C_LIGHT_CGS) / K_B_CGS
            denom = np.ones((b_size, len(self.wl_um)), dtype=np.float64)
            sp_m = f_spot > 0.0
            if np.any(sp_m):
                t_sp = np.maximum(1500.0, self.t_star_k + dt_spot_k[sp_m])
                x_sp = np.clip(hc_k / (wl_cm[None, :] * t_sp[:, None]), 1e-6, 700.0)
                b_sp = (wl_cm[None, :] ** -5) / np.expm1(x_sp)
                denom[sp_m] -= f_spot[sp_m, None] * (1.0 - b_sp / self.b_phot[None, :])
            fa_m = f_fac > 0.0
            if np.any(fa_m):
                t_fa = np.minimum(8000.0, self.t_star_k + dt_fac_k[fa_m])
                x_fa = np.clip(hc_k / (wl_cm[None, :] * t_fa[:, None]), 1e-6, 700.0)
                b_fa = (wl_cm[None, :] ** -5) / np.expm1(x_fa)
                denom[fa_m] -= f_fac[fa_m, None] * (1.0 - b_fa / self.b_phot[None, :])
            depth = depth / np.maximum(denom, 0.25)

        if seg_id is not None and seg_offsets is not None and seg_offsets.shape[1] > 0:
            for k in range(1, seg_offsets.shape[1] + 1):
                mk = seg_id == k
                if np.any(mk):
                    depth[:, mk] += seg_offsets[:, k - 1 : k]

        return depth
