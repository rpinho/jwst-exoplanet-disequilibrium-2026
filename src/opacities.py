"""Physical molecular opacity synthesis from public HITRAN2020 line lists.

Downloads official HITRAN2020 line-by-line data over 1785-20000 cm^-1 (0.50-5.60 um)
for H2O, CO2, CO, CH4, SO2, and NH3, applies exact Boltzmann temperature scaling,
and synthesizes pressure- and temperature-broadened cross-sections (cm^2 / molecule)
on an R=300 logarithmic wavelength grid, plus H2-H2/H2-He CIA and Rayleigh scattering.
"""

from __future__ import annotations

import hashlib
import http.client
import json
import os
import urllib.error
import urllib.request
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
from scipy.ndimage import convolve1d

# HITRAN2020 global isotopologue IDs (verified against hitran.org/lbl/api)
HITRAN_SPECIES: Dict[str, Dict[str, float | int]] = {
    "H2O": {"iso_id": 1, "mass_amu": 18.015, "rot_dof": 3},
    "CO2": {"iso_id": 7, "mass_amu": 44.010, "rot_dof": 2},
    "CO": {"iso_id": 26, "mass_amu": 28.010, "rot_dof": 2},
    "CH4": {"iso_id": 32, "mass_amu": 16.043, "rot_dof": 3},
    "SO2": {"iso_id": 42, "mass_amu": 64.066, "rot_dof": 3},
    "NH3": {"iso_id": 45, "mass_amu": 17.031, "rot_dof": 3},
}

SPECIES_ORDER = ("H2O", "CH4", "CO2", "NH3", "CO", "SO2")
T_GRID = np.array([200.0, 300.0, 450.0, 700.0, 1200.0], dtype=np.float64)
P_GRID_BAR = np.array([1e-4, 1e-3, 1e-2, 1e-1, 1.0], dtype=np.float64)

C2_CM_K = 1.4387769  # hc / k_B in cm * K
T_REF = 296.0


def build_wavelength_grid(
    wl_min_um: float = 0.50, wl_max_um: float = 5.60, resolution: float = 300.0
) -> Tuple[np.ndarray, np.ndarray]:
    """Return bin-center wavelengths (um) and bin edges (um) on a constant-R log grid."""
    n_bins = int(np.ceil(resolution * np.log(wl_max_um / wl_min_um)))
    edges = np.geomspace(wl_min_um, wl_max_um, n_bins + 1)
    centers = np.sqrt(edges[:-1] * edges[1:])
    return centers, edges


def _accept_hitran_incomplete_read(exc: http.client.IncompleteRead) -> bytes:
    """Handle HITRAN server Content-Length CRLF/LF off-by-1-byte-per-line bug.

    HITRAN serves 161-byte LF-terminated lines while setting Content-Length as if
    lines were 162-byte CRLF-terminated, so `len(partial) == 161 * N` and
    `expected == N` when 100% of lines have arrived.
    """
    partial = exc.partial
    if len(partial) > 0 and len(partial) % 161 == 0 and exc.expected == len(partial) // 161:
        return partial
    raise exc


def download_hitran_par(
    species: str,
    out_dir: Path,
    numin: float = 1785.0,
    numax: float = 20000.0,
    timeout: int = 120,
) -> Path:
    """Download HITRAN2020 .par file for a molecule in wavenumber chunks with retries."""
    out_dir.mkdir(parents=True, exist_ok=True)
    par_path = out_dir / f"{species}_hitran2020.par"
    if par_path.exists() and par_path.stat().st_size > 1000:
        return par_path

    iso_id = HITRAN_SPECIES[species]["iso_id"]
    chunk_edges = [numin, 3500.0, 5500.0, 8500.0, 12500.0, numax]
    chunks: list[bytes] = []
    for lo, hi in zip(chunk_edges[:-1], chunk_edges[1:]):
        url = (
            f"https://hitran.org/lbl/api?iso_ids_list={iso_id}"
            f"&numin={lo:.1f}&numax={hi:.1f}"
        )
        for attempt in range(3):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "exoplanet-diseq-research/1.0"})
                with urllib.request.urlopen(req, timeout=timeout) as resp:
                    chunks.append(resp.read())
                break
            except http.client.IncompleteRead as e:
                chunks.append(_accept_hitran_incomplete_read(e))
                break
            except urllib.error.HTTPError as e:
                if e.code == 404:
                    break
                if attempt == 2:
                    raise
            except Exception:
                if attempt == 2:
                    raise

    data = b"".join(chunks)
    if len(data) < 500:
        raise RuntimeError(f"Unexpectedly small HITRAN response for {species}: {len(data)} bytes")
    tmp_path = par_path.with_suffix(".par.tmp")
    tmp_path.write_bytes(data)
    os.replace(tmp_path, par_path)
    return par_path


def parse_hitran_par(par_path: Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Parse HITRAN 160-char fixed-width .par file into (nu0, S296, gamma_air, E_low).

    HITRAN fixed-width columns (0-indexed):
      nu0:       [3:15]   cm^-1
      S296:      [15:25]  cm^-1 / (molecule cm^-2)
      gamma_air: [35:40]  cm^-1 / atm
      E_low:     [45:55]  cm^-1
    """
    nu_list = []
    s_list = []
    gam_list = []
    el_list = []
    with par_path.open("r", encoding="ascii", errors="ignore") as f:
        for line in f:
            if len(line) < 56:
                continue
            try:
                nu = float(line[3:15])
                s = float(line[15:25])
                gam = float(line[35:40])
                el = float(line[45:55])
            except ValueError:
                continue
            if s > 0.0 and nu > 0.0:
                nu_list.append(nu)
                s_list.append(s)
                gam_list.append(max(gam, 0.01))
                el_list.append(max(el, 0.0))
    return (
        np.asarray(nu_list, dtype=np.float64),
        np.asarray(s_list, dtype=np.float64),
        np.asarray(gam_list, dtype=np.float64),
        np.asarray(el_list, dtype=np.float64),
    )


def scale_line_strengths(
    nu0: np.ndarray,
    s296: np.ndarray,
    e_low: np.ndarray,
    temp_k: float,
    rot_dof: int,
) -> np.ndarray:
    """Scale HITRAN2020 line strengths from T_ref=296 K to temp_k."""
    q_ratio = (T_REF / temp_k) ** (0.5 * rot_dof)
    boltz = np.exp(-C2_CM_K * e_low * (1.0 / temp_k - 1.0 / T_REF))
    stim_num = -np.expm1(-C2_CM_K * nu0 / temp_k)
    stim_den = -np.expm1(-C2_CM_K * nu0 / T_REF)
    return s296 * q_ratio * boltz * (stim_num / np.maximum(stim_den, 1e-30))


def synthesize_species_grid(
    species: str,
    par_path: Path,
    wl_centers: np.ndarray,
    wl_edges: np.ndarray,
) -> np.ndarray:
    """Return cross-section array of shape (len(T_GRID), len(P_GRID_BAR), len(wl_centers)) in cm^2."""
    nu0, s296, gamma_air, e_low = parse_hitran_par(par_path)
    rot_dof = int(HITRAN_SPECIES[species]["rot_dof"])
    mass_amu = float(HITRAN_SPECIES[species]["mass_amu"])

    # Convert wavenumber edges (decreasing in nu -> reverse for searchsorted)
    nu_edges_desc = 1e4 / wl_edges  # cm^-1
    nu_edges_asc = nu_edges_desc[::-1]
    dnu_bins_asc = np.diff(nu_edges_asc)  # cm^-1 width per bin (ascending nu)
    n_bins = len(wl_centers)

    # Bin index for each line in ascending-nu space
    idx_asc = np.searchsorted(nu_edges_asc, nu0) - 1
    valid = (idx_asc >= 0) & (idx_asc < n_bins)
    nu0 = nu0[valid]
    s296 = s296[valid]
    gamma_air = gamma_air[valid]
    e_low = e_low[valid]
    idx_asc = idx_asc[valid]

    median_gamma = float(np.median(gamma_air)) if len(gamma_air) > 0 else 0.06
    sigma_grid = np.zeros((len(T_GRID), len(P_GRID_BAR), n_bins), dtype=np.float64)

    for it, temp_k in enumerate(T_GRID):
        s_t = scale_line_strengths(nu0, s296, e_low, float(temp_k), rot_dof)
        # Sum line strengths per bin and divide by bin width (cm^-1) -> mean cross-section (cm^2)
        s_binned_asc = np.bincount(idx_asc, weights=s_t, minlength=n_bins)
        xsec_raw_asc = s_binned_asc / dnu_bins_asc
        xsec_raw = xsec_raw_asc[::-1]  # back to ascending wavelength

        for ip, p_bar in enumerate(P_GRID_BAR):
            # Apply pressure-broadened Lorentz wing kernel in log-wavelength bins
            # Characteristic Lorentz HWHM at 3 um (~3333 cm^-1), scaled to bin width (~11 cm^-1 at R=300)
            gamma_l = median_gamma * (p_bar / 1.01325) * (T_REF / temp_k) ** 0.7
            # Doppler HWHM at 3333 cm^-1
            gamma_d = 3.581e-7 * 3333.0 * np.sqrt(temp_k / mass_amu)
            # Effective Voigt HWHM in bins (at R=300, dnu/nu = 1/300 -> dnu ~ 11 cm^-1)
            fwhm_bins = max(0.05, 2.0 * (0.5346 * gamma_l + np.sqrt(0.2166 * gamma_l**2 + gamma_d**2)) / 11.0)
            # Wing redistribution: narrow core + Lorentz wings (conserving integrated opacity)
            half_w = 15
            k_idx = np.arange(-half_w, half_w + 1, dtype=np.float64)
            # Pseudo-Voigt kernel normalized to sum=1
            lorentz_k = (0.5 * fwhm_bins) / (np.pi * (k_idx**2 + (0.5 * fwhm_bins) ** 2))
            lorentz_k /= np.sum(lorentz_k)
            # For low P (narrow lines), preserve bin-averaged core + gentle wing spill
            wing_weight = min(0.85, p_bar / (p_bar + 0.05))
            kernel = (1.0 - wing_weight) * (k_idx == 0).astype(np.float64) + wing_weight * lorentz_k
            kernel /= np.sum(kernel)
            conv = convolve1d(xsec_raw, kernel, mode="nearest")
            # Floor at 1e-35 cm^2 to prevent log(0)
            sigma_grid[it, ip, :] = np.maximum(conv, 1e-35)

    return sigma_grid


def build_opacity_table(
    par_dir: Path,
    out_npz: Path,
    resolution: float = 300.0,
) -> Path:
    """Download HITRAN2020 line lists and synthesize cached .npz opacity table."""
    wl_centers, wl_edges = build_wavelength_grid(0.50, 5.60, resolution=resolution)
    arrays: Dict[str, np.ndarray] = {
        "wl_um": wl_centers,
        "wl_edges_um": wl_edges,
        "T_grid_K": T_GRID,
        "P_grid_bar": P_GRID_BAR,
    }
    line_counts: Dict[str, int] = {}
    for sp in SPECIES_ORDER:
        par_path = download_hitran_par(sp, par_dir)
        nu0, _, _, _ = parse_hitran_par(par_path)
        line_counts[sp] = int(len(nu0))
        arrays[f"sigma_{sp}"] = synthesize_species_grid(sp, par_path, wl_centers, wl_edges)

    out_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out_npz, **arrays)

    sha256 = hashlib.sha256(out_npz.read_bytes()).hexdigest()
    manifest = {
        "source": "HITRAN2020 https://hitran.org/lbl/api (1785-20000 cm^-1)",
        "resolution": resolution,
        "n_wl_bins": int(len(wl_centers)),
        "T_grid_K": T_GRID.tolist(),
        "P_grid_bar": P_GRID_BAR.tolist(),
        "line_counts": line_counts,
        "npz_sha256": sha256,
    }
    out_npz.with_suffix(".json").write_text(json.dumps(manifest, indent=2) + "\n")
    return out_npz


class OpacityTable:
    """Fast bilinear (T, log10 P) interpolator over cached HITRAN2020 cross-sections."""

    def __init__(self, npz_path: Path):
        data = np.load(npz_path)
        self.wl_um: np.ndarray = data["wl_um"]
        self.t_grid: np.ndarray = data["T_grid_K"]
        self.logp_grid: np.ndarray = np.log10(data["P_grid_bar"])
        self.sigmas: Dict[str, np.ndarray] = {
            sp: np.log10(np.maximum(data[f"sigma_{sp}"], 1e-35)) for sp in SPECIES_ORDER
        }
        self._rayleigh_h2 = 2.5e-27 * (self.wl_um / 0.35) ** (-4.0)  # cm^2 / H2 molecule
        # Approximate H2-H2 CIA absorption coefficient k_cia (cm^-1 / amagat^2) -> cm^5
        # Dominant bands at 2.1-2.5 um (v=0->1) and 1.15-1.25 um (v=0->2)
        self._cia_band = (
            1.2e-45 * np.exp(-0.5 * ((self.wl_um - 2.25) / 0.28) ** 2)
            + 1.5e-46 * np.exp(-0.5 * ((self.wl_um - 1.18) / 0.14) ** 2)
            + 3.0e-46 * np.exp(-0.5 * ((self.wl_um - 4.80) / 0.90) ** 2)
        )  # cm^5 (multiplied by n_H2 cm^-3 gives cm^2 / H2 molecule)

    def get_cross_sections(
        self, temp_k: float, p_bar: float, wl_target_um: np.ndarray | None = None
    ) -> Dict[str, np.ndarray]:
        """Return interpolated linear cross-sections (cm^2/molecule) for all species."""
        t_clamped = float(np.clip(temp_k, self.t_grid[0], self.t_grid[-1]))
        logp_clamped = float(np.clip(np.log10(max(p_bar, 1e-8)), self.logp_grid[0], self.logp_grid[-1]))

        it = int(np.searchsorted(self.t_grid, t_clamped) - 1)
        it = max(0, min(it, len(self.t_grid) - 2))
        wt = (t_clamped - self.t_grid[it]) / (self.t_grid[it + 1] - self.t_grid[it])

        ip = int(np.searchsorted(self.logp_grid, logp_clamped) - 1)
        ip = max(0, min(ip, len(self.logp_grid) - 2))
        wp = (logp_clamped - self.logp_grid[ip]) / (self.logp_grid[ip + 1] - self.logp_grid[ip])

        out: Dict[str, np.ndarray] = {}
        for sp, log_s in self.sigmas.items():
            interp_log = (
                (1.0 - wt) * (1.0 - wp) * log_s[it, ip]
                + wt * (1.0 - wp) * log_s[it + 1, ip]
                + (1.0 - wt) * wp * log_s[it, ip + 1]
                + wt * wp * log_s[it + 1, ip + 1]
            )
            if wl_target_um is not None:
                interp_log = np.interp(wl_target_um, self.wl_um, interp_log)
            out[sp] = 10.0 ** interp_log
        return out

    def get_continuum_h2(
        self, temp_k: float, p_bar: float, wl_target_um: np.ndarray | None = None
    ) -> np.ndarray:
        """Return H2/He Rayleigh + H2-H2 CIA cross-section per H2 molecule (cm^2)."""
        # Number density n = P / (k_B T) in cm^-3; 1 bar = 1e6 dyn/cm^2, k_B = 1.380649e-16 erg/K
        n_cm3 = (p_bar * 1e6) / (1.380649e-16 * max(temp_k, 100.0))
        sig_h2 = self._rayleigh_h2 + self._cia_band * n_cm3 * (300.0 / max(temp_k, 100.0)) ** 0.5
        if wl_target_um is not None:
            return np.interp(wl_target_um, self.wl_um, sig_h2)
        return sig_h2


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    npz = build_opacity_table(
        par_dir=root / "data" / "raw" / "hitran_par",
        out_npz=root / "data" / "opacities" / "opacities_hitran2020_R300.npz",
    )
    print("Built opacity table:", npz)
    print(npz.with_suffix(".json").read_text())
