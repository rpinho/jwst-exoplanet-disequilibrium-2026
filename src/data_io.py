"""Public NASA Exoplanet Archive transmission spectrum fetcher, parser, and binner.

Enforces the blinding boundary in code: temperate targets cannot be fetched or loaded
unless `allow_unblind=True` is explicitly passed after pre-unblinding gates pass.
"""

from __future__ import annotations

import hashlib
import os
import re
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np


@dataclass(frozen=True)
class PlanetParams:
    name: str
    r_p_rearth: float
    m_p_mearth: float
    t_eq_k: float
    r_s_rsun: float
    t_s_k: float
    is_positive_control: bool = False

    @property
    def gravity_cgs(self) -> float:
        """Surface gravity g in cm/s^2."""
        g_earth = 980.665
        return g_earth * self.m_p_mearth / (self.r_p_rearth ** 2)

    @property
    def r_p_cm(self) -> float:
        return self.r_p_rearth * 6.371e8

    @property
    def r_s_cm(self) -> float:
        return self.r_s_rsun * 6.957e10

    @property
    def nominal_depth(self) -> float:
        return (self.r_p_cm / self.r_s_cm) ** 2


@dataclass(frozen=True)
class SpectrumSpec:
    seg_name: str
    spec_path: str
    reference: str


@dataclass
class SpectrumDataset:
    planet: PlanetParams
    wl_um: np.ndarray          # (N,)
    depth: np.ndarray          # (N,) dimensionless transit depth (Rp/Rs)^2
    depth_err: np.ndarray      # (N,) dimensionless 1-sigma error
    seg_id: np.ndarray         # (N,) int segment index 0..K-1
    seg_names: List[str]       # length K


# Frozen target registry (matches FREEZE.md exactly)
PLANET_REGISTRY: Dict[str, Tuple[PlanetParams, List[SpectrumSpec]]] = {
    "WASP-39 b": (
        PlanetParams("WASP-39 b", 14.336311, 89.31023, 1166.0, 0.939, 5485.0, is_positive_control=True),
        [
            SpectrumSpec(
                "JWST_NIRSpec_PRISM",
                "48/21/79/45/WASP_39_b_3.11466_5087_1.tbl",
                "Rustamkulov et al. 2023",
            ),
        ],
    ),
    "LHS 1140 b": (
        PlanetParams("LHS 1140 b", 1.730, 5.600, 226.0, 0.2159, 3096.0, is_positive_control=False),
        [
            SpectrumSpec(
                "JWST_NIRISS_SOSS",
                "99/51/35/59/LHS_1140_b_3.12019_5422_1.tbl",
                "Cadieux et al. 2024",
            ),
            SpectrumSpec(
                "JWST_NIRSpec_G235H",
                "02/33/10/72/LHS_1140_b_3.12019_5435_1.tbl",
                "Damiano et al. 2024",
            ),
            SpectrumSpec(
                "JWST_NIRSpec_G395H",
                "59/93/04/78/LHS_1140_b_3.12019_5435_2.tbl",
                "Damiano et al. 2024",
            ),
            SpectrumSpec(
                "HST_WFC3",
                "15/36/14/66/LHS_1140_b_3.12019_6081_1.tbl",
                "Edwards et al. 2021",
            ),
        ],
    ),
    "TOI-270 d": (
        PlanetParams("TOI-270 d", 2.000, 4.200, 383.0, 0.380, 3506.0, is_positive_control=False),
        [
            SpectrumSpec(
                "JWST_NIRISS_SOSS",
                "86/01/55/03/TOI_270_d_3.12406_5800_1.tbl",
                "Felix et al. 2025",
            ),
            SpectrumSpec(
                "JWST_NIRSpec_G395H_HM24",
                "00/08/96/61/TOI_270_d_3.12406_5949_1.tbl",
                "Holmberg & Madhusudhan 2024",
            ),
            SpectrumSpec(
                "HST_WFC3",
                "56/50/32/92/TOI_270_d_3.12406_5212_1.tbl",
                "Mikal-Evans et al. 2023",
            ),
        ],
    ),
    "TOI-270 d (Felix25 G395H)": (
        PlanetParams("TOI-270 d", 2.000, 4.200, 383.0, 0.380, 3506.0, is_positive_control=False),
        [
            SpectrumSpec(
                "JWST_NIRISS_SOSS",
                "86/01/55/03/TOI_270_d_3.12406_5800_1.tbl",
                "Felix et al. 2025",
            ),
            SpectrumSpec(
                "JWST_NIRSpec_G395H_F25",
                "66/97/58/60/TOI_270_d_3.12406_5800_2.tbl",
                "Felix et al. 2025",
            ),
            SpectrumSpec(
                "HST_WFC3",
                "56/50/32/92/TOI_270_d_3.12406_5212_1.tbl",
                "Mikal-Evans et al. 2023",
            ),
        ],
    ),
    "GJ 9827 d": (
        PlanetParams("GJ 9827 d", 1.980, 3.020, 675.0, 0.580, 4236.0, is_positive_control=False),
        [
            SpectrumSpec(
                "JWST_NIRISS_SOSS",
                "65/00/61/00/GJ_9827_d_3.12079_5513_1.tbl",
                "Piaulet-Ghorayeb et al. 2024",
            ),
            SpectrumSpec(
                "HST_WFC3",
                "62/25/77/48/GJ_9827_d_3.12079_5263_1.tbl",
                "Roy et al. 2023",
            ),
        ],
    ),
    "K2-18 b": (
        PlanetParams("K2-18 b", 2.370, 8.920, 284.0, 0.411, 3457.0, is_positive_control=False),
        [
            SpectrumSpec(
                "JWST_NIRISS_SOSS",
                "42/18/18/80/K2_18_b_3.11793_5255_2.tbl",
                "Madhusudhan et al. 2023",
            ),
            SpectrumSpec(
                "JWST_NIRSpec_G395H",
                "53/95/71/99/K2_18_b_3.11793_5255_1.tbl",
                "Madhusudhan et al. 2023",
            ),
        ],
    ),
}


def _get_nea_firefly_workspace(timeout: int = 30) -> str:
    url = "https://exoplanetarchive.ipac.caltech.edu/cgi-bin/atmospheres/nph-firefly?atmospheres"
    req = urllib.request.Request(url, headers={"User-Agent": "exoplanet-diseq-research/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        html = resp.read().decode("utf-8", errors="replace")
    m = re.search(r"/workspace/TMP_[A-Za-z0-9_]+", html)
    if not m:
        raise RuntimeError("Could not initialize NASA Exoplanet Archive Firefly workspace URL")
    return m.group(0)


def download_nea_spectrum(
    spec_path: str, out_dir: Path, ws_prefix: str | None = None, timeout: int = 30
) -> Path:
    """Download a single IPAC .tbl spectrum from NASA Exoplanet Archive if not cached."""
    out_dir.mkdir(parents=True, exist_ok=True)
    fname = spec_path.split("/")[-1]
    local_path = out_dir / fname
    if local_path.exists() and local_path.stat().st_size > 200:
        return local_path

    if ws_prefix is None:
        ws_prefix = _get_nea_firefly_workspace(timeout=timeout)
    url = f"https://exoplanetarchive.ipac.caltech.edu{ws_prefix}/atmospheres/tab1/data/{spec_path}"
    req = urllib.request.Request(url, headers={"User-Agent": "exoplanet-diseq-research/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read()
    if b"CENTRALWAVELNG" not in data:
        raise RuntimeError(f"Downloaded file for {spec_path} is not a valid IPAC spectrum table")
    tmp_path = local_path.with_suffix(".tbl.tmp")
    tmp_path.write_bytes(data)
    os.replace(tmp_path, local_path)
    return local_path


def parse_ipac_spectrum(tbl_path: Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Parse NASA Exoplanet Archive IPAC .tbl into (wl_um, depth_frac, err_frac).

    Uses pipe-column positions from the header line so fixed-width fields with
    embedded spaces in author names parse cleanly.
    """
    lines = tbl_path.read_text(encoding="utf-8", errors="replace").splitlines()
    header_idx = None
    for i, line in enumerate(lines):
        if line.startswith("|") and "CENTRALWAVELNG" in line:
            header_idx = i
            break
    if header_idx is None:
        raise ValueError(f"No IPAC header found in {tbl_path}")

    header_line = lines[header_idx]
    pipe_pos = [i for i, ch in enumerate(header_line) if ch == "|"]
    col_slices: Dict[str, Tuple[int, int]] = {}
    for j in range(len(pipe_pos) - 1):
        c0, c1 = pipe_pos[j], pipe_pos[j + 1]
        cname = header_line[c0 + 1 : c1].strip()
        col_slices[cname] = (c0, c1)

    # Check units line (header_idx + 2) for PL_TRANDEP (% vs ppm vs dimensionless)
    units_line = lines[header_idx + 2] if header_idx + 2 < len(lines) else ""
    dep_unit = ""
    if "PL_TRANDEP" in col_slices and units_line.startswith("|"):
        c0, c1 = col_slices["PL_TRANDEP"]
        dep_unit = units_line[c0 + 1 : c1].strip().lower()
    if dep_unit == "%":
        scale = 1e-2
    elif dep_unit == "ppm":
        scale = 1e-6
    else:
        scale = 1.0

    # Data starts after 4 header lines (names, types, units, nulls)
    data_start = header_idx + 4
    wls, deps, errs = [], [], []
    for line in lines[data_start:]:
        if not line.strip() or line.startswith("\\") or line.startswith("|"):
            continue

        def _get(col: str) -> float | None:
            if col not in col_slices:
                return None
            c0, c1 = col_slices[col]
            raw = line[c0:c1].strip()
            if not raw or raw.lower() == "null":
                return None
            try:
                return float(raw)
            except ValueError:
                return None

        wl = _get("CENTRALWAVELNG")
        dep = _get("PL_TRANDEP")
        e1 = _get("PL_TRANDEPERR1")
        e2 = _get("PL_TRANDEPERR2")

        # Fallback to PL_RATROR if PL_TRANDEP is null
        if dep is None:
            ror = _get("PL_RATROR")
            re1 = _get("PL_RATRORERR1")
            re2 = _get("PL_RATRORERR2")
            if ror is not None and re1 is not None:
                rerr = 0.5 * (abs(re1) + abs(re2 if re2 is not None else re1))
                dep = ror ** 2
                err = 2.0 * abs(ror) * rerr
                if wl is not None and np.isfinite(wl) and np.isfinite(dep) and err > 0:
                    wls.append(wl)
                    deps.append(dep)
                    errs.append(err)
                continue

        if wl is None or dep is None or e1 is None:
            continue
        err = 0.5 * (abs(e1) + abs(e2 if e2 is not None else e1)) * scale
        dep_f = dep * scale
        if np.isfinite(wl) and np.isfinite(dep_f) and np.isfinite(err) and err > 0 and 0.45 <= wl <= 5.60:
            wls.append(wl)
            deps.append(dep_f)
            errs.append(err)

    if len(wls) == 0:
        raise ValueError(f"Zero valid spectral bins parsed from {tbl_path}")

    order = np.argsort(wls)
    return (
        np.asarray(wls, dtype=np.float64)[order],
        np.asarray(deps, dtype=np.float64)[order],
        np.asarray(errs, dtype=np.float64)[order],
    )


def bin_spectrum_log_r(
    wl: np.ndarray, depth: np.ndarray, err: np.ndarray, resolution: float = 100.0
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Inverse-variance weighted binning onto a fixed constant-R log wavelength grid."""
    wl_min, wl_max = float(np.min(wl)), float(np.max(wl))
    n_bins = max(1, int(np.ceil(resolution * np.log(wl_max / wl_min))))
    edges = np.geomspace(wl_min * 0.9999, wl_max * 1.0001, n_bins + 1)
    idx = np.searchsorted(edges, wl) - 1
    out_wl, out_d, out_e = [], [], []
    for b in range(n_bins):
        m = idx == b
        if not np.any(m):
            continue
        w = 1.0 / (err[m] ** 2)
        wsum = float(np.sum(w))
        out_wl.append(float(np.sum(w * wl[m]) / wsum))
        out_d.append(float(np.sum(w * depth[m]) / wsum))
        out_e.append(float(1.0 / np.sqrt(wsum)))
    return (
        np.asarray(out_wl, dtype=np.float64),
        np.asarray(out_d, dtype=np.float64),
        np.asarray(out_e, dtype=np.float64),
    )


def load_target_dataset(
    target_key: str,
    raw_dir: Path,
    allow_unblind: bool = False,
    bin_threshold: int = 250,
    bin_resolution: float = 100.0,
) -> SpectrumDataset:
    """Download (if needed), parse, and assemble a target's multi-instrument spectrum."""
    if target_key not in PLANET_REGISTRY:
        raise KeyError(f"Unknown target {target_key!r}; valid: {list(PLANET_REGISTRY)}")
    planet, specs = PLANET_REGISTRY[target_key]
    if not planet.is_positive_control and not allow_unblind:
        raise PermissionError(
            f"BLINDING GUARD: Refusing to load temperate target {target_key!r} with allow_unblind=False. "
            "Complete all pre-unblinding control gates first!"
        )

    ws_prefix: str | None = None
    wl_parts, d_parts, e_parts, seg_parts = [], [], [], []
    seg_names: List[str] = []

    for seg_idx, spec in enumerate(specs):
        fname = spec.spec_path.split("/")[-1]
        local_path = raw_dir / fname
        if not (local_path.exists() and local_path.stat().st_size > 200):
            if ws_prefix is None:
                ws_prefix = _get_nea_firefly_workspace()
            local_path = download_nea_spectrum(spec.spec_path, raw_dir, ws_prefix=ws_prefix)

        wl, dep, err = parse_ipac_spectrum(local_path)
        if len(wl) > bin_threshold:
            wl, dep, err = bin_spectrum_log_r(wl, dep, err, resolution=bin_resolution)

        wl_parts.append(wl)
        d_parts.append(dep)
        e_parts.append(err)
        seg_parts.append(np.full(len(wl), seg_idx, dtype=np.int32))
        seg_names.append(spec.seg_name)

    return SpectrumDataset(
        planet=planet,
        wl_um=np.concatenate(wl_parts),
        depth=np.concatenate(d_parts),
        depth_err=np.concatenate(e_parts),
        seg_id=np.concatenate(seg_parts),
        seg_names=seg_names,
    )


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()
