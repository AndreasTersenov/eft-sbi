"""Baryonic suppression ratios: CAMELS measured (hydro/DM-only Pk) + BCM parametric.

Data from the public release (scripts/fetch_camels_pk.sh); k in h/Mpc, P in
(Mpc/h)^3, box L=25 Mpc/h so measured k starts at ~0.36 h/Mpc — below that the
ratio is padded to exactly 1 (baryons do not move power on near-linear scales).
"""
import re
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator


def _natural_key(name):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", name)]


def _z_of(fname):
    return float(re.search(r"z=([\d.]+)\.txt", fname).group(1))


def read_suite_ratios(root, suite, set_name, return_names=False, kcut=25.0):
    """R = P_hydro / P_DMO on the shared measured k-grid, truncated at kcut.

    kcut (h/Mpc) defaults to 25, safely below the box Nyquist (pi*256/25 ~ 32);
    beyond it the measured Pk is shot-noise/aliasing dominated and ratios are
    meaningless. The survey needs k <~ 20 h/Mpc.
    Returns (k, zs, R) with R shaped (nsims, nz, nk); optionally the sim names.
    """
    root = Path(root)
    hydro_dir = root / suite / set_name
    dm_dir = root / f"{suite}_DM" / set_name
    sims = sorted((d.name for d in hydro_dir.iterdir() if d.is_dir()), key=_natural_key)
    zfiles = sorted((f.name for f in (hydro_dir / sims[0]).glob("Pk_m_z=*.txt")),
                    key=_z_of)
    zs = np.array([_z_of(f) for f in zfiles])

    k_ref = None
    R = []
    for sim in sims:
        rows = []
        for f in zfiles:
            kh_h, p_h = np.loadtxt(hydro_dir / sim / f, unpack=True)
            kh_d, p_d = np.loadtxt(dm_dir / sim / f, unpack=True)
            n = min(kh_h.size, kh_d.size)
            assert np.allclose(kh_h[:n], kh_d[:n], rtol=1e-4), (suite, sim, f)
            if k_ref is None:
                k_ref = kh_h[:n][kh_h[:n] <= kcut]
            m = k_ref.size
            rows.append(p_h[:m] / p_d[:m])
        R.append(rows)
    nk = min(len(r) for rows in R for r in rows)
    R = np.array([[r[:nk] for r in rows] for rows in R])
    out = (k_ref[:nk], zs, R)
    return out + (sims,) if return_names else out


def ratio_interpolator(k, zs, Rz):
    """R(k_h, z) callable from a measured grid Rz (nz, nk).

    - k below the box's measured range: exactly 1 (linear scales unaffected);
    - k above the measured range and z outside [zs.min, zs.max]: clamped.
    Accepts array k with scalar or same-shape z.
    """
    k_ext = np.concatenate([[1e-6, 0.7 * k[0]], k])
    R_ext = np.concatenate([np.ones((zs.size, 2)), Rz], axis=1)
    itp = RegularGridInterpolator((zs, np.log(k_ext)), R_ext,
                                  bounds_error=False, fill_value=None)  # clamped

    def fn(k_arr, z):
        k_arr = np.asarray(k_arr, float)
        z_arr = np.broadcast_to(np.asarray(z, float), k_arr.shape)
        pts = np.stack([np.clip(z_arr, zs[0], zs[-1]).ravel(),
                        np.clip(np.log(k_arr), np.log(k_ext[0]), np.log(k_ext[-1])).ravel()],
                       axis=1)
        return itp(pts).reshape(k_arr.shape)

    return fn


def bcm_ratio(A, ks, beta):
    """Parametric BCM-style suppression R(k) = 1 - A / (1 + (ks/k)^beta),
    z-independent (free-periphery simplification, logged). Saturates at 1-A."""

    def fn(k_arr, z):
        k_arr = np.asarray(k_arr, float)
        return 1.0 - A / (1.0 + (ks / np.maximum(k_arr, 1e-10)) ** beta)

    return fn
