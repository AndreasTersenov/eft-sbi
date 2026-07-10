"""Baryon-template input sanity (CAMELS ratio readers + BCM family).

Uses the downloaded public-release Pk files under data/camels_pk/ (fetch script:
scripts/fetch_camels_pk.sh; the /project mirror lacks the hydro leg — logged).
"""
from pathlib import Path

import numpy as np
import pytest

from conftest import make_schemes  # noqa: F401  (repo-root sys.path side effect)

DATA = Path(__file__).resolve().parents[1] / "data" / "camels_pk"
pytestmark = pytest.mark.skipif(not DATA.exists(), reason="CAMELS Pk not fetched")


@pytest.fixture(scope="module")
def tng_cv():
    from phase05.baryons import read_suite_ratios

    return read_suite_ratios(DATA, "IllustrisTNG", "CV")


def test_ratio_grids_and_ranges(tng_cv):
    k, zs, R = tng_cv                             # (nk,), (nz,), (nsims, nz, nk)
    assert R.shape[0] == 27 and R.shape[1] == zs.size and R.shape[2] == k.size
    assert np.all(np.isfinite(R))
    assert np.all((R > 0.3) & (R < 1.5))          # physical suppression range
    # box fundamental mode ~0.36 h/Mpc: lowest measured bins near unity
    assert np.abs(np.median(R[:, :, 0]) - 1.0) < 0.05
    # z=0 mean shows actual suppression at intermediate k (the baryon signature)
    mean0 = R[:, 0, :].mean(axis=0)
    sel = (k > 3) & (k < 15)
    assert mean0[sel].min() < 0.95


def test_ratio_interpolator_limits(tng_cv):
    from phase05.baryons import ratio_interpolator

    k, zs, R = tng_cv
    fn = ratio_interpolator(k, zs, R.mean(axis=0))
    assert np.allclose(fn(np.array([1e-3, 0.05]), 0.0), 1.0)     # below box scale -> 1
    inside = fn(np.array([5.0]), 0.0)
    assert 0.5 < inside[0] < 1.0
    # z beyond the grid: held at endpoints, still finite/physical
    assert 0.3 < fn(np.array([5.0]), 5.5)[0] < 1.2
    # vectorized in k and accepts scalar z
    out = fn(np.geomspace(0.01, 20, 50), 1.0)
    assert out.shape == (50,) and np.all(np.isfinite(out))


def test_simba_and_1p_available():
    from phase05.baryons import read_suite_ratios

    k, zs, R = read_suite_ratios(DATA, "SIMBA", "CV")
    assert R.shape[0] == 27
    k1, z1, R1, names = read_suite_ratios(DATA, "IllustrisTNG", "1P", return_names=True)
    assert R1.shape[0] == 9 and len(names) == 9
    # AGN-boosted extreme (1P_p4_2) suppresses more at z=0 mid-k than fiducial 1P_p3_0
    i_fid = names.index("1P_p3_0")
    i_agn = names.index("1P_p4_2")
    sel = (k1 > 3) & (k1 < 15)
    assert R1[i_agn, 0, sel].mean() < R1[i_fid, 0, sel].mean()


def test_bcm_family():
    from phase05.baryons import bcm_ratio

    fn = bcm_ratio(A=0.2, ks=5.0, beta=3.0)
    k = np.geomspace(1e-3, 50, 100)
    r = fn(k, 0.3)
    assert np.all((r > 0.79) & (r <= 1.0 + 1e-12))
    assert np.isclose(fn(np.array([1e-4]), 0.0)[0], 1.0, atol=1e-6)
    assert np.all(np.diff(r) <= 1e-12)            # monotone suppression in k
    assert np.isclose(r[-1], 0.8, atol=0.01)      # saturates at 1-A
