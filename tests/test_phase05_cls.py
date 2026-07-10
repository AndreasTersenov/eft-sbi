"""C_ell engine sanity tests (cheap configs; CAMB runs seconds-scale here).

The load-bearing test is the Limber-vs-CAMB-source-window comparison: our own
Limber integrator (needed so baryon ratios can multiply P(k,z) inside the
integrand) must reproduce CAMB's lensing-window C_ell to a few percent.
"""
import numpy as np
import pytest

from conftest import make_schemes  # noqa: F401  (repo-root sys.path side effect)

pytest.importorskip("camb")


@pytest.fixture(scope="module")
def small_engine():
    from phase05.cls import ClEngine, FIDUCIAL
    from phase05.survey import Survey

    sv = Survey(nbins=2, lmin=100.0, lmax=1500.0, nbands=6)
    # kmax must comfortably exceed (lmax+0.5)/chi(z~0.1) or the low-z leg of the
    # Limber integrand truncates and the high-ell bands come out low
    eng = ClEngine(sv, kmax_hmpc=12.0, n_ell=80, cache_dir="data/cls_cache_test")
    return eng, FIDUCIAL


def test_cl_bands_positive_and_cauchy_schwarz(small_engine):
    eng, fid = small_engine
    cl = eng.cl_bands(fid)                        # (npairs, nbands), pairs (00,01,11)
    assert cl.shape == (3, 6)
    assert np.all(cl[0] > 0) and np.all(cl[2] > 0)
    assert np.all(cl[1] ** 2 <= cl[0] * cl[2] * (1 + 1e-10))
    # deeper bin has more lensing power
    assert np.all(cl[2] > cl[0])


def test_limber_matches_camb_source_windows(small_engine):
    """Our Limber C_ell^{ij} vs CAMB SplinedSourceWindow lensing C_ell: <=5% for
    ell in [100, 1500] (both use Limber internally at these ell; residual is
    integration detail)."""
    eng, fid = small_engine
    ells, mine = eng.cl_pairs_fine(fid)
    ref = eng.camb_source_window_cls(fid, lmax=1600)   # dict (i,j) -> C_ell array
    for p, (i, j) in enumerate(eng.pairs):
        sel = (ells >= 100) & (ells <= 1500)
        theirs = np.interp(ells[sel], np.arange(ref[i, j].size), ref[i, j])
        rel = np.abs(mine[p][sel] / theirs - 1.0)
        assert np.median(rel) < 0.03, (i, j, np.median(rel))
        assert rel.max() < 0.05, (i, j, rel.max())


def test_signal_derivatives_signs(small_engine):
    eng, fid = small_engine
    S = eng.signal_matrix(fid)                    # (n_d, 3) band-major, (Om, s8, ns)
    n_d = 3 * 6
    assert S.shape == (n_d, 3)
    assert np.all(np.isfinite(S))
    assert np.all(S[:, 0] > 0)                    # more matter -> more lensing
    assert np.all(S[:, 1] > 0)                    # higher sigma8 -> more power
    # tilt: pivot-dependent sign flip across ell is allowed; just require variation
    assert S[:, 2].std() > 0


def test_suppression_template_shape(small_engine):
    eng, fid = small_engine

    def ratio(k_h, z):
        return 1.0 - 0.2 / (1.0 + (5.0 / np.maximum(k_h, 1e-8)) ** 3)

    u = eng.u_template(fid, ratio)                # (n_d,) band-major, raw units
    cl = eng.cl_bands(fid)
    ufrac = (u.reshape(6, 3).T / cl)              # (npairs, nbands) fractional
    assert np.all(u <= 1e-30)                     # suppression removes power
    # fractional suppression grows toward high ell for every pair
    assert np.all(ufrac[:, -1] < ufrac[:, 0])
    assert np.all(np.abs(ufrac) < 0.25)           # sane magnitude for this ratio
