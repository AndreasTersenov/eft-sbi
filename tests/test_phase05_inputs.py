"""Phase-0.5 input sanity tests (PLAN.md free-periphery validation requirement):
every new input matrix gets checked before use. eftsbi itself is untouched; these
tests cover the NEW phase05 builders.

Engine-independent parts (survey geometry, Knox covariance, whitener) are tested
with synthetic C_ell inputs so they run without pyccl/camb.
"""
import numpy as np
import pytest

from conftest import make_schemes  # noqa: F401  (repo-root sys.path side effect)


@pytest.fixture(scope="module")
def survey():
    from phase05.survey import Survey

    return Survey()


@pytest.fixture(scope="module")
def synthetic_cls(survey):
    """Positive, smoothly falling fake band powers (npairs, nbands) + noise diag."""
    from phase05.survey import ell_bands, pair_indices, shape_noise

    _, centers, _ = ell_bands(survey)
    pairs = pair_indices(survey.nbins)
    amp = {0: 3.0, 1: 2.0, 2: 1.5}
    cls_bands = np.array([
        np.sqrt(amp[i] * amp[j]) * 1e-7 * (centers / 100.0) ** -1.2
        for (i, j) in pairs])
    return cls_bands, shape_noise(survey)


def test_nz_bins_equal_counts_and_normalized(survey):
    from phase05.survey import bin_nz, zgrid_default

    z = zgrid_default()
    nz = bin_nz(survey, z)                       # (nbins, nz), photo-z smeared
    assert nz.shape[0] == survey.nbins
    assert np.all(nz >= 0)
    norms = np.trapezoid(nz, z, axis=1)
    assert np.allclose(norms, 1.0, rtol=1e-6)    # each bin normalized
    # smeared bins still ordered in mean redshift
    means = np.trapezoid(nz * z[None, :], z, axis=1)
    assert np.all(np.diff(means) > 0)


def test_ell_bands_structure(survey):
    from phase05.survey import ell_bands

    edges, centers, nmodes = ell_bands(survey)
    assert edges.size == survey.nbands + 1
    assert np.all(np.diff(edges) > 0)
    assert edges[0] >= survey.lmin - 0.5 and edges[-1] <= survey.lmax + 0.5
    assert np.all((centers > edges[:-1]) & (centers < edges[1:]))
    assert np.all(nmodes > 0)                    # sum of (2l+1) per band, pre-f_sky


def test_knox_covariance_structure(survey, synthetic_cls):
    from phase05.survey import knox_covariance, pair_indices

    cls_bands, noise = synthetic_cls
    cov = knox_covariance(cls_bands, noise, survey)
    npairs = len(pair_indices(survey.nbins))
    n_d = npairs * survey.nbands
    assert cov.shape == (n_d, n_d)
    assert np.allclose(cov, cov.T, rtol=1e-12)
    evals = np.linalg.eigvalsh(cov)
    assert evals.min() > 0                        # strictly PD (noise > 0)
    # band-major flattening: exactly block-diagonal in 6x6 band blocks
    mask = np.ones_like(cov, dtype=bool)
    for b in range(survey.nbands):
        sl = slice(b * npairs, (b + 1) * npairs)
        mask[sl, sl] = False
    assert np.all(cov[mask] == 0.0)
    # more modes at higher ell => smaller relative errors: diag/(C^2) decreasing
    var00 = np.diag(cov).reshape(survey.nbands, npairs)[:, 0]
    rel = var00 / cls_bands[0] ** 2
    assert np.all(np.diff(rel) < 0)


def test_whitener_inverts_covariance(survey, synthetic_cls):
    from phase05.survey import knox_covariance, whitener

    cls_bands, noise = synthetic_cls
    cov = knox_covariance(cls_bands, noise, survey)
    Linv = whitener(cov)
    ident = Linv @ cov @ Linv.T
    assert np.allclose(ident, np.eye(cov.shape[0]), atol=1e-10)


def test_whitened_model_is_unit_noise(survey, synthetic_cls):
    """The eftsbi adapter: pre-whitened Model must carry nsig == 1 and a unit-SNR u."""
    from phase05.survey import build_whitened_model, knox_covariance

    cls_bands, noise = synthetic_cls
    cov = knox_covariance(cls_bands, noise, survey)
    n_d = cov.shape[0]
    rng = np.random.default_rng(0)
    S_raw = rng.normal(size=(n_d, 3)) * 1e-8
    u_raw = rng.normal(size=n_d) * 1e-8
    model = build_whitened_model(cov, S_raw, u_raw, ell_index=np.arange(n_d, dtype=float))
    assert np.all(model.nsig == 1.0)
    assert np.isclose(np.linalg.norm(model.u), 1.0, rtol=1e-12)   # unit SNR
    # whitening is the survey metric: S~ = Linv S_raw reproduced
    from phase05.survey import whitener

    assert np.allclose(model.S, whitener(cov) @ S_raw)
