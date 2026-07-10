"""Counterterm-scheme sanity: ell-space transplants + designed PCA scheme.

Schemes live in WHITENED (survey-metric) space with unit-norm columns, matching
the pre-whitened eftsbi.Model(nsig=1); they duck-type the .B/.sigma(Lam) protocol
of eftsbi.measure.cutoff_sweep. Uses synthetic C_ell so no CAMB is needed here.
"""
import numpy as np
import pytest

from conftest import make_schemes  # noqa: F401  (repo-root sys.path side effect)


@pytest.fixture(scope="module")
def wmodel():
    from phase05.survey import (Survey, build_whitened_model, ell_bands,
                                knox_covariance, pair_indices, shape_noise)

    sv = Survey()
    _, centers, _ = ell_bands(sv)
    pairs = pair_indices(sv.nbins)
    amp = [3.0, 2.0, 1.5]
    cls_bands = np.array([np.sqrt(amp[i] * amp[j]) * 1e-7 * (centers / 100) ** -1.2
                          for (i, j) in pairs])
    cov = knox_covariance(cls_bands, shape_noise(sv), sv)
    n_d = cov.shape[0]
    rng = np.random.default_rng(1)
    S_raw = rng.normal(size=(n_d, 3)) * 1e-8
    u_raw = -np.abs(rng.normal(size=n_d)) * 1e-9
    ell_index = np.repeat(centers, len(pairs))          # band-major row ells
    model = build_whitened_model(cov, S_raw, u_raw, ell_index)
    return sv, model, cov


@pytest.mark.parametrize("name", ["bands_m2", "ladder"])
def test_scheme_cov_whitening_path(wmodel, name):
    """Production path: raw-space templates whitened through the survey Cholesky."""
    from eftsbi.posterior import Posterior, no_ct_posterior
    from phase05.schemes import make_ell_scheme

    sv, model, cov = wmodel
    sch = make_ell_scheme(name, sv, model, cov=cov)
    assert np.allclose(np.linalg.norm(sch.B, axis=0), 1.0)
    post = Posterior(model, sch.B, sch.sigma(1e9))
    assert np.allclose(post.theta_cov, no_ct_posterior(model).theta_cov, rtol=1e-6)
    # whitening mixes rows: a whitened indicator is NOT the unit vector
    if name == "bands_m2":
        assert np.abs(sch.B[:, 0]).max() < 1.0 - 1e-6


@pytest.mark.parametrize("name", ["bands_m2", "bands_m4", "ladder"])
def test_transplanted_schemes_structure(wmodel, name):
    from phase05.schemes import make_ell_scheme

    sv, model = wmodel[:2]
    sch = make_ell_scheme(name, sv, model)
    npairs = 6
    if name.startswith("bands"):
        nhigh = int(np.sum(np.unique(model.k) >= 500.0))
        assert sch.B.shape == (model.k.size, npairs * nhigh)
    else:
        assert sch.B.shape == (model.k.size, npairs * 4)
    assert np.allclose(np.linalg.norm(sch.B, axis=0), 1.0)      # unit-norm whitened
    s_hi, s_lo = sch.sigma(1e5), sch.sigma(500.0)
    assert np.all(s_hi > 0) and np.all(s_lo > s_hi)             # power counting
    # channel off at huge Lambda: theta posterior == no-counterterm
    from eftsbi.posterior import Posterior, no_ct_posterior

    post = Posterior(model, sch.B, sch.sigma(1e9))
    ref = no_ct_posterior(model)
    assert np.allclose(post.theta_cov, ref.theta_cov, rtol=1e-6)


def test_pca_scheme_recovers_family_subspace(wmodel):
    from phase05.schemes import PCAScheme

    sv, model = wmodel[:2]
    rng = np.random.default_rng(2)
    basis = np.linalg.qr(rng.normal(size=(model.k.size, 3)))[0]
    fam = basis @ rng.normal(size=(3, 12)) + 1e-6 * rng.normal(size=(model.k.size, 12))
    sch = PCAScheme(fam, model.k, var_target=0.95)
    assert sch.B.shape[1] == 3                                   # true family rank
    assert sch.captured >= 0.95
    assert np.allclose(sch.B.T @ sch.B, np.eye(3), atol=1e-10)   # orthonormal PCs
    # spans agree: projecting the basis onto the PCs loses almost nothing
    resid = basis - sch.B @ (sch.B.T @ basis)
    assert np.linalg.norm(resid) < 1e-3
    assert np.all(sch.sigma(500.0) > sch.sigma(5000.0))


def test_scheme_feeds_cutoff_sweep(wmodel):
    from eftsbi.measure import cutoff_sweep
    from phase05.schemes import make_ell_scheme

    sv, model = wmodel[:2]
    sch = make_ell_scheme("bands_m2", sv, model)
    sw = cutoff_sweep(model, sch, np.geomspace(3e4, 300, 6))
    assert np.all(np.isfinite(sw["r"])) and np.all(np.diff(sw["r"]) <= 1e-12)
    assert np.all(np.isfinite(sw["unit_bias"]))
    assert 0.0 < sw["overlap"] <= 1.0
