"""Supporting machinery validation (backs the numbers that reach RESULTS.md).

- Internal consistency: the stable SVD/Woodbury theta-marginal equals the theta block
  of the directly inverted joint precision matrix (two independent code paths).
- Certificate moments: closed-form E/Var of the certificate statistics against
  Monte Carlo over noise realizations.
- Geometry: canonical correlations reproduce known principal angles.
- Theorem-seed sanity: residual factor r(Lambda) is monotone non-increasing as the
  cutoff is lowered; variance inflation matrix is PSD (counterterms never tighten).
"""
import numpy as np
import pytest

from conftest import make_schemes


@pytest.mark.parametrize("scheme_name", ["ladder", "bands"])
def test_marginal_matches_direct_joint_inverse(prod_model, scheme_name):
    from eftsbi.posterior import Posterior

    scheme = dict(make_schemes(prod_model))[scheme_name]
    sig = scheme.sigma(0.4)
    post = Posterior(prod_model, scheme.B, sig)

    Sw = prod_model.S / prod_model.nsig[:, None]
    Phi = (scheme.B * sig[None, :]) / prod_model.nsig[:, None]
    X = np.hstack([Sw, Phi])
    K = Phi.shape[1]
    p = Sw.shape[1]
    A = X.T @ X + np.diag(np.r_[np.zeros(p), np.ones(K)])
    cov_direct = np.linalg.inv(A)

    assert np.allclose(post.joint_cov, cov_direct, rtol=1e-9, atol=1e-13)
    assert np.allclose(post.theta_cov, cov_direct[:p, :p], rtol=1e-9)

    rng = np.random.default_rng(5)
    d = (prod_model.S @ prod_model.theta_star + prod_model.u
         + rng.normal(size=prod_model.k.size) * prod_model.nsig)
    mu_direct = cov_direct @ (X.T @ (d / prod_model.nsig))
    assert np.allclose(post.joint_mean(d), mu_direct, rtol=1e-9, atol=1e-12)
    assert np.allclose(post.theta_mean(d), mu_direct[:p], rtol=1e-9, atol=1e-12)


@pytest.mark.parametrize("kind", ["nat", "data"])
def test_certificate_moments_match_monte_carlo(prod_model, kind):
    from eftsbi.posterior import Posterior

    scheme = dict(make_schemes(prod_model))["bands"]
    post = Posterior(prod_model, scheme.B, scheme.sigma(0.4))
    gamma = 2.0

    mom = post.cert_moments(gamma, kind=kind)

    rng = np.random.default_rng(17)
    ndraw = 20000
    noise = rng.normal(size=(ndraw, prod_model.k.size)) * prod_model.nsig
    d = prod_model.S @ prod_model.theta_star + gamma * prod_model.u + noise
    q = np.array([post.cert_posterior_mean(di, kind=kind) for di in d])

    sem = q.std(ddof=1) / np.sqrt(ndraw)
    assert abs(q.mean() - mom["mean"]) < 5.0 * sem
    assert 0.9 < q.var(ddof=1) / mom["var"] < 1.1


def test_canonical_correlations_known_angles():
    from eftsbi.geometry import canonical_correlations

    n = 30
    nsig = np.ones(n)
    e = np.eye(n)
    psi = 0.3
    A = e[:, :1]
    Bmix = np.cos(psi) * e[:, [1]] + np.sin(psi) * e[:, [0]]
    assert np.allclose(canonical_correlations(A, Bmix, nsig), [np.sin(psi)], atol=1e-12)
    assert np.allclose(canonical_correlations(A, A, nsig), [1.0], atol=1e-12)
    assert np.allclose(canonical_correlations(A, e[:, [2]], nsig), [0.0], atol=1e-12)
    # non-trivial metric: whitening must be applied before measuring angles
    nsig2 = np.linspace(0.2, 2.0, n)
    Aw = nsig2[:, None] * e[:, :1]
    Bw = nsig2[:, None] * Bmix
    assert np.allclose(canonical_correlations(Aw, Bw, nsig2), [np.sin(psi)], atol=1e-12)


@pytest.mark.parametrize("scheme_name", ["ladder", "bands"])
def test_residual_factor_monotone_and_inflation_psd(prod_model, scheme_name):
    from eftsbi.posterior import Posterior, no_ct_posterior

    scheme = dict(make_schemes(prod_model))[scheme_name]
    ref = no_ct_posterior(prod_model)
    lams = np.geomspace(5.0, 0.05, 25)          # decreasing cutoff
    r = []
    for lam in lams:
        post = Posterior(prod_model, scheme.B, scheme.sigma(lam))
        r.append(post.residual_factor)
        infl = post.theta_cov - ref.theta_cov
        assert np.linalg.eigvalsh(infl).min() > -1e-12
    r = np.array(r)
    assert np.all(r[1:] <= r[:-1] + 1e-12)
    assert np.all((0.0 <= r) & (r <= 1.0))
