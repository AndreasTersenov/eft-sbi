"""Gate 2: zero contamination (gamma=0) => bias consistent with zero.

(a) Exact: the posterior mean applied to noiseless uncontaminated data returns
    theta* exactly, and the fitted counterterm coefficients are exactly zero
    (the estimator's alpha-block annihilates the signal columns, W_a S = 0).
(b) Monte Carlo: noise-averaged posterior mean is consistent with theta* within
    4 standard errors, per component — checks the "linear estimator" claim end to end.
"""
import numpy as np
import pytest

from conftest import make_schemes


@pytest.mark.parametrize("scheme_name", ["ladder", "bands"])
def test_exact_unbiasedness_at_gamma_zero(prod_model, scheme_name):
    from eftsbi.posterior import Posterior

    scheme = dict(make_schemes(prod_model))[scheme_name]
    post = Posterior(prod_model, scheme.B, scheme.sigma(0.4))

    assert np.all(post.bias(0.0) == 0.0)

    d0 = prod_model.S @ prod_model.theta_star          # noiseless, gamma = 0
    mu = post.joint_mean(d0)
    p = prod_model.S.shape[1]
    assert np.allclose(mu[:p], prod_model.theta_star, rtol=1e-9, atol=1e-11)
    assert np.allclose(mu[p:], 0.0, atol=1e-10)


@pytest.mark.parametrize("scheme_name", ["ladder", "bands"])
def test_mc_bias_consistent_with_zero(prod_model, scheme_name):
    from eftsbi.posterior import Posterior

    scheme = dict(make_schemes(prod_model))[scheme_name]
    post = Posterior(prod_model, scheme.B, scheme.sigma(0.4))

    rng = np.random.default_rng(7)
    ndraw = 4000
    noise = rng.normal(size=(ndraw, prod_model.k.size)) * prod_model.nsig
    d = prod_model.S @ prod_model.theta_star + noise
    est = np.array([post.theta_mean(di) for di in d])

    err = est.mean(axis=0) - prod_model.theta_star
    sem = est.std(axis=0, ddof=1) / np.sqrt(ndraw)
    assert np.all(np.abs(err) < 4.0 * sem)
