"""Gate 4: cutoff limits.

Lambda -> inf : every counterterm prior width -> 0, the discrepancy channel switches
                off, and the theta posterior recovers the no-counterterm GLS posterior.
Lambda -> 0  : every width -> inf; the theta posterior approaches the unstructured
                maximal-flexibility limit = flat-prior alpha, i.e. all information in
                the (whitened) template span projected out.

Both compared on mean (fixed data draw), covariance, and analytic bias.
"""
import numpy as np
import pytest

from conftest import make_schemes

LAM_HI = {"ladder": 1e3, "bands": 1e6}
LAM_LO = {"ladder": 0.02, "bands": 1e-4}


def _fixed_data(model, seed=11, gamma=2.0):
    rng = np.random.default_rng(seed)
    return (model.S @ model.theta_star + gamma * model.u
            + rng.normal(size=model.k.size) * model.nsig)


@pytest.mark.parametrize("scheme_name", ["ladder", "bands"])
def test_lambda_to_infinity_recovers_no_counterterm(prod_model, scheme_name):
    from eftsbi.posterior import Posterior, no_ct_posterior

    scheme = dict(make_schemes(prod_model))[scheme_name]
    post = Posterior(prod_model, scheme.B, scheme.sigma(LAM_HI[scheme_name]))
    ref = no_ct_posterior(prod_model)
    d = _fixed_data(prod_model)

    assert np.allclose(post.theta_cov, ref.theta_cov, rtol=1e-8)
    assert np.allclose(post.theta_mean(d), ref.theta_mean(d), rtol=1e-8, atol=1e-12)
    assert np.allclose(post.bias(2.0), ref.bias(2.0), rtol=1e-6, atol=1e-12)


@pytest.mark.parametrize("scheme_name", ["ladder", "bands"])
def test_lambda_to_zero_approaches_projection_limit(prod_model, scheme_name):
    from eftsbi.posterior import Posterior, projection_posterior

    scheme = dict(make_schemes(prod_model))[scheme_name]
    post = Posterior(prod_model, scheme.B, scheme.sigma(LAM_LO[scheme_name]))
    ref = projection_posterior(prod_model, scheme.B)
    d = _fixed_data(prod_model)

    assert np.allclose(post.theta_cov, ref.theta_cov, rtol=1e-6)
    assert np.allclose(post.theta_mean(d), ref.theta_mean(d), rtol=1e-6, atol=1e-10)
    assert np.allclose(post.bias(2.0), ref.bias(2.0), rtol=1e-5, atol=1e-10)
