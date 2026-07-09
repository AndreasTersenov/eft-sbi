"""Gate 3: counterterm span orthogonal to signal derivatives => zero theta-alpha
posterior correlation.

Orthogonality is in the N^{-1} inner product (the one the likelihood uses). The
derivation's corollary is also asserted: orthogonal counterterms leave the theta
posterior — mean, covariance, AND bias — exactly at the no-counterterm values.
Bias reduction can only be bought through S-C overlap (K&O confounding as identity).
"""
import numpy as np

from conftest import make_schemes


def test_orthogonal_span_decouples(prod_model):
    from eftsbi.geometry import canonical_correlations, orthogonalize_templates
    from eftsbi.posterior import Posterior, no_ct_posterior

    scheme = dict(make_schemes(prod_model))["ladder"]
    B_perp = orthogonalize_templates(prod_model, scheme.B)
    # construction sanity: spans really are orthogonal, templates not degenerate
    assert canonical_correlations(prod_model.S, B_perp, prod_model.nsig).max() < 1e-10
    assert np.all(np.linalg.norm(B_perp / prod_model.nsig[:, None], axis=0) > 1e-3)

    post = Posterior(prod_model, B_perp, scheme.sigma(0.4))
    ref = no_ct_posterior(prod_model)

    # zero posterior correlation between theta and the counterterm coefficients
    assert np.max(np.abs(post.corr_theta_alpha)) < 1e-10

    # corollary: theta posterior identical to the no-counterterm one
    assert np.allclose(post.theta_cov, ref.theta_cov, rtol=1e-10)
    rng = np.random.default_rng(3)
    d = (prod_model.S @ prod_model.theta_star + 2.0 * prod_model.u
         + rng.normal(size=prod_model.k.size) * prod_model.nsig)
    assert np.allclose(post.theta_mean(d), ref.theta_mean(d), rtol=1e-9, atol=1e-12)
    assert np.allclose(post.bias(2.0), ref.bias(2.0), rtol=1e-9, atol=1e-14)
