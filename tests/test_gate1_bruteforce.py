"""Gate 1: closed-form joint posterior == brute-force grid posterior (small case).

The brute force is mechanical: evaluate the unnormalized log posterior
    logp(theta, a) = -1/2 ||d - S theta - C diag(sigma) a||^2_{N^-1} - 1/2 ||a||^2
pointwise on a 4-D grid (p=2 cosmology dims x K=2 whitened counterterm coefficients),
normalize by summation, and take moments. No posterior algebra from eftsbi is reused
beyond choosing the grid window. Validates the joint mean AND the full joint covariance
(hence also the theta-alpha cross block used by M4/M5).
"""
import numpy as np
import pytest

from conftest import make_schemes

NPTS = 41      # grid points per dimension
HALF = 9.0     # window half-width in posterior sigmas (boundary density ~ e^{-40.5})


def brute_force_moments(model, B, sigma, d, center, window_cov):
    """Grid posterior moments over beta = (theta, a-whitened). Chunked over axis 0.

    The lattice lives in the eigenbasis of window_cov (the posterior is a thin ridge —
    the ladder templates are near-collinear — so an axis-aligned lattice undersamples
    transverse to the ridge). Only the lattice GEOMETRY uses the closed form; the
    density is evaluated from the model definition, and the boundary-face assertion
    fails the test if the window does not actually cover the posterior.
    """
    X = np.hstack([model.S, B * sigma[None, :]])      # (n, 4): d = X beta + noise
    Xw = X / model.nsig[:, None]
    dw = d / model.nsig
    q = X.shape[1]
    lam, V = np.linalg.eigh(window_cov)
    E = V * np.sqrt(lam)[None, :]                     # beta = center + E z, z ~ isotropic
    axes = [np.linspace(-HALF, HALF, NPTS)] * q
    grids = np.meshgrid(*axes, indexing="ij")
    z = np.stack([g.ravel() for g in grids], axis=1)             # (NPTS^4, 4)
    beta = center[None, :] + z @ E.T

    logp = np.empty(beta.shape[0])
    for i0 in range(NPTS):                                        # chunk to bound memory
        sl = slice(i0 * NPTS**3, (i0 + 1) * NPTS**3)
        r = dw[None, :] - beta[sl] @ Xw.T                         # residuals, direct
        logp[sl] = -0.5 * np.sum(r * r, axis=1) - 0.5 * np.sum(beta[sl, 2:] ** 2, axis=1)

    logp -= logp.max()
    # posterior must be interior to the grid: max log-density on any boundary face
    lp4 = logp.reshape((NPTS,) * q)
    for ax in range(q):
        for face in (0, -1):
            assert np.take(lp4, face, axis=ax).max() < -35.0, "grid window too narrow"
    w = np.exp(logp)
    w /= w.sum()
    mean = w @ beta
    dev = beta - mean
    cov = (dev * w[:, None]).T @ dev
    return mean, cov


@pytest.mark.parametrize("scheme_name", ["ladder", "bands"])
def test_joint_posterior_matches_grid(small_model, scheme_name):
    from eftsbi.posterior import Posterior

    scheme = dict(make_schemes(small_model, small=True))[scheme_name]
    Lam = 0.5
    post = Posterior(small_model, scheme.B, scheme.sigma(Lam))

    rng = np.random.default_rng(42)
    gamma = 1.5
    d = (small_model.S @ small_model.theta_star + gamma * small_model.u
         + rng.normal(size=small_model.k.size) * small_model.nsig)

    mean_cf = post.joint_mean(d)
    cov_cf = post.joint_cov
    sig_cf = np.sqrt(np.diag(cov_cf))

    mean_bf, cov_bf = brute_force_moments(
        small_model, scheme.B, scheme.sigma(Lam), d, mean_cf, cov_cf)

    assert np.all(np.abs(mean_cf - mean_bf) < 1e-5 * sig_cf)
    assert np.all(np.abs(cov_cf - cov_bf) < 1e-4 * np.outer(sig_cf, sig_cf))
