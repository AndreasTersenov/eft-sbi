"""Phase-0.5 measurement drivers on top of the eftsbi instrument (unmodified).

directional_sweep generalizes stage-0's per-component gamma_max to arbitrary
theta-directions (P14 concerns combinations, e.g. an S8-like or shape direction).
blind_spot is the stage-0 theta-share / alpha-share decomposition on the whitened
model (nsig = 1)."""
import numpy as np

from eftsbi.measure import BIAS_CRIT, INFL_CRIT, signal_overlap
from eftsbi.posterior import Posterior, no_ct_posterior


def directional_sweep(model, scheme, lams, dirs, bias_crit=BIAS_CRIT,
                      infl_crit=INFL_CRIT):
    """gamma_max(Lambda) along each unit direction (columns of dirs).

    For direction e: window_e(Lambda) requires sigma_e(Lambda)/sigma_e^{noCT} - 1
    <= infl_crit; where admissible, gamma_max = bias_crit * sigma_e / |e . b(1)|.
    envelope = max over Lambda (0 where never admissible, inf if unbiased)."""
    dirs = np.asarray(dirs, float)
    ref = no_ct_posterior(model)
    s0 = np.sqrt(np.einsum("pd,pq,qd->d", dirs, ref.theta_cov, dirs))
    nd, L = dirs.shape[1], len(lams)
    gmax = np.zeros((nd, L))
    for l, lam in enumerate(lams):
        post = Posterior(model, scheme.B, scheme.sigma(lam))
        b = post.bias(1.0)
        se = np.sqrt(np.einsum("pd,pq,qd->d", dirs, post.theta_cov, dirs))
        be = np.abs(dirs.T @ b)
        ok = se / s0 - 1.0 <= infl_crit
        with np.errstate(divide="ignore"):
            g = bias_crit * se / be
        gmax[:, l] = np.where(ok, g, 0.0)
    return {"lams": np.asarray(lams, float), "gmax": gmax,
            "envelope": gmax.max(axis=1)}


def blind_spot(model, scheme, lam):
    """Who absorbs a unit-SNR contamination with the channel at cutoff lam:
    alpha_share = survey-metric amplitude the counterterms pick up,
    theta_share = amplitude absorbed into the parameter fit (invisible to the
    certificate). model must be pre-whitened (nsig = 1)."""
    post = Posterior(model, scheme.B, scheme.sigma(lam))
    Phi = scheme.B * post_sigma_vec(scheme, lam)[None, :]
    uw = model.u / model.nsig
    Sw = model.S / model.nsig[:, None]
    resp_a = Phi @ (post.Wa @ uw)
    resp_t = Sw @ post.bias(1.0)
    return {
        "signal_overlap": signal_overlap(model),
        "alpha_share": float(np.linalg.norm(resp_a)),
        "theta_share": float(np.linalg.norm(resp_t)),
        # signed projections onto u-hat: reveal anticorrelated overshoot (a
        # confounding signature: alpha overshoots along u, theta pulls against)
        "alpha_along_u": float(resp_a @ uw),
        "theta_along_u": float(resp_t @ uw),
    }


def post_sigma_vec(scheme, lam):
    return np.asarray(scheme.sigma(lam), float)
