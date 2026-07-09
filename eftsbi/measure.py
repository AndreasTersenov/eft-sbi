"""Measurement drivers for M1-M5 (PLAN.md). All quantities are exact closed forms
evaluated on cutoff / geometry grids; no sampling anywhere.
"""
from dataclasses import replace

import numpy as np

from .geometry import orthonormal_basis
from .posterior import Posterior, no_ct_posterior

BIAS_CRIT = 0.25   # window: max_i |bias_i| <= BIAS_CRIT * sigma_i(Lambda)  ("bias << stat")
INFL_CRIT = 0.50   # window: max_i sigma_i(Lambda)/sigma_i(no-CT) - 1 <= INFL_CRIT


def in_span_contamination(model, B):
    """Contamination projected into the (whitened) counterterm span, re-normalized —
    the 'within the span closure' case of P10a."""
    Q = orthonormal_basis(B / model.nsig[:, None])
    uw = model.u / model.nsig
    uin = Q @ (Q.T @ uw)
    return replace(model, u=(uin / np.linalg.norm(uin)) * model.nsig)


def span_fraction(model, B):
    """||P_span u~||^2: fraction of contamination power inside the counterterm span."""
    Q = orthonormal_basis(B / model.nsig[:, None])
    uw = model.u / model.nsig
    return float(np.sum((Q.T @ uw) ** 2))


def degenerate_direction(model, B):
    """theta-direction most degenerate with the counterterm span (M3 prediction):
    a1 = F0^{-1} S~' y1 with y1 the top canonical vector of span(S~) vs span(B~)."""
    Sw = model.S / model.nsig[:, None]
    Qs = orthonormal_basis(Sw)
    Qc = orthonormal_basis(B / model.nsig[:, None])
    Uc, sv, _ = np.linalg.svd(Qs.T @ Qc)
    y1 = Qs @ Uc[:, 0]
    a1 = np.linalg.inv(Sw.T @ Sw) @ (Sw.T @ y1)
    return a1 / np.linalg.norm(a1), float(np.clip(sv[0], 0, 1))


def cutoff_sweep(model, scheme, lams):
    """Exact per-Lambda summaries feeding M1-M4."""
    ref = no_ct_posterior(model)
    sig0 = np.sqrt(np.diag(ref.theta_cov))
    a1, overlap = degenerate_direction(model, scheme.B)
    z1 = a1 / sig0
    z1 /= np.linalg.norm(z1)                      # predicted inflation eigvec, z-coords

    L, p = len(lams), model.S.shape[1]
    out = {
        "lams": np.asarray(lams, float),
        "unit_bias": np.empty((L, p)), "sig": np.empty((L, p)),
        "mahal_unit": np.empty(L), "r": np.empty(L),
        "track_slope": np.empty(L), "z_unit": np.empty(L),
        "corr_max": np.empty(L),
        "top1_frac": np.empty(L), "top2_frac": np.empty(L), "align": np.empty(L),
        "sig0": sig0, "unit_bias0": ref.bias(1.0),
        "mahal_unit0": float(np.sqrt(ref.bias(1.0) @ ref.F @ ref.bias(1.0))),
        "overlap": overlap,
    }
    for i, lam in enumerate(lams):
        post = Posterior(model, scheme.B, scheme.sigma(lam))
        ub = post.bias(1.0)
        out["unit_bias"][i] = ub
        out["sig"][i] = np.sqrt(np.diag(post.theta_cov))
        out["mahal_unit"][i] = np.sqrt(max(0.0, ub @ (post.F @ ub)))
        out["r"][i] = post.residual_factor
        m0n, m1n = post.cert_moments(0.0, "nat"), post.cert_moments(1.0, "nat")
        m0d, m1d = post.cert_moments(0.0, "data"), post.cert_moments(1.0, "data")
        out["track_slope"][i] = m1d["mean"] - m0d["mean"]     # dE[q_data]/d(gamma^2)
        out["z_unit"][i] = (m1n["mean"] - m0n["mean"]) / np.sqrt(m0n["var"])
        out["corr_max"][i] = float(np.max(np.abs(post.corr_theta_alpha)))

        infl_z = (post.theta_cov - ref.theta_cov) / np.outer(sig0, sig0)
        evals, evecs = np.linalg.eigh(infl_z)
        tot = max(evals.sum(), 1e-300)
        out["top1_frac"][i] = evals[-1] / tot
        out["top2_frac"][i] = (evals[-1] + evals[-2]) / tot
        out["align"][i] = abs(evecs[:, -1] @ z1)
    return out


def window_mask(sweep, gamma, bias_crit=BIAS_CRIT, infl_crit=INFL_CRIT):
    """Boolean over the Lambda grid: bias small vs CURRENT stat error AND bounded
    variance inflation vs the no-counterterm posterior."""
    signif = gamma * np.abs(sweep["unit_bias"]) / sweep["sig"]
    infl = sweep["sig"] / sweep["sig0"][None, :] - 1.0
    return (signif.max(axis=1) <= bias_crit) & (infl.max(axis=1) <= infl_crit)


def window_bounds(lams, mask):
    """(lam_lo, lam_hi, n_points) of the admissible set, or None if empty."""
    lams = np.asarray(lams, float)
    if not mask.any():
        return None
    sel = lams[mask]
    return (float(sel.min()), float(sel.max()), int(mask.sum()))


def signal_overlap(model):
    """||P_span(S~) u~||: fraction of contamination amplitude that mimics signal.
    Governs the certificate blind spot (theta absorbs this part, alpha never sees it)."""
    Sw = model.S / model.nsig[:, None]
    Qs = orthonormal_basis(Sw)
    return float(np.linalg.norm(Qs.T @ (model.u / model.nsig)))


def frontier_scalars(sweep, gammas, bias_crit=BIAS_CRIT, infl_crit=INFL_CRIT):
    """Window-existence scalars, exact in gamma.

    A1   = min over {Lambda : inflation <= infl_crit} of the gamma=1 worst-component
           bias significance. Since significance is exactly linear in gamma and the
           inflation-admissible set is gamma-independent, a window exists at gamma
           iff gamma * A1 <= bias_crit, i.e. gamma_max = bias_crit / A1.
    B(g) = min inflation over {Lambda : bias criterion met at gamma=g} — how much
           conservatism the bias target forces (inf if bias never met).
    """
    unit_signif = (np.abs(sweep["unit_bias"]) / sweep["sig"]).max(axis=1)
    infl_max = (sweep["sig"] / sweep["sig0"][None, :] - 1.0).max(axis=1)
    ok_infl = infl_max <= infl_crit
    A1 = float(unit_signif[ok_infl].min()) if ok_infl.any() else np.inf
    gamma_max = bias_crit / A1 if A1 > 0 else np.inf
    B = {}
    for g in gammas:
        ok_bias = g * unit_signif <= bias_crit
        B[g] = float(infl_max[ok_bias].min()) if ok_bias.any() else np.inf
    return {"A1": A1, "gamma_max": float(gamma_max), "B": B}


def per_component_gamma_max(sweep, bias_crit=BIAS_CRIT, infl_crit=INFL_CRIT):
    """gamma_max separately per theta direction: window_i = {Lambda : |b_i| <=
    bias_crit * sigma_i AND inflation_i <= infl_crit}. Directions unconfounded with
    the counterterm span can retain a window at much larger gamma than the joint one
    (localized conservatism, M3, turned into a tolerance number). gamma_max = 0 means
    the inflation cap fails at every Lambda, so no window exists at any gamma."""
    unit_signif = np.abs(sweep["unit_bias"]) / sweep["sig"]
    infl = sweep["sig"] / sweep["sig0"][None, :] - 1.0
    p = unit_signif.shape[1]
    out = np.empty(p)
    for i in range(p):
        ok = infl[:, i] <= infl_crit
        a1 = unit_signif[ok, i].min() if ok.any() else np.inf
        out[i] = bias_crit / a1 if a1 > 0 else np.inf
    return out


def overlap_sweep(model, omegas, gammas, sigmas=None,
                  bias_crit=BIAS_CRIT, infl_crit=INFL_CRIT):
    """M5: pure K&O geometry. Single counterterm template q(omega) at controlled
    overlap omega with span(S~); contamination u = q(omega) (fully absorbable, so
    every residual bias is removable and the only question is the theta-space cost).
    The prior width sigma IS the cutoff dial (all Lambda-dependence enters through it).

    Returns cost[omega, gamma] = minimal variance inflation subject to the bias
    criterion, corr_on[omega] = max |corr(theta, alpha)| with the channel fully on,
    and omega_star per gamma = largest omega whose cost stays within infl_crit.
    """
    if sigmas is None:
        sigmas = np.geomspace(1e-3, 1e3, 141)
    Sw = model.S / model.nsig[:, None]
    uw = model.u / model.nsig
    Qs = orthonormal_basis(Sw)
    us = Qs @ (Qs.T @ uw)
    e_s = us / np.linalg.norm(us)                 # "dangerous" direction, in span(S~)
    e_p = uw - us
    e_p /= np.linalg.norm(e_p)                    # orthogonal complement direction
    ref = no_ct_posterior(model)
    sig0 = np.sqrt(np.diag(ref.theta_cov))

    no, ng = len(omegas), len(gammas)
    cost = np.full((no, ng), np.inf)
    corr_on = np.zeros(no)
    for i, om in enumerate(omegas):
        q = om * e_s + np.sqrt(1.0 - om**2) * e_p
        m_om = replace(model, u=q * model.nsig)   # ||u~|| = 1 by construction
        B1 = (q * model.nsig)[:, None]
        ub = np.empty((len(sigmas), model.S.shape[1]))
        sig = np.empty_like(ub)
        infl_max = np.empty(len(sigmas))
        for j, s in enumerate(sigmas):
            post = Posterior(m_om, B1, np.array([s]))
            ub[j] = post.bias(1.0)
            sig[j] = np.sqrt(np.diag(post.theta_cov))
            infl_max[j] = (sig[j] / sig0 - 1.0).max()
            if j == len(sigmas) - 1:
                corr_on[i] = float(np.max(np.abs(post.corr_theta_alpha)))
        for g, gamma in enumerate(gammas):
            ok = (gamma * np.abs(ub) / sig).max(axis=1) <= bias_crit
            if ok.any():
                cost[i, g] = infl_max[ok].min()

    omegas = np.asarray(omegas, float)
    omega_star = np.array([
        omegas[cost[:, g] <= infl_crit].max() if (cost[:, g] <= infl_crit).any() else np.nan
        for g in range(ng)])
    return {"omegas": omegas, "gammas": np.asarray(gammas, float),
            "cost": cost, "corr_on": corr_on, "omega_star": omega_star}
