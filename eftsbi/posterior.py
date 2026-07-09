"""Closed-form posteriors for the stage-0 model (notes/derivation.md, secs. 2-5).

All linear algebra is done in whitened data space (tilde = N^{-1/2} .) through the thin
SVD of the prior-weighted template matrix Phi = N^{-1/2} C Sigma_alpha^{1/2}; every
block below stays bounded for prior widths from 0 to infinity, so the same code covers
both Lambda limits without conditioning trouble.
"""
import numpy as np

from .geometry import orthonormal_basis


class _GLSPosterior:
    """theta | d ~ N(F^{-1} S~' M d~, F^{-1}) for a given PSD weight M (<= I)."""

    def __init__(self, model, Mmat):
        self.model = model
        self.Sw = model.S / model.nsig[:, None]
        self.uw = model.u / model.nsig
        self.M = Mmat
        self.F = self.Sw.T @ Mmat @ self.Sw
        self.theta_cov = np.linalg.inv(self.F)
        self.Wt = self.theta_cov @ self.Sw.T @ Mmat          # acts on whitened data

    def theta_mean(self, d):
        return self.Wt @ (d / self.model.nsig)

    def bias(self, gamma):
        """E[theta_hat] - theta* = gamma * F^{-1} S~' M u~ (exact, linear in gamma)."""
        return gamma * (self.Wt @ self.uw)

    @property
    def residual_factor(self):
        """r = ||M^{1/2} u~||: unabsorbed contamination fraction; ||bias||_F <= gamma*r."""
        return float(np.sqrt(max(0.0, self.uw @ (self.M @ self.uw))))


def no_ct_posterior(model):
    """Counterterm channel off (Lambda -> inf limit): plain GLS."""
    return _GLSPosterior(model, np.eye(model.k.size))


def projection_posterior(model, B):
    """Unstructured maximal-flexibility limit (Lambda -> 0): flat-prior alpha,
    i.e. all information in the whitened template span projected out."""
    Q = orthonormal_basis(B / model.nsig[:, None])
    return _GLSPosterior(model, np.eye(model.k.size) - Q @ Q.T)


class Posterior(_GLSPosterior):
    """Joint (theta, alpha~) posterior with naturalness prior widths sigma (per template).

    alpha~ = Sigma_alpha^{-1/2} alpha are the coefficients in naturalness units.
    """

    def __init__(self, model, B, sigma):
        sigma = np.asarray(sigma, dtype=float)
        self.Phi = (B * sigma[None, :]) / model.nsig[:, None]
        U, s, Vt = np.linalg.svd(self.Phi, full_matrices=False)
        self.w = s**2 / (1.0 + s**2)
        M = np.eye(model.k.size) - (U * self.w[None, :]) @ U.T
        super().__init__(model, M)

        # bounded helper blocks (derivation.md sec. 3/5):
        #   G = V diag(s/(1+s^2)) U',  H = V diag(1/(1+s^2)) V'
        G = (Vt.T * (s / (1.0 + s**2))[None, :]) @ U.T       # (K, n)
        H = (Vt.T * (1.0 / (1.0 + s**2))[None, :]) @ Vt      # (K, K)
        GS = G @ self.Sw                                     # (K, p)
        self.cross_cov = -self.theta_cov @ GS.T              # Sigma_theta,alpha~
        self.alpha_cov = H + GS @ self.theta_cov @ GS.T      # Sigma_alpha~,alpha~
        self.Wa = G @ (np.eye(model.k.size) - self.Sw @ self.Wt)   # mu_alpha~ = Wa d~
        self._U, self._s = U, s

    def alpha_mean(self, d):
        return self.Wa @ (d / self.model.nsig)

    def joint_mean(self, d):
        dw = d / self.model.nsig
        return np.concatenate([self.Wt @ dw, self.Wa @ dw])

    @property
    def joint_cov(self):
        return np.block([[self.theta_cov, self.cross_cov],
                         [self.cross_cov.T, self.alpha_cov]])

    @property
    def corr_theta_alpha(self):
        sd_t = np.sqrt(np.diag(self.theta_cov))
        sd_a = np.sqrt(np.diag(self.alpha_cov))
        return self.cross_cov / np.outer(sd_t, sd_a)

    # ---- certificate statistics (derivation.md sec. 5) ----

    def _cert_blocks(self, kind):
        """(TW, trTST) for q_T(d) = ||T mu_alpha~(d)||^2 + tr(T Sigma_a~a~ T')."""
        if kind == "nat":                                    # T = I: naturalness units
            return self.Wa, float(np.trace(self.alpha_cov))
        if kind == "data":                                   # T = Phi: sigma-units in data space
            U, w = self._U, self.w
            UwUt = (U * w[None, :]) @ U.T
            TW = UwUt @ (np.eye(self.model.k.size) - self.Sw @ self.Wt)
            US = UwUt @ self.Sw
            trTST = float(np.sum(w) + np.trace(US @ self.theta_cov @ US.T))
            return TW, trTST
        raise ValueError(f"unknown certificate kind {kind!r}")

    def cert_posterior_mean(self, d, kind="nat"):
        TW, trTST = self._cert_blocks(kind)
        v = TW @ (d / self.model.nsig)
        return float(v @ v) + trTST

    def cert_moments(self, gamma, kind="nat"):
        """Exact noise moments of q_T under truth (theta*, gamma u):
        mu ~ N(gamma TW u~, TW TW') and Gaussian quadratic-form identities."""
        TW, trTST = self._cert_blocks(kind)
        mbar = gamma * (TW @ self.uw)
        V = TW @ TW.T
        mean = float(mbar @ mbar) + float(np.trace(V)) + trTST
        var = 2.0 * float(np.sum(V * V)) + 4.0 * float(mbar @ (V @ mbar))
        return {"mean": mean, "var": var}
