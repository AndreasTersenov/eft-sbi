"""Stage-0 linear-Gaussian model components (see notes/derivation.md, sec. 1).

d = S theta + C(Lambda) alpha + noise;  noise ~ N(0, diag(nsig^2));
truth d ~ N(S theta* + gamma u, N) with ||N^{-1/2} u|| = 1 so gamma is the
contamination's total SNR.
"""
from dataclasses import dataclass, field

import numpy as np


def band_scales(n, kmin, kmax):
    """Log-spaced band centers k_1 < ... < k_n."""
    return np.geomspace(kmin, kmax, n)


def signal_matrix(k, k_pivot=0.2, p=3):
    """Signal derivative columns: amplitude, tilt, running (a la A_s, n_s, alpha_s)."""
    x = np.log(k / k_pivot)
    cols = [np.ones_like(k), x, 0.5 * x**2]
    if not 1 <= p <= 3:
        raise ValueError("p must be 1, 2 or 3")
    return np.stack(cols[:p], axis=1)


def noise_sigma(k, sigma_ref=0.3, slope=-0.5):
    """Per-band noise std, decreasing with k (more modes at high k)."""
    return sigma_ref * (k / k[0]) ** slope


def bump_contamination(k, center=0.7, width=0.15):
    """Localized UV feature (raw shape; normalize with normalize_contamination)."""
    return np.exp(-0.5 * ((k - center) / width) ** 2)


def suppression_contamination(k, k_u=0.6):
    """Baryon-like smooth high-k suppression (raw shape)."""
    return -(k**2) / (k**2 + k_u**2)


def normalize_contamination(u, nsig):
    """Scale u to unit noise-metric norm: ||N^{-1/2} u|| = 1."""
    return u / np.linalg.norm(u / nsig)


@dataclass(frozen=True)
class Model:
    k: np.ndarray            # (n,) band scales
    S: np.ndarray            # (n, p) signal derivatives
    nsig: np.ndarray         # (n,) noise std per band (N diagonal)
    u: np.ndarray            # (n,) contamination shape, unit N^{-1/2} norm
    theta_star: np.ndarray   # (p,) true parameters


@dataclass(frozen=True)
class BandScheme:
    """Indicator template per band at k_i >= k_floor; naturalness width grows as the
    band passes the cutoff: sigma_i(Lambda) = sigma_nat * (k_i / Lambda)^m."""
    k: np.ndarray
    k_floor: float = 0.3
    m: int = 2
    sigma_nat: float = 0.5
    B: np.ndarray = field(init=False)
    kscales: np.ndarray = field(init=False)

    def __post_init__(self):
        idx = np.flatnonzero(self.k >= self.k_floor)
        if idx.size == 0:
            raise ValueError("k_floor leaves no counterterm bands")
        B = np.zeros((self.k.size, idx.size))
        B[idx, np.arange(idx.size)] = 1.0
        object.__setattr__(self, "B", B)
        object.__setattr__(self, "kscales", self.k[idx])

    def sigma(self, lam):
        return self.sigma_nat * (self.kscales / lam) ** self.m


@dataclass(frozen=True)
class LadderScheme:
    """EFT derivative ladder c_j(k) = (k/Lambda)^{step*(j+1)}, alpha_j ~ N(0, sigma_nat^2).
    Stored as fixed shapes B_j = k^{step*(j+1)} with the Lambda scaling absorbed into the
    prior width: sigma_j(Lambda) = sigma_nat * Lambda^{-step*(j+1)}."""
    k: np.ndarray
    K: int = 4
    sigma_nat: float = 0.5
    step: int = 2
    B: np.ndarray = field(init=False)
    exps: np.ndarray = field(init=False)

    def __post_init__(self):
        exps = self.step * (np.arange(self.K) + 1)
        object.__setattr__(self, "B", self.k[:, None] ** exps[None, :])
        object.__setattr__(self, "exps", exps)

    def sigma(self, lam):
        return self.sigma_nat * float(lam) ** (-self.exps.astype(float))
