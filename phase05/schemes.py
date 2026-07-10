"""Counterterm schemes in ell-space, in the WHITENED survey metric.

All schemes expose .B (whitened, unit-norm columns; coefficients are in SNR units)
and .sigma(Lam) — the duck-typed protocol eftsbi.measure.cutoff_sweep expects.
Stage-0 transplants: per-(pair, ell-band) indicators with power-counting priors
(m=2, m=4) and a per-pair derivative ladder. Designed scheme: PCA of the baryon
template family — minimal flexibility that still spans the physical contamination
(the overlap-minimization objective frozen in PLAN.md; construction is periphery).
"""
from dataclasses import dataclass, field

import numpy as np

from .survey import ell_bands, pair_indices, whitener

SIGMA_NAT = 5.0     # prior SNR allowed per unit-norm template channel at Lam = ell


@dataclass(frozen=True)
class EllScheme:
    B: np.ndarray                 # (n_d, K) whitened, unit-norm columns
    ell_scale: np.ndarray         # (K,) the ell governing each template's prior
    exponent: np.ndarray          # (K,) power-counting exponent per template
    sigma_nat: float = SIGMA_NAT

    def sigma(self, lam):
        return self.sigma_nat * (self.ell_scale / float(lam)) ** self.exponent


def make_ell_scheme(name, survey, model, cov=None, ell_floor=500.0,
                    ell_pivot=None, K_ladder=4, sigma_nat=SIGMA_NAT):
    """Stage-0 transplants on the whitened model. `model.k` must hold the
    band-major row ells; if cov is given, raw-space templates are whitened with
    it, otherwise model is assumed pre-whitened with identity noise (nsig=1) and
    templates are built directly in that space via the ell bookkeeping."""
    _, centers, _ = ell_bands(survey)
    pairs = pair_indices(survey.nbins)
    npairs = len(pairs)
    n_d = npairs * survey.nbands
    if model.k.size != n_d:
        raise ValueError("model rows do not match survey layout")
    Linv = whitener(cov) if cov is not None else None
    ell_pivot = ell_pivot or survey.lmax

    cols, scales, exps = [], [], []
    if name in ("bands_m2", "bands_m4"):
        m = 2 if name.endswith("2") else 4
        for b, ell in enumerate(centers):
            if ell < ell_floor:
                continue
            for p in range(npairs):
                v = np.zeros(n_d)
                v[b * npairs + p] = 1.0
                cols.append(v)
                scales.append(ell)
                exps.append(m)
    elif name == "ladder":
        for p in range(npairs):
            for j in range(K_ladder):
                v = np.zeros(n_d)
                for b, ell in enumerate(centers):
                    v[b * npairs + p] = (ell / ell_pivot) ** (2 * (j + 1))
                cols.append(v)
                scales.append(ell_pivot)
                exps.append(2 * (j + 1))
    else:
        raise ValueError(f"unknown scheme {name!r}")

    B = np.stack(cols, axis=1)
    if Linv is not None:
        B = Linv @ B
    B = B / np.linalg.norm(B, axis=0, keepdims=True)
    return EllScheme(B=B, ell_scale=np.array(scales, float),
                     exponent=np.array(exps, float), sigma_nat=sigma_nat)


@dataclass(frozen=True)
class PCAScheme:
    """Principal components of the (whitened) baryon template family.

    K chosen as the smallest number of PCs capturing >= var_target of the family
    variance. Prior dial: sigma_j(Lam) = sigma_nat * (ell_eff_j / Lam)^2 with
    ell_eff_j the |PC|^2-weighted mean row ell.
    """
    family: np.ndarray            # (n_d, n_fam) whitened templates
    row_ell: np.ndarray           # (n_d,) band-major row ells
    var_target: float = 0.95
    sigma_nat: float = SIGMA_NAT
    B: np.ndarray = field(init=False)
    ell_scale: np.ndarray = field(init=False)
    captured: float = field(init=False)

    def __post_init__(self):
        fam = self.family / np.linalg.norm(self.family, axis=0, keepdims=True)
        U, s, _ = np.linalg.svd(fam, full_matrices=False)
        frac = np.cumsum(s**2) / np.sum(s**2)
        K = int(np.searchsorted(frac, self.var_target) + 1)
        B = U[:, :K]
        ell_eff = (B**2 * self.row_ell[:, None]).sum(axis=0)
        object.__setattr__(self, "B", B)
        object.__setattr__(self, "ell_scale", ell_eff)
        object.__setattr__(self, "captured", float(frac[K - 1]))

    def sigma(self, lam):
        return self.sigma_nat * (self.ell_scale / float(lam)) ** 2
