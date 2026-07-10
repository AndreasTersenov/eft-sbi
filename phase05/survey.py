"""Euclid-like tomographic survey: n(z) bins, band powers, Knox covariance, whitener.

Free-periphery choices logged in log/2026-07-10-phase05-setup.md. Data-vector
flattening is BAND-MAJOR: index = band * npairs + pair, so the Gaussian covariance
is exactly block-diagonal in contiguous (npairs x npairs) band blocks.
"""
from dataclasses import dataclass

import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import erf

ARCMIN_PER_SR = (180.0 * 60.0 / np.pi) ** 2


@dataclass(frozen=True)
class Survey:
    fsky: float = 0.36
    ngal_total: float = 30.0      # gal / arcmin^2, all bins
    sigma_eps: float = 0.26       # shape noise per component
    nbins: int = 3
    z0: float = 0.64              # n(z) ∝ z^2 exp(-(z/z0)^1.5), median z ~ 0.9
    sigma_z0: float = 0.05        # photo-z scatter sigma_z0 * (1+z)
    lmin: float = 100.0
    lmax: float = 5000.0
    nbands: int = 20


def zgrid_default(zmax=4.0, nz=800):
    return np.linspace(1e-3, zmax, nz)


def nz_overall(z, z0):
    n = z**2 * np.exp(-((z / z0) ** 1.5))
    return n / np.trapezoid(n, z)


def bin_edges_equal_counts(survey, z):
    n = nz_overall(z, survey.z0)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (n[1:] + n[:-1]) * np.diff(z))])
    cdf /= cdf[-1]
    qs = np.linspace(0.0, 1.0, survey.nbins + 1)
    return np.interp(qs, cdf, z)


def bin_nz(survey, z):
    """True-z distributions of photo-z-selected equal-count bins, each normalized."""
    edges = bin_edges_equal_counts(survey, z)
    n = nz_overall(z, survey.z0)
    sz = survey.sigma_z0 * (1.0 + z)
    out = np.empty((survey.nbins, z.size))
    for i in range(survey.nbins):
        sel = 0.5 * (erf((edges[i + 1] - z) / (np.sqrt(2) * sz))
                     - erf((edges[i] - z) / (np.sqrt(2) * sz)))
        ni = n * sel
        out[i] = ni / np.trapezoid(ni, z)
    return out


def ell_bands(survey):
    """(edges, centers, nmodes) with nmodes = sum of (2l+1) per band (before f_sky)."""
    edges = np.geomspace(survey.lmin, survey.lmax, survey.nbands + 1)
    centers = np.sqrt(edges[:-1] * edges[1:])
    ints = np.floor(edges).astype(int)
    nmodes = np.array([
        float(np.sum(2 * np.arange(lo, hi) + 1)) for lo, hi in zip(ints[:-1], ints[1:])])
    return edges, centers, nmodes


def pair_indices(nbins):
    return [(i, j) for i in range(nbins) for j in range(i, nbins)]


def shape_noise(survey):
    """Per-bin noise power N_ii = sigma_eps^2 / nbar_i  [sr]."""
    nbar = (survey.ngal_total / survey.nbins) * ARCMIN_PER_SR
    return np.full(survey.nbins, survey.sigma_eps**2 / nbar)


def knox_covariance(cls_bands, noise_diag, survey):
    """Gaussian band-power covariance, band-major block-diagonal.

    cls_bands: (npairs, nbands) fiducial band powers; noise_diag: (nbins,).
    Cov[(ij),(kl)] = (Chat_ik Chat_jl + Chat_il Chat_jk) / (f_sky * nmodes_band).
    """
    pairs = pair_indices(survey.nbins)
    npairs = len(pairs)
    _, _, nmodes = ell_bands(survey)
    n_d = npairs * survey.nbands
    cov = np.zeros((n_d, n_d))
    for b in range(survey.nbands):
        chat = np.zeros((survey.nbins, survey.nbins))
        for p, (i, j) in enumerate(pairs):
            chat[i, j] = chat[j, i] = cls_bands[p, b]
        chat[np.diag_indices_from(chat)] += noise_diag
        block = np.empty((npairs, npairs))
        for a, (i, j) in enumerate(pairs):
            for c, (k, l) in enumerate(pairs):
                block[a, c] = chat[i, k] * chat[j, l] + chat[i, l] * chat[j, k]
        sl = slice(b * npairs, (b + 1) * npairs)
        cov[sl, sl] = block / (survey.fsky * nmodes[b])
    return cov


def whitener(cov):
    """L^{-1} with L the lower Cholesky factor: Linv @ cov @ Linv.T = I."""
    L = np.linalg.cholesky(cov)
    return solve_triangular(L, np.eye(cov.shape[0]), lower=True)


def build_whitened_model(cov, S_raw, u_raw, ell_index, theta_star=None):
    """Pre-whiten all inputs with the survey metric and wrap in eftsbi.Model(nsig=1).

    This uses the instrument unmodified: the N^{-1} inner product of eftsbi becomes
    the full survey-covariance metric. u is normalized to unit whitened norm so that
    gamma = total survey SNR of the contamination (stage-0 convention).
    """
    from eftsbi.model import Model

    Linv = whitener(cov)
    Sw = Linv @ S_raw
    uw = Linv @ u_raw
    uw = uw / np.linalg.norm(uw)
    n_d = cov.shape[0]
    if theta_star is None:
        theta_star = np.zeros(S_raw.shape[1])
    return Model(k=np.asarray(ell_index, float), S=Sw, nsig=np.ones(n_d),
                 u=uw, theta_star=np.asarray(theta_star, float))
