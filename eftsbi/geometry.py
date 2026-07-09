"""Span geometry in the whitened (N^{-1}) metric (derivation.md, sec. 6)."""
import numpy as np


def orthonormal_basis(Xw, rtol=1e-12):
    """Orthonormal basis of the column span of a whitened matrix (rank-safe)."""
    U, s, _ = np.linalg.svd(Xw, full_matrices=False)
    if s.size == 0 or s[0] == 0.0:
        return U[:, :0]
    return U[:, s > rtol * s[0]]


def canonical_correlations(A, B, nsig):
    """Cosines of the principal angles between span(A) and span(B) under N^{-1}.

    Returns singular values in [0, 1], length min(rank A, rank B), descending.
    """
    Qa = orthonormal_basis(A / nsig[:, None])
    Qb = orthonormal_basis(B / nsig[:, None])
    sv = np.linalg.svd(Qa.T @ Qb, compute_uv=False)
    return np.clip(sv, 0.0, 1.0)


def orthogonalize_templates(model, B):
    """Project template columns off span(S) in the N^{-1} inner product (gate 3)."""
    Sw = model.S / model.nsig[:, None]
    Qs = orthonormal_basis(Sw)
    Bw = B / model.nsig[:, None]
    Bw_perp = Bw - Qs @ (Qs.T @ Bw)
    return Bw_perp * model.nsig[:, None]
