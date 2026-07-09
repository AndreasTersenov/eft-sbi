"""Shared fixtures: the small validation model and counterterm schemes.

Conventions follow notes/derivation.md. Tests import `eftsbi` from the repo root.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


@pytest.fixture(scope="session")
def small_model():
    """p=2, n=12 model used for the brute-force grid gate (4-D grid must stay small)."""
    from eftsbi.model import (Model, band_scales, bump_contamination,
                              noise_sigma, normalize_contamination,
                              signal_matrix)

    k = band_scales(12, 0.05, 1.0)
    S = signal_matrix(k, k_pivot=0.3, p=2)
    nsig = noise_sigma(k, sigma_ref=0.3, slope=-0.5)
    u = normalize_contamination(bump_contamination(k, center=0.7, width=0.15), nsig)
    return Model(k=k, S=S, nsig=nsig, u=u, theta_star=np.array([0.8, -0.4]))


@pytest.fixture(scope="session")
def prod_model():
    """p=3, n=40 model (the production geometry) for machinery tests."""
    from eftsbi.model import (Model, band_scales, bump_contamination,
                              noise_sigma, normalize_contamination,
                              signal_matrix)

    k = band_scales(40, 0.02, 1.0)
    S = signal_matrix(k, k_pivot=0.2, p=3)
    nsig = noise_sigma(k, sigma_ref=0.3, slope=-0.5)
    u = normalize_contamination(bump_contamination(k, center=0.7, width=0.15), nsig)
    return Model(k=k, S=S, nsig=nsig, u=u, theta_star=np.array([0.8, -0.4, 0.15]))


def make_schemes(model, small=False):
    """The two counterterm schemes at matched K, as (name, scheme) pairs.

    small=True keeps K=2 so the joint (theta, alpha) space stays 4-D for the grid.
    """
    from eftsbi.model import BandScheme, LadderScheme

    if small:
        return [
            ("ladder", LadderScheme(model.k, K=2, sigma_nat=0.5)),
            ("bands", BandScheme(model.k, k_floor=0.7, m=2, sigma_nat=0.5)),
        ]
    return [
        ("ladder", LadderScheme(model.k, K=4, sigma_nat=0.5)),
        ("bands", BandScheme(model.k, k_floor=0.3, m=2, sigma_nat=0.5)),
    ]
