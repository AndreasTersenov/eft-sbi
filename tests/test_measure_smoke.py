"""Structural validation of the measurement drivers (the RESULTS.md plumbing).

The posterior machinery itself is gate-tested; these tests check the sweep logic:
shapes, finiteness, ranges, window extraction, and the monotonicities that are
guaranteed by the algebra (r non-increasing, M5 cost non-decreasing in gamma,
full-on confounding correlation non-decreasing in overlap).
"""
import numpy as np
import pytest

from conftest import make_schemes


@pytest.fixture(scope="module")
def sweep(prod_model):
    from eftsbi.measure import cutoff_sweep

    scheme = dict(make_schemes(prod_model))["bands"]
    lams = np.geomspace(3.0, 0.05, 16)
    return cutoff_sweep(prod_model, scheme, lams), lams


def test_cutoff_sweep_structure(sweep, prod_model):
    sw, lams = sweep
    p = prod_model.S.shape[1]
    assert sw["unit_bias"].shape == (16, p) and sw["sig"].shape == (16, p)
    for key in ("mahal_unit", "r", "track_slope", "z_unit", "corr_max",
                "top1_frac", "top2_frac", "align"):
        assert np.all(np.isfinite(sw[key])), key
    assert np.all(sw["r"][1:] <= sw["r"][:-1] + 1e-12)          # theorem-seed monotonicity
    assert np.all((sw["track_slope"] >= -1e-12) & (sw["track_slope"] <= 1.0 + 1e-9))
    assert np.all((sw["top1_frac"] >= 0) & (sw["top1_frac"] <= sw["top2_frac"] + 1e-12))
    assert np.all(sw["top2_frac"] <= 1 + 1e-12)
    assert np.all((sw["align"] >= 0) & (sw["align"] <= 1 + 1e-12))
    assert np.all(sw["corr_max"] >= 0) and np.all(sw["corr_max"] <= 1 + 1e-12)
    assert 0.0 < sw["overlap"] < 1.0
    # bias in posterior-sigma units never exceeds its theorem bound gamma*r
    mahal_signif = sw["mahal_unit"]
    assert np.all(mahal_signif <= sw["r"] + 1e-10)


def test_window_extraction_logic(sweep):
    from eftsbi.measure import window_bounds, window_mask

    sw, lams = sweep
    mask = window_mask(sw, gamma=3.0)
    wb = window_bounds(lams, mask)
    if wb is not None:
        lo, hi, npts = wb
        assert lo <= hi and npts == mask.sum()
    # crafted mask: bounds must bracket exactly the True entries
    crafted = np.zeros(16, bool)
    crafted[4:9] = True
    lo, hi, npts = window_bounds(lams, crafted)
    assert npts == 5 and lo == lams[8] and hi == lams[4]        # lams is decreasing
    assert window_bounds(lams, np.zeros(16, bool)) is None


def test_in_span_contamination_and_fraction(prod_model):
    from eftsbi.measure import in_span_contamination, span_fraction

    scheme = dict(make_schemes(prod_model))["bands"]
    frac = span_fraction(prod_model, scheme.B)
    assert 0.0 < frac <= 1.0
    m_in = in_span_contamination(prod_model, scheme.B)
    assert np.isclose(np.linalg.norm(m_in.u / m_in.nsig), 1.0)
    assert np.isclose(span_fraction(m_in, scheme.B), 1.0, atol=1e-12)


def test_overlap_sweep_monotonicities(prod_model):
    from eftsbi.measure import overlap_sweep

    res = overlap_sweep(prod_model, omegas=np.linspace(0.05, 0.95, 7),
                        gammas=[1.0, 3.0, 10.0],
                        sigmas=np.geomspace(1e-3, 1e3, 61))
    assert res["cost"].shape == (7, 3)
    # tighter bias requirement (larger gamma) can never get cheaper
    assert np.all(np.diff(res["cost"], axis=1) >= -1e-10)
    # full-on confounding correlation grows with geometric overlap
    assert np.all(np.diff(res["corr_on"]) >= -1e-10)
    assert np.all((res["corr_on"] >= 0) & (res["corr_on"] <= 1 + 1e-12))
    # omega_star is either NaN or within the sweep range, non-increasing in gamma
    os_ = res["omega_star"]
    finite = np.isfinite(os_)
    assert np.all((os_[finite] >= 0.05) & (os_[finite] <= 0.95))
    assert np.all(np.diff(os_[finite]) <= 1e-12)
