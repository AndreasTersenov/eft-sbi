"""Phase-0.5 measurement plumbing: directional gamma_max + blind-spot shares.

Cross-validated against the stage-0 per-component helper: along the coordinate
axes, the directional envelope must equal eftsbi.measure.per_component_gamma_max.
"""
import numpy as np
import pytest

from conftest import make_schemes  # noqa: F401
from test_phase05_schemes import wmodel  # noqa: F401  (fixture reuse)


def test_directional_matches_per_component_on_axes(wmodel):  # noqa: F811
    from eftsbi.measure import cutoff_sweep, per_component_gamma_max
    from phase05.measure05 import directional_sweep
    from phase05.schemes import make_ell_scheme

    sv, model = wmodel[:2]
    sch = make_ell_scheme("bands_m2", sv, model)
    lams = np.geomspace(3e4, 200, 12)

    sw = cutoff_sweep(model, sch, lams)
    ref = per_component_gamma_max(sw)

    ds = directional_sweep(model, sch, lams, np.eye(3))
    assert ds["gmax"].shape == (3, 12)
    assert np.allclose(ds["envelope"], ref, rtol=1e-9)


def test_directional_general_direction_bounds(wmodel):  # noqa: F811
    from phase05.measure05 import directional_sweep
    from phase05.schemes import make_ell_scheme

    sv, model = wmodel[:2]
    sch = make_ell_scheme("bands_m2", sv, model)
    lams = np.geomspace(3e4, 200, 8)
    rng = np.random.default_rng(4)
    dirs = rng.normal(size=(3, 4))
    dirs /= np.linalg.norm(dirs, axis=0)
    ds = directional_sweep(model, sch, lams, dirs)
    assert np.all(ds["gmax"] >= 0)
    assert np.all(np.isfinite(ds["envelope"]) | np.isinf(ds["envelope"]))


def test_blind_spot_shares(wmodel):  # noqa: F811
    from phase05.measure05 import blind_spot
    from phase05.schemes import make_ell_scheme

    sv, model = wmodel[:2]
    sch = make_ell_scheme("bands_m2", sv, model)
    bs = blind_spot(model, sch, lam=200.0)
    assert 0.0 <= bs["signal_overlap"] <= 1.0 + 1e-12
    assert bs["alpha_share"] >= 0 and bs["theta_share"] >= 0
    # with the channel fully on, the two shares account for most of a unit-SNR u
    assert 0.3 < bs["alpha_share"] + bs["theta_share"] < 2.0
