import numpy as np
import pytest

from pyrefra.utilities.intercept_times import Branch, ray_path
from pyrefra.utilities.plus_minus import plus_minus, report

V1, V2, DIP, L, H_A = 500., 2000., np.radians(5.), 60., 4.
IC = np.arcsin(V1 / V2)
H_B = H_A + L * np.sin(DIP)
X = np.arange(0., L + 0.1, 2.)


def times(direction):
    """Exact first arrivals over a planar refractor dipping towards +x."""
    if direction > 0:
        off, v_app, h = X, V1 / np.sin(IC + DIP), H_A
    else:
        off, v_app, h = L - X, V1 / np.sin(IC - DIP), H_B
    tau = 2 * h * np.cos(IC) / V1
    return np.minimum(off / V1, tau + off / v_app), v_app, tau


def branch(shot, direction):
    _, v_app, tau = times(direction)
    xs = 0. if direction > 0 else L
    b = Branch(shot, xs, direction, 0., max_layers=2)
    xc = tau / (1 / V1 - 1 / v_app)
    assert b.add_point(xs + direction * xc, xc / V1) is None
    assert b.add_point(xs + direction * L, tau + L / v_app) is None
    return b


def picks(direction, keep=None):
    t = times(direction)[0]
    sel = np.ones_like(X, bool) if keep is None else keep
    return {"rec_x": X[sel], "t": t[sel]}


def test_plus_minus_planar_dipping_refractor():
    res = plus_minus(branch(0, 1), branch(1, -1), picks(1), picks(-1),
                     tol=0.1)
    assert res.t_ab == pytest.approx(times(1)[0][-1])
    assert res.v1 == pytest.approx(V1)
    assert res.v2_from_fit
    # minus terms give V2 / cos(dip) (small bias of the method)
    assert res.v2 == pytest.approx(V2 / np.cos(DIP), rel=1e-6)
    val = res.valid
    assert len(val) > 10
    assert all(g.measured for g in val)
    # depths below the geophones: exact with the true V2, here within 1 %
    for g in val:
        assert g.depth == pytest.approx(H_A + g.x * np.sin(DIP), rel=0.01)
    # near the shots the first arrival is the direct wave: no depth there
    assert not np.isfinite(res.geophones[0].depth)
    assert "V2 = " in report(res)


def test_extrapolation_fills_missing_and_near_shot_geophones():
    keep = np.ones_like(X, bool)
    keep[10:13] = False                       # missing picks of shot A
    without = plus_minus(branch(0, 1), branch(1, -1), picks(1, keep),
                         picks(-1), tol=0.1)
    with_ext = plus_minus(branch(0, 1), branch(1, -1), picks(1, keep),
                          picks(-1), tol=0.1, extrapolate=True)
    assert len(with_ext.valid) == len(with_ext.geophones)
    assert len(with_ext.valid) > len(without.valid)
    assert any(not g.measured for g in with_ext.valid)
    # the straight extension is exact for a planar refractor
    for g in with_ext.valid:
        assert g.depth == pytest.approx(H_A + g.x * np.sin(DIP), rel=0.01)


def test_section_and_rays():
    res = plus_minus(branch(0, 1), branch(1, -1), picks(1), picks(-1),
                     tol=0.1)
    sec = res.section(0., L)
    assert sec.dips[0] == pytest.approx(np.degrees(np.arctan(np.sin(DIP))),
                                        abs=0.2)
    ray = ray_path(sec, 0., 50., 1)
    assert ray is not None
    with pytest.raises(ValueError):
        plus_minus(branch(0, 1).truncated(1), branch(1, -1), picks(1),
                   picks(-1))
