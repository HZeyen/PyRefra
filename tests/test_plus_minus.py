import numpy as np
import pytest

from pyrefra.utilities.intercept_times import Branch, ray_path
from pyrefra.utilities.plus_minus import (crossover_distance, plus_minus,
                                          report)

V1, V2, DIP, L, H_A = 500., 2000., np.radians(5.), 60., 4.
IC = np.arcsin(V1 / V2)
X = np.arange(0., L + 0.1, 2.)


def depth(x):
    """Perpendicular depth of the planar refractor (deeper towards +x)."""
    return H_A + x * np.sin(DIP)


def times(x_shot, x=X):
    """Exact first arrivals of a shot at x_shot over the planar refractor."""
    d = np.where(x >= x_shot, 1., -1.)
    off = np.abs(x - x_shot)
    v_app = np.where(d > 0, V1 / np.sin(IC + DIP), V1 / np.sin(IC - DIP))
    tau = 2 * depth(x_shot) * np.cos(IC) / V1
    return np.minimum(off / V1, tau + off / v_app)


def branch(shot, x_shot, direction):
    v_app = V1 / np.sin(IC + direction * DIP)
    tau = 2 * depth(x_shot) * np.cos(IC) / V1
    b = Branch(shot, x_shot, direction, 0., max_layers=2)
    xc = tau / (1 / V1 - 1 / v_app)
    assert b.add_point(x_shot + direction * xc, xc / V1) is None
    assert b.add_point(x_shot + direction * L, tau + L / v_app) is None
    return b


def picks(x_shot, keep=None):
    t = times(x_shot)
    sel = np.ones_like(X, bool) if keep is None else keep
    return {"x": x_shot, "rec_x": X[sel], "t": t[sel]}


def run(**kw):
    return plus_minus(branch(0, 0., 1), branch(1, L, -1), picks(0.),
                      picks(L), tol=0.1, **kw)


def test_plus_minus_planar_dipping_refractor():
    res = run()
    assert res.t_ab == pytest.approx(times(0.)[-1])
    assert res.v1 == pytest.approx(V1)
    assert res.v2_from_fit
    # minus terms give V2 / cos(dip) (small bias of the method)
    assert res.v2 == pytest.approx(V2 / np.cos(DIP), rel=1e-6)
    val = res.valid
    assert len(val) > 10
    assert all(g.source == "measured" for g in val)
    for g in val:
        assert g.depth == pytest.approx(depth(g.x), rel=0.01)
    # near the shots the first arrival is the direct wave: no depth there
    assert not np.isfinite(res.geophones[0].depth)
    assert "V2 = " in report(res)


def test_straight_line_fills_missing_and_near_shot_geophones():
    keep = np.ones_like(X, bool)
    keep[10:13] = False                       # missing picks of shot A
    a = branch(0, 0., 1)
    without = plus_minus(a, branch(1, L, -1), picks(0., keep), picks(L),
                         tol=0.1)
    full = plus_minus(a, branch(1, L, -1), picks(0., keep), picks(L),
                      tol=0.1, complete=True)
    assert len(full.valid) == len(full.geophones)
    assert len(full.valid) > len(without.valid)
    assert {g.source for g in full.valid} == {"measured", "line"}
    for g in full.valid:                      # exact for a planar refractor
        assert g.depth == pytest.approx(depth(g.x), rel=0.01)


def test_offset_shots_give_phantom_times():
    off_a = (2, picks(-25.))                  # A' 25 m left of A
    off_b = (3, picks(L + 25.))               # B' 25 m right of B
    res = run(complete=True, offset_a=off_a, offset_b=off_b)
    oa = res.offsets["A'"]
    assert oa.usable and oa.n_overlap >= 2
    assert oa.scatter == pytest.approx(0., abs=1e-9)   # parallel curves
    # near A, the times of A come from A' (not from the straight line)
    near_a = [g for g in res.valid if g.x < crossover_distance(
        res.branch_a)]
    assert near_a and all(g.source_a == "phantom" for g in near_a)
    assert all(g.source in ("measured", "phantom") for g in res.valid)
    for g in res.valid:
        assert g.depth == pytest.approx(depth(g.x), rel=0.01)
    assert "delta" in report(res)


def test_offset_too_short_falls_back_to_the_line():
    # A' only 2 m before A: its first arrivals at the first geophones are
    # still direct waves -> straight line there
    res = run(complete=True, offset_a=(2, picks(-2.)))
    oa = res.offsets["A'"]
    assert oa.x_refracted > 0.
    sources = {g.source_a for g in res.valid if g.x < oa.x_refracted}
    assert sources == {"line"}


def test_centre_shot_checks_v1():
    res = run(centre=(5, picks(30.)))
    assert res.centre["left"] == pytest.approx(V1, rel=1e-6)
    assert res.centre["right"] == pytest.approx(V1, rel=1e-6)


def test_section_and_rays():
    res = run()
    sec = res.section(0., L)
    assert sec.dips[0] == pytest.approx(np.degrees(np.arctan(np.sin(DIP))),
                                        abs=0.2)
    assert ray_path(sec, 0., 50., 1) is not None
    with pytest.raises(ValueError):
        plus_minus(branch(0, 0., 1).truncated(1), branch(1, L, -1),
                   picks(0.), picks(L))
