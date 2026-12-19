"""Plus-minus with three layers: horizontal layers, exact first arrivals."""
import numpy as np
import pytest

from pyrefra.utilities.intercept_times import Branch, ray_path
from pyrefra.utilities.plus_minus import plus_minus, report

V = (500., 1500., 3000.)


def model(h1, h2):
    """Intercept times and crossover distances of the 3-layer model."""
    s = [1 / v for v in V]
    q = lambda j, k: np.sqrt(s[j]**2 - s[k]**2)          # noqa: E731
    tau1 = 2 * h1 * q(0, 1)
    tau2 = 2 * h1 * q(0, 2) + 2 * h2 * q(1, 2)
    x1 = tau1 / (s[0] - s[1])
    x2 = (tau2 - tau1) / (s[1] - s[2])
    return s, tau1, tau2, x1, x2


def times(x_shot, x, h1, h2):
    s, tau1, tau2, _, _ = model(h1, h2)
    off = np.abs(x - x_shot)
    return np.minimum.reduce([off * s[0], tau1 + off * s[1],
                              tau2 + off * s[2]])


def branch(shot, x_shot, d, length, h1, h2):
    s, tau1, tau2, x1, x2 = model(h1, h2)
    b = Branch(shot, x_shot, d, 0.)
    for off, t in ((x1, x1 * s[0]), (x2, tau1 + x2 * s[1]),
                   (length, tau2 + length * s[2])):
        assert b.add_point(x_shot + d * off, t) is None
    return b


def run(length, h1, h2, **kw):
    x = np.arange(0., length + 0.1, 2.)
    pk = [{"x": xs, "rec_x": x, "t": times(xs, x, h1, h2)}
          for xs in (0., length)]
    return plus_minus(branch(0, 0., 1, length, h1, h2),
                      branch(1, length, -1, length, h1, h2), pk[0], pk[1],
                      tol=0.1, n_layers=3, **kw)


def test_long_spread_interface_2_with_interpolated_h1():
    h1, h2, length = 3., 8., 120.
    _, _, _, x1, x2 = model(h1, h2)
    res = run(length, h1, h2)
    assert res.n_layers == 3
    i1, i2 = res.interfaces
    # interface 1: A and B on segment 1 near their own shot only
    assert i1.coverage["A"] == pytest.approx((x1, x2))
    assert i1.coverage["B"] == pytest.approx((length - x2, length - x1))
    assert i1.coverage["both"] is None and not i1.valid
    # interface 2: reciprocal in the middle
    assert i2.coverage["both"] == pytest.approx((x2, length - x2))
    # V2 without reciprocal times: apparent velocities (exact if horizontal)
    assert not i1.from_fit
    assert res.velocities == pytest.approx(list(V))
    assert i2.from_fit and i2.velocity == pytest.approx(V[2])
    # h1 from the intercept times below A and B
    assert np.ravel(res.h1_anchors) == pytest.approx([0., h1, length, h1])
    assert len(i2.valid) > 20
    for g in i2.valid:
        assert g.above == "interpolated" and g.measured
        assert g.thickness == pytest.approx(h2, rel=1e-6)
        assert g.depth == pytest.approx(h1 + h2, rel=1e-6)
    text = report(res)
    assert "three layers" in text and "Interface 2" in text


def test_complete_gives_both_interfaces_everywhere():
    h1, h2, length = 3., 8., 120.
    res = run(length, h1, h2, complete=True)
    i1, i2 = res.interfaces
    assert i1.from_fit and i1.velocity == pytest.approx(V[1])
    assert len(i1.valid) == len(i1.geophones)
    for g in i1.valid:
        assert g.depth == pytest.approx(h1, rel=1e-6)
    for g in i2.valid:
        assert g.above == "plus-minus"
        assert g.depth == pytest.approx(h1 + h2, rel=1e-6)
    sec = res.section(0., length)
    assert len(sec.interfaces) == 2
    assert ray_path(sec, 0., 100., 2) is not None


def test_short_spread_interface_1_only():
    h1, h2, length = 3., 8., 50.
    _, _, _, x1, x2 = model(h1, h2)
    res = run(length, h1, h2)
    i1, i2 = res.interfaces
    assert i1.coverage["both"] == pytest.approx((length - x2, x2))
    for g in i1.valid:
        assert g.depth == pytest.approx(h1, rel=1e-6)
    assert i2.coverage["both"] is None and not i2.valid


def test_two_layers_need_two_segments_three_need_three():
    b = Branch(0, 0., 1, 0.)
    b.add_point(10., 0.02)
    b.add_point(40., 0.04)
    c = Branch(1, 50., -1, 0.)
    c.add_point(40., 0.02)
    c.add_point(10., 0.04)
    pk = {"x": 0., "rec_x": np.array([20.]), "t": np.array([0.03])}
    with pytest.raises(ValueError):
        plus_minus(b, c, pk, pk, n_layers=3)
