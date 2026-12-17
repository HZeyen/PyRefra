import numpy as np
import pytest

from pyrefra.utilities.intercept_times import (MAX_LAYERS, Branch,
                                               anchor_time, build_section,
                                               combined_misfit, directions,
                                               misfit, ray_path, report)

V = (400., 1500., 3000.)
H = (3., 8.)


def travel_times(off, v=V, h=H, t0=0.):
    """Exact first arrivals over horizontal layers."""
    s = 1 / np.asarray(v)
    lines = [s[0] * off]
    for k in range(1, len(v)):
        tau = sum(2 * h[j] * np.sqrt(s[j]**2 - s[k]**2) for j in range(k))
        lines.append(tau + s[k] * off)
    return t0 + np.min(lines, axis=0)


def branch_through_layers(x_shot, direction, t0=0.):
    """Branch whose breakpoints are the exact crossover points."""
    b = Branch(0, x_shot, direction, t0)
    s = 1 / np.asarray(V)
    taus = [0.] + [sum(2 * H[j] * np.sqrt(s[j]**2 - s[k]**2)
                       for j in range(k)) for k in range(1, len(V))]
    for k in range(1, len(V)):
        xc = (taus[k] - taus[k-1]) / (s[k-1] - s[k])
        assert b.add_point(x_shot + direction * xc,
                           t0 + taus[k] + s[k] * xc) is None
    off_end = 200.
    assert b.add_point(x_shot + direction * off_end,
                       t0 + travel_times(np.array([off_end]))[0]) is None
    return b


@pytest.mark.parametrize("direction", [1, -1])
def test_model_recovers_layers(direction):
    b = branch_through_layers(50., direction, t0=0.002)
    layers = b.model()
    assert [round(lay["velocity"]) for lay in layers] == list(V)
    assert layers[0]["thickness"] == pytest.approx(H[0])
    assert layers[1]["thickness"] == pytest.approx(H[1])
    assert layers[2]["thickness"] is None
    assert layers[2]["top"] == pytest.approx(sum(H))


def test_predict_and_misfit_zero_on_exact_picks():
    b = branch_through_layers(0., 1)
    x = np.linspace(1., 150., 40)
    t = travel_times(x)
    assert b.predict(x) == pytest.approx(t)
    res, mae, rms = misfit(b, np.r_[-5., x], np.r_[1., t])
    assert len(res) == 40          # pick behind the shot ignored
    assert mae == pytest.approx(0., abs=1e-12)
    res2, mae2, rms2 = misfit(b, x, t + 0.001)
    assert mae2 == pytest.approx(0.001) and rms2 == pytest.approx(0.001)
    assert combined_misfit([res, res2])[2] == 80


def test_constraints():
    b = Branch(3, 100., -1, 0.)
    assert "left" in b.check_point(110., 0.01)      # wrong side
    assert "increase" in b.check_point(90., -0.01)  # time decreasing
    assert b.add_point(90., 0.02) is None           # 500 m/s
    assert "not higher" in b.add_point(80., 0.045)  # 400 m/s: refused
    assert b.add_point(80., 0.025) is None          # 2000 m/s
    b.remove_point()
    b.remove_point()
    b.remove_point()                                # anchor stays
    assert b.points == [(100., 0.)]


def test_move_point():
    b = Branch(3, 100., -1, 0.)
    assert b.add_point(90., 0.02) is None           # 500 m/s
    assert b.add_point(70., 0.03) is None           # 2000 m/s
    assert "start point" in b.move_point(0, 99., 0.)
    assert "left" in b.move_point(1, 65., 0.02)     # beyond the next point
    assert "not higher" in b.move_point(1, 90., 0.005)  # layer 2 too slow
    assert b.points == [(100., 0.), (90., 0.02), (70., 0.03)]
    assert b.move_point(1, 92., 0.016) is None
    assert b.points[1] == (92., 0.016)
    assert np.allclose(b.velocities(), [500., 22. / 0.014])


def test_anchor_and_directions():
    rec = np.array([0., 2., 4., 6.])
    t = np.array([0.003, 0.01, 0.02, 0.03])
    assert anchor_time(rec, t, 0., 0.5) == 0.003
    assert anchor_time(rec, t, 1., 0.5) == 0.
    assert directions(rec, 0., 0.5) == [1]
    assert directions(rec, 6., 0.5) == [-1]
    assert directions(rec, 3., 0.5) == [1, -1]


def two_segment_branch(shot, x_shot, direction, v1, v2, tau, far=100.):
    b = Branch(shot, x_shot, direction, 0.)
    xc = tau / (1 / v1 - 1 / v2)
    assert b.add_point(x_shot + direction * xc, xc / v1) is None
    assert b.add_point(x_shot + direction * far, tau + far / v2) is None
    return b


def test_dipping_refractor_from_reciprocal_pair():
    v1, v2, dip, length = 500., 2000., np.radians(5.), 100.
    ic = np.arcsin(v1 / v2)
    h_a = 4.                                   # perpendicular depth at A
    h_b = h_a + length * np.sin(dip)           # deeper towards +x
    fwd = two_segment_branch(0, 0., 1, v1, v1 / np.sin(ic + dip),
                             2 * h_a * np.cos(ic) / v1, far=length)
    rev = two_segment_branch(1, length, -1, v1, v1 / np.sin(ic - dip),
                             2 * h_b * np.cos(ic) / v1, far=length)
    # apparent velocities differ, the true one is recovered
    assert fwd.velocities()[1] < v2 < rev.velocities()[1]
    sec = build_section([fwd, rev], 0., length)
    assert sec.velocities[1]["velocity"] == pytest.approx(v2)
    assert sec.velocities[1]["pairs"] == 1
    (xa, za), (xb, zb) = sec.depth_points[1]
    assert za == pytest.approx(h_a) and zb == pytest.approx(h_b)
    assert sec.dips[0] == pytest.approx(5., abs=0.1)
    # a single branch: apparent velocity only
    one = build_section([fwd], 0., length)
    assert not one.velocities[1]["true"]


def test_max_layers_and_rays():
    b = branch_through_layers(0., 1)
    assert b.n_segments == MAX_LAYERS == 3
    assert "at most" in b.check_point(300., 1.)
    sec = build_section([b], 0., 200.)
    assert sec.depth(2, 50.) == pytest.approx(sum(H))
    ray = ray_path(sec, 0., 150., 2)
    assert ray is not None
    x, z = ray
    assert x[0] == 0. and x[-1] == pytest.approx(150.)
    assert z.max() == pytest.approx(sum(H))
    assert ray_path(sec, 0., 1., 2) is None    # too close for layer 3
    assert list(b.segment_at(np.array([1., 150.]))) == [0, 2]


def test_report():
    b = branch_through_layers(0., 1)
    x = np.linspace(1., 150., 10)
    text = report([b], {0: {"rec_x": x, "t": travel_times(x)}})
    assert "Shot 1 at x = 0.00 m" in text and "1500" in text
    assert "All branches: 10 picks" in text
