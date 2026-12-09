import numpy as np
import pytest

from pyrefra.utilities.intercept_times import (Branch, anchor_time,
                                               combined_misfit, directions,
                                               misfit, report)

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


def test_anchor_and_directions():
    rec = np.array([0., 2., 4., 6.])
    t = np.array([0.003, 0.01, 0.02, 0.03])
    assert anchor_time(rec, t, 0., 0.5) == 0.003
    assert anchor_time(rec, t, 1., 0.5) == 0.
    assert directions(rec, 0., 0.5) == [1]
    assert directions(rec, 6., 0.5) == [-1]
    assert directions(rec, 3., 0.5) == [1, -1]


def test_report():
    b = branch_through_layers(0., 1)
    x = np.linspace(1., 150., 10)
    text = report([b], {0: {"rec_x": x, "t": travel_times(x)}})
    assert "Shot 1 at x = 0.00 m" in text and "1500" in text
    assert "All branches: 10 picks" in text
