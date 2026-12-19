"""
Test of the coordinates of a click for the correlation picking (clicks outside
of the axes are accepted). Run with:
python -m pytest tests/test_click_coordinates.py
"""

from types import SimpleNamespace

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pyrefra.plotting.picking_auto import AutoPickMixin


class Fake(AutoPickMixin):
    def __init__(self):
        fig, ax = plt.subplots()
        ax.set_xlim(0, 100)
        ax.set_ylim(1, 0)
        fig.canvas.draw()
        self.axes = [ax]
        self.fig_plotted = 0
        self.data = SimpleNamespace(t0=0., nsamp=1001, dt=0.001)


def test_inside_axes_unchanged():
    w = Fake()
    ev = SimpleNamespace(xdata=12., ydata=0.3, x=1, y=1)
    assert w.clickCoordinates(ev) == (12., 0.3)


def test_outside_axes_uses_pixels():
    w = Fake()
    ax = w.axes[0]
    px, py = ax.transData.transform((-5., 0.2))   # left of the axes
    ev = SimpleNamespace(xdata=None, ydata=None, x=px, y=py)
    x, t = w.clickCoordinates(ev)
    assert abs(x+5.) < 1e-6 and abs(t-0.2) < 1e-6


def test_time_clamped_to_record():
    w = Fake()
    ax = w.axes[0]
    px, py = ax.transData.transform((10., -0.5))  # above the record start
    ev = SimpleNamespace(xdata=None, ydata=None, x=px, y=py)
    assert w.clickCoordinates(ev)[1] == 0.


def test_no_position():
    w = Fake()
    ev = SimpleNamespace(xdata=None, ydata=None, x=None, y=None)
    assert w.clickCoordinates(ev) is None
