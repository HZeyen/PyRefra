"""Intercept times window: edit a validated hodochrone with the mouse."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
from matplotlib.backend_bases import MouseEvent  # noqa: E402
from PyQt5 import QtWidgets  # noqa: E402

from pyrefra.plotting.intercept_window import InterceptTimesWindow  # noqa


def _window():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    x = np.arange(0., 101., 5.)
    t = np.minimum(x / 500., 0.01 + x / 2000.)
    picks = {0: {"x": 0., "rec_x": x, "t": t, "files": []}}
    w = InterceptTimesWindow(picks, dx=5.)
    w.set_shots([0])
    return app, w


def _mouse(w, name, x, t, button=1):
    w.canvas.draw()
    px, py = w.ax_data.transData.transform((x, t))
    return MouseEvent(name, w.canvas, px, py, button=button)


def test_edit_button_and_drag():
    app, w = _window()
    assert not w.edit_button.isEnabled()
    w.start_branch(0, 1)
    assert w.click(20., 0.04) and w.click(100., 0.06)
    w.validate()
    assert w.edit_button.isEnabled()

    w.start_edit((0, 1))
    assert w.editing and (0, 1) not in w.branches
    # drag the last breakpoint down to 0.055 s
    w.on_press(_mouse(w, "button_press_event", 100., 0.06))
    assert w.drag == 2
    w.on_move(_mouse(w, "motion_notify_event", 100., 0.055))
    w.on_release(_mouse(w, "button_release_event", 100., 0.055))
    assert w.drag is None
    assert np.allclose(w.current.points[2], (100., 0.055), atol=1e-3)
    # a position making layer 2 slower than layer 1 is refused
    w.on_press(_mouse(w, "button_press_event", 100., 0.055))
    w.on_move(_mouse(w, "motion_notify_event", 25., 0.055))
    w.on_release(_mouse(w, "button_release_event", 25., 0.055))
    assert "refused" in w.message
    assert np.allclose(w.current.points[2], (100., 0.055), atol=1e-3)
    w.validate()
    assert not w.editing
    assert np.allclose(w.branches[(0, 1)].points[2], (100., 0.055),
                       atol=1e-3)
    del app


def test_escape_restores_the_hodochrone():
    app, w = _window()
    w.start_branch(0, 1)
    w.click(20., 0.04)
    w.validate()
    before = list(w.branches[(0, 1)].points)
    w.start_edit((0, 1))
    w.on_press(_mouse(w, "button_press_event", 20., 0.04))
    w.on_move(_mouse(w, "motion_notify_event", 30., 0.05))
    w.on_release(_mouse(w, "button_release_event", 30., 0.05))
    assert w.current.points != before
    w.cancel_branch()
    assert w.branches[(0, 1)].points == before
    assert not w.editing
    del app
