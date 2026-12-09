# -*- coding: utf-8 -*-
"""
Interactive choice of a frequency band on a spectrum plot.

Contains the following function:
    select_band
"""

from matplotlib.widgets import SpanSelector
from PyQt5 import QtCore, QtWidgets


class _KeyFilter(QtCore.QObject):
    """
    Application-wide filter catching Enter/Return and Escape while a band is
    chosen, whichever widget has the keyboard focus (the canvas usually has
    not, so matplotlib would not see the keys).
    """

    def __init__(self, on_accept, on_cancel):
        super().__init__()
        self.on_accept = on_accept
        self.on_cancel = on_cancel

    def eventFilter(self, obj, event):
        if event.type() == QtCore.QEvent.KeyPress:
            key = event.key()
            if key in (QtCore.Qt.Key_Return, QtCore.Qt.Key_Enter):
                self.on_accept()
                return True
            if key == QtCore.Qt.Key_Escape:
                self.on_cancel()
                return True
        return False


def select_band(ax, fmax, initial=None, wait=True):
    """
    Let the user choose a frequency band on a spectrum with a SpanSelector:
    drag with the left button to draw the band, then drag the band or its
    edges to adjust it. Right click or Enter accepts, Escape cancels.

    A band starting left of 0 Hz means "no low-cut", a band ending right of
    fmax means "no high-cut". The x-axis is therefore extended a little on
    both sides.

    Parameters
    ----------
    ax : matplotlib Axes
        Axes containing the spectrum (frequency on the x-axis).
    fmax : float
        Largest plotted frequency [Hz].
    initial : tuple of two floats, optional
        Band shown at the start (e.g. the filter used before).
    wait : bool, optional
        If True (default), process Qt events until the user has finished and
        return the result. If False, return the selector and the state
        dictionary immediately (used for tests).

    Returns
    -------
    (f1, f2) : tuple of floats, or None if cancelled or nothing selected.
    """
    margin = 0.03*fmax
    ax.set_xlim(-2*margin, fmax+2*margin)
    ax.axvline(0., color="gray", lw=0.8, ls="--")
    ax.axvline(fmax, color="gray", lw=0.8, ls="--")
    info = ax.text(0.99, 0.97, "", transform=ax.transAxes, ha="right",
                   va="top", fontsize=14,
                   bbox=dict(facecolor="white", alpha=0.8))
    state = {"done": False, "band": None}

    def describe(f1, f2):
        low = "no low-cut" if f1 <= 0 else f"low-cut {f1:.0f} Hz"
        high = "no high-cut" if f2 >= fmax else f"high-cut {f2:.0f} Hz"
        info.set_text(f"{low}, {high}\nright click / Enter: accept,"
                      " Esc: cancel")

    def on_select(f1, f2):
        if abs(f2-f1) < 1e-9:
            return
        state["band"] = (f1, f2)
        describe(f1, f2)
        ax.figure.canvas.draw_idle()

    def on_move(f1, f2):
        describe(f1, f2)

    selector = SpanSelector(
        ax, on_select, "horizontal", useblit=False, interactive=True,
        button=1,
        drag_from_anywhere=True, onmove_callback=on_move,
        props=dict(facecolor="tab:green", alpha=0.25),
        handle_props=dict(color="tab:green", linewidth=2))
    if initial is not None:
        selector.extents = initial
        state["band"] = tuple(initial)
        describe(*initial)
    else:
        info.set_text("Drag with the left button to choose the pass band\n"
                      "right click / Enter: accept, Esc: cancel")
    canvas = ax.figure.canvas

    def finish(accept):
        if state["done"]:
            return
        if not accept:
            state["band"] = None
        state["done"] = True
        canvas.mpl_disconnect(cid_press)
        canvas.mpl_disconnect(cid_key)
        selector.set_active(False)
        app = QtWidgets.QApplication.instance()
        if app is not None:
            app.removeEventFilter(key_filter)

    def on_press(event):
        if event.button == 3 and event.inaxes is ax:
            finish(True)

    def on_key(event):
        if event.key in ("enter", "return"):
            finish(True)
        elif event.key == "escape":
            finish(False)

    cid_press = canvas.mpl_connect("button_press_event", on_press)
    cid_key = canvas.mpl_connect("key_press_event", on_key)
    key_filter = _KeyFilter(lambda: finish(True), lambda: finish(False))
    app = QtWidgets.QApplication.instance()
    if app is not None:
        app.installEventFilter(key_filter)
# Give the keyboard focus to the plot
    if hasattr(canvas, "setFocusPolicy"):
        canvas.setFocusPolicy(QtCore.Qt.StrongFocus)
        canvas.setFocus()
    canvas.draw_idle()
    if not wait:
        return selector, state, finish
    while not state["done"]:
        QtCore.QCoreApplication.processEvents()
        QtCore.QThread.msleep(10)
    return state["band"]
