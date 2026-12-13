"""
Dialog shown when PyRefra is closed (File > Quit, the close button of the
window, or CTRL-C): confirmation, and choice of what to save before quitting.
"""

import os
from datetime import datetime

import numpy as np
from PyQt5 import QtWidgets

from ..version import APP_NAME


def _stamp():
    return f"{datetime.now():%Y-%m-%d_%H-%M-%S}"


class QuitDialog(QtWidgets.QDialog):
    """
    "Are you sure you want to quit?" with one check box per thing that can be
    saved. exec_() returns SAVE_QUIT, QUIT or 0 (cancel); then
    selected() gives the keys of the checked boxes.
    """

    SAVE_QUIT = 1
    QUIT = 2

    def __init__(self, options, parent=None):
        """options: list of (key, text, checked by default)."""
        super().__init__(parent)
        self.setWindowTitle(f"Quit {APP_NAME}")
        lay = QtWidgets.QVBoxLayout(self)
        head = QtWidgets.QLabel(
            f"<b>Are you sure you want to quit {APP_NAME}?</b>")
        lay.addWidget(head)
        self.boxes = {}
        if options:
            group = QtWidgets.QGroupBox("Save before quitting")
            glay = QtWidgets.QVBoxLayout(group)
            for key, text, checked in options:
                box = QtWidgets.QCheckBox(text)
                box.setChecked(checked)
                glay.addWidget(box)
                self.boxes[key] = box
            lay.addWidget(group)
        note = QtWidgets.QLabel(
            "Picks are also written to picks.dat after every picking action.")
        note.setStyleSheet("color: #666666;")
        lay.addWidget(note)
        buttons = QtWidgets.QDialogButtonBox()
        self.save_button = buttons.addButton(
            "Save and quit", QtWidgets.QDialogButtonBox.AcceptRole)
        self.quit_button = buttons.addButton(
            "Quit without saving", QtWidgets.QDialogButtonBox.DestructiveRole)
        buttons.addButton(QtWidgets.QDialogButtonBox.Cancel)
        self.save_button.setDefault(True)
        self.save_button.clicked.connect(lambda: self.done(self.SAVE_QUIT))
        self.quit_button.clicked.connect(lambda: self.done(self.QUIT))
        buttons.rejected.connect(self.reject)
        for box in self.boxes.values():
            box.toggled.connect(self._update)
        lay.addWidget(buttons)
        self._update()

    def _update(self):
        any_checked = bool(self.selected())
        self.save_button.setEnabled(any_checked)
        self.save_button.setText("Save and quit" if any_checked else
                                 "Save and quit (nothing checked)")

    def selected(self):
        return [k for k, b in self.boxes.items() if b.isChecked()]


def traces_modified(main):
    """True if traces were muted or sign-inverted."""
    return max(main.traces.amplitudes) != main.window.general_sign


def save_options(main):
    """[(key, text, checked)] of what can be saved now."""
    opts = []
    n_picks = int(np.sum(main.traces.npick))
    if n_picks > 0:
        opts.append(("picks", f"Picks ({n_picks}) in picks.dat", True))
        opts.append(("gimli", "Picks in PyGimli format (picks.sgt)", False))
    if traces_modified(main):
        opts.append(("modified", "Muted / sign-inverted traces "
                     "(receivers_modify.dat)", True))
    opts.append(("plot", "Current plot of the main window (PNG)", False))
    u = main.utilities
    w = getattr(u, "w_intercept", None)
    if w is not None and w.shown_branches():
        opts.append(("intercept", "Intercept-time interpretation "
                     "(intercept_times_<date>.txt and .png)", True))
    w = getattr(u, "w_plus_minus", None)
    if w is not None and getattr(w, "result", None) is not None:
        opts.append(("plus_minus", "Plus-Minus interpretation "
                     "(plus_minus_<date>.txt and .png)", True))
    return opts


def write_modified(main):
    """Muted / inverted traces into receivers_modify.dat."""
    tr, sign = main.traces, main.window.general_sign
    with open("receivers_modify.dat", "w") as fh:
        for i in range(tr.number_of_traces):
            if tr.amplitudes[i] != sign:
                fh.write(f"{tr.receiver[i]} {tr.amplitudes[i] * sign:0.0f}\n")


def save_selected(main, keys):
    """Save what was checked. Returns the list of errors (empty if fine)."""
    errors = []
    u = main.utilities
    actions = {
        "picks": main.traces.storePicks,
        "gimli": main.traces.saveGimli,
        "modified": lambda: write_modified(main),
        "plot": main.window.savePlot,
        "intercept": lambda: u.w_intercept.save(
            os.path.join(os.getcwd(), f"intercept_times_{_stamp()}.txt")),
        "plus_minus": lambda: u.w_plus_minus.save(
            os.path.join(os.getcwd(), f"plus_minus_{_stamp()}.txt")),
    }
    for key in keys:
        try:
            actions[key]()
        except Exception as err:   # report, but let the user decide
            errors.append(f"{key}: {err}")
    return errors
