"""
Test of the warning before automatic picking erases the picks of the shot.
Run with: python -m pytest tests/test_confirm_erase_picks.py
"""

import numpy as np
from PyQt5 import QtWidgets

from pyrefra.plotting.picking_auto import AutoPickMixin

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


class Obj:
    pass


class Fake(AutoPickMixin, QtWidgets.QWidget):
    def __init__(self, npick):
        super().__init__()
        self.main = Obj()
        self.main.function = "sta_lta_pick"
        self.traces = Obj()
        self.traces.npick = np.array(npick)
        self.actual_traces = [0, 1, 2]
        self.erased_in = None

    def erase_Picks(self):
        self.erased_in = self.main.function
        self.traces.npick[:] = 0


def answer_with(monkeypatch, button):
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: button))


def test_ok_erases_inside_main_state(monkeypatch):
    answer_with(monkeypatch, QtWidgets.QMessageBox.Ok)
    w = Fake([1, 0, 2, 5])
    assert w.confirmErasePicks()
    assert w.erased_in == "main"
    assert w.main.function == "sta_lta_pick"
    assert w.erased_in == "main"


def test_cancel_keeps_picks(monkeypatch):
    answer_with(monkeypatch, QtWidgets.QMessageBox.Cancel)
    w = Fake([1, 1, 1])
    assert not w.confirmErasePicks()
    assert w.erased_in is None
    assert list(w.traces.npick) == [1, 1, 1]


def test_no_question_without_picks(monkeypatch):
    def fail(*a, **k):
        raise AssertionError("no popup expected")
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", staticmethod(fail))
    assert Fake([0, 0, 0]).confirmErasePicks()
