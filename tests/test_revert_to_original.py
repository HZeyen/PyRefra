"""
Test of Filter > Revert to original (warning, then raw signals again).
Run with: python -m pytest tests/test_revert_to_original.py
"""

from types import SimpleNamespace

from PyQt5 import QtWidgets

from pyrefra.plotting.trace_processing import ProcessingMixin
from pyrefra.plotting.refraPlot import Ui_MainWindow, QMainWindow

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


class Fake(ProcessingMixin, QtWidgets.QWidget):
    def __init__(self):
        super().__init__()
        self.main = SimpleNamespace(test_function=lambda: True)
        self.calls = 0

    def original(self):
        self.calls += 1


def answer_with(monkeypatch, button):
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: button))


def test_ok_reverts(monkeypatch):
    answer_with(monkeypatch, QtWidgets.QMessageBox.Ok)
    w = Fake()
    w.revertToOriginal()
    assert w.calls == 1


def test_cancel_does_nothing(monkeypatch):
    answer_with(monkeypatch, QtWidgets.QMessageBox.Cancel)
    w = Fake()
    w.revertToOriginal()
    assert w.calls == 0


def test_last_entry_of_filter_menu():
    class Window(QMainWindow, Ui_MainWindow):
        pass
    w = Window()
    w.setupUi(w)
    assert w.Filter.actions()[-1].text() == "Revert to original"
