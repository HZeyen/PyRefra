"""
Test of the shared button appearance of the interpretation windows.
Run with: python -m pytest tests/test_window_buttons.py
"""

from PyQt5 import QtWidgets

from pyrefra.plotting.window_buttons import (KIND_COLORS, button_kind,
                                             style_button)

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def test_button_kinds():
    assert button_kind("Choose shots...") == "choose"
    assert button_kind("Choose layers and shots...") == "choose"
    assert button_kind("Update picks") == "update"
    assert button_kind("Edit hodochrone...") == "edit"
    assert button_kind("Save...") == "save"
    assert button_kind("Draw hodochrone of A...") is None


def test_style_adds_icon_and_colour():
    b = QtWidgets.QPushButton("Save...")
    style_button(b, KIND_COLORS["save"], "save")
    assert not b.icon().isNull()
    assert KIND_COLORS["save"] in b.styleSheet()
    c = QtWidgets.QPushButton("Draw hodochrone of A...")
    style_button(c, "#aa0000")
    assert c.icon().isNull() and "#aa0000" in c.styleSheet()
