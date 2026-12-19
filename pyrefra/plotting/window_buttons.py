# -*- coding: utf-8 -*-
"""
Appearance of the buttons shared by the intercept-time, plus-minus and GRM
windows: a small white icon and a strong colour for each kind of button.

Contains the following functions:
    button_kind
    style_button
"""

from PyQt5 import QtCore, QtGui, QtWidgets

# kind -> background colour: blues and greys, dark enough for white text
KIND_COLORS = {
    "choose": "#24527a",    # deep steel blue
    "update": "#3d7ab0",    # lighter blue
    "edit": "#5b6b7c",      # slate grey
    "save": "#2f3e4e",      # dark blue-grey
}

# Start of the text of the buttons -> kind
_PREFIXES = (("Choose", "choose"), ("Update", "update"), ("Edit", "edit"),
             ("Save", "save"))

SIZE = 64


def button_kind(text):
    """Kind of a button from its text, None if it has no fixed appearance."""
    for prefix, kind in _PREFIXES:
        if text.startswith(prefix):
            return kind
    return None


def _pen(painter, width=6):
    pen = QtGui.QPen(QtGui.QColor("white"), width)
    pen.setCapStyle(QtCore.Qt.RoundCap)
    pen.setJoinStyle(QtCore.Qt.RoundJoin)
    painter.setPen(pen)
    painter.setBrush(QtCore.Qt.NoBrush)


def _draw_choose(p):
    """List with check boxes."""
    _pen(p, 5)
    for k, y in enumerate((14, 32, 50)):
        p.drawRect(QtCore.QRectF(6, y-6, 12, 12))
        p.drawLine(26, y, 58, y)
        if k < 2:
            p.drawLine(9, y, 12, y+3)
            p.drawLine(12, y+3, 17, y-4)


def _draw_update(p):
    """Circular arrow."""
    _pen(p, 6)
    rect = QtCore.QRectF(12, 12, 40, 40)
    p.drawArc(rect, 40*16, 280*16)
    # arrow head at the end of the arc (angle 320 deg, counter-clockwise)
    p.setBrush(QtGui.QColor("white"))
    p.drawPolygon(QtGui.QPolygonF([QtCore.QPointF(50, 8),
                                   QtCore.QPointF(52, 26),
                                   QtCore.QPointF(34, 22)]))


def _draw_edit(p):
    """Pencil."""
    _pen(p, 5)
    p.drawLine(14, 50, 46, 18)
    p.drawLine(20, 56, 52, 24)
    p.drawLine(46, 18, 52, 24)
    p.setBrush(QtGui.QColor("white"))
    p.drawPolygon(QtGui.QPolygonF([QtCore.QPointF(8, 58),
                                   QtCore.QPointF(12, 44),
                                   QtCore.QPointF(22, 54)]))


def _draw_save(p):
    """Floppy disk."""
    _pen(p, 5)
    p.drawRoundedRect(QtCore.QRectF(8, 8, 48, 48), 5, 5)
    p.drawRect(QtCore.QRectF(18, 8, 24, 16))
    p.drawRect(QtCore.QRectF(18, 36, 28, 20))


_DRAWERS = {"choose": _draw_choose, "update": _draw_update,
            "edit": _draw_edit, "save": _draw_save}


def kind_icon(kind):
    """White icon of a kind of button (QIcon)."""
    pix = QtGui.QPixmap(SIZE, SIZE)
    pix.fill(QtCore.Qt.transparent)
    p = QtGui.QPainter(pix)
    p.setRenderHint(QtGui.QPainter.Antialiasing)
    _DRAWERS[kind](p)
    p.end()
    return QtGui.QIcon(pix)


def style_button(button, color, kind=None):
    """
    Strong colour (white bold text, grey when disabled) and, if kind is
    given, the icon of that kind. The same function is used in all windows.
    """
    button.setStyleSheet(
        f"QPushButton {{background-color: {color}; color: white; "
        "font-weight: bold; padding: 5px 8px; border-radius: 4px; "
        "border: 1px solid rgba(0, 0, 0, 90);} "
        "QPushButton:hover {border: 2px solid white;} "
        "QPushButton:pressed {background-color: #444444;} "
        "QPushButton:disabled {background-color: #b8b8b8; "
        "color: #eeeeee;}")
    button.setMinimumHeight(32)
    if kind is not None:
        button.setIcon(kind_icon(kind))
        button.setIconSize(QtCore.QSize(20, 20))
