"""
Picking progress in the right panel of the data window:

    - below the list of gathers, a green bar: picked traces among all traces
      of the profile (number and %)
    - in the list, a very small bar below every gather name (shot, file,
      receiver): picked traces of this gather (with the % right of the name)

A trace counts as picked if it has at least one pick.
"""

import numpy as np
from PyQt5 import QtCore, QtGui, QtWidgets

PICKED_COLOR = "#2e9e44"           # green
TRACK_COLOR = "#d9d9d9"
MINI_BAR = 4                       # height of the bar in the list (pixels)
FRACTION_ROLE = QtCore.Qt.UserRole + 1


def picked_mask(traces):
    """Boolean array: trace has at least one pick."""
    return np.asarray(traces.npick)[:traces.number_of_traces] > 0


def gather_mask(traces, text, row):
    """Traces of the list entry `text` (row `row`), None if unknown."""
    kind, _, num = text.partition(" ")
    try:
        n = int(num)
    except ValueError:
        return None
    if kind == "Shot":
        return np.asarray(traces.shot) == n - 1
    if kind == "Receiver":
        return np.asarray(traces.receiver) == n - 1
    if kind == "File":
        # list entries follow the order of the files (traces.file = index)
        return np.asarray(traces.file) == row
    return None


class ProgressDelegate(QtWidgets.QStyledItemDelegate):
    """List entry: name, % picked on the right, mini bar below."""

    def sizeHint(self, option, index):
        size = super().sizeHint(option, index)
        if index.data(FRACTION_ROLE) is None:
            return size
        return QtCore.QSize(size.width(), size.height() + MINI_BAR + 3)

    def paint(self, painter, option, index):
        frac = index.data(FRACTION_ROLE)
        if frac is None:
            return super().paint(painter, option, index)
        # standard drawing (background, selection, name) in the full rect
        super().paint(painter, option, index)
        r = option.rect
        selected = bool(option.state & QtWidgets.QStyle.State_Selected)
        painter.save()
        # percentage, right of the name
        font = QtGui.QFont(option.font)
        font.setPointSizeF(max(option.font.pointSizeF() * 0.85, 6.))
        font.setBold(False)
        painter.setFont(font)
        painter.setPen(QtGui.QColor("white" if selected else "#555555"))
        text_rect = QtCore.QRect(r.left(), r.top(), r.width() - 6,
                                 r.height() - MINI_BAR - 3)
        painter.drawText(text_rect, QtCore.Qt.AlignRight
                         | QtCore.Qt.AlignVCenter, f"{100 * frac:.0f} %")
        # mini bar at the bottom of the entry
        bar = QtCore.QRect(r.left() + 4, r.bottom() - MINI_BAR - 1,
                           r.width() - 8, MINI_BAR)
        painter.setPen(QtCore.Qt.NoPen)
        painter.setBrush(QtGui.QColor(TRACK_COLOR))
        painter.drawRect(bar)
        if frac > 0:
            done = QtCore.QRect(bar)
            done.setWidth(max(int(round(bar.width() * frac)), 1))
            painter.setBrush(QtGui.QColor(PICKED_COLOR))
            painter.drawRect(done)
        painter.restore()


class PickProgressMixin:
    """Progress bars of picking in the right panel of the data window."""

    def setupPickProgress(self):
        """Put the list of gathers and the global bar into one column."""
        lst = self.mplfigs
        lay = self.centralwidget.layout()
        idx = lay.indexOf(lst)
        lay.removeWidget(lst)
        panel = QtWidgets.QWidget(self.centralwidget)
        panel.setSizePolicy(QtWidgets.QSizePolicy.Maximum,
                            QtWidgets.QSizePolicy.Expanding)
        panel.setMaximumWidth(lst.maximumWidth())
        col = QtWidgets.QVBoxLayout(panel)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(3)
        col.addWidget(lst, stretch=1)
        label = QtWidgets.QLabel("Picked traces (profile)")
        label.setStyleSheet("color: #333333;")
        col.addWidget(label)
        bar = QtWidgets.QProgressBar(panel)
        bar.setMinimum(0)
        bar.setTextVisible(True)
        bar.setAlignment(QtCore.Qt.AlignCenter)
        bar.setStyleSheet(
            "QProgressBar { border: 1px solid #999999; border-radius: 3px;"
            f" background: {TRACK_COLOR}; color: black; min-height: 18px; }}"
            f"QProgressBar::chunk {{ background: {PICKED_COLOR}; }}")
        bar.setToolTip("Traces with a pick / all traces of the profile")
        col.addWidget(bar)
        lay.insertWidget(idx, panel)
        lst.setItemDelegate(ProgressDelegate(lst))
        self.pick_bar = bar
        self.updatePickProgress()

    def updatePickProgress(self):
        """Recount the picked traces: global bar and bars of the list."""
        bar = getattr(self, "pick_bar", None)
        traces = getattr(getattr(self, "main", None), "traces", None)
        if bar is None or traces is None or \
                not getattr(traces, "number_of_traces", 0):
            return
        picked = picked_mask(traces)
        n, total = int(picked.sum()), len(picked)
        bar.setMaximum(total)
        bar.setValue(n)
        bar.setFormat(f"{n} / {total}  ({100 * n / total:.1f} %)")
        lst = self.mplfigs
        for row in range(lst.count()):
            item = lst.item(row)
            mask = gather_mask(traces, item.text(), row)
            frac = None
            if mask is not None and len(mask) == len(picked) and mask.any():
                frac = float(picked[mask].mean())
            item.setData(FRACTION_ROLE, frac)
            tip = None if frac is None else \
                f"{int(picked[mask].sum())} / {int(mask.sum())} traces " \
                f"picked ({100 * frac:.0f} %)"
            item.setToolTip(tip)
        lst.viewport().update()
