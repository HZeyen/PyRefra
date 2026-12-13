# -*- coding: utf-8 -*-
"""
Matplotlib/Qt widgets shared by the plotting modules.

Contains the following Classes:
    HelpLabel
    newWindow
"""

import numpy as np
from PyQt5.QtWidgets import QVBoxLayout, QWidget
from matplotlib.backends.backend_qt5agg import (
        FigureCanvasQTAgg as FigureCanvas,
        NavigationToolbar2QT as NavigationToolbar)
from matplotlib.figure import Figure
from datetime import datetime, date
from PyQt5 import QtCore, QtGui, QtWidgets


class HelpLabel(QtWidgets.QLabel):
    """
    Help bar at the bottom of the data window.

    Its height is fixed (HELP_LINES lines of the normal font) and it never
    asks for more width, so changing the help text never changes the size of
    the seismogram. If a text does not fit, the font is reduced (down to
    HELP_MIN_SIZE points); the full text is also shown as a tooltip.
    """

    HELP_LINES = 2
    HELP_MIN_SIZE = 6.

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWordWrap(True)
        self.setSizePolicy(QtWidgets.QSizePolicy.Ignored,
                           QtWidgets.QSizePolicy.Fixed)
        self.setAlignment(QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter)
        self.setStyleSheet("QLabel {background-color: #fff2bf; color: black;"
                           " border: 1px solid #d4b85a; padding: 1px 6px;}")
        self.base_size = self.font().pointSizeF()
        line = QtGui.QFontMetrics(self.font()).lineSpacing()
        self.setFixedHeight(self.HELP_LINES*line + 8)
        self.help_text = ""

    def setHelpText(self, text):
        """Show text, reducing the font size if it does not fit."""
        self.help_text = text
        self.setToolTip(text)
        self.fitText()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.fitText()

    def fitText(self):
        rect = self.contentsRect()
        width = rect.width()-2
        height = rect.height()
        font = QtGui.QFont(self.font())
        size = self.base_size
        if width > 0 and self.help_text:
            while size > self.HELP_MIN_SIZE:
                font.setPointSizeF(size)
                need = QtGui.QFontMetrics(font).boundingRect(
                    QtCore.QRect(0, 0, width, 100000),
                    QtCore.Qt.TextWordWrap, self.help_text).height()
                if need <= height:
                    break
                size -= 0.5
        font.setPointSizeF(max(size, self.HELP_MIN_SIZE))
        self.setFont(font)
        super().setText(self.help_text)


# Space kept around seismogram axes, in points (1/72 inch): enough for the
# tick labels (e.g. "-0.100"), axis labels and title, which are drawn in
# DejaVu Sans Mono with 18 and 20 pt fonts.
SEISMOGRAM_MARGINS = {"left": 100., "right": 25., "bottom": 60., "top": 50.}


def seismogram_axes_fractions(w_pt, h_pt):
    """
    Position of the seismogram axes (left, right, bottom, top, as fractions
    of the figure) for a figure of w_pt x h_pt points.
    """
    m = SEISMOGRAM_MARGINS
    left = min(m["left"]/w_pt, 0.3)
    right = max(1.-m["right"]/w_pt, left+0.1)
    bottom = min(m["bottom"]/h_pt, 0.3)
    top = max(1.-m["top"]/h_pt, bottom+0.1)
    return left, right, bottom, top


def fit_seismogram_margins(fig):
    """
    Reduce the white space around the axes of a seismogram figure to what the
    labels need. The margins are fixed in points, so they stay the same when
    the window size changes. Figures not drawn by seismogram() are left alone.
    """
    if not getattr(fig, "pyrefra_seismogram", False):
        return
    w_pt, h_pt = fig.get_size_inches()*72.
    if w_pt <= 0 or h_pt <= 0:
        return
    left, right, bottom, top = seismogram_axes_fractions(w_pt, h_pt)
    fig.subplots_adjust(left=left, right=right, bottom=bottom, top=top)


class newWindow(QWidget):
    """
    This "window" is a QWidget. If it has no parent, it
    will appear as a free-floating window as we want.
    """

    def __init__(self, title):
        super().__init__()
        self.layout = QVBoxLayout()
        self.setLayout(self.layout)
        self.resize(1800, 1200)
        self.setWindowTitle(title)
        self.fig = Figure()
        self.canvas = FigureCanvas(self.fig)
        self.layout.addWidget(self.canvas)
        self.canvas.draw()
        self.toolbar = NavigationToolbar(self.canvas, self)
        self.layout.addWidget(self.toolbar)

# Gather plotted in the central window, in the list on the right side
PLOTTED_COLOR = "#1f4e9c"

# Cursor of the picking modes (manual, correlation, moving picks...): thin
# crosshair, red with a white outline (visible on black and coloured
# traces), open in the middle so that the picked point stays visible
PICK_CURSOR_COLOR = "#d62728"
PICK_CURSOR_SIZE = 41          # pixels (odd: the hot spot is the centre)
PICK_CURSOR_GAP = 4            # half width of the open centre (pixels)
_pick_cursor = None


def pick_cursor():
    """The crosshair cursor of the picking modes (created once)."""
    global _pick_cursor
    if _pick_cursor is not None:
        return _pick_cursor
    n, c, g = PICK_CURSOR_SIZE, PICK_CURSOR_SIZE // 2, PICK_CURSOR_GAP
    pm = QtGui.QPixmap(n, n)
    pm.fill(QtCore.Qt.transparent)
    p = QtGui.QPainter(pm)
    segments = [(0, c, c-g, c), (c+g, c, n-1, c),
                (c, 0, c, c-g), (c, c+g, c, n-1)]
    for color, width in (("white", 3), (PICK_CURSOR_COLOR, 1)):
        pen = QtGui.QPen(QtGui.QColor(color), width)
        pen.setCapStyle(QtCore.Qt.FlatCap)
        p.setPen(pen)
        for x0, y0, x1, y1 in segments:
            p.drawLine(x0, y0, x1, y1)
# Centre: one red point on white, the exact position of the pick
    p.fillRect(c-1, c-1, 3, 3, QtGui.QColor("white"))
    p.fillRect(c, c, 1, 1, QtGui.QColor(PICK_CURSOR_COLOR))
    p.end()
    _pick_cursor = QtGui.QCursor(pm, c, c)
    return _pick_cursor


def clear_figure(fig):
    """
    Figure.clear() without updating the tool bar of its canvas: the tool bar
    of an earlier canvas of the Figure may have been deleted by Qt already.
    """
    canvas = getattr(fig, "canvas", None)
    if canvas is not None and getattr(canvas, "toolbar", None) is not None:
        canvas.toolbar = None
    fig.clear()


class CoordToolbar(NavigationToolbar):
    """
    Matplotlib tool bar of the seismogram that writes the cursor position
    into a label of its own (placed by the window after the other controls
    of the tool bar row) instead of at its right end.
    """

    def __init__(self, canvas, parent, label):
        self.coord_label = label
        super().__init__(canvas, parent, coordinates=False)

    def set_message(self, s):
        self.coord_label.setText(s)


class CanvasMixin:
    """Canvas, figure list, help line and plot saving of the data window."""

    def addMPL(self, fig):
        """
        Add widget to actual Figure
        Parameters
        ----------
        fig : matplotlib.figure.Figure object
            Is the actually used Figure
        """
        self.canvas = FigureCanvas(fig)
# Crosshair cursor in the picking modes, also on a new canvas (redraws
# during picking) and after matplotlib changed the cursor
        self.canvas.mpl_connect("motion_notify_event",
                                lambda event: self.updatePickCursor())
# matplotlib sets its own cursor through canvas.set_cursor (tool bar modes,
# arrow again after each draw): put the crosshair back while picking
        mpl_set_cursor = self.canvas.set_cursor

        def set_cursor(cursor):
            mpl_set_cursor(cursor)
            self.updatePickCursor()
        self.canvas.set_cursor = set_cursor
        self.updatePickCursor()
        self.hover_ann = None
        self.hover_bg = None
        self.canvas.mpl_connect("draw_event", self.hoverSaveBackground)
        self.canvas.mpl_connect("motion_notify_event", self.hoverMotion)
        self.canvas.mpl_connect(
            "resize_event",
            lambda event: fit_seismogram_margins(event.canvas.figure))

        self.mplvl.addWidget(self.canvas)
        self.canvas.draw()
# Tool bar row: matplotlib tool bar, the "normalize each trace" check box
# and gain button, then the cursor position. Fixed height, so that all the
# free space goes to the seismogram
        self._removeToolbarRow()
        self.toolbar_row = QtWidgets.QWidget(self)
        self.toolbar_row.setSizePolicy(QtWidgets.QSizePolicy.Preferred,
                                       QtWidgets.QSizePolicy.Fixed)
        coord = QtWidgets.QLabel(self.toolbar_row)
        coord.setSizePolicy(QtWidgets.QSizePolicy.Ignored,
                            QtWidgets.QSizePolicy.Preferred)
        coord.setMinimumWidth(10)
        self.toolbar = CoordToolbar(self.canvas, self, coord)
        row = QtWidgets.QHBoxLayout(self.toolbar_row)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self.toolbar)
        row.addWidget(self.traceControls())
        row.addStretch(16)
        row.addWidget(coord, stretch=1)
        self.mplvl.addWidget(self.toolbar_row)
# Ctrl + mouse wheel on a trace changes its individual gain
        self.canvas.mpl_connect("scroll_event", self.traceGainScroll)
# Canvas and toolbar are added after an existing help label: move it back to
# the bottom
        help_label = getattr(self, "help", None)
        if help_label is not None:
            self.mplvl.removeWidget(help_label)
            self.mplvl.addWidget(help_label)
# The matplotlib tool bar resets the cursor of the canvas when it is created
        self.updatePickCursor()

    def isPickMode(self):
        """True during an interactive picking action."""
        main = getattr(self, "main", None)
        return "pick" in str(getattr(main, "function", ""))

    def updatePickCursor(self):
        """Crosshair on the seismogram while picking, normal cursor else."""
        canvas = getattr(self, "canvas", None)
        if canvas is None:
            return
# The crosshair is the only bitmap cursor (matplotlib uses standard ones)
        shown = canvas.cursor().shape() == QtCore.Qt.BitmapCursor
        if self.isPickMode():
            if not shown:
                canvas.setCursor(pick_cursor())
        elif shown:
            canvas.unsetCursor()

    def rmMPL(self):
        """
        Remove widget from actual Figure
        """
        if self.canvas:
            self.mplvl.removeWidget(self.canvas)
            self.canvas.close()
#         row = getattr(self, "toolbar_row", None)
#         if row is not None:
# # Keep the check box (and its state) for the next tool bar row
#             box = getattr(self, "trace_norm_box", None)
#             if box is not None:
#                 box.setParent(None)
#             self.mplvl.removeWidget(row)
#             row.deleteLater()
#             self.toolbar_row = None
#             self.toolbar = None
# The canvas stays attached to its Figure (kept in self.figs) while its tool
# bar is deleted below: forget the tool bar, else a later Figure.clear()
# updates the deleted tool bar ("wrapped C/C++ object of type QAction has
# been deleted", crash when coming back to that gather)
            self.canvas.toolbar = None
        if getattr(self, "toolbar_row", None) is not None:
            self._removeToolbarRow()
        elif self.toolbar:
            self.mplvl.removeWidget(self.toolbar)
            self.toolbar.close()

    def _removeToolbarRow(self):
        """Remove the tool bar row at once (keeping the check box)."""
        row = getattr(self, "toolbar_row", None)
        if row is None:
            return
        controls = getattr(self, "trace_controls", None)
        if controls is not None:
            controls.setParent(None)
        self.mplvl.removeWidget(row)
        row.hide()
        row.setParent(None)
        row.deleteLater()
        self.toolbar_row = None
        self.toolbar = None

    def traceControls(self):
        """
        Widget with the "normalize each trace" check box and the button
        resetting the individual trace gains, created at the first call and
        kept (with its state) when the seismogram canvas is replaced.
        """
        controls = getattr(self, "trace_controls", None)
        if controls is None:
            controls = QtWidgets.QWidget()
            lay = QtWidgets.QHBoxLayout(controls)
            lay.setContentsMargins(0, 0, 0, 0)
            if hasattr(self, "timeWindowBox"):
                lay.addWidget(QtWidgets.QLabel("Time window:"))
                lay.addWidget(self.timeWindowBox())
                lay.addSpacing(12)
            lay.addWidget(self.traceNormBox())
            reset = QtWidgets.QPushButton("reset Ctrl+wheel gains")
            reset.setFocusPolicy(QtCore.Qt.NoFocus)
            reset.setToolTip(
                "Ctrl + mouse wheel on a trace multiplies or divides the "
                "display gain of this trace by 1.41.\nThis button sets all "
                "these individual gains back to 1 (it is greyed out while "
                "no trace has its own gain).\nThe global amplitude (keys + "
                "and -) is not changed.")
            reset.clicked.connect(self.resetTraceGains)
            lay.addWidget(reset)
            self.reset_gain_btn = reset
            self.trace_controls = controls
        self.updateGainButton()
        return controls

    def updateGainButton(self):
        """Enable the reset button only if a trace has its own gain."""
        btn = getattr(self, "reset_gain_btn", None)
        if btn is None:
            return
        gains = getattr(self, "trace_gain", None)
        changed = gains is not None and not np.allclose(gains, 1.)
        btn.setEnabled(bool(changed))

    def traceNormBox(self):
        """
        Check box "normalize each trace" of the "Signal (time)" tab, created
        at the first call. Checked: each trace is scaled to its own maximum;
        not checked: all traces of the gather get the same scale factor, so
        their relative amplitudes are kept.
        """
        box = getattr(self, "trace_norm_box", None)
        if box is None:
            box = QtWidgets.QCheckBox("normalize each trace")
            box.setFocusPolicy(QtCore.Qt.NoFocus)
            box.setToolTip(
                "Checked: every trace is scaled to its own maximum.\n"
                "Not checked: the same scale factor for all traces of the "
                "gather (relative amplitudes are kept).")
            box.setChecked(bool(getattr(self, "trace_norm", True)))
            box.toggled.connect(self.setTraceNorm)
            self.trace_norm_box = box
        return box

    def setTraceNorm(self, checked):
        """Normalize each trace (checked) or use one scale for all traces."""
        self.trace_norm = bool(checked)
        self.drawNew(True)
        self.setHelp(self.main_text)

    def setTraceStyle(self, black):
        """Black traces, Sardine style (checked) or coloured traces."""
        self.trace_style = "black" if black else "colors"
        self.drawNew(True)
        self.setHelp(self.main_text)

    def syncTraceNorm(self):
        """Show the actual value of trace_norm in the check box."""
        box = getattr(self, "trace_norm_box", None)
        if box is not None:
            box.blockSignals(True)
            box.setChecked(bool(self.trace_norm))
            box.blockSignals(False)

    def addFig(self, name, fig):
        """
        add data set to list of plottable data sets (right side of screen)

        Parameters
        ----------
        name : str
            Name of the data set to be added (text)
        fig : matplotlib.figure.Figure object
            Actual figure
        """
        self.fig_dict[name] = fig
        self.mplfigs.addItem(name)

    def savePlot(self):
        """
        Function saves plot inside actual window into a png file
        The file name is prefix_date_time.png
        Prefix depends on the actual image type (inversion result, tau-p,
            data gather type).

        Returns
        -------
        None.

        """
        answer = self.main.test_function()
        if not answer:
            return
        now = datetime.now()
        c_time = now.strftime("%H-%M-%S")
        today = date.today()
        d1 = today.strftime("%Y-%m-%d")
        if self.main.function == "inver":
            fname = f"Inversion_{d1}_{c_time}.png"
            self.figs[-1].savefig(fname)
        elif self.main.function == "tau_p":
            tit = self.axes[self.fig_plotted].get_title()
            tits = tit.split()
            fname = f"Tau-P_{tits[1]}-{tits[2]}_{d1}_{c_time}.png"
            self.figs[self.fig_plotted].savefig(fname)
        if self.main.function == "attenuation":
            tit = self.axes[self.fig_plotted].get_title()
            tits = tit.split()
            fname = f"Attenuation_{tits[1]}{tits[2][:-1]}_{d1}_{c_time}.png"
        else:
            if self.rg_flag:
                fname = "receiver_"\
                    + f"{self.actual_receivers[0]+1:0>5}_{d1}_{c_time}.png"
            if self.fg_flag:
                fil_num = int(self.plot_names[self.fig_plotted_F].split()[1])
                fname = f"file_{fil_num:0>5}_{d1}_{c_time}.png"
            elif self.sg_flag:
                fname = "shot_point_"\
                    + f"{self.actual_shot+1:0>5}_{d1}_{c_time}.png"
            elif self.dg_flag:
                fname = "distance_"\
                    + f"{int(round(self.actual_dist,0)):0>5}_{d1}_{c_time}.png"
            else:
                fname = f"file_{self.actual_shot:0>5}_{d1}_{c_time}.png"
            self.figs[self.fig_plotted].savefig(fname)

    def drawNew(self, plot_flag):
        """
        Draw a new data set
        input:
            plot_flag (Boolean): If True plot seismograms
                                 if False only plot frame
        """
# remove actual window
        self.rmMPL()
# remove actual Figure
        clear_figure(self.figs[self.fig_plotted])
# create new Figure
        self.figs[self.fig_plotted] = Figure()
# add axes to Figure
        self.axes[self.fig_plotted] = self.figs[self.fig_plotted].add_subplot()
# Add Figure to central widget
        self.addMPL(self.figs[self.fig_plotted])
# Plot record section, depending on which type of plot is wanted
# (shot section, record section, distance section)
        if plot_flag:
            if self.dg_flag:
                self.plotDistance(self.axes[self.fig_plotted],
                                  self.distances[self.fig_plotted])
                if self.PlotCalculatedTimes.isChecked():
                    self.plotCalcPicks()
            elif self.rg_flag:
                self.plotReceiver(self.axes[self.fig_plotted],
                                  self.receivers[self.fig_plotted])
                if self.PlotCalculatedTimes.isChecked():
                    self.plotCalcPicks()
            elif self.fg_flag:
                self.plotFile(self.axes[self.fig_plotted], self.fig_plotted)
                if self.PlotCalculatedTimes.isChecked():
                    self.plotCalcPicks()
            else:
                self.plotShot(self.axes[self.fig_plotted], self.fig_plotted)
                if self.PlotCalculatedTimes.isChecked():
                    self.plotCalcPicks()

# Plot picks if available
            self.picksPlot(self.figs[self.fig_plotted],
                           self.axes[self.fig_plotted])
            self.updateTraceTable()
        self.highlightPlotted()
        self.main.function = "main"

    def highlightPlotted(self):
        """
        Mark the gather plotted in the central window in the list on the
        right side: selected, bold, in a solid colour that stays visible when
        the list does not have the focus, and scrolled into view.
        """
        lst = getattr(self, "mplfigs", None)
        if lst is None or not lst.count():
            return
        if hasattr(self, "updatePickProgress"):
            self.updatePickProgress()
        if not getattr(self, "_list_styled", False):
            lst.setStyleSheet(
                "QListWidget::item:selected, "
                "QListWidget::item:selected:!active "
                f"{{ background: {PLOTTED_COLOR}; color: white; }}")
            self._list_styled = True
        row = int(getattr(self, "fig_plotted", 0))
        if not 0 <= row < lst.count():
            return
        for i in range(lst.count()):
            item = lst.item(i)
            font = item.font()
            font.setBold(i == row)
            item.setFont(font)
        lst.blockSignals(True)
        lst.setCurrentRow(row)
        lst.blockSignals(False)
        lst.scrollToItem(lst.item(row))

    def setHelp(self, text):
        """
        Set help text at bottom of screen

        Parameters
        ----------
        Input : str
            text is the text to be printed (defined in __init__).
            Text is written in QLabel widget. In order to keep the widget at
            the bottom of the screen, the existing one is first erased and then
            reopened

        This call has to be done after any modification of the graphics window

        The help bar (HelpLabel) has a fixed height and never asks for more
        width, so a long text cannot change the size of the seismogram.
        """
        # self.mplvl.removeWidget(self.help)
        # self.help.close()
        # self.help = QtWidgets.QLabel(self)
        # self.help.setMaximumHeight(15)
        if not isinstance(getattr(self, "help", None), HelpLabel):
            old = getattr(self, "help", None)
            if old is not None:
                self.mplvl.removeWidget(old)
                old.close()
            self.help = HelpLabel(self)
        if self.mplvl.indexOf(self.help) < 0:
            self.mplvl.addWidget(self.help)
        self.help.show()
        # self.help.setText(text)
        self.help.setHelpText(text)
        self.figs[self.fig_plotted].canvas.flush_events()
