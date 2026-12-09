# -*- coding: utf-8 -*-
"""
"Signal (time)" / "Signal (FFT)" / "Table" tabs of the data window.

The seismogram canvas is put into a "Signal (time)" tab. "Signal (FFT)" shows
the amplitude spectra of the traces (see spectrum_tab.py). A "Table" tab lists,
for the gather on the screen, one line per trace with geometry, picked and
calculated travel times and some header information.

Contains the following Class:
    TraceTableMixin
"""

import os
import numpy as np
import matplotlib
from PyQt5 import QtCore, QtGui, QtWidgets

# Column titles of the table, in order
COLUMNS = ["Geophone", "Shot", "Shot x [m]", "Shot y [m]", "Shot z [m]",
           "Geoph. x [m]", "Geoph. y [m]", "Geoph. z [m]", "Offset [m]",
           "Picked t [s]", "Pick unc. [s]", "Calc. t [s]", "Residual [s]",
           "t0 [s]", "dt [s]", "Samples", "Component", "Status", "File",
           "Trace in file"]


class _Item(QtWidgets.QTableWidgetItem):
    """
    Read-only table cell showing a formatted text and sorted by value.
    Empty cells (value None) are sorted after all others.
    """

    def __init__(self, value, fmt="{}"):
        text = "" if value is None else fmt.format(value)
        super().__init__(text)
        self.value = value
        self.setFlags(QtCore.Qt.ItemIsSelectable | QtCore.Qt.ItemIsEnabled)
        if isinstance(value, (int, float, np.integer, np.floating)):
            self.setTextAlignment(QtCore.Qt.AlignRight |
                                  QtCore.Qt.AlignVCenter)

    def __lt__(self, other):
        a, b = self.value, getattr(other, "value", None)
        if a is None:
            return False
        if b is None:
            return True
        try:
            return a < b
        except TypeError:
            return str(a) < str(b)


RESIDUAL_COLUMN = COLUMNS.index("Residual [s]")
RESIDUAL_CMAP = "RdBu_r"


def residual_limit(traces):
    """
    Colour scale limit of the residuals: largest |picked - calculated| time
    of the whole data set (95% quantile, so one outlier does not make all
    other cells white). The same scale is used for all gathers.
    """
    calc_t = getattr(traces, "calc_t", None)
    if calc_t is None:
        return None
    res = []
    for ntr in range(min(len(calc_t), len(traces.npick))):
        if traces.npick[ntr] > 0:
            tp = _number(traces.pick_times[ntr][0])
            tc = _number(calc_t[ntr])
            if tp is not None and tc is not None:
                res.append(abs(tp-tc))
    if not res:
        return None
    lim = float(np.quantile(res, 0.95))
    return lim if lim > 0 else None


def residual_brushes(residual, limit, cmap):
    """Background and text brushes of a residual cell."""
    r, g, b, _ = cmap(0.5+0.5*np.clip(residual/limit, -1., 1.))
    back = QtGui.QBrush(QtGui.QColor.fromRgbF(r, g, b))
    light = 0.299*r+0.587*g+0.114*b
    text = QtGui.QBrush(QtGui.QColor("black" if light > 0.5 else "white"))
    return back, text


def _number(value):
    """Return value as float, or None if it is missing or not a number."""
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return None if np.isnan(value) else value


class TraceTableMixin:
    """Signal/Table tabs and trace table of the data window."""

    def setupTabs(self):
        """
        Put the seismogram widget (mplwindow) into a "Signal" tab and add a
        "Table" tab. Must be called after setupUi.
        """
        self.data_tabs = QtWidgets.QTabWidget(self.centralwidget)
        self.data_tabs.setSizePolicy(QtWidgets.QSizePolicy.Expanding,
                                     QtWidgets.QSizePolicy.Expanding)
        self.data_tabs.setFocusPolicy(QtCore.Qt.NoFocus)
        index = self.horizontalLayout.indexOf(self.mplwindow)
        self.horizontalLayout.removeWidget(self.mplwindow)
        self.data_tabs.addTab(self.mplwindow, "Signal (time)")
        self.fft_page = self.setupSpectrumTab()
        self.data_tabs.addTab(self.fft_page, "Signal (FFT)")

        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)
        self.table_title = QtWidgets.QLabel(page)
        self.table_title.setWordWrap(True)
        layout.addWidget(self.table_title)
        self.trace_table = QtWidgets.QTableWidget(page)
        self.trace_table.setColumnCount(len(COLUMNS))
        self.trace_table.setHorizontalHeaderLabels(COLUMNS)
        self.trace_table.verticalHeader().setVisible(False)
        self.trace_table.setAlternatingRowColors(True)
        self.trace_table.setSelectionBehavior(
            QtWidgets.QAbstractItemView.SelectRows)
        layout.addWidget(self.trace_table)
        self.table_page = page
        self.data_tabs.addTab(page, "Table")

        self.horizontalLayout.insertWidget(index, self.data_tabs)
        self.data_tabs.currentChanged.connect(self.updateTraceTable)

    def updateTraceTable(self, *args):
        """
        Refill the table or the spectra if their tab is on the screen. Called
        when the tab changes, when a display option changes and when another
        gather is plotted, so calculated times appear as soon as they exist
        (e.g. after an inversion).
        """
        tabs = getattr(self, "data_tabs", None)
        if tabs is None:
            return
        page = tabs.currentWidget()
        try:
            if page is self.table_page:
                self.fillTraceTable()
            elif page is self.fft_page:
                self.fillSpectrum()
        except Exception as error:
            print(f"Error filling tab: {error}.")

    def fillTraceTable(self):
        """Fill the table with the traces of the gather on the screen."""
        traces = self.traces
        geom = self.geom
        table = self.trace_table
        calc_t = getattr(traces, "calc_t", None)
        names = getattr(self.files, "names", [])

        actual = list(self.actual_traces)
# Same order as on the screen (increasing plotted position)
        if len(self.x) == len(actual):
            actual = [actual[i] for i in np.argsort(self.x, kind="stable")]

        table.setSortingEnabled(False)
        table.clearContents()
        table.setRowCount(len(actual))
        npicks = 0
        res_lim = residual_limit(traces)
        res_cmap = matplotlib.colormaps[RESIDUAL_CMAP]
        for row, ntr in enumerate(actual):
            sht = int(traces.shot[ntr])
            rec = int(traces.receiver[ntr])
            s = geom.sht_dict.get(sht, {})
            r = geom.rec_dict.get(rec, {})

            t_pick = unc = None
            if traces.npick[ntr] > 0:
                npicks += 1
                t_pick = _number(traces.pick_times[ntr][0])
                try:
                    unc = 0.5*(traces.pick_times_max[ntr][0]
                               - traces.pick_times_min[ntr][0])
                except (IndexError, TypeError):
                    unc = None
            t_calc = None
            if calc_t is not None and ntr < len(calc_t):
                t_calc = _number(calc_t[ntr])
            residual = None
            if t_pick is not None and t_calc is not None:
                residual = t_pick-t_calc

            amp = traces.amplitudes[ntr]
            if amp == 0:
                status = "muted"
            elif amp*self.data.general_sign < 0:
                status = "reversed"
            else:
                status = ""
            ifile = int(traces.file[ntr])
            fname = os.path.basename(names[ifile]) if ifile < len(names)\
                else str(ifile+1)

            values = [
                (rec+1, "{}"), (sht+1, "{}"),
                (_number(s.get("x")), "{:.3f}"),
                (_number(s.get("y")), "{:.3f}"),
                (_number(s.get("z")), "{:.3f}"),
                (_number(r.get("x")), "{:.3f}"),
                (_number(r.get("y")), "{:.3f}"),
                (_number(r.get("z")), "{:.3f}"),
                (_number(traces.offset[ntr]), "{:.3f}"),
                (t_pick, "{:.5f}"), (unc, "{:.5f}"), (t_calc, "{:.5f}"),
                (residual, "{:+.5f}"),
                (_number(traces.t0_trace[ntr]), "{:.5f}"),
                (_number(traces.dt_trace[ntr]), "{:.6f}"),
                (int(traces.nsample_trace[ntr]), "{}"),
                (str(traces.component[ntr]), "{}"),
                (status, "{}"), (fname, "{}"),
                (int(traces.trace[ntr])+1, "{}")]
            for col, (value, fmt) in enumerate(values):
                item = _Item(value, fmt)
                if col == RESIDUAL_COLUMN and value is not None\
                        and res_lim is not None:
                    back, text = residual_brushes(value, res_lim, res_cmap)
                    item.setBackground(back)
                    item.setForeground(text)
                table.setItem(row, col, item)
        table.setSortingEnabled(True)
        table.resizeColumnsToContents()

        try:
            title = self.axes[self.fig_plotted].get_title()
        except (IndexError, TypeError, AttributeError):
            title = ""
        text = f"{title}  —  {len(actual)} traces, {npicks} picked"
        if calc_t is None:
            text += "; calculated times: none yet (run an inversion)"
        else:
            source = getattr(traces, "calc_source", None)
            if source:
                text += f"; calculated times from {source}"
        if calc_t is not None and res_lim is not None:
            text += ("; residual colours: red = picked later than "
                     "calculated, blue = earlier, full colour at "
                     f"±{res_lim*1000:.2f} ms (95% of all residuals)")
        self.table_title.setToolTip(text)
        self.table_title.setText(text)
