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
from PyQt5 import QtCore, QtWidgets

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
                table.setItem(row, col, _Item(value, fmt))
        table.setSortingEnabled(True)
        table.resizeColumnsToContents()

        try:
            title = self.axes[self.fig_plotted].get_title()
        except (IndexError, TypeError, AttributeError):
            title = ""
        text = f"{title}  —  {len(actual)} traces, {npicks} picked"
        if calc_t is None:
            text += "; calculated times: none yet (run an inversion)"
        self.table_title.setText(text)
