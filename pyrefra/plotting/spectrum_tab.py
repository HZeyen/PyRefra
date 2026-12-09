# -*- coding: utf-8 -*-
"""
"Signal (FFT)" tab of the data window: amplitude spectrum of every trace of
the gather on the screen, plotted as a colour image (position vs frequency).

The axes of the spectra are placed on the screen exactly where the axes of
the seismogram are in the "Signal (time)" tab, with the same x-limits, so that
switching between the two tabs does not move the traces.

Contains the following Class:
    SpectrumTabMixin
"""

import numpy as np
import matplotlib
from matplotlib.backends.backend_qt5agg import (
    FigureCanvasQTAgg as FigureCanvas,
    NavigationToolbar2QT as NavigationToolbar)
from matplotlib.figure import Figure
from PyQt5 import QtCore, QtWidgets
from scipy.ndimage import uniform_filter1d
from scipy.signal.windows import tukey

from .canvas_manager import HelpLabel, seismogram_axes_fractions

DEFAULT_COLORMAP = "viridis"
DEFAULT_FMAX = 200
DEFAULT_SMOOTHING = 5.
DB_RANGE = 60.


def amplitude_spectra(data, dt, taper=0.1):
    """
    Amplitude spectra of traces.

    Parameters
    ----------
    data : 2D numpy array [ntraces, nsamples]
    dt : float
        Sampling interval [s]
    taper : float
        Fraction of the window tapered (Tukey window), against leakage

    Returns
    -------
    freq : 1D array [nfreq]
        Frequencies [Hz]
    amp : 2D array [ntraces, nfreq]
        Amplitude spectra
    """
    d = np.asarray(data, dtype=float)
    d = d-d.mean(axis=1, keepdims=True)
    d = d*tukey(d.shape[1], taper)[np.newaxis, :]
    amp = np.abs(np.fft.rfft(d, axis=1))
    freq = np.fft.rfftfreq(d.shape[1], dt)
    return freq, amp


def smooth_spectra(amp, df, width):
    """
    Running mean of the spectra over frequency.

    Parameters
    ----------
    amp : 2D array [ntraces, nfreq]
    df : float
        Frequency step [Hz]
    width : float
        Width of the running mean [Hz]. No smoothing if it is smaller than
        two frequency steps.

    Returns
    -------
    Smoothed spectra and the number of frequency bins averaged.
    """
    if df <= 0:
        return amp, 1
    n = int(round(width/df))
    if n < 2:
        return amp, 1
    return uniform_filter1d(amp, n, axis=1, mode="nearest"), n


class SpectrumTabMixin:
    """Spectrum tab of the data window."""

    def setupSpectrumTab(self):
        """Create the widget of the "Signal (FFT)" tab and return it."""
        page = QtWidgets.QWidget()
# Same layout as the "Signal (time)" tab: canvas, a tool bar row and a
# two-line text bar at the bottom, so that both canvases have about the same
# size
        layout = QtWidgets.QVBoxLayout(page)
        layout.setContentsMargins(self.mplvl.contentsMargins())
        layout.setSpacing(self.mplvl.spacing())
        self.fft_fig = Figure()
        self.fft_canvas = FigureCanvas(self.fft_fig)
        layout.addWidget(self.fft_canvas, stretch=1)

        controls = QtWidgets.QHBoxLayout()
        controls.addWidget(NavigationToolbar(self.fft_canvas, page))
        controls.addWidget(QtWidgets.QLabel("Colormap:"))
        self.fft_cmap = QtWidgets.QComboBox()
        names = sorted((m for m in matplotlib.colormaps
                        if not m.endswith("_r")), key=str.lower)
        self.fft_cmap.addItems(names)
        self.fft_cmap.setCurrentText(DEFAULT_COLORMAP)
# Narrow box (some colormap names are long), the list itself is wider
        self.fft_cmap.setSizeAdjustPolicy(
            QtWidgets.QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.fft_cmap.setMinimumContentsLength(12)
        self.fft_cmap.view().setMinimumWidth(
            self.fft_cmap.view().sizeHintForColumn(0)+30)
        self.fft_cmap.setSizePolicy(QtWidgets.QSizePolicy.Fixed,
                                    QtWidgets.QSizePolicy.Fixed)
        self.fft_cmap.setMaxVisibleItems(25)
        controls.addWidget(self.fft_cmap)
        self.fft_reversed = QtWidgets.QCheckBox("reversed")
        controls.addWidget(self.fft_reversed)
        self.fft_db = QtWidgets.QCheckBox(f"dB (0 to -{DB_RANGE:.0f})")
        self.fft_db.setChecked(True)
        controls.addWidget(self.fft_db)
        self.fft_norm = QtWidgets.QCheckBox("normalize each trace")
        self.fft_norm.setChecked(True)
        controls.addWidget(self.fft_norm)
        controls.addWidget(QtWidgets.QLabel("f max [Hz]:"))
        self.fft_fmax = QtWidgets.QSpinBox()
        self.fft_fmax.setRange(1, 100000)
        self.fft_fmax.setValue(DEFAULT_FMAX)
        controls.addWidget(self.fft_fmax)

# Advanced options in a drop-down menu: smoothing over frequency
        advanced = QtWidgets.QToolButton()
        advanced.setText("Advanced")
        advanced.setPopupMode(QtWidgets.QToolButton.InstantPopup)
        menu = QtWidgets.QMenu(advanced)
        box = QtWidgets.QWidget()
        form = QtWidgets.QFormLayout(box)
        self.fft_smooth = QtWidgets.QDoubleSpinBox()
        self.fft_smooth.setRange(0., 1000.)
        self.fft_smooth.setDecimals(1)
        self.fft_smooth.setSingleStep(1.)
        self.fft_smooth.setValue(DEFAULT_SMOOTHING)
        self.fft_smooth.setToolTip(
            "Width of the running mean applied to each spectrum along the "
            "frequency axis. 0: no smoothing.")
        form.addRow("Smoothing over frequency [Hz]:", self.fft_smooth)
        action = QtWidgets.QWidgetAction(menu)
        action.setDefaultWidget(box)
        menu.addAction(action)
        advanced.setMenu(menu)
        controls.addWidget(advanced)
        layout.addLayout(controls)

        self.fft_info = HelpLabel(page)
        layout.addWidget(self.fft_info)

        for w in (self.fft_cmap.currentTextChanged,
                  self.fft_reversed.toggled, self.fft_db.toggled,
                  self.fft_norm.toggled):
            w.connect(self.updateTraceTable)
        self.fft_fmax.editingFinished.connect(self.updateTraceTable)
        self.fft_smooth.editingFinished.connect(self.updateTraceTable)
        self.fft_canvas.mpl_connect("resize_event", self._fftResize)
        self.fft_ax = None
        self.fft_cax = None
        return page

    def _timeAxesFractions(self):
        """
        Rectangle of the seismogram axes in the "Signal (time)" tab, as
        fractions (x0, y0, width, height) of the FFT canvas, or None.
        """
        tc = getattr(self, "canvas", None)
        fc = self.fft_canvas
        try:
            tax = self.axes[self.fig_plotted]
        except (IndexError, TypeError, AttributeError):
            return None
        if tc is None or tc.width() < 10 or tc.height() < 10\
                or fc.width() < 10 or fc.height() < 10:
            return None
        tw, th = tc.width(), tc.height()
        fig = tax.figure
# The time canvas may be hidden behind the FFT tab, and its figure not yet
# resized: compute the axes position from the size of the canvas widget.
        if getattr(fig, "pyrefra_seismogram", False):
            ratio = getattr(tc, "device_pixel_ratio", 1.) or 1.
            dpi = fig.dpi/ratio
            left, right, bottom, top = seismogram_axes_fractions(
                tw/dpi*72., th/dpi*72.)
        else:
            pos = tax.get_position()
            left, right, bottom, top = pos.x0, pos.x1, pos.y0, pos.y1
        corner = tc.mapToGlobal(QtCore.QPoint(int(round(left*tw)),
                                              int(round((1.-top)*th))))
        p = fc.mapFromGlobal(corner)
        fw, fh = fc.width(), fc.height()
        width = (right-left)*tw/fw
        height = (top-bottom)*th/fh
        x0 = p.x()/fw
        y0 = 1.-p.y()/fh-height
        if width <= 0 or height <= 0:
            return None
        return x0, y0, width, height

    def _placeFFTAxes(self):
        """Put spectra axes and colour bar at their place."""
        if self.fft_ax is None:
            return
        rect = self._timeAxesFractions()
        if rect is None:
            w_pt, h_pt = self.fft_fig.get_size_inches()*72.
            if w_pt <= 0 or h_pt <= 0:
                return
            left, right, bottom, top = seismogram_axes_fractions(w_pt, h_pt)
            rect = (left, bottom, right-left, top-bottom)
        x0, y0, w, h = rect
        self.fft_ax.set_position([x0, y0, w, h])
# Colour bar: horizontal, in the top margin, right part
        if self.fft_cax is not None:
            fh = max(self.fft_canvas.height(), 1)
            gap, thick = 6./fh, 8./fh
            self.fft_cax.set_position([x0+0.62*w, y0+h+gap, 0.38*w, thick])

    def _fftResize(self, event=None):
        self._placeFFTAxes()
        self.fft_canvas.draw_idle()

    def fillSpectrum(self):
        """Plot the amplitude spectra of the gather on the screen."""
        fig = self.fft_fig
        fig.clear()
        self.fft_ax = ax = fig.add_axes([0.1, 0.1, 0.8, 0.8])
        self.fft_cax = None
        x = np.asarray(self.x, dtype=float)
        v = np.asarray(self.v)
        if len(x) == 0 or v.ndim != 2 or v.shape[0] < len(x):
            ax.set_title("No data")
            self._placeFFTAxes()
            self.fft_canvas.draw_idle()
            return
# Time window: the one shown in the "Signal (time)" tab
        n1 = max(int(self.nt_mn), 0)
        n2 = int(self.nt_mx) if self.nt_mx > 0 else v.shape[1]
        n2 = min(max(n2, n1+2), v.shape[1])
        order = np.argsort(x, kind="stable")
        freq, amp = amplitude_spectra(v[order, n1:n2], self.data.dt)
        df = freq[1]-freq[0] if len(freq) > 1 else 0.
        amp, nsmooth = smooth_spectra(amp, df, self.fft_smooth.value())
        keep = freq <= self.fft_fmax.value()
        freq, amp = freq[keep], amp[:, keep]
        if self.fft_norm.isChecked():
            mx = amp.max(axis=1, keepdims=True)
            mx[mx == 0] = 1.
        else:
            mx = max(amp.max(), 1e-30)
        amp = amp/mx
        if self.fft_db.isChecked():
            amp = 20.*np.log10(np.maximum(amp, 10**(-DB_RANGE/20.)))
            vmin, vmax, label = -DB_RANGE, 0., "Amplitude [dB]"
        else:
            vmin, vmax, label = 0., 1., "Amplitude (normalized)"
        cmap = self.fft_cmap.currentText()
        if self.fft_reversed.isChecked():
            cmap += "_r"
        img = ax.pcolormesh(x[order], freq, amp.T, cmap=cmap, vmin=vmin,
                            vmax=vmax, shading="nearest")
# Same x-limits, fonts and labels as the seismogram
        try:
            tax = self.axes[self.fig_plotted]
            ax.set_xlim(tax.get_xlim())
            xlabel = tax.get_xlabel()
            title = tax.get_title()
        except (IndexError, TypeError, AttributeError):
            xlabel = title = ""
        ax.set_ylim(0., freq[-1] if len(freq) else 1.)
        ax.tick_params(axis="both", labelsize=18)
        ax.set_xlabel(xlabel, fontsize=18)
        ax.set_ylabel("Frequency [Hz]", fontsize=18)
        ax.set_title(f"{title}: spectra", fontsize=16, loc="left")
        self.fft_cax = fig.add_axes([0.6, 0.92, 0.3, 0.02])
        cb = fig.colorbar(img, cax=self.fft_cax, orientation="horizontal")
        self.fft_cax.xaxis.set_ticks_position("top")
        self.fft_cax.xaxis.set_label_position("top")
        self.fft_cax.tick_params(labelsize=10, pad=1)
        cb.set_label(label, fontsize=10, labelpad=2)
        self._placeFFTAxes()
        self.fft_canvas.draw_idle()
        t1 = self.data.t0+n1*self.data.dt
        t2 = self.data.t0+(n2-1)*self.data.dt
        text = (f"Time window {t1:.3f} to {t2:.3f} s (zoom of the time "
                f"display), {len(x)} traces, frequency step {df:.2f} Hz")
        if nsmooth > 1:
            text += (f", smoothed over {nsmooth} bins "
                     f"({nsmooth*df:.1f} Hz, see Advanced)")
        else:
            text += ", no smoothing"
        self.fft_info.setHelpText(text)
