# -*- coding: utf-8 -*-
"""
"Signal (FFT)" tab of the data window: amplitude spectrum of every trace of
the gather on the screen, plotted as a colour image (position vs frequency).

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
from scipy.signal.windows import tukey

DEFAULT_COLORMAP = "viridis"
DEFAULT_FMAX = 200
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


class SpectrumTabMixin:
    """Spectrum tab of the data window."""

    def setupSpectrumTab(self):
        """Create the widget of the "Signal (FFT)" tab and return it."""
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)
        controls = QtWidgets.QHBoxLayout()
        controls.addWidget(QtWidgets.QLabel("Colormap:"))
        self.fft_cmap = QtWidgets.QComboBox()
        names = sorted((m for m in matplotlib.colormaps
                        if not m.endswith("_r")), key=str.lower)
        self.fft_cmap.addItems(names)
        self.fft_cmap.setCurrentText(DEFAULT_COLORMAP)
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
        controls.addStretch()
        layout.addLayout(controls)

        self.fft_fig = Figure()
        self.fft_canvas = FigureCanvas(self.fft_fig)
        layout.addWidget(self.fft_canvas)
        layout.addWidget(NavigationToolbar(self.fft_canvas, page))
        self.fft_info = QtWidgets.QLabel()
        layout.addWidget(self.fft_info)

        for w in (self.fft_cmap.currentTextChanged,
                  self.fft_reversed.toggled, self.fft_db.toggled,
                  self.fft_norm.toggled):
            w.connect(self.updateTraceTable)
        self.fft_fmax.editingFinished.connect(self.updateTraceTable)
        return page

    def fillSpectrum(self):
        """Plot the amplitude spectra of the gather on the screen."""
        fig = self.fft_fig
        fig.clear()
        ax = fig.add_subplot()
        x = np.asarray(self.x, dtype=float)
        v = np.asarray(self.v)
        if len(x) == 0 or v.ndim != 2 or v.shape[0] < len(x):
            ax.set_title("No data")
            self.fft_canvas.draw_idle()
            return
# Time window: the one shown in the "Signal (time)" tab
        n1 = max(int(self.nt_mn), 0)
        n2 = int(self.nt_mx) if self.nt_mx > 0 else v.shape[1]
        n2 = min(max(n2, n1+2), v.shape[1])
        order = np.argsort(x, kind="stable")
        freq, amp = amplitude_spectra(v[order, n1:n2], self.data.dt)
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
        fig.colorbar(img, ax=ax, label=label, pad=0.01)
        ax.set_xlabel(self.axes[self.fig_plotted].get_xlabel())
        ax.set_ylabel("Frequency [Hz]")
        try:
            title = self.axes[self.fig_plotted].get_title()
        except (IndexError, TypeError, AttributeError):
            title = ""
        t1 = self.data.t0+n1*self.data.dt
        t2 = self.data.t0+(n2-1)*self.data.dt
        ax.set_title(f"{title}: amplitude spectra")
        fig.tight_layout()
        self.fft_canvas.draw_idle()
        self.fft_info.setText(
            f"Time window {t1:.3f} to {t2:.3f} s (zoom of the time display), "
            + f"{len(x)} traces, frequency step {freq[1]-freq[0]:.2f} Hz"
            if len(freq) > 1 else "")
