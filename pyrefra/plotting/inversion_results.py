# -*- coding: utf-8 -*-
"""
Window showing the results of a tomographic inversion in three tabs:

    Model     starting model, final model and ray coverage, one above the
              other. Rays and mesh cells can be shown or hidden, and the final
              model can be shaded where the coverage is below a cut-off value
              chosen with a slider. Misfit statistics are shown as a legend.
    Inversion progress
              data misfit chi2 for every iteration, with explanation.
    Data      observed and calculated travel times per shot, misfit matrix
              (shot position vs receiver position) and mean misfit per shot
              and per receiver.

The window does not do any calculation on the inversion itself: everything
is passed in an InversionResult object built by Utilities.inversion.

Contains the following Classes:
    InversionResult
    InversionResultsWindow
Contains the following functions:
    misfit_statistics
    coverage_alpha
    add_crosses
"""

from dataclasses import dataclass, field
from typing import Any

import numpy as np
from matplotlib.backends.backend_qt5agg import (
    FigureCanvasQTAgg as FigureCanvas,
    NavigationToolbar2QT as NavigationToolbar)
from matplotlib.cm import ScalarMappable
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import BoundaryNorm, Normalize
from matplotlib.figure import Figure
from matplotlib.offsetbox import AnchoredText
from matplotlib.ticker import MaxNLocator
from matplotlib import colors, tri
import matplotlib.pyplot as plt
import colorcet as cc
from PyQt5 import QtCore, QtWidgets

# Width (in decades of coverage) over which the shading fades below cut-off
FADE_DECADES = 0.5
# Space around the model panels, in points: axis labels on the left and the
# bottom, colour bars with their labels on the right, titles above. "gap" is
# the vertical space between the upper panel and the lower ones (tick labels
# and titles), "hgap" the horizontal space between the two lower panels (colour
# bar of the left one with its label, axis labels of the right one)
MODEL_MARGINS = {"left": 62., "right": 92., "top": 52., "bottom": 46.,
                 "gap": 52., "hgap": 140., "cbar_pad": 8., "cbar_width": 14.}
# Same for the data page; the right margin holds the legend and colour bar
DATA_MARGINS = {"left": 70., "right": 175., "top": 50., "bottom": 46.,
                "gap": 46., "cbar_pad": 8., "cbar_width": 14.}
# Relative heights of the three panels of the data page
DATA_HEIGHTS = (1.7, 1.2, 1.)
# Colours of the curves (blue of the start screen, orange): sober and
# distinguishable for colour-blind readers
SERIES_COLORS = ("#2b5c8a", "#d9822b")


@dataclass
class InversionResult:
    """Everything the results window needs (velocities in m/s, times in ms)."""
    cells: list                 # list of (n, 2) arrays: cell polygons (x, z)
    start_model: Any            # velocity of every cell, starting model
    final_model: Any            # velocity of every cell, final model
    coverage: Any               # summed ray length in every cell [m]
    rays: list                  # list of (n, 2) arrays: ray paths
    xlim: tuple                 # horizontal extent [m]
    zmax: float                 # maximum plotted depth [m]
    shot_x: Any                 # shot position of every pick [m]
    rec_x: Any                  # receiver position of every pick [m]
    t_obs: Any                  # measured travel times [ms]
    t_calc: Any                 # calculated travel times [ms]
    chi2: float = np.nan
    chi2_history: Any = field(default_factory=list)
    iterations: int = 0
    smoothing: str = ""
    sensors: Any = None         # (n, 2) array of shot/receiver positions
    title: str = ""
    dir_start: str = ""
    dir_end: str = ""
    show_rays: bool = False
    show_mesh: bool = False
    constraint_lines: list = field(default_factory=list)  # a priori lines
# Function without argument returning ray paths traced in the smoothed final
# model (display only, see utilities/smooth_rays.py), or None
    smooth_rays_fn: Any = None
# Shot and receiver point numbers (as in PyRefra, counting from 1) of every
# pick, shown when hovering the data page; None: not known
    shot_nr: Any = None
    rec_nr: Any = None


def misfit_statistics(t_obs, t_calc):
    """
    Misfit of calculated vs observed times.

    Returns
    -------
    dict with n, rms (L2 norm: sqrt(mean(dt**2))), l1 (mean |dt|) and
    mean (mean dt), dt = t_calc - t_obs, same unit as the input.
    """
    dt = np.asarray(t_calc, dtype=float)-np.asarray(t_obs, dtype=float)
    if len(dt) == 0:
        return {"n": 0, "rms": np.nan, "l1": np.nan, "mean": np.nan}
    return {"n": len(dt), "rms": float(np.sqrt(np.mean(dt**2))),
            "l1": float(np.mean(np.abs(dt))), "mean": float(np.mean(dt))}


def coverage_alpha(log_cov, cutoff, fade=FADE_DECADES):
    """
    Opacity of every cell for shading by coverage: 1 at and above the cut-off
    (log10 of coverage), decreasing linearly to 0 at cutoff-fade. Cells
    without coverage (nan) get 0.
    """
    log_cov = np.asarray(log_cov, dtype=float)
    alpha = np.clip(1.-(cutoff-log_cov)/fade, 0., 1.)
    alpha[~np.isfinite(log_cov)] = 0.
    return alpha


def polygon_area(xy):
    """Area of a polygon given by its (n, 2) corner coordinates."""
    xy = np.asarray(xy, dtype=float)
    if len(xy) < 3:
        return 0.
    x, y = xy[:, 0], xy[:, 1]
    return 0.5*abs(np.dot(x, np.roll(y, -1))-np.dot(y, np.roll(x, -1)))


def add_crosses(ax):
    """
    Replace the grid of ax by small crosses at the intersections of the major
    ticks (as on maps).
    """
    ax.grid(False)
    x0, x1 = sorted(ax.get_xlim())
    z0, z1 = sorted(ax.get_ylim())
    xt = [x for x in ax.get_xticks() if x0 < x < x1]
    zt = [z for z in ax.get_yticks() if z0 < z < z1]
    if not xt or not zt:
        return None
    xx, zz = np.meshgrid(xt, zt)
    line, = ax.plot(xx.ravel(), zz.ravel(), "+", color="k", ms=8, mew=0.7,
                    zorder=6)
    return line


def draw_constraint_lines(ax, lines):
    """
    Draw the a priori lines (see utilities/constraints.py): interfaces as
    dashed black lines with a white halo, borehole layer boundaries as short
    thick lines on a thin vertical line showing the hole, with its name.
    """
    if not lines:
        return
    halo = dict(color="white", lw=3.2, zorder=8, solid_capstyle="butt")
    holes = {}
    for line in lines:
        xz = np.asarray(line["xz"])
        if line["kind"] == "interface":
            ax.plot(xz[:, 0], xz[:, 1], **halo)
            ax.plot(xz[:, 0], xz[:, 1], color="black", lw=1.6, ls="--",
                    zorder=9)
        else:
            ax.plot(xz[:, 0], xz[:, 1], **halo)
            ax.plot(xz[:, 0], xz[:, 1], color="black", lw=2.2, zorder=9,
                    solid_capstyle="butt")
            h = holes.setdefault(line["name"], [line["x"], line["surface"],
                                                line["depth"]])
            h[2] = max(h[2], line["depth"])
    for name, (x, z0, dmax) in holes.items():
        ax.plot([x, x], [z0, z0-dmax], color="black", lw=0.8, ls=":",
                zorder=9)
        ax.text(x, z0-dmax, f" {name}", ha="left", va="top", fontsize=8,
                zorder=9, bbox=dict(facecolor="white", alpha=0.7, lw=0,
                                    pad=0.5))


class InversionProgress:
    """
    Small window shown during the inversion: iteration number, data misfit
    chi2 of each iteration and a progress bar.

    The bar shows the fraction of the maximum number of iterations if one is
    given, otherwise how far chi2 has come down from its starting value
    towards the target chi2 = 1 (on a logarithmic scale).

    Usage: progress = InversionProgress(max_iter); then
    mgr.inv.setPostStep(progress.step) before mgr.invert(...);
    progress.message("...") for other phases; progress.close() at the end.
    """

    def __init__(self, max_iter=0, parent=None):
        self.max_iter = int(max_iter) if max_iter and max_iter < 1000 else 0
        self.chi2_0 = None
        self.history = []
        self.dialog = QtWidgets.QProgressDialog(parent)
        self.dialog.setWindowTitle("Tomography inversion")
        self.dialog.setCancelButton(None)
        self.dialog.setMinimumDuration(0)
        self.dialog.setAutoClose(False)
        self.dialog.setAutoReset(False)
        self.dialog.setMinimumWidth(520)
        self.dialog.setRange(0, 1000)
        self.dialog.setValue(0)
        self.message("Building the mesh and the starting model, first "
                     "forward calculation...")
        self.dialog.show()
        self._refresh()

    @staticmethod
    def _refresh():
        QtWidgets.QApplication.processEvents()

    def message(self, text):
        """Show a text without changing the progress bar."""
        self.dialog.setLabelText(text)
        self._refresh()

    def step(self, iteration, inv):
        """Post-step function of the pyGIMLi inversion."""
        try:
            chi2 = float(inv.chi2())
        except Exception:
            chi2 = np.nan
        if iteration == 0 or self.chi2_0 is None:
            self.chi2_0 = chi2
            self.history = []
            text = (f"Starting model: chi² = {chi2:.2f}\n"
                    "Iteration 1 running...")
        else:
            self.history.append(chi2)
            iteration = len(self.history)
            last = ", ".join(f"{c:.2f}" for c in self.history[-6:])
            if len(self.history) > 6:
                last = "..., "+last
            of = f" of {self.max_iter}" if self.max_iter else ""
            if chi2 <= 1. or (self.max_iter and iteration >= self.max_iter):
                nxt = "Finished: calculating rays, preparing the plots..."
            else:
                nxt = (f"Iteration {iteration+1} running (unless the misfit "
                       "does not decrease any more)...")
            text = (f"Iteration {iteration}{of} done: chi² = {chi2:.2f}"
                    f"  (target: 1)\nchi² per iteration: {last}\n"
                    f"Starting model: chi² = {self.chi2_0:.2f}.\n{nxt}")
        self.dialog.setLabelText(text)
        self.dialog.setValue(int(round(1000*self._fraction(iteration,
                                                            chi2))))
        self._refresh()

    def _fraction(self, iteration, chi2):
        if self.max_iter:
            frac = iteration/self.max_iter
        else:
            frac = 0.
        c0 = self.chi2_0
        if c0 is not None and np.isfinite(chi2) and c0 > 1. and chi2 > 0:
            frac = max(frac, np.log(c0/chi2)/np.log(c0))
        return float(np.clip(frac, 0., 1.))

    def close(self):
        self.dialog.setValue(1000)
        self.dialog.close()
        self._refresh()


class _Page(QtWidgets.QWidget):
    """Tab page with a matplotlib figure, its toolbar and optional controls."""

    def __init__(self, controls=None):
        super().__init__()
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(2, 2, 2, 2)
        layout.setSpacing(2)
        if controls is not None:
            layout.addLayout(controls)
        self.fig = Figure()
        self.canvas = FigureCanvas(self.fig)
        layout.addWidget(self.canvas, stretch=1)
        layout.addWidget(NavigationToolbar(self.canvas, self))


class InversionResultsWindow(QtWidgets.QWidget):
    """Results of the tomography in three tabs (see module docstring)."""

    closed = QtCore.pyqtSignal()

    def __init__(self, result):
        super().__init__()
        self.res = result
# Velocity color scale of the model page: limits, index in model_colors,
# colormap and color levels (changed with the controls of the model page).
# Default limits are the 1% and 99% quantiles of the final model, rounded to
# 50 m/s (minimum, upwards) and 100 m/s (maximum, downwards); if the maximum
# is below 1600 m/s the rainbow scale is used instead of the special one
        self.model_colors = ["Special P (cyan=1500)", "Special S (cyan=500)",
                             "rainbow", "viridis", "seismic"]
        final = np.asarray(result.final_model, dtype=float)
        self.v_scale_min = np.ceil(np.quantile(final, 0.01)/50.)*50.
        self.v_scale_max = int(np.quantile(final, 0.99)/100.)*100.
        self.color_number = 2 if self.v_scale_max < 1600. else 0
        self.cmap = None
        self.levels = None
        self.color_map()
        self.setWindowTitle("Tomography results")
        self.resize(1600, 1000)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(2, 2, 2, 2)
        self.tabs = QtWidgets.QTabWidget()
        layout.addWidget(self.tabs)

        diff = np.asarray(result.t_calc)-np.asarray(result.t_obs)
        self.diff = diff
        self.stats = misfit_statistics(result.t_obs, result.t_calc)
        self.cell_area = np.array([polygon_area(c) for c in result.cells])
        self.density = True
        self._set_coverage()

        self.model_page = _Page(self._model_controls())
        self.tabs.addTab(self.model_page, "Model")
        self.progress_page = _Page()
        self.tabs.addTab(self.progress_page, "Inversion progress")
        self.data_page = _Page()
        self.tabs.addTab(self.data_page, "Data (observed and calculated)")

        self.draw_model_page()
        self.draw_progress_page()
        self.draw_data_page()

    def closeEvent(self, event):
        self.closed.emit()
        super().closeEvent(event)

    def wait_for_user(self):
        """
        Block (with the GUI running) until the user finishes with a right
        click in the model figure or ESC, or until the window is closed.
        """
        loop = QtCore.QEventLoop()

        def on_click(ev):
            if ev.button == 3:
                loop.quit()

        def on_key(ev):
            if ev.key == "escape":
                loop.quit()

        self.closed.connect(loop.quit)
        canvas = self.model_page.canvas
        cids = [canvas.mpl_connect("button_press_event", on_click),
                canvas.mpl_connect("key_press_event", on_key)]
        loop.exec_()
        for cid in cids:
            canvas.mpl_disconnect(cid)
        try:
            self.closed.disconnect(loop.quit)
        except TypeError:
            pass

    def vel_scale(self, ncol=128, scale="specialP"):
        if "special" in scale:
            cmp = colors.LinearSegmentedColormap.from_list(
                'velocities',
                ['violet', 'darkgreen', 'forestgreen', 'cyan', 'blue',
                 'springgreen', 'lime', 'greenyellow', 'yellow', 'yellow',
                 'gold', 'orange', 'orangered', 'red'], N=ncol)
        elif "rainbow" in scale:
            cmp = cc.cm.rainbow4
        else:
            cmp = plt.get_cmap(scale)

        cmp.set_under('pink')
        cmp.set_over('darkred')
        cols = cmp(np.linspace(0, 1, ncol))
        return cmp, cols

    def color_map(self):
        """
        Calculate the colormap (self.cmap) and the color levels (self.levels)
        from self.v_scale_min, self.v_scale_max and self.color_number.
        Limits <= 0 are replaced by the quantiles of the models, rounded to
        100 m/s. If the scale is not possible, a warning is shown and nothing
        is changed.

        Returns
        -------
        bool
            True if the color scale has been changed.
        """
        res = self.res
        color_number = self.color_number
        color_scale = self.model_colors[color_number]
        if "Special" in color_scale:
            color_scale = "specialP" if "1500" in color_scale else "specialS"
        ncol = 128
        lin_scale = "special" not in color_scale
        vmin, vmax = self.v_scale_min, self.v_scale_max
        if vmin <= 0:
            vmin = max(np.quantile(res.start_model, 0.01),
                       np.quantile(res.final_model, 0.01))
            vmin = np.ceil(vmin/100.)*100.
        if vmax <= 0:
            vmax = max(np.quantile(res.start_model, 0.99),
                       np.quantile(res.final_model, 0.99))
            vmax = int(vmax/100.)*100.
        if vmax < 1600 and color_scale == "specialP":
            QtWidgets.QMessageBox.warning(
                self, "Warning", "Maximum velocity < 1600\nColor scale "
                "changed to rainbow")
            lin_scale = True
            color_scale = "rainbow"
            color_number = self.model_colors.index("rainbow")
# Define color scale and colors for values above and below extreme scale values
        cmp, _ = self.vel_scale(ncol=ncol, scale=color_scale)
        if lin_scale:
            levels = np.linspace(vmin, vmax, ncol)
        else:
            ncyan = int(ncol/16*4)
            vcyan = 1500 if color_scale == "specialP" else 500
            levels = np.array(list(np.linspace(vmin, vcyan, ncyan))
                              + list(np.linspace(vcyan+1, vmax, ncol-ncyan)))
        if np.any(np.diff(levels) <= 0):
            QtWidgets.QMessageBox.warning(
                self, "Warning", "The velocity limits are not possible for "
                "this color scale (the minimum must be smaller than the "
                "maximum and, for the special color scales, than "
                "1500 m/s (P) or 500 m/s (S))")
            return False
        self.v_scale_min, self.v_scale_max = vmin, vmax
        self.color_number = color_number
        self.cmap, self.levels = cmp, levels
        return True

    def _change_colors(self, *args):
        """
        Apply the velocity limits and the colormap chosen in the controls of
        the model page and redraw the page.
        """
        try:
            vmin = float(self.ed_vmin.text())
            vmax = float(self.ed_vmax.text())
        except ValueError:
            self._show_color_controls()
            return
        number = self.cmap_combo.currentIndex()
        if (vmin, vmax, number) == (self.v_scale_min, self.v_scale_max,
                                    self.color_number):
            return
        old = (self.v_scale_min, self.v_scale_max, self.color_number)
        self.v_scale_min, self.v_scale_max, self.color_number = (
            vmin, vmax, number)
        if not self.color_map():
            self.v_scale_min, self.v_scale_max, self.color_number = old
        self._show_color_controls()
        self.draw_model_page()

    def _show_color_controls(self):
        """Show the actual color scale (limits, colormap) in the controls."""
        for w, text in ((self.ed_vmin, f"{self.v_scale_min:g}"),
                        (self.ed_vmax, f"{self.v_scale_max:g}")):
            w.setText(text)
        self.cmap_combo.blockSignals(True)
        self.cmap_combo.setCurrentIndex(self.color_number)
        self.cmap_combo.blockSignals(False)

# ------------------------------------------------------------------ model
    def _model_controls(self):
        row = QtWidgets.QHBoxLayout()
        self.cb_rays = QtWidgets.QCheckBox("Rays")
        self.cb_rays.setChecked(self.res.show_rays)
        self.cb_smooth = QtWidgets.QCheckBox("smooth rays")
        self.cb_smooth.setToolTip(
            "Rays traced again in the final model interpolated linearly "
            "between cell centres (fine mesh): they bend continuously "
            "instead of at the cell edges.\nDisplay only: travel times, "
            "coverage and inversion are those of the pyGIMLi rays.")
        self.cb_smooth.setEnabled(self.res.smooth_rays_fn is not None)
        self.smooth_rays = None
        self.cb_mesh = QtWidgets.QCheckBox("Mesh cells")
        self.cb_mesh.setChecked(self.res.show_mesh)
        self.cb_true = QtWidgets.QCheckBox("true scale")
        self.cb_true.setToolTip("Same scale for distance and depth (no "
                                "vertical exaggeration)")
        self.cb_true.setChecked(True)
        self.cb_interp = QtWidgets.QCheckBox("interpolated")
        self.cb_interp.setToolTip(
            "Final model interpolated between the cell centres (triangulated"
            " contour plot) instead of one color per cell")
        self.cb_interp.setChecked(False)
        self.cb_shade = QtWidgets.QCheckBox("Shade by coverage")
        self.cb_shade.setToolTip("Final model faded where the coverage is "
                                 "below the cut-off")
        self.cb_shade.setChecked(True)
        self.cov_kind = QtWidgets.QComboBox()
        self.cov_kind.addItems(["per m² of cell", "per cell"])
        self.cov_kind.setToolTip(
            "Coverage of every cell:\n"
            "per m²: summed length of the rays in the cell divided by its "
            "area [m/m²]; small cells near the surface are not penalized.\n"
            "per cell: summed length of the rays in the cell [m].")
        self.slider = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.slider.setRange(0, 200)
        self.slider.setMinimumWidth(250)
        self.cut_label = QtWidgets.QLabel()
        self.cov_kind.setSizeAdjustPolicy(
            QtWidgets.QComboBox.AdjustToContents)
        self.cov_kind.setSizePolicy(QtWidgets.QSizePolicy.Fixed,
                                    QtWidgets.QSizePolicy.Fixed)
        self.slider.setMaximumWidth(400)
        self.cut_label.setSizePolicy(QtWidgets.QSizePolicy.Ignored,
                                     QtWidgets.QSizePolicy.Preferred)
        self.cut_label.setMinimumWidth(10)
        self.ed_vmin = QtWidgets.QLineEdit()
        self.ed_vmax = QtWidgets.QLineEdit()
        for ed, name in ((self.ed_vmin, "minimum"), (self.ed_vmax, "maximum")):
            ed.setFixedWidth(ed.fontMetrics().horizontalAdvance("00000")+14)
            ed.setToolTip(f"{name.capitalize()} velocity of the color scale "
                          "[m/s]; 0: calculated automatically")
        self.cmap_combo = QtWidgets.QComboBox()
        self.cmap_combo.addItems(self.model_colors)
        self.cmap_combo.setToolTip("Color map of the velocity models")
        self.cmap_combo.setSizeAdjustPolicy(
            QtWidgets.QComboBox.AdjustToContents)
        self.cmap_combo.setSizePolicy(QtWidgets.QSizePolicy.Fixed,
                                      QtWidgets.QSizePolicy.Fixed)
        self._show_color_controls()
        for w in (self.cb_rays, self.cb_smooth, self.cb_mesh, self.cb_true,
                  self.cb_interp):
            row.addWidget(w)
        row.addWidget(QtWidgets.QLabel("   vmin:"))
        row.addWidget(self.ed_vmin)
        row.addWidget(QtWidgets.QLabel(" vmax:"))
        row.addWidget(self.ed_vmax)
        row.addWidget(QtWidgets.QLabel(" color map:"))
        row.addWidget(self.cmap_combo)
        row.addWidget(self.cb_shade)
        row.addWidget(QtWidgets.QLabel("   Coverage:"))
        row.addWidget(self.cov_kind)
        row.addWidget(QtWidgets.QLabel(" cut-off:"))
        row.addWidget(self.slider)
        row.addWidget(self.cut_label, stretch=1)
        self._default_cut()
        self.cb_rays.toggled.connect(self.update_model_page)
        self.cb_smooth.toggled.connect(self.update_model_page)
        self.cb_mesh.toggled.connect(self.update_model_page)
        self.cb_shade.toggled.connect(self.update_model_page)
        self.cb_interp.toggled.connect(self.update_model_page)
        self.cb_true.toggled.connect(self._model_resize_draw)
        self.cov_kind.currentIndexChanged.connect(self._change_coverage)
        self.slider.valueChanged.connect(self.update_model_page)
        self.ed_vmin.editingFinished.connect(self._change_colors)
        self.ed_vmax.editingFinished.connect(self._change_colors)
        self.cmap_combo.currentIndexChanged.connect(self._change_colors)
        return row

    def _set_coverage(self):
        """
        log10 of the coverage of every cell: ray length per cell area
        (self.density True) or per cell, and its range.
        """
        cov = np.asarray(self.res.coverage, dtype=float)
        if self.density:
            with np.errstate(divide="ignore", invalid="ignore"):
                cov = np.where(self.cell_area > 0, cov/self.cell_area, 0.)
        with np.errstate(divide="ignore"):
            self.log_cov = np.where(cov > 0, np.log10(cov), np.nan)
        finite = self.log_cov[np.isfinite(self.log_cov)]
        self.lc_min = float(finite.min()) if len(finite) else 0.
        self.lc_max = float(finite.max()) if len(finite) else 1.
        if self.lc_max <= self.lc_min:
            self.lc_max = self.lc_min+1.

    def _cov_unit(self):
        return "m/m²" if self.density else "m"

    def _default_cut(self):
        """Default cut-off: 10% quantile of the (non zero) coverage."""
        finite = self.log_cov[np.isfinite(self.log_cov)]
        cut0 = np.quantile(finite, 0.1) if len(finite) else self.lc_min
        self.slider.blockSignals(True)
        self.slider.setValue(self._cut_to_slider(cut0))
        self.slider.blockSignals(False)

    def _change_coverage(self, index):
        self.density = index == 0
        self._set_coverage()
        self._default_cut()
        self.draw_model_page()

    def _model_resize_draw(self, *args):
        self._model_resize()
        self.model_page.canvas.draw_idle()

    def _slider_to_cut(self, value):
        return self.lc_min+(self.lc_max-self.lc_min)*value/200.

    def _cut_to_slider(self, cut):
        return int(round((cut-self.lc_min)/(self.lc_max-self.lc_min)*200.))

    def cutoff(self):
        """Actual coverage cut-off, log10 of the summed ray length [m]."""
        return self._slider_to_cut(self.slider.value())

    def _model_axes_setup(self, ax, title):
        res = self.res
        ax.set_xlim(*res.xlim)
        ax.set_ylim(-res.zmax, max(0., self._top()))
# The panels fill the page width: the vertical exaggeration is shown at the
# bottom of the page (see _update_exaggeration)
        ax.set_aspect("auto")
        ax.set_title(title, fontsize=12)
        ax.set_ylabel("Depth [m]")
        ax.xaxis.set_major_locator(MaxNLocator(nbins=12, steps=[1, 2, 5, 10]))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 5, 10]))
        if res.sensors is not None and len(res.sensors):
            s = np.asarray(res.sensors)
            ax.plot(s[:, 0], s[:, 1], "v", color="k", ms=4, zorder=7,
                    clip_on=False)

    def _top(self):
        s = self.res.sensors
        if s is None or len(s) == 0:
            return 0.
        return float(np.max(np.asarray(s)[:, 1]))

    def draw_model_page(self):
        res = self.res
        fig = self.model_page.fig
        fig.clear()
# Final model in the upper half, starting model and coverage side by side in
# the lower half (positions are set by _layout_model)
        self.ax_final = fig.add_axes([0.1, 0.5, 0.8, 0.4])
        self.ax_start = fig.add_axes([0.1, 0.1, 0.35, 0.3],
                                     sharex=self.ax_final,
                                     sharey=self.ax_final)
        self.ax_cov = fig.add_axes([0.55, 0.1, 0.35, 0.3],
                                   sharex=self.ax_final,
                                   sharey=self.ax_final)
        axs = [self.ax_final, self.ax_start, self.ax_cov]
        levels = np.asarray(self.levels, dtype=float)
# Values outside the levels get the "under" and "over" colors of the colormap
        self.vnorm = BoundaryNorm(levels, self.cmap.N, clip=False)

# Starting model
        pc = PolyCollection(res.cells, array=np.asarray(res.start_model),
                            cmap=self.cmap, norm=self.vnorm, edgecolors="face",
                            linewidths=0.)
        self.ax_start.add_collection(pc)
        self._model_axes_setup(self.ax_start, "Starting model")

# Final model: faces coloured "by hand" so that they can be shaded
        self.pc_final = PolyCollection(res.cells, edgecolors="none",
                                       linewidths=0.)
        self.ax_final.add_collection(self.pc_final)
# Interpolated final model (created when first needed) and white cover
# whose opacity is the coverage shading in that case
        self.tri_cs = None
        self.shade_pc = PolyCollection(res.cells, edgecolors="none",
                                       linewidths=0., zorder=2)
        self.ax_final.add_collection(self.shade_pc)
        self._model_axes_setup(self.ax_final, "Final model")
        self.rays_lc = LineCollection(res.rays, colors="k", linewidths=0.3,
                                      alpha=0.5, zorder=4)
        self.ax_final.add_collection(self.rays_lc)
        self.mesh_pc = PolyCollection(res.cells, facecolors="none",
                                      edgecolors=(0.3, 0.3, 0.3, 0.8),
                                      linewidths=0.2, zorder=3)
        self.ax_final.add_collection(self.mesh_pc)
        s = self.stats
        legend = (f"$\\chi^2$ = {res.chi2:.2f}, {s['n']} picks, "
                  f"{res.iterations} it.\n"
                  f"RMS (L2) = {s['rms']:.2f} ms, L1 = {s['l1']:.2f} ms\n"
                  f"v: {res.final_model.min():0.0f} - "
                  f"{res.final_model.max():0.0f} m/s")
        box = AnchoredText(legend, loc="lower right", prop=dict(size=9),
                           frameon=True)
# White, slightly transparent box drawn above the model, rays, mesh and the
# tick crosses (zorder 6)
        box.patch.set_facecolor("white")
        box.patch.set_alpha(0.8)
        box.set_zorder(10)
        self.ax_start.add_artist(box)

# Coverage
        cov_norm = Normalize(self.lc_min, self.lc_max)
        lc = np.ma.masked_invalid(self.log_cov)
        pc_cov = PolyCollection(res.cells, array=lc, cmap=_coverage_cmap(),
                                norm=cov_norm, edgecolors="face",
                                linewidths=0.)
        self.ax_cov.add_collection(pc_cov)
        self._model_axes_setup(self.ax_cov, "Ray coverage")
        self.ax_start.set_xlabel("Distance [m]")
        self.ax_cov.set_xlabel("Distance [m]")

        for ax in axs:
            add_crosses(ax)
            draw_constraint_lines(ax, res.constraint_lines)
        if res.dir_start:
            for ax in axs:
                ax.text(0., 1.01, res.dir_start, transform=ax.transAxes,
                        ha="left", va="bottom", fontsize=11)
                ax.text(1., 1.01, res.dir_end, transform=ax.transAxes,
                        ha="right", va="bottom", fontsize=11)
        sm = ScalarMappable(norm=self.vnorm, cmap=self.cmap)
# Colour bars in axes of their own, placed by _layout_model
        self.model_axes = list(axs)
        self.model_caxes = [fig.add_axes([0.9, 0.1, 0.01, 0.2])
                            for _ in axs]
        for cax in self.model_caxes[:2]:
            fig.colorbar(sm, cax=cax, label="Velocity [m/s]", extend="both")
        label = ("log10(ray length per area [m/m²])" if self.density
                 else "log10(ray length [m])")
        cb = fig.colorbar(pc_cov, cax=self.model_caxes[2], label=label)
        self.cut_line = cb.ax.axhline(self.cutoff(), color=SERIES_COLORS[0],
                                      lw=2)
        if res.title:
            fig.suptitle(res.title, fontsize=14, fontweight="bold",
                         y=0.995, va="top")
        self.ve_text = fig.text(0.995, 0.005, "", ha="right", va="bottom",
                                fontsize=10)
        self.quit_text = fig.text(0.005, 0.005, "Press right mouse button to "
                                  "quit", ha="left", va="bottom", fontsize=10)
        if getattr(self, "_ve_cid", None) is None:
            self._ve_cid = fig.canvas.mpl_connect(
                "resize_event", self._model_resize)
        self._model_resize()
        self.update_model_page()

    def _model_resize(self, *args):
        self._layout_model()
        self._update_exaggeration()

    def _layout_model(self):
        """
        Make the model panels as large as possible: the final model in the
        upper half, the starting model (left) and the coverage (right) in the
        lower half. The margins around them are fixed in points (room for
        labels and colour bars only), so they keep the same size when the
        window size changes.
        """
        fig = self.model_page.fig
        w_pt, h_pt = fig.get_size_inches()*72.
        if w_pt <= 0 or h_pt <= 0:
            return
        m = MODEL_MARGINS
        top = m["top"] if self.res.title else m["top"]-18.
        width = w_pt-m["left"]-m["right"]
        h_avail = h_pt-top-m["bottom"]-m["gap"]
        if width <= m["hgap"]+20 or h_avail <= 20:
            return
        left = m["left"]
        h_top = h_bot = h_avail/2.
# True scale: height/width of the panels = depth range/distance range. If
# the panels would be too high, they are made narrower (and centred)
        if self.cb_true.isChecked():
            ratio = self._depth_to_distance()
            w_new = min(width, (h_avail/ratio+m["hgap"]/2.)/1.5)
            if w_new <= m["hgap"]+20:
                return
            left += (width-w_new)/2.
            width = w_new
            h_top = ratio*width
            h_bot = ratio*(width-m["hgap"])/2.
        w_bot = (width-m["hgap"])/2.
        y_top = h_pt-top
        y_bot = y_top-h_top-m["gap"]
# Panels and colour bars: final model, starting model, coverage
        rects = ((left, y_top-h_top, width, h_top),
                 (left, y_bot-h_bot, w_bot, h_bot),
                 (left+w_bot+m["hgap"], y_bot-h_bot, w_bot, h_bot))
        for (x, y, w, h), ax, cax in zip(rects, self.model_axes,
                                         self.model_caxes):
            ax.set_position([x/w_pt, y/h_pt, w/w_pt, h/h_pt])
            cax.set_position([(x+w+m["cbar_pad"])/w_pt, y/h_pt,
                              m["cbar_width"]/w_pt, h/h_pt])

    def _depth_to_distance(self):
        """Depth range / distance range of the model panels."""
        x0, x1 = self.res.xlim
        dz = max(0., self._top())+self.res.zmax
        return dz/abs(x1-x0) if x1 != x0 and dz > 0 else 0.3

    def model_figure_size(self, width_in=16.):
        """
        Figure size (inches) for saving the model page: with true scale, the
        height follows from the width so that the panels are not reduced.
        """
        m = MODEL_MARGINS
        top = m["top"] if self.res.title else m["top"]-18.
        w_pt = width_in*72.
        width = w_pt-m["left"]-m["right"]
        if self.cb_true.isChecked():
            ratio = self._depth_to_distance()
            h_top = min(max(width*ratio, 72.), 5.*72.)
            h_bot = min(max((width-m["hgap"])/2.*ratio, 72.), 5.*72.)
        else:
            h_top = h_bot = 4.*72.
        return width_in, (top+m["bottom"]+m["gap"]+h_top+h_bot)/72.

    def _update_exaggeration(self, *args):
        """Write the vertical exaggeration of the final model panel."""
        ax = self.ax_final
        bb = ax.get_window_extent()
        x0, x1 = ax.get_xlim()
        z0, z1 = ax.get_ylim()
        if bb.width <= 0 or bb.height <= 0 or x1 == x0 or z1 == z0:
            return
        ve = (bb.height/abs(z1-z0))/(bb.width/abs(x1-x0))
        self.ve_text.set_text(f"Vertical exaggeration: x {ve:.2f}")

    def _ray_paths(self):
        """
        Rays to draw: those of the inversion, or, if "smooth rays" is
        checked, those traced in the smoothed model (calculated at the first
        use only, which takes a few seconds).
        """
        if not (self.cb_smooth.isChecked() and self.cb_rays.isChecked()):
            return self.res.rays
        if self.smooth_rays is None:
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
            try:
                self.smooth_rays = self.res.smooth_rays_fn()
            except Exception as error:
                print(f"Smooth rays could not be calculated: {error}")
                self.smooth_rays = []
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()
        if len(self.smooth_rays) == 0:
            self.cb_smooth.blockSignals(True)
            self.cb_smooth.setChecked(False)
            self.cb_smooth.blockSignals(False)
            return self.res.rays
        return self.smooth_rays

    def update_model_page(self, *args):
        res = self.res
        cut = self.cutoff()
        rgba = self.cmap(self.vnorm(np.asarray(res.final_model)))
        alpha = np.ones(len(rgba))
        if self.cb_shade.isChecked():
            alpha = coverage_alpha(self.log_cov, cut)
            rgba[:, 3] = alpha
            per = "per m² of cell" if self.density else "per cell"
            self.cut_label.setText(
                f"10^{cut:.2f} = {10**cut:.3g} m of rays {per}")
        else:
            self.cut_label.setText("(shading off)")
        self.slider.setEnabled(self.cb_shade.isChecked())
        self.pc_final.set_facecolor(rgba)
        self._update_interpolated(alpha)
        self.rays_lc.set_segments(self._ray_paths())
        self.cb_smooth.setEnabled(self.cb_rays.isChecked()
                                  and self.res.smooth_rays_fn is not None)
        self.rays_lc.set_visible(self.cb_rays.isChecked())
        self.mesh_pc.set_visible(self.cb_mesh.isChecked())
        self.cut_line.set_ydata([cut, cut])
        self.cut_line.set_visible(self.cb_shade.isChecked())
        self.model_page.canvas.draw_idle()

    def _update_interpolated(self, alpha):
        """
        Show the final model either cell by cell (pc_final) or interpolated
        between the cell centres (triangulated contour plot, triangles
        between cells without coverage left out). In the latter case the
        coverage shading (opacity alpha of every cell) is done with a white
        semi-transparent cover over the model.
        """
        interp = self.cb_interp.isChecked()
        self.pc_final.set_visible(not interp)
        if interp and self.tri_cs is None:
            centers = np.array([np.mean(c, axis=0) for c in self.res.cells])
            triang = tri.Triangulation(centers[:, 0], centers[:, 1])
            isbad = np.isclose(np.asarray(self.res.coverage, dtype=float), 0.)
            triang.set_mask(np.all(isbad[triang.triangles], axis=1))
            self.tri_cs = self.ax_final.tricontourf(
                triang, np.asarray(self.res.final_model, dtype=float),
                levels=np.asarray(self.levels, dtype=float), cmap=self.cmap,
                norm=self.vnorm, extend="both", zorder=1)
        if self.tri_cs is not None:
            self.tri_cs.set_visible(interp)
        self.shade_pc.set_visible(interp)
        if interp:
            cover = np.ones((len(alpha), 4))
            cover[:, 3] = 1.-alpha
            self.shade_pc.set_facecolor(cover)

# --------------------------------------------------------------- progress
    def draw_progress_page(self):
        res = self.res
        fig = self.progress_page.fig
        fig.clear()
        gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.2], hspace=0.35)
        ax = fig.add_subplot(gs[0])
        hist = np.asarray(res.chi2_history, dtype=float)
# chi2_history[0] is the misfit of the starting model, the following values
# the misfit after each iteration: the x-axis starts at iteration 1
        if len(hist) > 1:
            it = np.arange(1, len(hist))
            ax.semilogy(it, hist[1:], "o-", color=SERIES_COLORS[0], lw=1.6,
                        ms=6)
            ax.set_xlim(0.5, max(len(hist)-0.5, 1.5))
        ax.axhline(1., color="0.35", ls="--", lw=1.2,
                   label="$\\chi^2$ = 1: fit within the pick uncertainties")
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.grid(True, which="major", color="0.6")
        ax.grid(True, which="minor", axis="y", color="0.85", ls=":")
        ax.set_xlabel("Iteration")
        ax.set_ylabel("$\\chi^2$ (log scale)")
        ax.set_title("Convergence of the inversion: data misfit $\\chi^2$ "
                     "after each iteration")
        ax.legend(loc="upper right")
        start = f"{hist[0]:.2f}" if len(hist) else "?"
        text = (
            "$\\chi^2$ (chi-square) is the mean of the squared misfits "
            "weighted by the pick uncertainties: "
            "$\\chi^2 = \\frac{1}{N}\\sum_i ((t_{calc,i}-t_{obs,i})"
            "/\\sigma_i)^2$.\n"
            "$\\chi^2 \\approx 1$: the model explains the picks within their "
            "uncertainties.  $\\chi^2 \\gg 1$: data not fitted (more "
            "iterations, less smoothing, or picking errors).\n"
            "$\\chi^2 \\ll 1$: over-fitting (uncertainties too large, model "
            "may contain artefacts).   Starting model: "
            f"$\\chi^2$ = {start}.\n"
            f"Smoothing: {res.smoothing}")
        tax = fig.add_subplot(gs[1])
        tax.axis("off")
        tax.text(0., 1., text, va="top", ha="left", fontsize=10, wrap=True,
                 transform=tax.transAxes)
        self.progress_page.canvas.draw_idle()

# ------------------------------------------------------------------- data
    def draw_data_page(self):
        res = self.res
        fig = self.data_page.fig
        fig.clear()
        ax_h = fig.add_subplot(3, 1, 1)
        ax_m = fig.add_subplot(3, 1, 2, sharex=ax_h)
        ax_a = fig.add_subplot(3, 1, 3, sharex=ax_h)
        self.data_axes = (ax_h, ax_m, ax_a)
        self.data_cax = fig.add_axes([0.9, 0.4, 0.01, 0.2])
        self.shot_cax = fig.add_axes([0.9, 0.7, 0.01, 0.2])
        sx = np.asarray(res.shot_x, dtype=float)
        gx = np.asarray(res.rec_x, dtype=float)
        tobs = np.asarray(res.t_obs, dtype=float)
        tcal = np.asarray(res.t_calc, dtype=float)
        diff = self.diff
        self._data_numbers(sx, gx)

# Travel time curves: observed (dots) and calculated (lines), one colour per
# shot. The calculated curve starts at t = 0 at the shot position (there is
# usually no receiver exactly there).
# The colour of a shot gives its position (continuous colour scale with a
# colour bar), so that neighbouring shots have similar colours
        shots = np.unique(sx)
        shot_norm = Normalize(shots.min(), shots.max()
                              if shots.max() > shots.min() else shots.min()+1)
        shot_cmap = _shot_cmap()
        self.shot_artists = {}
        for s in shots:
            col = shot_cmap(shot_norm(s))
            k = np.where(sx == s)[0]
            k = k[np.argsort(gx[k])]
            dots, = ax_h.plot(gx[k], tobs[k], "o", ms=3.5, color=col)
            xc = np.append(gx[k], s)
            tc = np.append(tcal[k], 0.)
            o = np.argsort(xc, kind="stable")
            line, = ax_h.plot(xc[o], tc[o], "-", lw=1.1, color=col)
            star, = ax_h.plot([s], [0.], "*", ms=8, color=col,
                              mec="k", mew=0.4, clip_on=False, zorder=5)
            self.shot_artists[s] = (dots, line, star)
        ax_h.plot([], [], "o", color="0.3", ms=3.5, label="observed")
        ax_h.plot([], [], "-", color="0.3", label="calculated")
        ax_h.plot([], [], "*", color="0.3", mec="k", mew=0.4, ms=8,
                  label="shot (t = 0)")
        ax_h.set_ylabel("Travel time [ms]")
        ax_h.set_ylim(bottom=0.)
        ax_h.set_title("Travel times per shot: observed (dots) and "
                       "calculated (lines).  Click a curve to highlight it",
                       fontsize=11)
        ax_h.grid(True, color="0.88")
        fig.colorbar(ScalarMappable(norm=shot_norm, cmap=shot_cmap),
                     cax=self.shot_cax, label="Shot position [m]")
        ax_h.legend(fontsize=8, loc="lower left", bbox_to_anchor=(1.01, 0.),
                    borderaxespad=0., handlelength=1.4)

# Misfit matrix: receiver position (x) vs shot position (y)
        ext = np.quantile(np.abs(diff), 0.99) if len(diff) else 1.
        ext = ext if ext > 0 else 1.
        ug, us = np.unique(gx), np.unique(sx)
        mat = np.full((len(us), len(ug)), np.nan)
        mat[np.searchsorted(us, sx), np.searchsorted(ug, gx)] = diff
        mesh = ax_m.pcolormesh(_edges(ug), _edges(us),
                               np.ma.masked_invalid(mat), cmap="RdBu_r",
                               vmin=-ext, vmax=ext, shading="flat")
        fig.colorbar(mesh, cax=self.data_cax, label="calc - obs [ms]")
        ax_m.set_ylabel("Shot position [m]")
        s = self.stats
        ax_m.set_title(f"Misfit per pick (receiver position horizontally): "
                       f"$\\chi^2$ = {res.chi2:.2f}, RMS = {s['rms']:.2f} ms",
                       fontsize=11)

# Mean misfit per shot and per receiver
        self.mean_shot = np.array([diff[sx == v].mean() for v in us])
        self.mean_rec = np.array([diff[gx == v].mean() for v in ug])
        self.n_shot = np.array([np.sum(sx == v) for v in us])
        self.n_rec = np.array([np.sum(gx == v) for v in ug])
        ax_a.plot(us, self.mean_shot, "o-", color=SERIES_COLORS[0], ms=5,
                  lw=1.4, label="per shot")
        ax_a.plot(ug, self.mean_rec, "s-", color=SERIES_COLORS[1], ms=3,
                  lw=1.1, label="per receiver")
        ax_a.axhline(0., color="k", lw=0.8)
        ax_a.set_xlabel("Position [m]")
        ax_a.set_ylabel("Mean calc - obs [ms]")
        ax_a.set_title("Mean misfit per shot and per receiver (hover the "
                       "points for their numbers)", fontsize=11)
        ax_a.grid(True, color="0.88")
        ax_a.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.),
                    borderaxespad=0.)
        x_all = np.concatenate([gx, sx]) if len(gx) else np.array([0., 1.])
        pad = 0.02*max(np.ptp(x_all), 1.)
        ax_h.set_xlim(x_all.min()-pad, x_all.max()+pad)
        for ax in (ax_h, ax_m):
            ax.tick_params(labelbottom=False)
        if res.title:
            fig.suptitle(res.title, fontsize=14, fontweight="bold",
                         y=0.995, va="top")

        self.data_ann = None
        canvas = self.data_page.canvas
        for cid in getattr(self, "_data_cids", []):
            canvas.mpl_disconnect(cid)
        self._data_cids = [
            canvas.mpl_connect("motion_notify_event", self._data_hover),
            canvas.mpl_connect("button_press_event", self._data_click),
            canvas.mpl_connect("resize_event", self._layout_data)]
        self._layout_data()
        canvas.draw_idle()

    def _layout_data(self, *args):
        """
        Three panels of the data page with the same width (same distance
        axis), margins fixed in points; legends and colour bar on the right.
        """
        fig = self.data_page.fig
        w_pt, h_pt = fig.get_size_inches()*72.
        m = DATA_MARGINS
        top = m["top"] if self.res.title else m["top"]-18.
        width = w_pt-m["left"]-m["right"]
        free = h_pt-top-m["bottom"]-2*m["gap"]
        if width <= 10 or free <= 30:
            return
        heights = [free*r/sum(DATA_HEIGHTS) for r in DATA_HEIGHTS]
        y_top = h_pt-top
        for ax, h in zip(self.data_axes, heights):
            ax.set_position([m["left"]/w_pt, (y_top-h)/h_pt, width/w_pt,
                             h/h_pt])
# Shot colour bar: upper part of the right margin of the first panel (the
# legend of the symbols is below it)
            if ax is self.data_axes[0]:
                hc = 0.6*h
                self.shot_cax.set_position(
                    [(m["left"]+width+m["cbar_pad"])/w_pt, (y_top-hc)/h_pt,
                     m["cbar_width"]/w_pt, hc/h_pt])
            if ax is self.data_axes[1]:
                self.data_cax.set_position(
                    [(m["left"]+width+m["cbar_pad"])/w_pt, (y_top-h)/h_pt,
                     m["cbar_width"]/w_pt, h/h_pt])
            y_top -= h+m["gap"]

    def _data_numbers(self, sx, gx):
        """Shot and receiver numbers of every position (if known)."""
        self.shot_numbers = {}
        self.rec_numbers = {}
        res = self.res
        if res.shot_nr is not None and len(res.shot_nr) == len(sx):
            self.shot_numbers = {float(x): int(n)
                                 for x, n in zip(sx, res.shot_nr)}
        if res.rec_nr is not None and len(res.rec_nr) == len(gx):
            self.rec_numbers = {float(x): int(n)
                                for x, n in zip(gx, res.rec_nr)}

    def _shot_name(self, x):
        n = self.shot_numbers.get(float(x))
        return f"{n} (x = {x:g} m)" if n is not None else f"x = {x:g} m"

    def _rec_name(self, x):
        n = self.rec_numbers.get(float(x))
        return f"{n} (x = {x:g} m)" if n is not None else f"x = {x:g} m"

    def _data_pick(self, event, radius=8.):
        """
        Object under the mouse on the data page: (text, shot position or
        None, xy) or None.
        """
        ax_h, ax_m, ax_a = self.data_axes
        ax = event.inaxes
        if ax is None or event.x is None:
            return None
        res = self.res
        sx = np.asarray(res.shot_x, dtype=float)
        gx = np.asarray(res.rec_x, dtype=float)

        def nearest(x, y):
            pts = ax.transData.transform(np.column_stack([x, y]))
            d = np.hypot(pts[:, 0]-event.x, pts[:, 1]-event.y)
            if len(d) == 0:
                return None
            i = int(np.argmin(d))
            return i if d[i] <= radius else None

        if ax is ax_h:
            i = nearest(gx, res.t_obs)
            if i is None:
                return None
            return (f"shot {self._shot_name(sx[i])}\n"
                    f"receiver {self._rec_name(gx[i])}\n"
                    f"obs {res.t_obs[i]:.2f} ms, calc {res.t_calc[i]:.2f} ms",
                    sx[i], (gx[i], res.t_obs[i]))
        if ax is ax_m:
            i = nearest(gx, sx)
            if i is None:
                return None
            return (f"shot {self._shot_name(sx[i])}\n"
                    f"receiver {self._rec_name(gx[i])}\n"
                    f"calc - obs = {self.diff[i]:+.2f} ms", sx[i],
                    (gx[i], sx[i]))
        if ax is ax_a:
            us, ug = np.unique(sx), np.unique(gx)
            i = nearest(us, self.mean_shot)
            if i is not None:
                return (f"shot {self._shot_name(us[i])}\n"
                        f"mean calc - obs = {self.mean_shot[i]:+.2f} ms\n"
                        f"{self.n_shot[i]} picks", us[i],
                        (us[i], self.mean_shot[i]))
            i = nearest(ug, self.mean_rec)
            if i is not None:
                return (f"receiver {self._rec_name(ug[i])}\n"
                        f"mean calc - obs = {self.mean_rec[i]:+.2f} ms\n"
                        f"{self.n_rec[i]} picks", None,
                        (ug[i], self.mean_rec[i]))
        return None

    def _data_hover(self, event):
        hit = self._data_pick(event)
        ann = self.data_ann
        if hit is None:
            if ann is not None and ann.get_visible():
                ann.set_visible(False)
                self.data_page.canvas.draw_idle()
            return
        text, _, xy = hit
        if ann is None or ann.axes is not event.inaxes:
            if ann is not None:
                ann.remove()
            ann = event.inaxes.annotate(
                "", xy=(0, 0), xytext=(12, 12), textcoords="offset points",
                fontsize=9, zorder=20,
                bbox=dict(boxstyle="round", fc="lightyellow", ec="k"))
            self.data_ann = ann
# Box on the left of the point in the right half of the panel
        right = event.x > event.inaxes.bbox.x0+0.5*event.inaxes.bbox.width
        ann.set_horizontalalignment("right" if right else "left")
        ann.xyann = (-12 if right else 12, 12)
        ann.xy = xy
        ann.set_text(text)
        ann.set_visible(True)
        self.data_page.canvas.draw_idle()

    def _data_click(self, event):
        """Click on a shot: highlight its curves; elsewhere: all normal."""
        hit = self._data_pick(event)
        shot = hit[1] if hit is not None else None
        for s, artists in self.shot_artists.items():
            alpha = 1. if shot is None or s == shot else 0.12
            for a in artists:
                a.set_alpha(alpha)
        self.data_page.canvas.draw_idle()

    def save_figures(self, prefix):
        """
        Save the three pages as prefix_model.png, _progress, _data, with a
        fixed size (independent of the size of the window on the screen).
        """
        sizes = ((self.model_page, "model", self.model_figure_size()),
                 (self.progress_page, "progress", (13., 8.)),
                 (self.data_page, "data", (16., 14.)))
        for page, name, size in sizes:
            fig = page.fig
            old = fig.get_size_inches().copy()
            fig.set_size_inches(*size, forward=False)
# The instruction to quit is for the screen only
            hide = page is self.model_page
            if hide:
                self.quit_text.set_visible(False)
            if page is self.model_page:
                self._model_resize()
            elif page is self.data_page:
                self._layout_data()
            fig.savefig(f"{prefix}_{name}.png", dpi=120)
            if hide:
                self.quit_text.set_visible(True)
            fig.set_size_inches(*old, forward=False)
            if page is self.model_page:
                self._model_resize()
            elif page is self.data_page:
                self._layout_data()
            page.canvas.draw_idle()


def _coverage_cmap():
    try:
        import colorcet as cc
        return cc.cm.fire_r
    except ImportError:
        from matplotlib import colormaps
        return colormaps["inferno_r"]


def _shot_cmap():
    """
    Colour scale of the shot positions: viridis without its pale yellow end
    (hardly visible on white).
    """
    from matplotlib import colormaps
    from matplotlib.colors import ListedColormap
    return ListedColormap(colormaps["viridis"](np.linspace(0., 0.85, 256)),
                          name="viridis_shots")

    from matplotlib import colormaps
    from matplotlib.colors import ListedColormap
    return ListedColormap(colormaps["viridis"](np.linspace(0., 0.85, 256)),
                          name="viridis_shots")


def _edges(values):
    """Cell edges around sorted unique positions (midpoints between them)."""
    v = np.asarray(values, dtype=float)
    if len(v) == 1:
        return np.array([v[0]-0.5, v[0]+0.5])
    mid = 0.5*(v[1:]+v[:-1])
    return np.concatenate([[v[0]-(mid[0]-v[0])], mid,
                           [v[-1]+(v[-1]-mid[-1])]])


def _marker_size(gx, sx):
    """Square marker size so that neighbouring cells about touch."""
    n = max(len(np.unique(gx)), len(np.unique(sx)), 1)
    return max(4., min(60., 4000./n**1.5))
