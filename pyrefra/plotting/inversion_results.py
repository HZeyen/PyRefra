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
from PyQt5 import QtCore, QtWidgets

# Width (in decades of coverage) over which the shading fades below cut-off
FADE_DECADES = 0.5
# Space around the model panels, in points: axis labels on the left and the
# bottom, colour bars with their labels on the right, titles above
MODEL_MARGINS = {"left": 62., "right": 92., "top": 52., "bottom": 46.,
                 "gap": 32., "cbar_pad": 8., "cbar_width": 14.}


@dataclass
class InversionResult:
    """Everything the results window needs (velocities in m/s, times in ms)."""
    cells: list                 # list of (n, 2) arrays: cell polygons (x, z)
    start_model: Any            # velocity of every cell, starting model
    final_model: Any            # velocity of every cell, final model
    coverage: Any               # summed ray length in every cell [m]
    rays: list                  # list of (n, 2) arrays: ray paths
    cmap: Any                   # velocity colormap
    levels: Any                 # velocity color levels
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

    def __init__(self, result):
        super().__init__()
        self.res = result
        self.setWindowTitle("Tomography results")
        self.resize(1600, 1000)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(2, 2, 2, 2)
        self.tabs = QtWidgets.QTabWidget()
        layout.addWidget(self.tabs)

        diff = np.asarray(result.t_calc)-np.asarray(result.t_obs)
        self.diff = diff
        self.stats = misfit_statistics(result.t_obs, result.t_calc)
        cov = np.asarray(result.coverage, dtype=float)
        with np.errstate(divide="ignore"):
            self.log_cov = np.where(cov > 0, np.log10(cov), np.nan)
        finite = self.log_cov[np.isfinite(self.log_cov)]
        self.lc_min = float(finite.min()) if len(finite) else 0.
        self.lc_max = float(finite.max()) if len(finite) else 1.
        if self.lc_max <= self.lc_min:
            self.lc_max = self.lc_min+1.

        self.model_page = _Page(self._model_controls())
        self.tabs.addTab(self.model_page, "Model")
        self.progress_page = _Page()
        self.tabs.addTab(self.progress_page, "Inversion progress")
        self.data_page = _Page()
        self.tabs.addTab(self.data_page, "Data (observed and calculated)")

        self.draw_model_page()
        self.draw_progress_page()
        self.draw_data_page()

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
        self.cb_shade = QtWidgets.QCheckBox("Shade final model by coverage")
        self.cb_shade.setChecked(True)
        self.slider = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.slider.setRange(0, 200)
        self.slider.setMinimumWidth(250)
        self.cut_label = QtWidgets.QLabel()
        for w in (self.cb_rays, self.cb_smooth, self.cb_mesh, self.cb_shade):
            row.addWidget(w)
        row.addWidget(QtWidgets.QLabel("   coverage cut-off:"))
        row.addWidget(self.slider)
        row.addWidget(self.cut_label)
        row.addStretch()
# Default cut-off: 10% quantile of the (non zero) coverage
        finite = self.log_cov[np.isfinite(self.log_cov)]
        cut0 = np.quantile(finite, 0.1) if len(finite) else self.lc_min
        self.slider.setValue(self._cut_to_slider(cut0))
        self.cb_rays.toggled.connect(self.update_model_page)
        self.cb_smooth.toggled.connect(self.update_model_page)
        self.cb_mesh.toggled.connect(self.update_model_page)
        self.cb_shade.toggled.connect(self.update_model_page)
        self.slider.valueChanged.connect(self.update_model_page)
        return row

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
# The panels fill the page width: the vertical exaggeration is shown below
# the lowest panel (see _update_exaggeration)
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
        axs = fig.subplots(3, 1, sharex=True, sharey=True)
        self.ax_start, self.ax_final, self.ax_cov = axs
        levels = np.asarray(res.levels, dtype=float)
# Values outside the levels get the "under" and "over" colors of the colormap
        self.vnorm = BoundaryNorm(levels, res.cmap.N, clip=False)

# Starting model
        pc = PolyCollection(res.cells, array=np.asarray(res.start_model),
                            cmap=res.cmap, norm=self.vnorm, edgecolors="face",
                            linewidths=0.)
        self.ax_start.add_collection(pc)
        self._model_axes_setup(self.ax_start, "Starting model")

# Final model: faces coloured "by hand" so that they can be shaded
        self.pc_final = PolyCollection(res.cells, edgecolors="none",
                                       linewidths=0.)
        self.ax_final.add_collection(self.pc_final)
        self._model_axes_setup(self.ax_final, "Final model")
        self.rays_lc = LineCollection(res.rays, colors="k", linewidths=0.3,
                                      alpha=0.5, zorder=4)
        self.ax_final.add_collection(self.rays_lc)
        self.mesh_pc = PolyCollection(res.cells, facecolors="none",
                                      edgecolors=(0.3, 0.3, 0.3, 0.8),
                                      linewidths=0.2, zorder=3)
        self.ax_final.add_collection(self.mesh_pc)
        s = self.stats
        legend = (f"$\\chi^2$ = {res.chi2:.2f}\n"
                  f"RMS (L2) = {s['rms']:.2f} ms\n"
                  f"mean |calc-obs| (L1) = {s['l1']:.2f} ms\n"
                  f"{s['n']} picks, {res.iterations} iterations")
        box = AnchoredText(legend, loc="lower right", prop=dict(size=9),
                           frameon=True)
# White, slightly transparent box drawn above the model, rays, mesh and the
# tick crosses (zorder 6)
        box.patch.set_facecolor("white")
        box.patch.set_alpha(0.8)
        box.set_zorder(10)
        self.ax_final.add_artist(box)

# Coverage
        cov_norm = Normalize(self.lc_min, self.lc_max)
        lc = np.ma.masked_invalid(self.log_cov)
        pc_cov = PolyCollection(res.cells, array=lc, cmap=_coverage_cmap(),
                                norm=cov_norm, edgecolors="face",
                                linewidths=0.)
        self.ax_cov.add_collection(pc_cov)
        self._model_axes_setup(self.ax_cov, "Ray coverage")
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
        sm = ScalarMappable(norm=self.vnorm, cmap=res.cmap)
# Colour bars in axes of their own, placed by _layout_model
        self.model_axes = list(axs)
        self.model_caxes = [fig.add_axes([0.9, 0.1, 0.01, 0.2])
                            for _ in axs]
        for cax in self.model_caxes[:2]:
            fig.colorbar(sm, cax=cax, label="Velocity [m/s]", extend="both")
        cb = fig.colorbar(pc_cov, cax=self.model_caxes[2],
                          label="log10(ray length [m])")
        self.cut_line = cb.ax.axhline(self.cutoff(), color="tab:blue", lw=2)
        if res.title:
            fig.suptitle(res.title, fontsize=14, fontweight="bold",
                         y=0.995, va="top")
        self.ve_text = fig.text(0.995, 0.005, "", ha="right", va="bottom",
                                fontsize=10)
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
        Make the three model panels as large as possible: the margins around
        them are fixed in points (room for labels and colour bars only), so
        they keep the same size when the window size changes.
        """
        fig = self.model_page.fig
        w_pt, h_pt = fig.get_size_inches()*72.
        if w_pt <= 0 or h_pt <= 0:
            return
        m = MODEL_MARGINS
        top = m["top"] if self.res.title else m["top"]-18.
        width = w_pt-m["left"]-m["right"]
        height = (h_pt-top-m["bottom"]-2*m["gap"])/3.
        if width <= 10 or height <= 10:
            return
        for k, (ax, cax) in enumerate(zip(self.model_axes, self.model_caxes)):
            y_top = h_pt-top-k*(height+m["gap"])
            ax.set_position([m["left"]/w_pt, (y_top-height)/h_pt,
                             width/w_pt, height/h_pt])
            cax.set_position([(m["left"]+width+m["cbar_pad"])/w_pt,
                              (y_top-height)/h_pt, m["cbar_width"]/w_pt,
                              height/h_pt])

    def _update_exaggeration(self, *args):
        """Write the vertical exaggeration of the model panels."""
        ax = self.ax_cov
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
        rgba = self.res.cmap(self.vnorm(np.asarray(res.final_model)))
        if self.cb_shade.isChecked():
            rgba[:, 3] = coverage_alpha(self.log_cov, cut)
            self.cut_label.setText(
                f"10^{cut:.2f} = {10**cut:.3g} m of rays per cell")
        else:
            self.cut_label.setText("(shading off)")
        self.slider.setEnabled(self.cb_shade.isChecked())
        self.pc_final.set_facecolor(rgba)
        self.rays_lc.set_segments(self._ray_paths())
        self.cb_smooth.setEnabled(self.cb_rays.isChecked()
                                  and self.res.smooth_rays_fn is not None)
        self.rays_lc.set_visible(self.cb_rays.isChecked())
        self.mesh_pc.set_visible(self.cb_mesh.isChecked())
        self.cut_line.set_ydata([cut, cut])
        self.cut_line.set_visible(self.cb_shade.isChecked())
        self.model_page.canvas.draw_idle()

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
            ax.semilogy(it, hist[1:], "o-", color="tab:blue")
            ax.set_xlim(0.5, max(len(hist)-0.5, 1.5))
        ax.axhline(1., color="tab:green", ls="--", lw=1.2,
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
        gs = fig.add_gridspec(2, 2, width_ratios=[1.4, 1], hspace=0.35,
                              wspace=0.25)
        ax_h = fig.add_subplot(gs[:, 0])
        ax_m = fig.add_subplot(gs[0, 1])
        ax_a = fig.add_subplot(gs[1, 1])
        sx = np.asarray(res.shot_x, dtype=float)
        gx = np.asarray(res.rec_x, dtype=float)
        tobs = np.asarray(res.t_obs, dtype=float)
        tcal = np.asarray(res.t_calc, dtype=float)

# Travel time curves: observed (dots) and calculated (lines), one colour per
# shot
        shots = np.unique(sx)
        cols = _cycle_colors(len(shots))
        for i, s in enumerate(shots):
            k = np.where(sx == s)[0]
            k = k[np.argsort(gx[k])]
            ax_h.plot(gx[k], tobs[k], "o", ms=3.5, color=cols[i],
                      label=f"x = {s:g} m" if len(shots) <= 15 else None)
            ax_h.plot(gx[k], tcal[k], "-", lw=1.2, color=cols[i])
        ax_h.plot([], [], "ko", ms=3.5, label="observed")
        ax_h.plot([], [], "k-", label="calculated")
        ax_h.set_xlabel("Receiver position [m]")
        ax_h.set_ylabel("Travel time [ms]")
        ax_h.set_title("Travel times per shot: observed (dots) and "
                       "calculated (lines)")
        ax_h.grid(True, color="0.85")
        ax_h.legend(fontsize=8, ncols=2 if len(shots) > 8 else 1,
                    title="shot")

# Misfit matrix
        diff = self.diff
        ext = np.quantile(np.abs(diff), 0.99) if len(diff) else 1.
        ext = ext if ext > 0 else 1.
        try:
            import pygimli as pg
            sc = pg.viewer.mpl.dataview.drawVecMatrix(
                ax_m, gx, sx, diff, squeeze=True, cMap="seismic",
                logScale=False, cMin=-ext, cMax=ext, aspect="auto",
                fitView=True)
        except Exception:
            sc = ax_m.scatter(gx, sx, c=diff, cmap="seismic", vmin=-ext,
                              vmax=ext, marker="s", s=_marker_size(gx, sx))
        fig.colorbar(sc, ax=ax_m, label="calc - obs [ms]", pad=0.01)
        ax_m.set_xlabel("Receiver position [m]")
        ax_m.set_ylabel("Shot position [m]")
        ax_m.set_aspect("auto")
        s = self.stats
        ax_m.set_title(f"Misfit, $\\chi^2$ = {res.chi2:.2f}, "
                       f"RMS = {s['rms']:.2f} ms")

# Mean misfit per shot and per receiver
        us, ug = np.unique(sx), np.unique(gx)
        ax_a.plot(us, [diff[sx == v].mean() for v in us], "o-",
                  label="per shot")
        ax_a.plot(ug, [diff[gx == v].mean() for v in ug], "s-", ms=3,
                  label="per receiver")
        ax_a.axhline(0., color="k", lw=0.8)
        ax_a.set_xlabel("Position [m]")
        ax_a.set_ylabel("Mean calc - obs [ms]")
        ax_a.set_title("Mean misfit per shot and per receiver")
        ax_a.grid(True, color="0.85")
        ax_a.legend(fontsize=8)
        if res.title:
            fig.suptitle(res.title, fontsize=14, fontweight="bold")
        self.data_page.canvas.draw_idle()

    def save_figures(self, prefix):
        """Save the three pages as prefix_model.png, _progress, _data."""
        for page, name in ((self.model_page, "model"),
                           (self.progress_page, "progress"),
                           (self.data_page, "data")):
            if page is self.model_page:
                self._model_resize()
            page.fig.savefig(f"{prefix}_{name}.png", dpi=120)


def _coverage_cmap():
    try:
        import colorcet as cc
        return cc.cm.fire_r
    except ImportError:
        from matplotlib import colormaps
        return colormaps["inferno_r"]


def _cycle_colors(n):
    from matplotlib import colormaps
    cmap = colormaps["tab10" if n <= 10 else "tab20"]
    return [cmap(i % cmap.N) for i in range(n)]


def _marker_size(gx, sx):
    """Square marker size so that neighbouring cells about touch."""
    n = max(len(np.unique(gx)), len(np.unique(sx)), 1)
    return max(4., min(60., 4000./n**1.5))
