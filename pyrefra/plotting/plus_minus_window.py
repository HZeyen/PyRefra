"""
Window of menu Interpret > Time terms > Plus-Minus (two layers).

One reciprocal pair at a time: shot A shooting towards +x, shot B further
right shooting towards -x (usually the end shots or offset shots). Both need
a two-segment hodochrone (direct wave, refraction), drawn as in the
intercept-time window, or taken from it if already drawn there.

Panels: picks with the hodochrones; plus and minus terms against position
(the minus-term fit gives V2); Ground Velocity Section with the refractor
below every geophone.

Mouse in the section:
    hover a shot        its rays, and the part of the refractor its measured
                        refracted arrivals really come from (thick)
    hover a geophone    the plus-minus triangle: rays from A and from B to
                        the geophone, with the values of the terms
"""

import os
from datetime import datetime

import numpy as np
from matplotlib import colormaps
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
from PyQt5 import QtGui, QtWidgets

from ..utilities.intercept_times import directions, ray_path
from ..utilities.plus_minus import plus_minus, report
from .intercept_window import (HOVER_PIXELS, SECTION_TITLE, VELOCITY_CMAP,
                               InterceptTimesWindow)

# Plus terms, minus terms (as the curves of the inversion results)
# Shots by role: forward A (blue), reverse B (red), visible on the pale
# first layer and on the dark second one
ROLE_COLORS = {"A": "#1f4e9c", "B": "#c0392b"}
ROLE_NAMES = {"A": "forward", "B": "reverse"}
# Plus terms, minus terms: neither blue nor red (the shots)
TERM_COLORS = ("#222222", "#7d3c98")
TRIANGLE_COLOR = "#555555"


class PairDialog(QtWidgets.QDialog):
    """Choice of the reciprocal pair: shot A (towards +x), shot B (-x)."""

    def __init__(self, picks, tol, pair=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Plus-Minus: reciprocal pair")
        self.picks = picks
        order = sorted(picks, key=lambda n: (picks[n]["x"], n))
        form = QtWidgets.QFormLayout(self)
        form.addRow(QtWidgets.QLabel(
            "Usually the end shots, or offset shots beyond the ends."))
        self.box_a = QtWidgets.QComboBox()
        self.box_b = QtWidgets.QComboBox()
        for ns in order:
            p = picks[ns]
            text = f"Shot {ns+1}   (x = {p['x']:.2f} m)"
            dirs = directions(p["rec_x"], p["x"], tol)
            if 1 in dirs:
                self.box_a.addItem(text, ns)
            if -1 in dirs:
                self.box_b.addItem(text, ns)
        a, b = pair if pair else (self.box_a.itemData(0),
                                  self.box_b.itemData(self.box_b.count() - 1))
        self.box_a.setCurrentIndex(max(self.box_a.findData(a), 0))
        self.box_b.setCurrentIndex(max(self.box_b.findData(b), 0))
        form.addRow("Shot A, towards +x (right):", self.box_a)
        form.addRow("Shot B, towards -x (left):", self.box_b)
        self.warning = QtWidgets.QLabel()
        form.addRow(self.warning)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok
                                         | QtWidgets.QDialogButtonBox.Cancel)
        box.accepted.connect(self.accept)
        box.rejected.connect(self.reject)
        self.ok_button = box.button(QtWidgets.QDialogButtonBox.Ok)
        form.addRow(box)
        self.box_a.currentIndexChanged.connect(self._check)
        self.box_b.currentIndexChanged.connect(self._check)
        self._check()

    def _check(self):
        a, b = self.choice()
        ok = a is not None and b is not None and \
            self.picks[b]["x"] > self.picks[a]["x"]
        self.warning.setText("" if ok else "Shot B must be to the right of A.")
        self.ok_button.setEnabled(ok)

    def choice(self):
        return self.box_a.currentData(), self.box_b.currentData()


class PlusMinusWindow(InterceptTimesWindow):
    """Plus-minus interpretation of one reciprocal pair (two layers)."""

    title = "Interpret: Time terms - Plus-Minus"
    max_layers = 2
    row_weights = (1.6, 1.)
    extrapolate = False

    def __init__(self, picks, dx=1., branches=None, parent=None):
        super().__init__(picks, dx, parent)
        self.imported = branches or {}
        self.pair = None
        self.result = None
        self.hover_geo = None
        self.ax_terms = self.middle_axes[0]
        self.ax_minus = self.ax_terms.twinx()

    def button_list(self):
        return (("Choose pair...", self.choose_pair),
                ("Draw hodochrone of A...", lambda: self.draw_pair_branch(0)),
                ("Draw hodochrone of B...", lambda: self.draw_pair_branch(1)),
                ("Save...", self.save))

    def extra_controls(self):
        self.extrap_box = QtWidgets.QCheckBox(
            "Extend the refracted lines\nwhere picks are missing")
        self.extrap_box.setToolTip(
            "Unchecked: measured refracted picks only.\nChecked: missing "
            "refracted times (no pick, or geophone before the crossover "
            "point) are taken on the straight refracted line of the shot, "
            "as in Sardine.")
        self.extrap_box.toggled.connect(self.set_extrapolate)
        return [self.extrap_box]

    def set_extrapolate(self, on):
        self.extrapolate = bool(on)
        self.redraw()

# Pair and hodochrones --------------------------------------------------------

    def choose_pair(self):
        """Ask for the reciprocal pair. Returns False if cancelled."""
        if self.current is not None:
            self.cancel_branch()
        dlg = PairDialog(self.picks, self.tol, self.pair, self)
        if not dlg.exec_():
            return False
        a, b = dlg.choice()
        self.pair = (a, b)
        for key in ((a, 1), (b, -1)):
            if key in self.branches:
                continue
            old = self.imported.get(key)
            if old is not None and old.n_segments >= 2:
                self.branches[key] = old.truncated(2)
        self.message = ""
        self.set_shots([a, b])
        return True

    def choose_shots(self):
        return self.choose_pair()

    def set_shots(self, shots):
        """Shots of the pair, coloured by role (not by position)."""
        a, b = self.pair
        self.shots = [a, b]
        self.colors = {a: ROLE_COLORS["A"], b: ROLE_COLORS["B"]}
        self.redraw(rescale=True)

    def roles(self):
        """[(role, shot)] of the pair."""
        return [] if self.pair is None else list(zip("AB", self.pair))

    def draw_picks(self):
        super().draw_picks()
        if self.pair is None:
            return
        ax = self.ax_data
        if self.current is None:
            ax.set_title("Picks: " + ", ".join(
                f"{r} = shot {s+1} ({ROLE_NAMES[r]})"
                for r, s in self.roles()), fontsize="medium")
        handles = [Line2D([], [], marker="o", ls="-", color=ROLE_COLORS[r],
                          label=f"{r}: shot {s+1}, {ROLE_NAMES[r]}")
                   for r, s in self.roles()]
        # bottom centre: below the refracted arrivals, between the shots
        ax.legend(handles=handles, fontsize="x-small", loc="lower center")

    def draw_surface(self, ax):
        super().draw_surface(ax)
        for r, s in self.roles():
            ax.annotate(r, (self.picks[s]["x"], 0.), xytext=(0, 9),
                        textcoords="offset points", ha="center",
                        va="bottom", fontsize="small", fontweight="bold",
                        color=ROLE_COLORS[r], annotation_clip=False,
                        zorder=12)

    def pair_keys(self):
        a, b = self.pair
        return (a, 1), (b, -1)

    def draw_pair_branch(self, i):
        if self.pair is None:
            return
        self.start_branch(*self.pair_keys()[i])

    def ask_branch(self, x=None):
        """Draw the hodochrone of A or B: the one missing, else nearest."""
        if self.pair is None:
            return
        keys = self.pair_keys()
        missing = [k for k in keys if k not in self.branches]
        if missing:
            self.start_branch(*missing[0])
        elif x is not None:
            k = min(keys, key=lambda k: abs(self.picks[k[0]]["x"] - x))
            self.start_branch(*k)
        else:
            self.start_branch(*keys[0])

    def validate(self):
        if self.current is not None and self.current.n_segments < 2:
            self.message = ("The hodochrone needs 2 segments: the direct "
                            "wave, then the refraction.")
            self.update_status()
            return
        super().validate()

    def shown_branches(self):
        if self.pair is None:
            return []
        return [self.branches[k] for k in self.pair_keys()
                if k in self.branches]

    def compute(self):
        self.result = None
        if self.pair is None:
            return
        ka, kb = self.pair_keys()
        ba, bb = self.branches.get(ka), self.branches.get(kb)
        if ba is None or bb is None or ba.n_segments < 2 or \
                bb.n_segments < 2:
            return
        self.result = plus_minus(ba, bb, self.picks[ka[0]],
                                 self.picks[kb[0]], self.tol,
                                 self.extrapolate)

    def context_menu(self, event):
        if self.current is not None:
            return super().context_menu(event)
        menu = QtWidgets.QMenu(self)
        if self.pair is not None:
            (a, _), (b, _) = self.pair_keys()
            menu.addAction(f"Draw hodochrone of A (shot {a+1}, →)",
                           lambda: self.draw_pair_branch(0))
            menu.addAction(f"Draw hodochrone of B (shot {b+1}, ←)",
                           lambda: self.draw_pair_branch(1))
            menu.addSeparator()
        menu.addAction("Choose pair...", self.choose_pair)
        act = menu.addAction("Extend the refracted lines where picks are "
                             "missing")
        act.setCheckable(True)
        act.setChecked(self.extrapolate)
        act.toggled.connect(self.extrap_box.setChecked)
        menu.addAction("Save interpretation...", self.save)
        menu.exec_(QtGui.QCursor.pos())

# Drawing ---------------------------------------------------------------------

    def draw_model(self):
        self.compute()
        self.draw_terms()
        ax = self.ax_model
        ax.set_xlabel("x (m)")
        ax.set_ylabel("depth (m)")
        ax.set_title(SECTION_TITLE, fontsize="medium")
        self.section = None
        self.ray_artists = []
        self.hover_geo = None
        if not self.shots:
            return
        res = self.result
        x_min, x_max = self.profile_extent()
        if res is None or not res.valid:
            self.fit_section(1.)
            text = "Draw the hodochrones of A and B (2 segments each)" \
                if res is None else "No geophone with refracted times " \
                "from both shots: try the extension of the refracted lines"
            ax.text(0.5, 0.5, text, transform=ax.transAxes, ha="center",
                    va="center", color="0.4")
            self.draw_surface(ax)
            self.cax.set_visible(False)
            return
        sec = res.section(x_min, x_max)
        self.section = sec
        val = res.valid
        gx = np.array([g.x for g in val])
        gz = np.array([g.depth for g in val])
        zmax = self.fit_section(max(gz.max() * 1.3, 1.))
        norm = Normalize(min(res.v1, res.v2), max(res.v1, res.v2) + 1)
        cmap = ListedColormap(colormaps[VELOCITY_CMAP](
            np.linspace(0.15, 1., 256)))
        inside = (sec.x >= gx.min()) & (sec.x <= gx.max())
        z = sec.interfaces[0]
        # grey: not resolved (no geophone with both refracted times)
        ax.fill_between(sec.x, 0, zmax, where=~inside, color="0.93", lw=0,
                        zorder=0)
        ax.fill_between(sec.x, 0, z, where=inside, color=cmap(norm(res.v1)),
                        lw=0, zorder=1)
        ax.fill_between(sec.x, z, zmax, where=inside,
                        color=cmap(norm(res.v2)), lw=0, zorder=1)
        ax.plot(sec.x[inside], z[inside], color="0.15", lw=1.2, zorder=3)
        meas = np.array([g.measured for g in val])
        ax.plot(gx[meas], gz[meas], "o", ms=4, color="0.15", zorder=4)
        ax.plot(gx[~meas], gz[~meas], "o", ms=4, mfc="white", mec="0.15",
                zorder=4)
        xc = 0.5 * (gx.min() + gx.max())
        zc = float(np.interp(xc, sec.x, z))
        box = {"boxstyle": "round,pad=0.2", "fc": "white", "ec": "0.5",
               "alpha": 0.85}
        ax.text(xc, 0.5 * zc, f"V1 = {res.v1:.0f} m/s", ha="center",
                va="center", fontsize="small", bbox=box, zorder=6)
        v2_how = "minus-term fit" if res.v2_from_fit else \
            "apparent velocities: no fit"
        dip = sec.dips[0]
        text = f"V2 = {res.v2:.0f} m/s ({v2_how})"
        if np.isfinite(dip):
            text += f"\nrefractor dip {dip:+.1f}°"
        ax.text(xc, 0.5 * (zc + zmax), text, ha="center", va="center",
                fontsize="small", bbox=box, zorder=6)
        self.draw_surface(ax)
        self.cax.set_visible(True)
        sm = ScalarMappable(norm, cmap)
        sm.set_array([])
        self.fig.colorbar(sm, cax=self.cax, label="velocity (m/s)")

    def draw_terms(self):
        ax, ax2 = self.ax_terms, self.ax_minus
        ax.clear()
        ax2.clear()
        # clear() puts the twin axis back on the left
        ax2.yaxis.tick_right()
        ax2.yaxis.set_label_position("right")
        ax.tick_params(labelbottom=False)
        ax.grid(alpha=0.3)
        ax.set_ylabel("T+ (ms)", color=TERM_COLORS[0])
        ax2.set_ylabel("T- (ms)", color=TERM_COLORS[1])
        ax.set_title("Plus terms (depth) and minus terms (slope: 2/V2); "
                     "hollow: with extended refracted times",
                     fontsize="medium")
        res = self.result
        if res is None:
            return
        use = [g for g in res.geophones if np.isfinite(g.plus)]
        if not use:
            return
        x = np.array([g.x for g in use])
        meas = np.array([g.measured for g in use])
        plus = np.array([g.plus for g in use]) * 1000
        minus = np.array([g.minus for g in use]) * 1000
        for vals, axis, col, lab in ((plus, ax, TERM_COLORS[0], "T+"),
                                     (minus, ax2, TERM_COLORS[1], "T-")):
            axis.plot(x[meas], vals[meas], "o", ms=4, color=col, label=lab)
            axis.plot(x[~meas], vals[~meas], "o", ms=4, mfc="white",
                      mec=col)
        slope, icpt = res.fit_line
        if np.isfinite(slope):
            xf = np.array([x.min(), x.max()])
            ax2.plot(xf, (slope * xf + icpt) * 1000, "-", color=TERM_COLORS[1],
                     lw=1, label=f"fit: V2 = {2/slope:.0f} m/s"
                     if slope > 0 else "fit")
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, fontsize="x-small", loc="upper left")

# Hover -----------------------------------------------------------------------

    def on_move(self, event):
        if self.current is not None:
            return super().on_move(event)
        shot = self.hovered_shot(event)
        geo = None if shot is not None else self.hovered_geophone(event)
        if (shot, geo) == (self.hover_shot, self.hover_geo):
            return
        self.hover_shot, self.hover_geo = shot, geo
        if geo is not None:
            self.draw_triangle(geo)
        else:
            self.draw_rays(shot)
        self.canvas.draw_idle()

    def hovered_geophone(self, event):
        """Geophone with a depth under the mouse (section or terms)."""
        if self.result is None or event.inaxes not in (
                self.ax_model, self.ax_terms, self.ax_minus):
            return None
        best, dist = None, HOVER_PIXELS
        for g in self.result.valid:
            if event.inaxes is self.ax_model:
                px, py = self.ax_model.transData.transform((g.x, 0.))
                d = np.hypot(px - event.x, py - event.y)
            else:
                px, _ = self.ax_terms.transData.transform((g.x, 0.))
                d = abs(px - event.x)
            if d <= dist:
                best, dist = g, d
        return best

    def draw_rays(self, shot):
        super().draw_rays(shot)
        if shot is None or self.result is None or self.section is None:
            return
        # Part of the refractor its measured refracted arrivals come from
        res = self.result
        b = res.branch_a if shot == res.branch_a.shot else res.branch_b
        meas = [g for g in res.valid
                if (g.measured_a if b is res.branch_a else g.measured_b)]
        ic = res.critical_angle()
        if not meas or not np.isfinite(ic):
            return
        sec = self.section
        far = max(meas, key=lambda g: b.offsets(np.array([g.x]))[0])
        d = b.direction
        x_in = b.x_shot + d * float(sec.depth(1, b.x_shot)) * np.tan(ic)
        x_out = far.x - d * far.depth * np.tan(ic)
        if d * (x_out - x_in) <= 0:
            return
        xs = np.linspace(x_in, x_out, 50)
        self.ray_artists += self.ax_model.plot(
            xs, sec.depth(1, xs), color=self.colors[shot], lw=5, alpha=0.6,
            solid_capstyle="butt", zorder=4)

    def draw_triangle(self, g):
        """Plus-minus triangle of geophone g: rays from A and B."""
        for a in self.ray_artists:
            a.remove()
        self.ray_artists = []
        res, sec = self.result, self.section
        if sec is None:
            return
        ic = res.critical_angle()
        d = g.depth * np.tan(ic) if np.isfinite(ic) else 0.
        pa = (g.x - d, float(sec.depth(1, g.x - d)))
        pb = (g.x + d, float(sec.depth(1, g.x + d)))
        tri = Polygon([(g.x, 0.), pa, pb], closed=True, fc=TRIANGLE_COLOR,
                      ec=TRIANGLE_COLOR, alpha=0.3, lw=1.5, zorder=6)
        self.ax_model.add_patch(tri)
        self.ray_artists.append(tri)
        for b in (res.branch_a, res.branch_b):
            ray = ray_path(sec, b.x_shot, g.x, 1)
            if ray is None:
                continue
            col = self.colors[b.shot]
            self.ray_artists += self.ax_model.plot(*ray, color=col, lw=1.5,
                                                   zorder=7, clip_on=False)
            x, z = ray
            n = len(x)
            for i0, i1 in ((0, 1), (1, n - 2), (n - 2, n - 1)):
                self.ray_artists.append(self._arrow(x[i0:i1 + 1],
                                                    z[i0:i1 + 1], col, 7))
        for ax in (self.ax_terms, self.ax_data):
            self.ray_artists.append(ax.axvline(g.x, color="0.3", lw=0.8,
                                               ls="--", zorder=1))
        flag = "" if g.measured else "\n(with extended times)"
        text = (f"geophone x = {g.x:.1f} m\n"
                f"t_AG {g.t_a*1000:.2f} ms\nt_BG {g.t_b*1000:.2f} ms\n"
                f"T_AB {res.t_ab*1000:.2f} ms\n"
                f"T+ {g.plus*1000:.2f} ms\nT- {g.minus*1000:.2f} ms\n"
                f"depth {g.depth:.2f} m{flag}")
        right = g.x > np.mean(self.ax_model.get_xlim())
        self.ray_artists.append(self.ax_model.annotate(
            text, (g.x, 0.), xytext=(-12 if right else 12, -12),
            textcoords="offset points", ha="right" if right else "left",
            va="top", fontsize="x-small", zorder=12,
            bbox={"boxstyle": "round,pad=0.3", "fc": "white", "ec": "0.4",
                  "alpha": 0.9}))

# Texts -----------------------------------------------------------------------

    def update_status(self):
        if self.pair is None:
            text = "Choose a reciprocal pair (button Choose pair...)."
        elif self.current is not None:
            b = self.current
            side = "right" if b.direction > 0 else "left"
            text = (f"Shot {b.shot+1}: click the crossover point, then a "
                    f"point on the refracted arrivals further {side} "
                    f"(2 segments: direct wave, refraction). Backspace: "
                    "remove last point - Enter or right click > OK: "
                    "validate - Esc: cancel.")
        elif self.result is None:
            text = ("Draw the hodochrones of A and B (buttons, or right "
                    "click): 2 segments each, direct wave then refraction.")
        else:
            text = ("Hover a shot star: its rays and the part of the "
                    "refractor it illuminates. Hover a geophone (section or "
                    "terms): its plus-minus triangle and values.")
        if self.message:
            text += "\n" + self.message
        self.status.setText(text)

    def update_summary(self):
        self.update_status()
        res = self.result
        if self.pair is None:
            self.summary.setPlainText("")
            return
        (a, _), (b, _) = self.pair_keys()
        lines = ["PAIR",
                 f" A: shot {a+1} → (x {self.picks[a]['x']:.1f} m)",
                 f" B: shot {b+1} ← (x {self.picks[b]['x']:.1f} m)"]
        for k, name in zip(self.pair_keys(), "AB"):
            if k not in self.branches:
                lines.append(f" hodochrone of {name}: to draw")
        if res is None:
            self.summary.setPlainText("\n".join(lines))
            return
        ab, ba = res.t_ab_picks
        lines.append(f" T_AB {res.t_ab*1000:.2f} ms")
        if np.isfinite(ab) and np.isfinite(ba):
            lines.append(f"  picks {ab*1000:.2f} / {ba*1000:.2f} ms,"
                         f" reciprocity error {abs(ab-ba)*1000:.2f} ms")
        elif np.isfinite(ab) or np.isfinite(ba):
            lines.append("  from one pick only")
        else:
            lines.append("  no pick at the other shot: from the refracted "
                         "lines")
        lines += ["", "VELOCITIES",
                  f" V1 {res.v1:.0f} m/s (direct waves)",
                  f" V2 {res.v2:.0f} m/s"]
        if res.v2_from_fit:
            lines.append(f"  minus-term fit, {res.fit_points} geophones,"
                         f" RMS {res.fit_rms*1000:.2f} ms")
        else:
            lines.append("  no fit: mean of the apparent velocities")
        lines.append(f" apparent: A→ {res.branch_a.velocities()[1]:.0f},"
                     f" B← {res.branch_b.velocities()[1]:.0f} m/s")
        val = res.valid
        lines += ["", "REFRACTOR"]
        if val:
            n_meas = sum(g.measured for g in val)
            z = np.array([g.depth for g in val])
            lines += [f" {len(val)} geophones ({n_meas} measured,"
                      f" {len(val)-n_meas} with extended times)",
                      f" depth {z.min():.2f} to {z.max():.2f} m,"
                      f" mean {z.mean():.2f} m"]
            if self.section is not None and np.isfinite(self.section.dips[0]):
                lines.append(f" dip {self.section.dips[0]:+.1f}° "
                             "(> 0: deeper towards +x)")
        else:
            lines.append(" no geophone with both refracted times")
        lines.append(f" extension of refracted lines: "
                     f"{'on' if self.extrapolate else 'off'}")
        self.summary.setPlainText("\n".join(lines))

# Output ----------------------------------------------------------------------

    def save(self, fname=None):
        if self.result is None:
            QtWidgets.QMessageBox.information(
                self, "Plus-Minus", "Nothing to save: draw the hodochrones "
                "of A and B first.")
            return None
        if fname is None:
            default = f"plus_minus_{datetime.now():%Y-%m-%d_%H-%M-%S}.txt"
            fname, _ = QtWidgets.QFileDialog.getSaveFileName(
                self, "Save plus-minus interpretation",
                os.path.join(os.getcwd(), default), "Text files (*.txt)")
            if not fname:
                return None
        with open(fname, "w") as fo:
            fo.write(report(self.result))
        self.fig.savefig(os.path.splitext(fname)[0] + ".png", dpi=150)
        self.message = f"Saved {fname} and the figure (.png)."
        self.update_status()
        return fname
