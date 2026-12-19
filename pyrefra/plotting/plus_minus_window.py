"""
Window of menu Interpret > Time terms > Plus-Minus (two or three layers).

Shots of one interpretation (dialog Choose shots..., which also asks the
number of layers, 2 or 3):
    A    end shot shooting towards +x (mandatory)
    B    end shot further right shooting towards -x (mandatory)
    A'   offset shot left of A (optional): refracted times near A
    B'   offset shot right of B (optional): refracted times near B
    C    centre shot (optional): only to check V1

A and B need a hodochrone of 2 (3) segments: direct wave, then one
refraction per interface, drawn as in the intercept-time window, or taken
from it if already drawn there.

With "Complete missing refracted times", a missing refracted time of A (B)
is the time of A' (B') shifted by delta (phantoming), where A' (B') is on
the same segment; else the segment of A (B) extended, as in Sardine.

Panels: picks with the hodochrones; coverage: for every interface, where A
and B are refracted on it and where both are (only there the plus-minus
depth is measured); plus and minus terms of one interface against position
(the minus-term fit gives the velocity below it); Ground Velocity Section
with the interfaces below the geophones (solid where computed, dotted
where interpolated). Three layers: the depth of interface 1 used for
interface 2 is interpolated where interface 1 has no depth (grey crosses).

Mouse in the section:
    hover a shot        its rays, and the parts of the interfaces its
                        refracted arrivals really come from (thick)
    hover a geophone    the plus-minus triangle of the interface shown in
                        the terms panel: rays from A and from B to the
                        geophone, with the values of the terms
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
from ..utilities.plus_minus import (coverage_text, crossover_distance,
                                    plus_minus, report)
from .intercept_window import (FORWARD_COLOR, HOVER_PIXELS, INNER_GREYS,
                               REVERSE_COLOR, SECTION_TITLE, SHOT_MARKERS,
                               VELOCITY_CMAP, InterceptTimesWindow)

# Shots by role, as in the intercept-time window: forward red, reverse dark
# blue; end shots diamonds, offset shots squares, centre shot grey triangles
ROLES = ("A", "A'", "B", "B'", "C")
ROLE_COLORS = {"A": FORWARD_COLOR, "A'": FORWARD_COLOR, "B": REVERSE_COLOR,
               "B'": REVERSE_COLOR, "C": str(np.mean(INNER_GREYS))}
ROLE_KINDS = {"A": "end", "A'": "offset", "B": "end", "B'": "offset",
              "C": "inner"}
ROLE_NAMES = {"A": "forward end shot", "A'": "forward offset shot",
              "B": "reverse end shot", "B'": "reverse offset shot",
              "C": "centre shot (V1 check)"}
OPTIONAL = ("A'", "B'", "C")
LAYER_CHOICES = (2, 3)
# Plus terms, minus terms: neither blue nor red (the shots)
TERM_COLORS = ("#222222", "#7d3c98")
TERM_MARKERS = ("o", "s")
# Fill of the markers by the source of the refracted times
SOURCE_FILL = {"measured": "full", "phantom": "left", "line": "none"}
SOURCE_NAMES = {"measured": "measured", "phantom": "phantom (offset shot)",
                "line": "straight line"}
TRIANGLE_COLOR = "#555555"
# Coverage panel: reciprocal coverage (both A and B refracted)
BOTH_COLOR = "#2e8b57"
# Markers of the depths of interface 1 and 2 in the section
INTERFACE_MARKERS = ("o", "s")
H1_COLOR = "0.45"


def marker_style(color, source, marker="o", ms=4.5):
    """Marker keywords: filled (measured), half (phantom), hollow (line)."""
    return {"marker": marker, "ms": ms, "ls": "none", "color": color,
            "mec": color, "fillstyle": SOURCE_FILL.get(source, "none"),
            "markerfacecoloralt": "white", "mfc": color
            if source != "line" else "white"}


def _segments(x, mask):
    """(x0, x1) of the runs where mask is True."""
    out = []
    start = None
    for xi, m in zip(x, mask):
        if m and start is None:
            start = xi
        if not m and start is not None:
            out.append((start, prev))
            start = None
        prev = xi
    if start is not None:
        out.append((start, prev))
    return out


class PairDialog(QtWidgets.QDialog):
    """Number of layers, and the shots: A, B (mandatory), A', B', C."""

    def __init__(self, picks, tol, chosen=None, n_layers=2, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Plus-Minus: layers and shots")
        self.picks = picks
        order = sorted(picks, key=lambda n: (picks[n]["x"], n))
        form = QtWidgets.QFormLayout(self)
        self.layers = QtWidgets.QComboBox()
        for n in LAYER_CHOICES:
            self.layers.addItem(f"{n} layers ({n-1} interface"
                                f"{'s' if n > 2 else ''})", n)
        self.layers.setCurrentIndex(max(self.layers.findData(n_layers), 0))
        self.layers.setToolTip(
            "2 layers: direct wave and one refractor (hodochrones of 2 "
            "segments).\n3 layers: direct wave and two refractors "
            "(hodochrones of 3 segments);\nthe second interface is computed "
            "by layer stripping, with the depth of the first one.")
        lab = QtWidgets.QLabel("Interpretation in:")
        lab.setStyleSheet("font-weight: bold;")
        form.addRow(lab, self.layers)
        form.addRow(QtWidgets.QLabel(
            "A and B: end shots, near the first and last geophones.\n"
            "A', B' (optional): offset shots beyond the ends, for the "
            "refracted times\nnear A and B. C (optional): centre shot, "
            "only to check V1."))
        dirs = {ns: directions(picks[ns]["rec_x"], picks[ns]["x"], tol)
                for ns in order}
        self.boxes = {}
        for role in ROLES:
            box = QtWidgets.QComboBox()
            if role in OPTIONAL:
                box.addItem("none", None)
            for ns in order:
                ok = role == "C" or \
                    (1 if role.startswith("A") else -1) in dirs[ns]
                if ok:
                    box.addItem(f"Shot {ns+1}   (x = {picks[ns]['x']:.2f} m)",
                                ns)
            self.boxes[role] = box
        chosen = chosen or self.defaults(order, dirs, tol)
        for role, box in self.boxes.items():
            idx = box.findData(chosen.get(role))
            box.setCurrentIndex(idx if idx >= 0 else 0)
        labels = {"A": "A, towards +x (right):",
                  "A'": "A', offset, left of A:",
                  "B": "B, towards -x (left):",
                  "B'": "B', offset, right of B:",
                  "C": "C, centre (V1 check):"}
        for role in ROLES:
            lab = QtWidgets.QLabel(labels[role])
            lab.setStyleSheet(f"color: {ROLE_COLORS[role]}; "
                              "font-weight: bold;")
            form.addRow(lab, self.boxes[role])
        self.warning = QtWidgets.QLabel()
        self.warning.setStyleSheet("color: #c0392b;")
        form.addRow(self.warning)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok
                                         | QtWidgets.QDialogButtonBox.Cancel)
        box.accepted.connect(self.accept)
        box.rejected.connect(self.reject)
        self.ok_button = box.button(QtWidgets.QDialogButtonBox.Ok)
        form.addRow(box)
        for b in self.boxes.values():
            b.currentIndexChanged.connect(self._check)
        self._check()

    def defaults(self, order, dirs, tol):
        """A, B: shots nearest the first and last geophones; A', B': the
        outermost shots beyond them; C: the shot nearest the middle."""
        p = self.picks
        geo = np.concatenate([p[n]["rec_x"] for n in order])
        g0, g1 = geo.min(), geo.max()
        fwd = [n for n in order if 1 in dirs[n]]
        rev = [n for n in order if -1 in dirs[n]]
        out = {}
        if fwd:
            out["A"] = min(fwd, key=lambda n: abs(p[n]["x"] - g0))
            left = [n for n in fwd if p[n]["x"] < p[out["A"]]["x"] - tol]
            if left:
                out["A'"] = left[0]
        if rev:
            out["B"] = min(rev, key=lambda n: abs(p[n]["x"] - g1))
            right = [n for n in rev if p[n]["x"] > p[out["B"]]["x"] + tol]
            if right:
                out["B'"] = right[-1]
        if "A" in out and "B" in out:
            xa, xb = p[out["A"]]["x"], p[out["B"]]["x"]
            mid = [n for n in order if xa + tol < p[n]["x"] < xb - tol]
            if mid:
                out["C"] = min(mid, key=lambda n: abs(p[n]["x"]
                                                      - 0.5 * (xa + xb)))
        return out

    def _check(self):
        c = self.choice()
        x = {r: self.picks[s]["x"] for r, s in c.items() if s is not None}
        problem = ""
        if "A" not in x or "B" not in x:
            problem = "Shots A and B are needed."
        elif x["B"] <= x["A"]:
            problem = "Shot B must be to the right of A."
        elif "A'" in x and x["A'"] >= x["A"]:
            problem = "Offset shot A' must be to the left of A."
        elif "B'" in x and x["B'"] <= x["B"]:
            problem = "Offset shot B' must be to the right of B."
        elif "C" in x and not x["A"] < x["C"] < x["B"]:
            problem = "Centre shot C must be between A and B."
        self.warning.setText(problem)
        self.ok_button.setEnabled(not problem)

    def choice(self):
        """{role: shot number or None}."""
        return {r: b.currentData() for r, b in self.boxes.items()}

    def n_layers(self):
        return int(self.layers.currentData())


class PlusMinusWindow(InterceptTimesWindow):
    """Plus-minus interpretation of one reciprocal pair (2 or 3 layers)."""

    title = "Interpret: Time terms - Plus-Minus"
    max_layers = 2
    n_layers = 2                        # 2 or 3, chosen in PairDialog
    term_k = 1                          # interface of the terms panel
    # picks, coverage, plus / minus terms (the section after them)
    row_weights = (1.6, 0.4, 1.)
    complete = False

    def __init__(self, picks, dx=1., branches=None, parent=None):
        super().__init__(picks, dx, parent)
        self.imported = branches or {}
        self.chosen = {}
        self.result = None
        self.missing = ""               # why there is no result
        self.hover_geo = None
        self.ax_cov = self.middle_axes[0]
        self.ax_terms = self.middle_axes[1]
        self.ax_minus = self.ax_terms.twinx()

    @property
    def pair(self):
        """(A, B) shot numbers, None before the choice."""
        if "A" not in self.chosen:
            return None
        return self.chosen["A"], self.chosen["B"]

    def button_list(self):
        return (("Choose layers and shots...", self.choose_pair),
                ("Draw hodochrone of A...", lambda: self.draw_pair_branch(0),
                 ROLE_COLORS["A"]),
                ("Draw hodochrone of B...", lambda: self.draw_pair_branch(1),
                 ROLE_COLORS["B"]),
                ("Save...", self.save))

    def extra_controls(self):
        self.complete_box = QtWidgets.QCheckBox(
            "Complete missing refracted\ntimes (offset shots, else\n"
            "straight line)")
        self.complete_box.setToolTip(
            "Unchecked: measured refracted picks of A and B only.\n"
            "Checked: where the refracted pick of A (B) on a segment is "
            "missing (no pick, or first\narrival on another segment), the "
            "time of the offset shot A' (B') minus the shift delta\nis used "
            "(phantoming) where A' (B') is on that segment; else the "
            "segment of A (B)\nextended, as in Sardine.")
        self.complete_box.toggled.connect(self.set_complete)
        self.term_box = QtWidgets.QComboBox()
        self.term_box.setToolTip("Interface whose plus and minus terms are "
                                 "drawn, and whose triangle\nis shown when "
                                 "hovering a geophone")
        self.term_box.currentIndexChanged.connect(self.set_term_interface)
        self._fill_term_box()
        box = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(box)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(QtWidgets.QLabel("Plus / minus terms of:"))
        lay.addWidget(self.term_box)
        return [self.complete_box, box]

    def _fill_term_box(self):
        self.term_box.blockSignals(True)
        self.term_box.clear()
        for k in range(1, self.n_layers):
            self.term_box.addItem(f"Interface {k} (top of layer {k+1})", k)
        self.term_k = min(self.term_k, self.n_layers - 1)
        self.term_box.setCurrentIndex(self.term_k - 1)
        self.term_box.setEnabled(self.n_layers > 2)
        self.term_box.blockSignals(False)

    def set_complete(self, on):
        self.complete = bool(on)
        self.redraw()

    def set_term_interface(self, index):
        k = self.term_box.itemData(index)
        if k:
            self.term_k = int(k)
            self.redraw()

    def interface(self, k=None):
        """Interface k (default: the one of the terms panel) of the result,
        None if no result."""
        if self.result is None:
            return None
        k = self.term_k if k is None else k
        return self.result.interfaces[k - 1]

# Shots and hodochrones -------------------------------------------------------

    def set_layers(self, n):
        """2 or 3 layers: hodochrones of n segments."""
        if n == self.n_layers:
            return
        self.n_layers = self.max_layers = n
        for key, b in list(self.branches.items()):
            if b.n_segments > n:
                self.branches[key] = b.truncated(n)
            else:
                b.max_layers = n
        self._fill_term_box()

    def choose_pair(self):
        """Ask for the layers and shots. Returns False if cancelled."""
        if self.current is not None:
            self.cancel_branch()
        dlg = PairDialog(self.picks, self.tol, self.chosen or None,
                         self.n_layers, self)
        if not dlg.exec_():
            return False
        self.set_layers(dlg.n_layers())
        self.chosen = {r: s for r, s in dlg.choice().items() if s is not None}
        for key in self.pair_keys():
            b = self.branches.get(key)
            if b is not None and b.n_segments >= self.n_layers:
                continue
            old = self.imported.get(key)
            if old is not None and old.n_segments >= self.n_layers:
                self.branches[key] = old.truncated(self.n_layers)
        self.message = ""
        self.set_shots(list(self.chosen.values()))
        return True

    def choose_shots(self):
        return self.choose_pair()

    def set_shots(self, shots):
        """Shots of the interpretation, coloured by role (not position)."""
        self.shots = [s for _, s in self.roles()]
        self.styles = {s: (ROLE_COLORS[r], *SHOT_MARKERS[ROLE_KINDS[r]])
                       for r, s in self.roles()}
        self.colors = {s: st[0] for s, st in self.styles.items()}
        self.redraw(rescale=True)

    def draw_shot_legend(self, ax):
        """Legend by role instead (draw_picks)."""

    def roles(self):
        """[(role, shot)] of the chosen shots, in the order of ROLES."""
        return [(r, self.chosen[r]) for r in ROLES if r in self.chosen]

    def role_of(self, shot):
        return next((r for r, s in self.roles() if s == shot), None)

    def pair_keys(self):
        return (self.chosen["A"], 1), (self.chosen["B"], -1)

    def draw_pair_branch(self, i):
        if self.pair is None:
            return
        self.start_branch(*self.pair_keys()[i])

    def ask_branch(self, x=None):
        """Draw the hodochrone of A or B: the one missing, else nearest."""
        if self.pair is None:
            return
        keys = self.pair_keys()
        missing = [k for k in keys if k not in self.branches
                   or self.branches[k].n_segments < self.n_layers]
        if missing:
            self.start_branch(*missing[0])
        elif x is not None:
            k = min(keys, key=lambda k: abs(self.picks[k[0]]["x"] - x))
            self.start_branch(*k)
        else:
            self.start_branch(*keys[0])

    def segments_text(self):
        return ("direct wave, then the refraction" if self.n_layers == 2 else
                "direct wave, refraction on interface 1, then on "
                "interface 2")

    def validate(self):
        if self.current is not None and \
                self.current.n_segments < self.n_layers:
            self.message = (f"The hodochrone needs {self.n_layers} segments:"
                            f" {self.segments_text()}.")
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
        self.missing = ""
        if self.pair is None:
            return
        ka, kb = self.pair_keys()
        ba, bb = self.branches.get(ka), self.branches.get(kb)
        short = [name for name, b in (("A", ba), ("B", bb))
                 if b is None or b.n_segments < self.n_layers]
        if short:
            self.missing = (f"Draw the hodochrone{'s' if len(short) > 1 else ''}"
                            f" of {' and '.join(short)} ({self.n_layers} "
                            "segments each)")
            return

        def opt(role):
            s = self.chosen.get(role)
            return None if s is None else (s, self.picks[s])

        self.result = plus_minus(ba, bb, self.picks[ka[0]],
                                 self.picks[kb[0]], self.tol, self.complete,
                                 opt("A'"), opt("B'"), opt("C"),
                                 n_layers=self.n_layers)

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
        menu.addAction("Choose layers and shots...", self.choose_pair)
        act = menu.addAction("Complete missing refracted times")
        act.setCheckable(True)
        act.setChecked(self.complete)
        act.toggled.connect(self.complete_box.setChecked)
        menu.addAction("Save interpretation...", self.save)
        menu.exec_(QtGui.QCursor.pos())

# Drawing ---------------------------------------------------------------------

    def phantom_points(self):
        """{end role: (x, t)} of the phantom times used (A' - delta...),
        all interfaces."""
        out = {}
        if self.result is None:
            return out
        for itf in self.result.interfaces:
            for role, o in itf.offsets.items():
                if not o.used:
                    continue
                p = self.picks[o.shot]
                x = np.array(o.used)
                i = [int(np.argmin(np.abs(p["rec_x"] - v))) for v in x]
                xs, ts = out.get(role[0], (np.array([]), np.array([])))
                out[role[0]] = (np.r_[xs, x], np.r_[ts, p["t"][i] - o.delta])
        return out

    def redraw(self, rescale=False):
        self.ax_cov.clear()
        super().redraw(rescale)

    def draw_picks(self):
        # computed here: the picks panel shows the phantom times
        self.compute()
        super().draw_picks()
        if self.pair is None:
            return
        ax = self.ax_data
        if self.current is None:
            ax.set_title(f"{self.n_layers} layers - picks: " + ", ".join(
                f"{r} = shot {s+1}" for r, s in self.roles())
                + " (stars: shots)", fontsize="medium")
        handles = [Line2D([], [], label=f"{r}: shot {s+1}, {ROLE_NAMES[r]}",
                          **self.pick_style(s))
                   for r, s in self.roles()]
        for role, (x, t) in self.phantom_points().items():
            col = ROLE_COLORS[role]
            ax.plot(x, t, zorder=3, **marker_style(col, "phantom", "D", 5))
            handles.append(Line2D([], [], label=f"phantom times of {role} "
                                  f"({role}' - delta)",
                                  **marker_style(col, "phantom", "D", 5)))
        # bottom centre: below the refracted arrivals, between the shots
        ax.legend(handles=handles, fontsize="x-small", loc="lower center")

    def draw_surface(self, ax):
        super().draw_surface(ax)
        for r, s in self.roles():
            # upper right of the star: below the section title
            ax.annotate(r, (self.picks[s]["x"], 0.), xytext=(5, 3),
                        textcoords="offset points", ha="left",
                        va="bottom", fontsize="small", fontweight="bold",
                        color=ROLE_COLORS[r], annotation_clip=False,
                        zorder=12)

    def draw_coverage(self):
        """
        One row per interface: where A (red) and B (blue) are refracted on
        it (their hodochrones), where both are (green band: the plus-minus
        depth is measured there), and the geophones with a depth (filled:
        both times measured, else completed).
        """
        ax = self.ax_cov
        ax.tick_params(labelbottom=False)
        ax.set_title("Coverage: refracted on each interface from A (red), "
                     "B (blue), both (green: plus-minus depth)",
                     fontsize="small")
        n_itf = self.n_layers - 1
        ax.set_ylim(-0.5, n_itf - 0.5)
        ax.set_yticks(range(n_itf))
        ax.set_yticklabels([f"interface {k}" for k in range(n_itf, 0, -1)],
                           fontsize="x-small")
        ax.grid(axis="x", alpha=0.3)
        res = self.result
        if res is None:
            return
        for itf in res.interfaces:
            y = n_itf - itf.k
            cov = itf.coverage
            if cov.get("both"):
                x0, x1 = cov["both"]
                ax.fill_between([x0, x1], y - 0.4, y + 0.4, color=BOTH_COLOR,
                                alpha=0.3, lw=0, zorder=1)
            for key, col, dy in (("A", FORWARD_COLOR, 0.2),
                                 ("B", REVERSE_COLOR, -0.2)):
                if cov.get(key):
                    ax.plot(cov[key], [y + dy] * 2, color=col, lw=3,
                            solid_capstyle="butt", zorder=2)
            val = itf.valid
            if val:
                meas = [g.x for g in val if g.measured]
                other = [g.x for g in val if not g.measured]
                if meas:
                    ax.plot(meas, [y] * len(meas), "o", ms=3, color="0.1",
                            zorder=3)
                if other:
                    ax.plot(other, [y] * len(other), "o", ms=3, mfc="white",
                            color="0.1", zorder=3)
            else:
                ax.text(0.5, y, "no geophone with times from both A and B"
                        + ("" if self.complete else
                           ": offset shots A'/B' or 'Complete'"),
                        transform=ax.get_yaxis_transform(), ha="center",
                        va="center", fontsize="x-small", color="0.25",
                        bbox={"boxstyle": "round,pad=0.15", "fc": "white",
                              "ec": "none", "alpha": 0.8}, zorder=4)

    def draw_model(self):
        self.draw_coverage()
        self.draw_terms()
        ax = self.ax_model
        ax.set_xlabel("x (m)")
        ax.set_ylabel("depth (m)")
        # above the role letters of the shots
        ax.set_title(SECTION_TITLE, fontsize="medium", pad=13)
        self.section = None
        self.ray_artists = []
        self.hover_geo = None
        if not self.shots:
            return
        res = self.result
        x_min, x_max = self.profile_extent()
        if res is None or not res.any_valid:
            self.fit_section(1.)
            text = self.missing if res is None else \
                "No geophone with refracted times from both shots: try " \
                "completing the missing times"
            ax.text(0.5, 0.5, text, transform=ax.transAxes, ha="center",
                    va="center", color="0.4")
            self.draw_surface(ax)
            self.cax.set_visible(False)
            return
        sec = res.section(x_min, x_max)
        self.section = sec
        exts = [i.extent for i in res.interfaces if i.extent]
        lo, hi = min(e[0] for e in exts), max(e[1] for e in exts)
        deepest = max(g.depth for i in res.interfaces for g in i.valid)
        zmax = self.fit_section(max(deepest * 1.3, 1.))
        # the deepest interface without any depth is not drawn (nor the
        # layer below it)
        n_itf = len(res.interfaces)
        if not res.interfaces[-1].valid:
            n_itf -= 1
        vels = res.velocities[:n_itf + 1]
        interfaces = sec.interfaces[:n_itf]
        norm = Normalize(min(res.velocities), max(res.velocities) + 1)
        cmap = ListedColormap(colormaps[VELOCITY_CMAP](
            np.linspace(0.15, 1., 256)))
        inside = (sec.x >= lo) & (sec.x <= hi)
        # grey: not resolved (no geophone with both times on any interface)
        ax.fill_between(sec.x, 0, zmax, where=~inside, color="0.93", lw=0,
                        zorder=0)
        tops = [np.zeros_like(sec.x)] + interfaces
        bottoms = interfaces + [np.full_like(sec.x, zmax)]
        for k, v in enumerate(vels):
            ax.fill_between(sec.x, tops[k], bottoms[k], where=inside,
                            color=cmap(norm(v)), lw=0, zorder=1)
        handles = []
        for itf, z in zip(res.interfaces, interfaces):
            ext = itf.extent
            known = inside & (np.zeros_like(inside) if ext is None else
                              (sec.x >= ext[0]) & (sec.x <= ext[1]))
            # solid where computed, dotted where interpolated
            for x0, x1 in _segments(sec.x, known):
                m = (sec.x >= x0) & (sec.x <= x1)
                ax.plot(sec.x[m], z[m], color="0.15", lw=1.2, zorder=3)
            for x0, x1 in _segments(sec.x, inside & ~known):
                m = (sec.x >= x0) & (sec.x <= x1)
                ax.plot(sec.x[m], z[m], ":", color="0.15", lw=1.2, zorder=3)
            val = itf.valid
            gx = np.array([g.x for g in val])
            gz = np.array([g.depth for g in val])
            src = np.array([g.source for g in val])
            mk = INTERFACE_MARKERS[itf.k - 1]
            for s in SOURCE_FILL:
                m = src == s
                if m.any():
                    ax.plot(gx[m], gz[m], zorder=4,
                            **marker_style("0.15", s, mk))
            # h1 interpolated for the layer stripping of interface 2
            interp = [g for g in val if g.above == "interpolated"]
            if interp:
                ax.plot([g.x for g in interp],
                        [g.depth - g.thickness for g in interp], "x", ms=4,
                        color=H1_COLOR, zorder=4)
                handles.append(Line2D(
                    [], [], marker="x", ls="none", ms=4, color=H1_COLOR,
                    label="interface 1 interpolated (used for interface 2)"))
        if self.n_layers > 2:
            handles = [Line2D([], [], label=f"interface {k}",
                              **marker_style("0.15", "measured",
                                             INTERFACE_MARKERS[k - 1]))
                       for k in (1, 2)] + handles + \
                [Line2D([], [], color="0.15", ls=":",
                        label="interpolated / extrapolated")]
            ax.legend(handles=handles, fontsize="x-small", loc="lower right",
                      framealpha=0.85)
        xc = 0.5 * (lo + hi)
        box = {"boxstyle": "round,pad=0.2", "fc": "white", "ec": "0.5",
               "alpha": 0.85}
        for k, v in enumerate(vels):
            zt = float(np.interp(xc, sec.x, tops[k]))
            zb = float(np.interp(xc, sec.x, bottoms[k]))
            text = f"V{k+1} = {v:.0f} m/s"
            if k:
                itf = res.interfaces[k - 1]
                text += " (minus-term fit)" if itf.from_fit else \
                    " (apparent velocities: no fit)"
                dip = sec.dips[k - 1]
                if np.isfinite(dip):
                    text += f"\ninterface {k} dip {dip:+.1f}°"
            else:
                text += " (direct waves)"
            if k == n_itf and n_itf < len(res.interfaces):
                text += (f"\ninterface {k+1} not resolved: no geophone with "
                         f"times from both A and B")
            ax.text(xc, 0.5 * (zt + zb), text, ha="center", va="center",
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
        # each y axis (spine, ticks, labels) in the colour of its terms
        for a in (ax, ax2):
            a.spines["left"].set_color(TERM_COLORS[0])
            a.spines["right"].set_color(TERM_COLORS[1])
        ax.tick_params(axis="y", colors=TERM_COLORS[0])
        ax2.tick_params(axis="y", colors=TERM_COLORS[1])
        # nearly constant terms: plain ms values, no offset above the axis
        for a in (ax, ax2):
            a.ticklabel_format(axis="y", useOffset=False)
        ax.set_ylabel("T+ (ms)", color=TERM_COLORS[0])
        ax2.set_ylabel("T- (ms)", color=TERM_COLORS[1])
        k = self.term_k
        where = f" - interface {k}" if self.n_layers > 2 else ""
        ax.set_title(f"Plus terms (depth) and minus terms (slope: 2/V{k+1})"
                     + where, fontsize="medium")
        itf = self.interface()
        if itf is None:
            return
        use = [g for g in itf.geophones if np.isfinite(g.plus)]
        if not use:
            return
        x = np.array([g.x for g in use])
        src = np.array([g.source for g in use])
        plus = np.array([g.plus for g in use]) * 1000
        minus = np.array([g.minus for g in use]) * 1000
        handles = []
        for vals, axis, col, mk, lab in (
                (plus, ax, TERM_COLORS[0], TERM_MARKERS[0], "T+"),
                (minus, ax2, TERM_COLORS[1], TERM_MARKERS[1], "T-")):
            for s in SOURCE_FILL:
                m = src == s
                if m.any():
                    axis.plot(x[m], vals[m], zorder=4,
                              **marker_style(col, s, mk))
            handles.append(Line2D([], [], label=lab,
                                  **marker_style(col, "measured", mk)))
        slope, icpt = itf.fit_line
        if np.isfinite(slope):
            xf = np.array([x.min(), x.max()])
            handles += ax2.plot(xf, (slope * xf + icpt) * 1000, "--",
                                color=TERM_COLORS[1], lw=0.6,
                                label=f"fit: V{k+1} = {2/slope:.0f} m/s"
                                if slope > 0 else "fit")
        present = [s for s in SOURCE_FILL if s in src]
        if len(present) > 1:
            handles += [Line2D([], [], label=SOURCE_NAMES[s],
                               **marker_style("0.3", s)) for s in present]
        ax.legend(handles=handles, fontsize="x-small", loc="upper left",
                  ncol=2 if len(handles) > 3 else 1)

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
        """Geophone with a depth of the interface of the terms panel under
        the mouse (section, coverage or terms)."""
        itf = self.interface()
        if itf is None or self.section is None or event.inaxes not in (
                self.ax_model, self.ax_terms, self.ax_minus, self.ax_cov):
            return None
        best, dist = None, HOVER_PIXELS
        for g in itf.valid:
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
        res = self.result
        role = self.role_of(shot)
        if role in ("A", "B"):
            # parts of the interfaces its measured refracted arrivals come
            # from
            b = res.branch_a if role == "A" else res.branch_b
            for itf in res.interfaces:
                xs = [g.x for g in itf.valid
                      if (g.measured_a if role == "A" else g.measured_b)]
                self._illuminate(itf.k, b.x_shot, xs, self.colors[shot])
        elif role in ("A'", "B'"):
            self._offset_rays(shot, role)
        elif role == "C":
            self._centre_rays(shot)

    def _ray(self, x_shot, x_rec, layer, color, lw=0.8, zorder=5):
        ray = ray_path(self.section, x_shot, x_rec, layer)
        if ray is None:
            return None
        self.ray_artists += self.ax_model.plot(
            *ray, color=color, lw=lw, alpha=0.9, zorder=zorder,
            clip_on=False)
        x, z = ray
        n = len(x)
        parts = [(0, n - 1)] if layer == 0 else \
            [(0, layer), (layer, n - 1 - layer), (n - 1 - layer, n - 1)]
        for i0, i1 in parts:
            self.ray_artists.append(self._arrow(x[i0:i1 + 1], z[i0:i1 + 1],
                                                color, zorder))
        return ray

    def _illuminate(self, k, x_shot, xs, color):
        """Thick interface k between the critical point of a shot and the
        emergence point of its farthest refracted arrival in xs."""
        if not len(xs):
            return
        d = 1 if np.mean(xs) > x_shot else -1
        far = max(xs, key=lambda x: d * x)
        ray = ray_path(self.section, x_shot, far, k)
        if ray is None:
            return
        x, z = ray
        self.ray_artists += self.ax_model.plot(
            x[k:len(x) - k], z[k:len(x) - k], color=color, lw=5, alpha=0.6,
            solid_capstyle="butt", zorder=4)

    def _offset_rays(self, shot, role):
        """Offset shot: rays to the geophones of its phantom times."""
        col = self.colors[shot]
        for itf in self.result.interfaces:
            off = itf.offsets.get(role)
            if off is None or not off.used:
                continue
            for x in off.used:
                self._ray(off.x, x, itf.k, col)
            self._illuminate(itf.k, off.x, off.used, col)

    def _centre_rays(self, shot):
        """Centre shot: its direct waves used for the V1 check."""
        res = self.result
        p = self.picks[shot]
        x_dir = min(crossover_distance(res.branch_a),
                    crossover_distance(res.branch_b))
        off = np.abs(p["rec_x"] - p["x"])
        for x in p["rec_x"][(off > self.tol) & (off <= x_dir)]:
            self._ray(p["x"], x, 0, self.colors[shot], lw=2.5, zorder=11)

    def draw_triangle(self, g):
        """Plus-minus triangle of geophone g on the interface of the terms
        panel: rays from A and B, their up legs closing the triangle."""
        for a in self.ray_artists:
            a.remove()
        self.ray_artists = []
        res, sec = self.result, self.section
        if sec is None:
            return
        k = self.term_k
        legs = []
        for b in (res.branch_a, res.branch_b):
            ray = self._ray(b.x_shot, g.x, k, self.colors[b.shot], lw=1.5,
                            zorder=7)
            if ray is not None:
                legs.append(np.column_stack(ray)[-(k + 1):])
        if len(legs) == 2:
            pts = np.r_[legs[0], legs[1][::-1][1:]]
            tri = Polygon(pts, closed=True, fc=TRIANGLE_COLOR,
                          ec=TRIANGLE_COLOR, alpha=0.3, lw=1.5, zorder=6)
            self.ax_model.add_patch(tri)
            self.ray_artists.append(tri)
        for ax in (self.ax_terms, self.ax_data, self.ax_cov):
            self.ray_artists.append(ax.axvline(g.x, color="0.3", lw=0.8,
                                               ls="--", zorder=1))
        itf = self.interface()
        text = (f"geophone x = {g.x:.1f} m"
                + (f", interface {k}" if self.n_layers > 2 else "") + "\n"
                f"t_AG {g.t_a*1000:.2f} ms ({g.source_a})\n"
                f"t_BG {g.t_b*1000:.2f} ms ({g.source_b})\n"
                f"T_AB {itf.t_ab*1000:.2f} ms\n"
                f"T+ {g.plus*1000:.2f} ms\nT- {g.minus*1000:.2f} ms\n"
                f"depth {g.depth:.2f} m")
        if k == 2:
            text += (f"\nh2 {g.thickness:.2f} m, h1 {g.depth-g.thickness:.2f}"
                     f" m ({g.above})")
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
            text = "Choose the layers and shots (button Choose layers and " \
                "shots...)."
        elif self.current is not None:
            b = self.current
            side = "right" if b.direction > 0 else "left"
            text = (f"Shot {b.shot+1}: click the breakpoints, then a point "
                    f"on the last refracted arrivals further {side} "
                    f"({self.n_layers} segments: {self.segments_text()}). "
                    "Backspace: remove last point - Enter or right click > "
                    "OK: validate - Esc: cancel.")
        elif self.result is None:
            text = (f"{self.missing} (buttons, or right click): "
                    f"{self.segments_text()}.")
        else:
            text = ("Coverage panel: where each interface is seen from A, "
                    "B and both. Hover a shot star: its rays and the parts "
                    "of the interfaces it illuminates. Hover a geophone: its "
                    "plus-minus triangle and values.")
        if self.message:
            text += "\n" + self.message
        self.status.setText(text)

    def update_summary(self):
        self.update_status()
        res = self.result
        if self.pair is None:
            self.summary.setPlainText("")
            return
        lines = [f"{self.n_layers} LAYERS", "", "SHOTS"]
        arrows = {"A": "→", "A'": "→", "B": "←", "B'": "←", "C": ""}
        for r, s in self.roles():
            lines.append(f" {r:2} shot {s+1} {arrows[r]} "
                         f"(x {self.picks[s]['x']:.1f} m)")
        for k, name in zip(self.pair_keys(), "AB"):
            b = self.branches.get(k)
            if b is None or b.n_segments < self.n_layers:
                lines.append(f" hodochrone of {name}: to draw "
                             f"({self.n_layers} segments)")
        if res is None:
            self.summary.setPlainText("\n".join(lines))
            return
        lines += ["", f"V1 {res.v1:.0f} m/s (direct waves of A and B)"]
        if res.centre:
            c = res.centre
            vals = [v for v in (c["left"], c["right"]) if np.isfinite(v)]
            lines.append(f" check C: {c['left']:.0f} (left), "
                         f"{c['right']:.0f} (right) m/s")
            if vals:
                dev = 100 * (np.mean(vals) - res.v1) / res.v1
                lines.append(f" mean {np.mean(vals):.0f} m/s, "
                             f"{dev:+.0f} % of V1")
        for itf in res.interfaces:
            lines += self._interface_lines(res, itf)
        lines.append("")
        lines.append("complete missing times: "
                     f"{'on' if self.complete else 'off'}")
        self.summary.setPlainText("\n".join(lines))

    def _interface_lines(self, res, itf):
        k = itf.k
        lines = ["", f"INTERFACE {k} (top of layer {k+1})"]
        lines += [" " + line for line in coverage_text(itf)]
        ab, ba = itf.t_ab_picks
        lines.append(f" T_AB {itf.t_ab*1000:.2f} ms")
        if np.isfinite(ab) and np.isfinite(ba):
            lines.append(f"  picks {ab*1000:.2f} / {ba*1000:.2f} ms,"
                         f" reciprocity error {abs(ab-ba)*1000:.2f} ms")
        elif np.isfinite(ab) or np.isfinite(ba):
            lines.append("  from one pick only")
        else:
            lines.append(f"  no pick on segment {k} at the other shot: "
                         "segments extended")
        for role in ("A'", "B'"):
            o = itf.offsets.get(role)
            if o is None:
                continue
            lines.append(f" {role}: on segment {k} beyond x "
                         f"{o.x_refracted:.1f} m")
            if o.usable:
                lines.append(f"  delta {o.delta*1000:.2f} ± "
                             f"{o.scatter*1000:.2f} ms ({o.n_overlap} "
                             "geophones)")
                lines.append(f"  phantom times: {len(o.used)} geophones"
                             if self.complete else
                             "  used if 'Complete' is checked")
            else:
                lines.append(f"  not usable: < 2 geophones on segment {k} "
                             f"for both {role[0]} and {role}: straight "
                             "line instead")
        lines.append(f" V{k+1} {itf.velocity:.0f} m/s")
        if itf.from_fit:
            lines.append(f"  minus-term fit, {itf.fit_points} geophones,"
                         f" RMS {itf.fit_rms*1000:.2f} ms")
        else:
            lines.append("  no fit: mean of the apparent velocities")
        lines.append(f"  apparent: A→ {res.branch_a.velocities()[k]:.0f},"
                     f" B← {res.branch_b.velocities()[k]:.0f} m/s")
        val = itf.valid
        if val:
            z = np.array([g.depth for g in val])
            count = {s: sum(g.source == s for g in val) for s in SOURCE_FILL}
            lines += [f" times: " + ", ".join(
                f"{n} {s}" for s, n in count.items() if n),
                      f" depth {z.min():.2f} to {z.max():.2f} m,"
                      f" mean {z.mean():.2f} m"]
            if k == 2:
                n_int = sum(g.above == "interpolated" for g in val)
                if n_int:
                    lines.append(f" h1 interpolated at {n_int} of "
                                 f"{len(val)} geophones")
            if self.section is not None and \
                    np.isfinite(self.section.dips[k - 1]):
                lines.append(f" dip {self.section.dips[k - 1]:+.1f}° "
                             "(> 0: deeper towards +x)")
        else:
            lines.append(" no depth: no geophone with both times")
        return lines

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
        with open(fname, "w", encoding="utf-8") as fo:
            fo.write(report(self.result))
        self.fig.savefig(os.path.splitext(fname)[0] + ".png", dpi=150)
        self.message = f"Saved {fname} and the figure (.png)."
        self.update_status()
        return fname
