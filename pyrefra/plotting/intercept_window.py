"""
Window of menu Interpret > Intercept times.

The measured picks of the chosen shots are plotted together as travel time
against position (upper panel). For every shot and direction, a hodochrone is
drawn by clicking its breakpoints: it starts at the shot, each segment must be
faster than the one before (refractors get faster with depth) and runs away
from the shot; at most 3 segments (layers). The section (lower panel) is
built live: true velocities from forward / reverse pairs, depths below the
shots from the intercept times, interfaces joined between the shots;
hovering a shot shows its rays. The misfit between the picks and the
hodochrones is updated at every mouse move.

A validated hodochrone can be edited (button or right click > Edit a
hodochrone...): its breakpoints are then dragged with the mouse, the model
following live; a position that breaks the rules above is refused.

Mouse and keys in the upper panel:
    right click         menu: pick or edit a hodochrone, validate, undo,
                        delete...
    left click          add a breakpoint to the hodochrone being drawn
    left drag           (editing) move the breakpoint under the mouse
    Backspace           remove the last breakpoint
    Enter               validate the hodochrone
    Esc                 cancel the hodochrone (editing: back to the
                        hodochrone as it was)
"""

import os
from datetime import datetime

import numpy as np
from matplotlib import colormaps
from matplotlib.backends.backend_qt5agg import (
    FigureCanvasQTAgg as FigureCanvas,
    NavigationToolbar2QT as NavigationToolbar)
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from PyQt5 import QtCore, QtGui, QtWidgets

from ..utilities.intercept_times import (MAX_LAYERS, Branch, anchor_time,
                                         build_section, combined_misfit,
                                         direction_name, directions, misfit,
                                         ray_path, report)

# Colour of the curves being drawn, and of refused positions
DRAW_COLOR = "black"
REFUSED_COLOR = "#c0392b"
# Distance (pixels) from a shot star within which its rays are shown
HOVER_PIXELS = 10
# Distance (pixels) from a breakpoint within which it is grabbed (editing)
GRAB_PIXELS = 8
# Smallest and largest share of the height for the true-scale section
SECTION_SHARE = (0.3, 0.7)
SECTION_TITLE = "Ground Velocity Section"
# Position of the velocity label along its segment (from its start)
LABEL_AT = 0.3
# Colour scale of the layer velocities (shots use viridis)
VELOCITY_CMAP = "YlOrBr"


# Symbols of the shots (picks of the shot, and its hodochrone): forward
# shots (left end) red, reverse shots (right end) dark blue; end shots
# diamonds, offset shots (beyond the geophones) squares, intermediate shots
# triangles in greys (darker to the left)
FORWARD_COLOR = "#c0392b"
REVERSE_COLOR = "#1a3a8a"
SHOT_MARKERS = {"end": ("D", 4.), "offset": ("s", 4.), "inner": ("^", 4.5)}
INNER_GREYS = (0.2, 0.6)


def shot_marker(col, mk, ms):
    """Marker keywords of the picks of a shot: offset shots hollow."""
    hollow = mk == SHOT_MARKERS["offset"][0]
    return {"marker": mk, "ms": ms, "ls": "none", "color": col, "mec": col,
            "mfc": "none" if hollow else col, "mew": 1. if hollow else 0.5}


def shot_styles(picks, shots, tol):
    """
    {shot: (colour, marker, size)}. The shot nearest the first geophone is
    the forward end shot (red), the one nearest the last geophone the
    reverse end shot (blue), on either side of it (an end shot is often
    just beyond the spread). Other shots beyond the geophones are offset
    shots: left forward (red), right reverse (blue). The remaining ones are
    intermediate shots.
    """
    if not shots:
        return {}
    geo = np.concatenate([picks[n]["rec_x"] for n in shots])
    g0, g1 = geo.min(), geo.max()
    x = {n: picks[n]["x"] for n in shots}
    first = min(shots, key=lambda n: (abs(x[n] - g0), n))
    last = min(shots, key=lambda n: (abs(x[n] - g1), n))
    ends = {first: FORWARD_COLOR, last: REVERSE_COLOR}
    if first == last:
        # one shot only: the end it is nearest to
        ends = {first: FORWARD_COLOR if abs(x[first] - g0) <=
                abs(x[first] - g1) else REVERSE_COLOR}
    out = {n: (col, *SHOT_MARKERS["end"]) for n, col in ends.items()}
    for n in shots:
        if n not in ends and (x[n] < g0 - tol or x[n] > g1 + tol):
            col = FORWARD_COLOR if x[n] < g0 else REVERSE_COLOR
            out[n] = (col, *SHOT_MARKERS["offset"])
    inner = sorted((n for n in shots if n not in out),
                   key=lambda n: (x[n], n))
    greys = np.linspace(*INNER_GREYS, len(inner)) if len(inner) > 1 else \
        [np.mean(INNER_GREYS)] * len(inner)
    for n, g in zip(inner, greys):
        out[n] = (str(round(float(g), 3)), *SHOT_MARKERS["inner"])
    return out


def _shot_label(ns, p):
    files = ", ".join(p["files"])
    return (f"Shot {ns+1:>3}   x = {p['x']:8.2f} m   {len(p['t']):4d} picks"
            + (f"   {files}" if files else ""))


class ShotChoiceDialog(QtWidgets.QDialog):
    """Check list of the shots whose picks are loaded."""

    def __init__(self, picks, checked=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Intercept times: shots to load")
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(QtWidgets.QLabel(
            "Shots with measured picks (file names of their SEG2 records).\n"
            "Check the shots to interpret:"))
        self.list = QtWidgets.QListWidget()
        self.list.setFont(QtGui.QFontDatabase.systemFont(
            QtGui.QFontDatabase.FixedFont))
        for ns in sorted(picks, key=lambda n: (picks[n]["x"], n)):
            item = QtWidgets.QListWidgetItem(_shot_label(ns, picks[ns]))
            item.setData(QtCore.Qt.UserRole, ns)
            item.setFlags(item.flags() | QtCore.Qt.ItemIsUserCheckable)
            on = checked is None or ns in checked
            item.setCheckState(QtCore.Qt.Checked if on else
                               QtCore.Qt.Unchecked)
            self.list.addItem(item)
        self.list.setMinimumWidth(self.list.sizeHintForColumn(0) + 40)
        self.list.setMinimumHeight(min(500, 22 * (len(picks) + 1)))
        lay.addWidget(self.list)
        row = QtWidgets.QHBoxLayout()
        for text, state in (("All", QtCore.Qt.Checked),
                            ("None", QtCore.Qt.Unchecked)):
            b = QtWidgets.QPushButton(text)
            b.clicked.connect(lambda _, s=state: self._set_all(s))
            row.addWidget(b)
        row.addStretch()
        lay.addLayout(row)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok
                                         | QtWidgets.QDialogButtonBox.Cancel)
        box.accepted.connect(self.accept)
        box.rejected.connect(self.reject)
        self.ok_button = box.button(QtWidgets.QDialogButtonBox.Ok)
        lay.addWidget(box)

    def _set_all(self, state):
        for i in range(self.list.count()):
            self.list.item(i).setCheckState(state)

    def selected(self):
        return [self.list.item(i).data(QtCore.Qt.UserRole)
                for i in range(self.list.count())
                if self.list.item(i).checkState() == QtCore.Qt.Checked]


class BranchDialog(QtWidgets.QDialog):
    """Choice of the shot and direction of the hodochrone to pick."""

    def __init__(self, picks, shots, tol, done, default=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Pick a hodochrone")
        self.picks = picks
        self.tol = tol
        self.done_dirs = done
        form = QtWidgets.QFormLayout(self)
        self.shot_box = QtWidgets.QComboBox()
        for ns in shots:
            self.shot_box.addItem(f"Shot {ns+1}   (x = {picks[ns]['x']:.2f} m)",
                                  ns)
        self.dir_box = QtWidgets.QComboBox()
        self.t0_label = QtWidgets.QLabel()
        form.addRow("Shot:", self.shot_box)
        form.addRow("Direction:", self.dir_box)
        form.addRow("Start point:", self.t0_label)
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok
                                         | QtWidgets.QDialogButtonBox.Cancel)
        box.accepted.connect(self.accept)
        box.rejected.connect(self.reject)
        self.ok_button = box.button(QtWidgets.QDialogButtonBox.Ok)
        form.addRow(box)
        self.shot_box.currentIndexChanged.connect(self._shot_changed)
        if default in shots:
            self.shot_box.setCurrentIndex(shots.index(default))
        self._shot_changed()

    def _shot_changed(self):
        ns = self.shot_box.currentData()
        p = self.picks[ns]
        self.dir_box.clear()
        for d in directions(p["rec_x"], p["x"], self.tol):
            text = direction_name(d)
            if (ns, d) in self.done_dirs:
                text += "   (redo)"
            self.dir_box.addItem(text, d)
        # Prefer a direction that is not interpreted yet
        for i in range(self.dir_box.count()):
            if (ns, self.dir_box.itemData(i)) not in self.done_dirs:
                self.dir_box.setCurrentIndex(i)
                break
        t0 = anchor_time(p["rec_x"], p["t"], p["x"], self.tol)
        at_shot = np.min(np.abs(p["rec_x"] - p["x"])) <= self.tol
        src = "pick of the geophone at the shot" if at_shot else \
            "no geophone pick at the shot: 0"
        self.t0_label.setText(f"x = {p['x']:.2f} m, t0 = {t0:.4f} s ({src})")
        self.ok_button.setEnabled(self.dir_box.count() > 0)

    def choice(self):
        return self.shot_box.currentData(), self.dir_box.currentData()


class EditDialog(QtWidgets.QDialog):
    """Choice of the validated hodochrone to edit."""

    def __init__(self, picks, branches, default=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Edit a hodochrone")
        form = QtWidgets.QFormLayout(self)
        self.box = QtWidgets.QComboBox()
        for b in branches:
            self.box.addItem(f"Shot {b.shot+1} {direction_name(b.direction)}"
                             f"   (x = {picks[b.shot]['x']:.2f} m, "
                             f"{b.n_segments} layer(s))",
                             (b.shot, b.direction))
        if default is not None:
            self.box.setCurrentIndex(default)
        form.addRow("Hodochrone:", self.box)
        form.addRow(QtWidgets.QLabel(
            "Then drag its breakpoints (squares) with the mouse."))
        box = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok
                                         | QtWidgets.QDialogButtonBox.Cancel)
        box.accepted.connect(self.accept)
        box.rejected.connect(self.reject)
        form.addRow(box)

    def choice(self):
        return self.box.currentData()


class InterceptTimesWindow(QtWidgets.QWidget):
    """Interactive intercept-time interpretation of the picks."""

    title = "Interpret: intercept times"
    max_layers = MAX_LAYERS
    # relative heights of the panels above the section
    row_weights = (1.,)

    def __init__(self, picks, dx=1., parent=None):
        super().__init__(parent)
        self.setWindowTitle(self.title)
        self.picks = picks
        self.tol = 0.25 * dx if dx and dx > 0 else 0.01
        self.shots = []
        self.branches = {}
        self.current = None
        self.replaced = None
        self.cursor = None
        self.colors = {}
        self.styles = {}
        self.message = ""
        self.section = None
        self.ray_artists = []
        self.hover_shot = None
        # editing a validated hodochrone; index of the breakpoint dragged
        self.editing = False
        self.drag = None
        self.edit_button = None

        self.fig = Figure()
        self.canvas = FigureCanvas(self.fig)
        self.canvas.setFocusPolicy(QtCore.Qt.ClickFocus)
        self.toolbar = NavigationToolbar(self.canvas, self)
        rows = len(self.row_weights) + 1
        gs = self.fig.add_gridspec(rows, 2, height_ratios=(1,) * rows,
                                   width_ratios=(1, 0.02), hspace=0.12,
                                   wspace=0.02, left=0.09, right=0.92,
                                   top=0.95, bottom=0.08)
        self.gs = gs
        self.ax_data = self.fig.add_subplot(gs[0, 0])
        self.middle_axes = [self.fig.add_subplot(gs[i, 0],
                                                 sharex=self.ax_data)
                            for i in range(1, rows - 1)]
        self.ax_model = self.fig.add_subplot(gs[rows - 1, 0],
                                             sharex=self.ax_data)
        self.cax = self.fig.add_subplot(gs[rows - 1, 1])

        self.status = QtWidgets.QLabel()
        self.status.setWordWrap(True)
        self.summary = QtWidgets.QPlainTextEdit()
        self.summary.setReadOnly(True)
        self.summary.setFont(QtGui.QFontDatabase.systemFont(
            QtGui.QFontDatabase.FixedFont))
        self.summary.setLineWrapMode(QtWidgets.QPlainTextEdit.WidgetWidth)
        self.summary.setHorizontalScrollBarPolicy(
            QtCore.Qt.ScrollBarAlwaysOff)

        buttons = QtWidgets.QVBoxLayout()
        # (text, slot) or (text, slot, colour of the button)
        for text, slot, *color in self.button_list():
            b = QtWidgets.QPushButton(text)
            if color:
                b.setStyleSheet(
                    f"QPushButton {{background-color: {color[0]}; "
                    "color: white; font-weight: bold; padding: 4px; "
                    "border-radius: 3px;} QPushButton:pressed "
                    "{background-color: #555555;}")
            b.clicked.connect(lambda _, f=slot: f())
            if slot == self.ask_edit:
                # enabled by redraw once a hodochrone is validated
                self.edit_button = b
                b.setEnabled(False)
                b.setToolTip("Move the breakpoints of a validated "
                             "hodochrone with the mouse")
            buttons.addWidget(b)
        side = QtWidgets.QVBoxLayout()
        side.addLayout(buttons)
        for w in self.extra_controls():
            side.addWidget(w)
        side.addWidget(QtWidgets.QLabel("Model and misfit:"))
        side.addWidget(self.summary)
        side_w = QtWidgets.QWidget()
        side_w.setLayout(side)
        side_w.setMinimumWidth(220)

        left = QtWidgets.QVBoxLayout()
        left.addWidget(self.canvas, 1)
        left.addWidget(self.toolbar)
        left.addWidget(self.status)
        left_w = QtWidgets.QWidget()
        left_w.setLayout(left)
        split = QtWidgets.QSplitter()
        split.addWidget(left_w)
        split.addWidget(side_w)
        split.setStretchFactor(0, 1)
        split.setSizes([1220, 280])
        lay = QtWidgets.QHBoxLayout(self)
        lay.addWidget(split)
        self.resize(1500, 950)

        self.canvas.mpl_connect("button_press_event", self.on_press)
        self.canvas.mpl_connect("motion_notify_event", self.on_move)
        self.canvas.mpl_connect("button_release_event", self.on_release)
        self.canvas.mpl_connect("key_press_event", self.on_key)
        # true-scale section: its height depends on the window shape
        self.canvas.mpl_connect("resize_event",
                                lambda _: self.shots and self.redraw())

    def button_list(self):
        return (("Choose shots...", self.choose_shots),
                ("Pick hodochrone...", self.ask_branch),
                ("Edit hodochrone...", self.ask_edit),
                ("Save...", self.save))

    def extra_controls(self):
        """Widgets under the buttons (none here)."""
        return []

# Shots and branches ----------------------------------------------------------

    def choose_shots(self):
        """Ask which shots to load. Returns False if cancelled."""
        if self.current is not None:
            self.cancel_branch()
        dlg = ShotChoiceDialog(self.picks, self.shots or None, self)
        if not dlg.exec_():
            return False
        chosen = dlg.selected()
        if not chosen:
            return False
        self.set_shots(chosen)
        return True

    def set_shots(self, shots):
        self.shots = sorted(shots, key=lambda n: (self.picks[n]["x"], n))
        self.styles = shot_styles(self.picks, self.shots, self.tol)
        self.colors = {n: s[0] for n, s in self.styles.items()}
        self.redraw(rescale=True)

    def pick_style(self, ns):
        """Marker keywords of the picks of shot ns."""
        return shot_marker(*self.styles.get(
            ns, (self.colors.get(ns, "k"), "o", 3.5)))

    def star_style(self, ns, ms):
        """Star of shot ns: black outline, hollow for offset shots."""
        col = self.colors[ns]
        if self.styles.get(ns, (None, None))[1] == SHOT_MARKERS["offset"][0]:
            return {"marker": "*", "ms": ms, "color": col, "mfc": "none",
                    "mec": col, "mew": 1.2}
        return {"marker": "*", "ms": ms, "color": col, "mec": "k",
                "mew": 0.5}

    def shown_branches(self):
        return [b for k, b in sorted(self.branches.items(),
                                     key=lambda kv: (self.picks[kv[0][0]]["x"],
                                                     -kv[0][1]))
                if k[0] in self.shots]

    def ask_branch(self, x=None):
        """Popup choosing shot and direction, then start drawing."""
        if not self.shots:
            return
        if self.current is not None:
            self.cancel_branch()
        default = None
        if x is not None:
            default = min(self.shots, key=lambda n: abs(self.picks[n]["x"]
                                                        - x))
        else:
            for n in self.shots:
                if any((n, d) not in self.branches for d in directions(
                        self.picks[n]["rec_x"], self.picks[n]["x"],
                        self.tol)):
                    default = n
                    break
        dlg = BranchDialog(self.picks, self.shots, self.tol,
                           set(self.branches), default, self)
        if dlg.exec_():
            self.start_branch(*dlg.choice())

    def start_branch(self, shot, direction):
        p = self.picks[shot]
        t0 = anchor_time(p["rec_x"], p["t"], p["x"], self.tol)
        self.replaced = self.branches.pop((shot, direction), None)
        self.current = Branch(shot, p["x"], direction, t0,
                              max_layers=self.max_layers)
        self.editing = False
        self.drag = None
        self.cursor = None
        self.message = ""
        self.canvas.setFocus()
        self.redraw()

    def ask_edit(self, x=None):
        """Popup choosing a validated hodochrone, then edit it."""
        branches = self.shown_branches()
        if not branches:
            return
        if self.current is not None:
            self.cancel_branch()
            branches = self.shown_branches()
        default = None
        if x is not None:
            default = int(np.argmin([abs(b.x_shot - x) for b in branches]))
        dlg = EditDialog(self.picks, branches, default, self)
        if dlg.exec_():
            self.start_edit(dlg.choice())

    def start_edit(self, key):
        """Edit a copy of a validated hodochrone; Esc restores the original."""
        b = self.branches.pop(key)
        self.replaced = b
        self.current = Branch(b.shot, b.x_shot, b.direction, b.t0,
                              list(b.points), b.max_layers)
        self.editing = True
        self.drag = None
        self.cursor = None
        self.message = ""
        self.canvas.setFocus()
        self.redraw()

    def end_edit(self):
        self.editing = False
        self.drag = None
        self.canvas.unsetCursor()

    def grabbed_point(self, event):
        """Index of the breakpoint (not the shot) under the mouse, or None."""
        if self.current is None or event.inaxes is not self.ax_data or \
                self.current.n_segments < 1:
            return None
        pts = np.array(self.current.points[1:])
        px = self.ax_data.transData.transform(pts)
        dist = np.hypot(px[:, 0] - event.x, px[:, 1] - event.y)
        i = int(np.argmin(dist))
        return i + 1 if dist[i] <= GRAB_PIXELS else None

    def click(self, x, t):
        """Add a breakpoint to the branch being drawn."""
        if self.current is None:
            return False
        reason = self.current.add_point(x, t)
        self.message = "" if reason is None else f"Point refused: {reason}."
        self.redraw()
        return reason is None

    def undo_point(self):
        if self.current is not None:
            self.current.remove_point()
            self.message = ""
            self.redraw()

    def validate(self):
        if self.current is None:
            return
        if self.current.n_segments < 1:
            self.message = "Click at least one point before validating."
            self.update_status()
            return
        b = self.current
        self.branches[(b.shot, b.direction)] = b
        self.current = None
        self.replaced = None
        self.cursor = None
        self.end_edit()
        self.message = (f"Hodochrone of shot {b.shot+1} "
                        f"{direction_name(b.direction)} validated.")
        self.redraw()

    def cancel_branch(self):
        if self.current is None:
            return
        if self.replaced is not None:
            b = self.replaced
            self.branches[(b.shot, b.direction)] = b
        self.current = None
        self.replaced = None
        self.cursor = None
        self.message = "Edit cancelled: hodochrone restored." \
            if self.editing else "Hodochrone cancelled."
        self.end_edit()
        self.redraw()

    def delete_branch(self, key):
        self.branches.pop(key, None)
        self.redraw()

# Events ----------------------------------------------------------------------

    def on_press(self, event):
        if self.toolbar.mode:
            return
        if event.button == 3:
            self.context_menu(event)
        elif (event.button == 1 and event.inaxes is self.ax_data
              and self.current is not None):
            i = self.grabbed_point(event) if self.editing else None
            if i is None:
                self.click(event.xdata, event.ydata)
            else:
                self.drag = i
                self.cursor = None
                self.canvas.setCursor(QtCore.Qt.ClosedHandCursor)

    def on_move(self, event):
        if self.current is None:
            shot = self.hovered_shot(event)
            if shot != self.hover_shot:
                self.hover_shot = shot
                self.draw_rays(shot)
                self.canvas.draw_idle()
            return
        if self.drag is not None:
            # the breakpoint follows the mouse while its position is allowed;
            # the whole figure is redrawn, so that the model follows
            if event.inaxes is self.ax_data:
                reason = self.current.move_point(self.drag, event.xdata,
                                                 event.ydata)
                self.message = "" if reason is None else \
                    f"Position refused: {reason}."
                self.redraw()
            return
        over = self.editing and self.grabbed_point(event) is not None
        if self.editing:
            self.canvas.setCursor(QtCore.Qt.OpenHandCursor if over else
                                  QtCore.Qt.ArrowCursor)
        if event.inaxes is self.ax_data and not over:
            self.cursor = (event.xdata, event.ydata)
        else:
            self.cursor = None
        self.draw_current()
        self.update_summary()
        self.canvas.draw_idle()

    def on_release(self, event):
        if self.drag is None:
            return
        self.drag = None
        self.canvas.setCursor(QtCore.Qt.OpenHandCursor)
        self.redraw()

    def on_key(self, event):
        if self.current is None:
            return
        if event.key == "backspace":
            self.undo_point()
        elif event.key == "escape":
            self.cancel_branch()
        elif event.key == "enter":
            self.validate()

    def context_menu(self, event):
        menu = QtWidgets.QMenu(self)
        if self.current is not None:
            menu.addAction("OK: validate this hodochrone (Enter)",
                           self.validate)
            act = menu.addAction("Remove last point (Backspace)",
                                 self.undo_point)
            act.setEnabled(self.current.n_segments > 0)
            menu.addAction("Cancel this hodochrone (Esc)", self.cancel_branch)
        else:
            menu.addAction("Pick a hodochrone...",
                           lambda: self.ask_branch(event.xdata))
            if self.shown_branches():
                menu.addAction("Edit a hodochrone...",
                               lambda: self.ask_edit(event.xdata))
                sub = menu.addMenu("Delete hodochrone")
                for b in self.shown_branches():
                    key = (b.shot, b.direction)
                    sub.addAction(f"Shot {b.shot+1} "
                                  f"{direction_name(b.direction)}",
                                  lambda k=key: self.delete_branch(k))
            menu.addSeparator()
            menu.addAction("Choose shots...", self.choose_shots)
            menu.addAction("Save interpretation...", self.save)
        menu.exec_(QtGui.QCursor.pos())

# Drawing ---------------------------------------------------------------------

    def redraw(self, rescale=False):
        if rescale or not self.ax_data.has_data():
            xlim = ylim = None
        else:
            xlim = self.ax_data.get_xlim()
            ylim = self.ax_data.get_ylim()
        self.ax_data.clear()
        self.ax_model.clear()
        self.cax.clear()
        self.draw_picks()
        for b in self.shown_branches():
            self.draw_branch(self.ax_data, b, self.colors[b.shot], lw=2.)
        self.current_artists = None
        self.draw_current()
        if xlim is not None:
            self.ax_data.set_xlim(xlim)
            self.ax_data.set_ylim(ylim)
        self.draw_model()
        self.hover_shot = None
        self.update_summary()
        if self.edit_button is not None:
            self.edit_button.setEnabled(bool(self.shown_branches()))
        self.canvas.draw_idle()

    def draw_picks(self):
        ax = self.ax_data
        active = None if self.current is None else self.current.shot
        for ns in self.shots:
            p = self.picks[ns]
            alpha = 1. if active in (None, ns) else 0.2
            ax.plot(p["rec_x"], p["t"], alpha=alpha, zorder=2,
                    **self.pick_style(ns))
            ax.plot([p["x"]], [anchor_time(p["rec_x"], p["t"], p["x"],
                                           self.tol)],
                    alpha=alpha, zorder=4, **self.star_style(ns, 11))
        ax.set_ylabel("t (s)")
        ax.tick_params(labelbottom=False)
        ax.grid(alpha=0.3)
        title = "Picks of the chosen shots (stars: shots)"
        if self.current is not None:
            verb = "Editing" if self.editing else "Drawing"
            title = (f"{verb} shot {self.current.shot+1} "
                     f"{direction_name(self.current.direction)}")
        ax.set_title(title, fontsize="medium")
        self.draw_shot_legend(ax)

    def draw_shot_legend(self, ax):
        """Meaning of the pick symbols (kinds of shots present)."""
        kinds = [("forward end shot", FORWARD_COLOR, "end"),
                 ("reverse end shot", REVERSE_COLOR, "end"),
                 ("forward offset shot", FORWARD_COLOR, "offset"),
                 ("reverse offset shot", REVERSE_COLOR, "offset")]
        present = set(self.styles.values())
        handles = []
        for label, col, kind in kinds:
            mk, ms = SHOT_MARKERS[kind]
            if (col, mk, ms) in present:
                names = [n + 1 for n, s in self.styles.items()
                         if s == (col, mk, ms)]
                handles.append(Line2D(
                    [], [], label=f"{label}: " + ", ".join(map(str, names)),
                    **shot_marker(col, mk, ms)))
        inner = [n for n in self.shots
                 if self.styles[n][1] == SHOT_MARKERS["inner"][0]]
        if inner:
            mk, ms = SHOT_MARKERS["inner"]
            handles.append(Line2D(
                [], [], **shot_marker(str(np.mean(INNER_GREYS)), mk, ms),
                label="intermediate shots: "
                + ", ".join(str(n + 1) for n in inner)))
        if handles:
            ax.legend(handles=handles, fontsize="x-small",
                      loc="lower center", title="shots", title_fontsize=
                      "x-small")

    def _extension(self, b):
        """End of the dotted extension of a branch: farthest pick."""
        p = self.picks[b.shot]
        off = b.offsets(p["rec_x"])
        far = p["rec_x"][off > 0]
        if not len(far):
            return None
        return far.max() if b.direction > 0 else far.min()

    def draw_branch(self, ax, b, color, lw=2., labels=True):
        pts = np.array(b.points)
        arts = ax.plot(pts[:, 0], pts[:, 1], "-", color=color, lw=lw,
                       zorder=5)
        arts += ax.plot(pts[1:, 0], pts[1:, 1], "s", ms=5, color=color,
                        mec="k", mew=0.5, zorder=6)
        end = self._extension(b)
        if end is not None and b.n_segments and \
                b.direction * (end - pts[-1, 0]) > 0:
            arts += ax.plot([pts[-1, 0], end],
                            [pts[-1, 1], b.predict(np.array([end]))[0]],
                            ":", color=color, lw=lw * 0.75, zorder=5)
        if labels:
            # near the start of each segment (forward and reverse labels
            # then do not meet in the middle), above for +x, below for -x
            for k, lay in enumerate(b.model()):
                xm = pts[k, 0] + LABEL_AT * (pts[k + 1, 0] - pts[k, 0])
                tm = pts[k, 1] + LABEL_AT * (pts[k + 1, 1] - pts[k, 1])
                up = b.direction > 0
                arts.append(ax.annotate(
                    f"L{k+1}: {lay['velocity']:.0f} m/s", (xm, tm),
                    xytext=(0, 7 if up else -7), textcoords="offset points",
                    ha="center", va="bottom" if up else "top",
                    fontsize="small", color="k",
                    bbox={"boxstyle": "round,pad=0.15", "fc": "white",
                          "ec": color, "alpha": 0.8}, zorder=7))
        return arts

    def draw_current(self):
        for a in getattr(self, "current_artists", None) or []:
            a.remove()
        self.current_artists = []
        b = self.current
        if b is None:
            return
        self.current_artists = self.draw_branch(self.ax_data, b, DRAW_COLOR,
                                                lw=2.)
        if self.cursor is not None:
            x, t = self.cursor
            refused = b.check_point(x, t)
            color = DRAW_COLOR if refused is None else REFUSED_COLOR
            x0, t0 = b.points[-1]
            self.current_artists += self.ax_data.plot(
                [x0, x], [t0, t], "--", color=color, lw=1.5, zorder=6)
            if refused is None:
                slow = (t - t0) / (b.direction * (x - x0))
                text = f"L{b.n_segments+1}: {1/slow:.0f} m/s"
            else:
                text = refused
            right = x > np.mean(self.ax_data.get_xlim())
            self.current_artists.append(self.ax_data.annotate(
                text, (x, t), xytext=(-8 if right else 8, -14),
                textcoords="offset points", ha="right" if right else "left",
                fontsize="small", color=color, zorder=8))

    def model_branches(self):
        """Validated branches, and the one being drawn (live model)."""
        branches = self.shown_branches()
        if self.current is not None and self.current.n_segments:
            branches = branches + [self.current]
        return branches

    def profile_extent(self):
        xs = [self.picks[n]["x"] for n in self.shots]
        all_x = np.concatenate([self.picks[n]["rec_x"] for n in self.shots]
                               + [np.array(xs)])
        return all_x.min(), all_x.max()

    def draw_surface(self, ax):
        """Geophones (triangles) and shots (stars) at the surface."""
        geo = np.unique(np.concatenate([self.picks[n]["rec_x"]
                                        for n in self.shots]))
        ax.plot(geo, np.zeros_like(geo), "v", ms=4, color="0.35",
                clip_on=False, zorder=9)
        for n in self.shots:
            ax.plot([self.picks[n]["x"]], [0.], clip_on=False, zorder=10,
                    **self.star_style(n, 12))

    def _label_position(self, x_min, x_max):
        """Centre of the widest gap between shots: room for the labels."""
        xs = np.sort(np.r_[x_min, [self.picks[n]["x"] for n in self.shots],
                           x_max])
        i = int(np.argmax(np.diff(xs)))
        return 0.5 * (xs[i] + xs[i + 1])

    def draw_model(self):
        ax = self.ax_model
        ax.set_xlabel("x (m)")
        ax.set_ylabel("depth (m)")
        self.section = None
        self.ray_artists = []
        branches = self.model_branches()
        if not self.shots:
            return
        x_min, x_max = self.profile_extent()
        if not branches:
            self.fit_section(1.)
            ax.set_title(SECTION_TITLE, fontsize="medium")
            ax.text(0.5, 0.5, "Validated hodochrones build the section here",
                    transform=ax.transAxes, ha="center", va="center",
                    color="0.4")
            self.draw_surface(ax)
            self.cax.set_visible(False)
            return
        sec = build_section(branches, x_min, x_max)
        self.section = sec
        vels = [v["velocity"] for v in sec.velocities]
        zmax = self.fit_section(max(
            max((z.max() for z in sec.interfaces), default=0.) * 1.15, 1.))
        norm =Normalize(min(vels), max(vels) if max(vels) > min(vels)
                         else min(vels) + 1)
        # without the palest colours, invisible on white
        cmap = ListedColormap(colormaps[VELOCITY_CMAP](
            np.linspace(0.15, 1., 256)))
        tops = [np.zeros_like(sec.x)] + sec.interfaces
        bottoms = sec.interfaces + [np.full_like(sec.x, zmax)]
        for k, v in enumerate(vels):
            ax.fill_between(sec.x, tops[k], bottoms[k], color=cmap(norm(v)),
                            lw=0, zorder=1)
        for k, z in enumerate(sec.interfaces, start=1):
            ax.plot(sec.x, z, color="0.15", lw=1.2, zorder=3)
            if k in sec.depth_points:
                ax.plot(*zip(*sec.depth_points[k]), "o", ms=4, color="0.15",
                        zorder=4)
        # True velocity (and dip of the top) in the middle of every layer
        xc = self._label_position(x_min, x_max)
        box = {"boxstyle": "round,pad=0.2", "fc": "white", "ec": "0.5",
               "alpha": 0.85}
        for k, info in enumerate(sec.velocities):
            z_top = np.interp(xc, sec.x, tops[k])
            z_bot = np.interp(xc, sec.x, bottoms[k])
            text = f"V{k+1} = {info['velocity']:.0f} m/s"
            if not info["true"]:
                text += "\n(apparent: no reverse shot)"
            elif k and np.isfinite(sec.dips[k - 1]):
                text += f"\ntop dip {sec.dips[k - 1]:+.1f}°"
            ax.text(xc, 0.5 * (z_top + z_bot), text, ha="center",
                    va="center", fontsize="small", bbox=box, zorder=6)
        # Apparent velocities next to the shots, arrow = shooting direction
        for b in branches:
            for k, v in enumerate(b.velocities()):
                z_top = sec.depth(k, b.x_shot)
                z_bot = sec.depth(k + 1, b.x_shot) if k < len(sec.interfaces)\
                    else zmax
                text = f"{v:.0f}→" if b.direction > 0 else f"←{v:.0f}"
                ax.annotate(text, (b.x_shot, 0.5 * (z_top + z_bot)),
                            xytext=(4 * b.direction, 0),
                            textcoords="offset points", va="center",
                            ha="left" if b.direction > 0 else "right",
                            fontsize="x-small", color="0.1", zorder=7,
                            bbox={"boxstyle": "round,pad=0.1", "fc": "white",
                                  "ec": "none", "alpha": 0.75})
        self.draw_surface(ax)
        ax.set_title(SECTION_TITLE, fontsize="medium")
        self.cax.set_visible(True)
        sm = ScalarMappable(norm, cmap)
        sm.set_array([])
        self.fig.colorbar(sm, cax=self.cax, label="velocity (m/s)")

    def fit_section(self, zmax):
        """
        True scale (no vertical exaggeration) for the section, which keeps
        the distance axis of the picks: its share of the height is set to
        what the depth zmax needs (between SECTION_SHARE limits), and its
        depth axis goes down to fill it. Returns the depth of the bottom.
        """
        ax = self.ax_model
        x0, x1 = ax.get_xlim()
        width_m = abs(x1 - x0) or 1.
        n_rows = len(self.row_weights) + 1
        self.gs.set_height_ratios((1,) * n_rows)
        bottoms, tops, lefts, rights = self.gs.get_grid_positions(self.fig)
        fig_w, fig_h = self.fig.get_size_inches()
        width_in = (rights[0] - lefts[0]) * fig_w
        total_in = float(np.sum(tops - bottoms)) * fig_h
        need_in = width_in * zmax / width_m
        model_in = float(np.clip(need_in, SECTION_SHARE[0] * total_in,
                                 SECTION_SHARE[1] * total_in))
        rest = (total_in - model_in) / sum(self.row_weights)
        self.gs.set_height_ratios([w * rest for w in self.row_weights]
                                  + [model_in])
        for a in self.fig.axes:
            spec = a.get_subplotspec()
            if spec is not None:
                a.set_position(spec.get_position(self.fig))
        z_bottom = max(zmax, width_m * model_in / width_in)
        ax.set_ylim(z_bottom, 0.)
        ax.set_aspect("equal", adjustable="box", anchor="N")
        return z_bottom

    def hovered_shot(self, event):
        """Shot whose star (picks or section) is under the mouse."""
        for ns in self.shots:
            p = self.picks[ns]
            for ax, t in ((self.ax_data, anchor_time(p["rec_x"], p["t"],
                                                     p["x"], self.tol)),
                          (self.ax_model, 0.)):
                if event.inaxes is not ax and event.inaxes is not None:
                    continue
                px, py = ax.transData.transform((p["x"], t))
                if np.hypot(px - event.x, py - event.y) <= HOVER_PIXELS:
                    return ns
        return None

    def draw_rays(self, shot):
        """Rays of the hodochrones of one shot in the section."""
        for a in self.ray_artists:
            a.remove()
        self.ray_artists = []
        if shot is None or self.section is None:
            return
        p = self.picks[shot]
        for b in self.model_branches():
            if b.shot != shot:
                continue
            use = b.offsets(p["rec_x"]) > 0
            for xr in p["rec_x"][use]:
                layer = int(b.segment_at(np.array([xr]))[0])
                ray = ray_path(self.section, b.x_shot, xr, layer)
                if ray is None:
                    continue
                color = self.colors[shot]
                # direct waves run along the surface: above the markers
                self.ray_artists += self.ax_model.plot(
                    *ray, color=color, lw=2.5 if layer == 0 else 0.8,
                    alpha=0.9, zorder=11 if layer == 0 else 5, clip_on=False)
                # arrows: down leg, along the refractor, up leg
                x, z = ray
                n = len(x)
                parts = [(0, n - 1)] if layer == 0 else \
                    [(0, layer), (layer, n - 1 - layer), (n - 1 - layer, n - 1)]
                for i0, i1 in parts:
                    self.ray_artists.append(self._arrow(
                        x[i0:i1 + 1], z[i0:i1 + 1], color,
                        12 if layer == 0 else 6))

    def _arrow(self, x, z, color, zorder):
        """Small arrow head halfway along the path (x, z)."""
        step = np.hypot(np.diff(x), np.diff(z))
        dist = np.r_[0., np.cumsum(step)]
        half = 0.5 * dist[-1]
        tip = (np.interp(half, dist, x), np.interp(half, dist, z))
        back = max(half - 0.02 * dist[-1], 0.)
        tail = (np.interp(back, dist, x), np.interp(back, dist, z))
        return self.ax_model.annotate(
            "", xy=tip, xytext=tail,
            arrowprops={"arrowstyle": "-|>,head_length=0.35,head_width=0.15",
                        "color": color, "lw": 0.5, "shrinkA": 0,
                        "shrinkB": 0},
            zorder=zorder, annotation_clip=False)

# Texts -----------------------------------------------------------------------

    def update_status(self):
        if self.current is None:
            text = ("Right click > Pick a hodochrone... (or the button) to "
                    "interpret a shot. Right click also deletes or saves. "
                    "Hover a shot star to see its rays in the section.")
        elif self.editing:
            b = self.current
            side = "right" if b.direction > 0 else "left"
            text = (f"Shot {b.shot+1}: drag a breakpoint (square) to move it, "
                    "the model follows; left click elsewhere adds a "
                    f"breakpoint towards the {side}. Backspace: remove last "
                    "point - Enter or right click > OK: validate - Esc: "
                    "cancel (hodochrone as before editing).")
        else:
            b = self.current
            side = "right" if b.direction > 0 else "left"
            text = (f"Shot {b.shot+1}: left click the breakpoints towards "
                    f"the {side}; every segment is a deeper, faster layer "
                    f"(now {b.n_segments} of at most {self.max_layers} "
                    "layers). "
                    "Backspace: remove last "
                    "point - Enter or right click > OK: validate - Esc: "
                    "cancel.")
        if self.message:
            text += "\n" + self.message
        self.status.setText(text)

    def update_summary(self):
        self.update_status()
        residuals = []
        shots = []
        for b in self.shown_branches():
            shots.append("")
            residuals.append(self._branch_text(b, shots))
        mae, rms, n = combined_misfit(residuals)
        lines = self._layers_text()
        lines += ["", "MISFIT (validated)", f" {n} picks",
                  f" MAE {mae*1000:.2f} ms", f" RMS {rms*1000:.2f} ms"]
        if self.current is not None:
            b = self.current
            if self.cursor is not None and b.check_point(*self.cursor) is None:
                b = b.with_point(*self.cursor)
            drawn = ["", "BEING DRAWN" + (" (+ cursor)" if self.cursor
                                         else "")]
            residuals.append(self._branch_text(b, drawn))
            mae, rms, n = combined_misfit(residuals)
            lines += ["", "MISFIT (validated + drawn)", f" {n} picks",
                      f" MAE {mae*1000:.2f} ms", f" RMS {rms*1000:.2f} ms"]
            lines += drawn
        if shots:
            lines += ["", "HODOCHRONES"] + shots
        self.summary.setPlainText("\n".join(lines))

    def _layers_text(self):
        sec = self.section
        if sec is None:
            return ["LAYERS", " (none yet)"]
        lines = ["LAYERS (true velocity;", " dip > 0: deeper towards +x)"]
        for k, info in enumerate(sec.velocities):
            lines.append(f" V{k+1} {info['velocity']:.0f} m/s")
            if not info["true"]:
                lines.append("   apparent only (no reverse shot)")
            elif k:
                dip = sec.dips[k - 1]
                lines.append(f"   {info['pairs']} fwd/rev pair(s)"
                             + (f", top dip {dip:+.1f}°"
                                if np.isfinite(dip) else ""))
        for k, pts in sorted(sec.depth_points.items()):
            lines.append(f" Top of layer {k+1} below shots:")
            lines += [f"   x {x:.1f} m: {z:.2f} m" for x, z in pts]
        return lines

    def _branch_text(self, b, lines):
        p = self.picks[b.shot]
        res, mae, rms = misfit(b, p["rec_x"], p["t"])
        arrow = "→" if b.direction > 0 else "←"
        lines.append(f"Shot {b.shot+1} {arrow} (x {b.x_shot:.1f} m)")
        lines.append(f" {len(res)} picks, MAE {mae*1000:.2f} ms,"
                     f" RMS {rms*1000:.2f} ms")
        for k, lay in enumerate(b.model()):
            th = lay["thickness"]
            if th is None:
                th_txt = ""
            elif np.isfinite(th) and th > 0:
                th_txt = f", h {th:.2f} m"
            else:
                th_txt = ", h ??? (check points)"
            lines.append(f" L{k+1} {lay['velocity']:.0f} m/s{th_txt}")
        return res

# Output ----------------------------------------------------------------------

    def save(self, fname=None):
        """Write the interpretation (text) and the figure (png)."""
        branches = self.shown_branches()
        if not branches:
            QtWidgets.QMessageBox.information(
                self, "Intercept times", "No validated hodochrone to save.")
            return None
        if fname is None:
            default = f"intercept_times_{datetime.now():%Y-%m-%d_%H-%M-%S}" \
                ".txt"
            fname, _ = QtWidgets.QFileDialog.getSaveFileName(
                self, "Save interpretation", os.path.join(os.getcwd(),
                                                          default),
                "Text files (*.txt)")
            if not fname:
                return None
        with open(fname, "w") as fo:
            fo.write(report(branches, self.picks))
        self.fig.savefig(os.path.splitext(fname)[0] + ".png", dpi=150)
        self.message = f"Saved {fname} and the figure (.png)."
        self.update_status()
        return fname
