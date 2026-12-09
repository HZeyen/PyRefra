"""
Intercept-time interpretation of refraction hodochrones (no Qt).

A hodochrone branch belongs to one shot and one direction (+1 towards
increasing x, -1 towards decreasing x). It is the polyline through its
breakpoints, the first of which is anchored at the shot, (x_shot, t0).
Segment k of the polyline is the arrival from the top of layer k
(k = 0: direct wave in the first layer). Slownesses must decrease from one
segment to the next (velocities increase with depth): the polyline is then
concave and its time at any offset is the minimum over the lines of its
segments.

With s_k the slowness of segment k and tau_k its intercept time at the shot,
relative to t0, the thickness of the layers is obtained recursively
(horizontal layers below the shot):

    tau_k = sum_{j<k} 2 h_j sqrt(s_j**2 - s_k**2)

The velocities are the apparent ones along the profile: forward and reverse
branches over the same refractor differ if it dips.
"""

from dataclasses import dataclass, field
from datetime import datetime

import numpy as np


@dataclass
class Branch:
    """One hodochrone: shot number (0-based), shot position, direction."""

    shot: int
    x_shot: float
    direction: int
    t0: float = 0.
    points: list = field(default_factory=list)

    def __post_init__(self):
        if not self.points:
            self.points = [(float(self.x_shot), float(self.t0))]

    @property
    def n_segments(self):
        return len(self.points) - 1

    def offsets(self, x):
        """Distance from the shot, counted along the branch direction."""
        return self.direction * (np.asarray(x, dtype=float) - self.x_shot)

    def slownesses(self, points=None):
        pts = np.array(self.points if points is None else points, dtype=float)
        if len(pts) < 2:
            return np.array([])
        return np.diff(pts[:, 1]) / (self.direction * np.diff(pts[:, 0]))

    def check_point(self, x, t):
        """
        Return None if (x, t) may be added as next breakpoint, else the reason
        why it is refused.
        """
        x_last, t_last = self.points[-1]
        dist = self.direction * (x - x_last)
        if dist <= 0:
            side = "right" if self.direction > 0 else "left"
            return f"points must go to the {side}, away from the shot"
        slow = (t - t_last) / dist
        if slow <= 0:
            return "times must increase away from the shot"
        sl = self.slownesses()
        if len(sl) and slow >= sl[-1]:
            return (f"velocity {1/slow:.0f} m/s is not higher than "
                    f"{1/sl[-1]:.0f} m/s of the layer above")
        return None

    def add_point(self, x, t):
        reason = self.check_point(x, t)
        if reason is None:
            self.points.append((float(x), float(t)))
        return reason

    def remove_point(self):
        if len(self.points) > 1:
            self.points.pop()

    def predict(self, x):
        """Travel times of the branch at positions x (extrapolating ends)."""
        sl = self.slownesses()
        if not len(sl):
            return np.full(np.shape(x), np.nan)
        off = self.offsets(x)
        tau = self.intercepts()
        lines = self.t0 + tau[:, None] + sl[:, None] * np.atleast_1d(off)
        return lines.min(axis=0).reshape(np.shape(x))

    def intercepts(self):
        """Intercept times of the segments at the shot, relative to t0."""
        pts = np.array(self.points, dtype=float)
        sl = self.slownesses()
        off = self.offsets(pts[:-1, 0])
        return pts[:-1, 1] - sl * off - self.t0

    def model(self):
        """
        Layer model below the shot.

        Returns
        -------
        list of dict with keys velocity, slowness, intercept, thickness
        (None for the deepest layer) and top (depth of the top of the layer).
        """
        sl = self.slownesses()
        tau = self.intercepts()
        layers = []
        thick = []
        top = 0.
        for k, s in enumerate(sl):
            layers.append({"velocity": 1. / s, "slowness": s,
                           "intercept": tau[k], "thickness": None,
                           "top": top})
            if k == 0:
                continue
            rest = tau[k] - sum(2 * thick[j] * np.sqrt(sl[j]**2 - s**2)
                                for j in range(k - 1))
            h = rest / (2 * np.sqrt(sl[k - 1]**2 - s**2))
            thick.append(h)
            layers[k - 1]["thickness"] = h
            top += h
            layers[k]["top"] = top
        return layers


def misfit(branch, x_picks, t_picks):
    """
    Residuals (picks - branch) of the picks on the side of the branch.

    Returns (residuals, mean absolute error, root mean square).
    """
    x_picks = np.asarray(x_picks, dtype=float)
    t_picks = np.asarray(t_picks, dtype=float)
    if branch.n_segments < 1:
        return np.array([]), np.nan, np.nan
    use = branch.offsets(x_picks) > 0
    res = t_picks[use] - branch.predict(x_picks[use])
    if not len(res):
        return res, np.nan, np.nan
    return res, np.abs(res).mean(), np.sqrt((res**2).mean())


def combined_misfit(residual_list):
    """MAE, RMS and count of several residual arrays together."""
    res = np.concatenate([r for r in residual_list if len(r)]) \
        if any(len(r) for r in residual_list) else np.array([])
    if not len(res):
        return np.nan, np.nan, 0
    return np.abs(res).mean(), np.sqrt((res**2).mean()), len(res)


def shot_picks(traces, geom, files=None):
    """
    Measured picks grouped by shot point.

    Returns
    -------
    dict: shot number (0-based) -> {"x": shot position, "rec_x": receiver
    positions, "t": pick times, "files": sorted file names}, for the shots
    with at least one pick. Times and positions are sorted by position.
    """
    out = {}
    names = getattr(files, "names", None) or []
    for ntr in range(len(traces.npick)):
        if traces.npick[ntr] <= 0:
            continue
        ns = int(traces.shot[ntr])
        d = out.setdefault(ns, {"x": float(traces.shot_pos[ntr]), "rec_x": [],
                                "t": [], "files": set()})
        d["rec_x"].append(float(traces.receiver_pos[ntr]))
        d["t"].append(float(traces.pick_times[ntr][0]))
        nf = int(traces.file[ntr])
        if nf < len(names):
            d["files"].add(names[nf].replace("\\", "/").split("/")[-1])
    for d in out.values():
        order = np.argsort(d["rec_x"])
        d["rec_x"] = np.array(d["rec_x"])[order]
        d["t"] = np.array(d["t"])[order]
        d["files"] = sorted(d["files"])
    return out


def anchor_time(rec_x, t, x_shot, tol):
    """Pick of the geophone at the shot position (within tol), else 0."""
    if len(rec_x):
        i = int(np.argmin(np.abs(np.asarray(rec_x) - x_shot)))
        if abs(rec_x[i] - x_shot) <= tol:
            return float(t[i])
    return 0.


def directions(rec_x, x_shot, tol):
    """Directions (+1, -1) in which the shot has picks."""
    rec_x = np.asarray(rec_x, dtype=float)
    dirs = []
    if np.any(rec_x > x_shot + tol):
        dirs.append(1)
    if np.any(rec_x < x_shot - tol):
        dirs.append(-1)
    return dirs


def direction_name(direction):
    return "towards +x (right)" if direction > 0 else "towards -x (left)"


def report(branches, picks):
    """Text of the interpretation, as written to file."""
    lines = [f"PyRefra intercept-time interpretation, "
             f"{datetime.now():%Y-%m-%d %H:%M:%S}",
             "Velocities are apparent velocities along the profile; depths "
             "are vertical below the shot (horizontal layers assumed).", ""]
    all_res = []
    for b in sorted(branches, key=lambda b: (b.x_shot, -b.direction)):
        p = picks.get(b.shot)
        res, mae, rms = misfit(b, p["rec_x"], p["t"]) if p else ([], np.nan,
                                                                np.nan)
        all_res.append(np.asarray(res))
        lines.append(f"Shot {b.shot+1} at x = {b.x_shot:.2f} m, "
                     f"{direction_name(b.direction)}, t0 = {b.t0:.4f} s, "
                     f"{len(res)} picks, MAE = {mae*1000:.2f} ms, "
                     f"RMS = {rms*1000:.2f} ms")
        lines.append("  breakpoints (x [m], t [s]): " + ", ".join(
            f"({x:.2f}, {t:.4f})" for x, t in b.points))
        lines.append("  layer  velocity[m/s]  intercept[s]  top[m]  "
                     "thickness[m]")
        for k, lay in enumerate(b.model()):
            th = "-" if lay["thickness"] is None else \
                f"{lay['thickness']:.2f}"
            lines.append(f"  {k+1:5d}  {lay['velocity']:13.0f}  "
                         f"{lay['intercept']:12.4f}  {lay['top']:6.2f}  "
                         f"{th:>12}")
        lines.append("")
    mae, rms, n = combined_misfit(all_res)
    lines.append(f"All branches: {n} picks, MAE = {mae*1000:.2f} ms, "
                 f"RMS = {rms*1000:.2f} ms")
    return "\n".join(lines) + "\n"
