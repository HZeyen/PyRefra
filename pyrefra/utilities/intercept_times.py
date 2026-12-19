"""
Intercept-time interpretation of refraction hodochrones (no Qt).

A hodochrone branch belongs to one shot and one direction (+1 towards
increasing x, -1 towards decreasing x). It is the polyline through its
breakpoints, the first of which is anchored at the shot, (x_shot, t0).
Segment k of the polyline is the arrival from the top of layer k
(k = 0: direct wave in the first layer). Slownesses must decrease from one
segment to the next (velocities increase with depth): the polyline is then
concave and its time at any offset is the minimum over the lines of its
segments. At most MAX_LAYERS layers.

With s_k the slowness of segment k and tau_k its intercept time at the shot,
relative to t0, the thickness of the layers is obtained recursively
(horizontal layers below the shot):

    tau_k = sum_{j<k} 2 h_j sqrt(s_j**2 - s_k**2)

The slownesses of one branch are apparent: over a dipping refractor, the
branch shooting down-dip is slower than the one shooting up-dip. True
velocities come from reciprocal pairs, a branch towards +x of one shot and a
branch towards -x of a shot further right, both seeing the refractor:

    layer 2 (first refractor), dip d, critical angle i:
        sin(i + d) = V1 / v+,  sin(i - d) = V1 / v-,  V2 = V1 / sin(i)
    deeper refractors (usual approximation for small dips):
        V = 2 v+ v- / (v+ + v-)

The depths below every shot are then computed with the true velocities and
the intercept times of its branches, and the interfaces of the section join
the depths below the shots (their slope is the dip).
"""

from dataclasses import dataclass, field
from datetime import datetime

import numpy as np

from ..version import APP_NAME

MAX_LAYERS = 3


@dataclass
class Branch:
    """One hodochrone: shot number (0-based), shot position, direction."""

    shot: int
    x_shot: float
    direction: int
    t0: float = 0.
    points: list = field(default_factory=list)
    max_layers: int = MAX_LAYERS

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

    def velocities(self):
        return 1. / self.slownesses()

    def check_point(self, x, t):
        """
        Return None if (x, t) may be added as next breakpoint, else the reason
        why it is refused.
        """
        if self.n_segments >= self.max_layers:
            return f"at most {self.max_layers} layers"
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

    def check_move(self, i, x, t):
        """
        Return None if breakpoint i may be moved to (x, t), else the reason
        why it is refused. The first point (the shot) cannot be moved.
        """
        if not 0 < i < len(self.points):
            return "the start point at the shot cannot be moved"
        pts = list(self.points)
        pts[i] = (float(x), float(t))
        b = Branch(self.shot, self.x_shot, self.direction, self.t0,
                   [pts[0]], self.max_layers)
        for p in pts[1:]:
            reason = b.add_point(*p)
            if reason is not None:
                return reason
        return None

    def move_point(self, i, x, t):
        reason = self.check_move(i, x, t)
        if reason is None:
            self.points[i] = (float(x), float(t))
        return reason

    def with_point(self, x, t):
        """Copy of the branch with one more breakpoint (not checked)."""
        return Branch(self.shot, self.x_shot, self.direction, self.t0,
                      list(self.points) + [(float(x), float(t))],
                      self.max_layers)

    def truncated(self, n_segments):
        """Copy of the branch with its first n_segments segments."""
        return Branch(self.shot, self.x_shot, self.direction, self.t0,
                      list(self.points[:n_segments + 1]), n_segments)

    def remove_point(self):
        if len(self.points) > 1:
            self.points.pop()

    def _lines(self, x):
        sl = self.slownesses()
        off = np.atleast_1d(self.offsets(x))
        return self.t0 + self.intercepts()[:, None] + sl[:, None] * off

    def predict(self, x):
        """Travel times of the branch at positions x (extrapolating ends)."""
        if not self.n_segments:
            return np.full(np.shape(x), np.nan)
        return self._lines(x).min(axis=0).reshape(np.shape(x))

    def segment_at(self, x):
        """Index of the segment (layer) giving the first arrival at x."""
        return self._lines(x).argmin(axis=0).reshape(np.shape(x))

    def intercepts(self):
        """Intercept times of the segments at the shot, relative to t0."""
        pts = np.array(self.points, dtype=float)
        sl = self.slownesses()
        off = self.offsets(pts[:-1, 0])
        return pts[:-1, 1] - sl * off - self.t0

    def model(self, velocities=None):
        """
        Layer model below the shot, with the apparent velocities of the
        branch or with the given (true) velocities.

        Returns
        -------
        list of dict with keys velocity, slowness, intercept, thickness
        (None for the deepest layer) and top (depth of the top of the layer).
        """
        sl = self.slownesses()
        if velocities is not None:
            sl = 1. / np.asarray(velocities[:len(sl)], dtype=float)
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
            with np.errstate(invalid="ignore", divide="ignore"):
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


# True velocities and section ------------------------------------------------

def reciprocal_pairs(branches, layer):
    """Pairs (branch towards +x, branch towards -x of a shot further right)
    that both see layer `layer` (0-based)."""
    fwd = [b for b in branches if b.direction > 0 and b.n_segments > layer]
    rev = [b for b in branches if b.direction < 0 and b.n_segments > layer]
    return [(f, r) for f in fwd for r in rev if r.x_shot > f.x_shot]


def true_velocities(branches):
    """
    Velocity of every layer from all branches.

    Returns a list (one dict per layer) with keys velocity, apparent (list of
    (branch, apparent velocity)), pairs (number of reciprocal pairs used) and
    true (False if no reciprocal pair: mean of the apparent velocities).
    """
    branches = [b for b in branches if b.n_segments]
    n_lay = max((b.n_segments for b in branches), default=0)
    out = []
    for k in range(n_lay):
        app = [(b, b.velocities()[k]) for b in branches if b.n_segments > k]
        pairs = reciprocal_pairs(branches, k) if k else []
        vals = []
        for f, r in pairs:
            vf, vr = f.velocities()[k], r.velocities()[k]
            v = 2 * vf * vr / (vf + vr)
            if k == 1:
                v1 = out[0]["velocity"]
                if v1 < min(vf, vr):
                    ic = 0.5 * (np.arcsin(v1 / vf) + np.arcsin(v1 / vr))
                    v = v1 / np.sin(ic)
            vals.append(v)
        if k == 0 or not vals:
            v = float(np.mean([a for _, a in app]))
        else:
            v = float(np.mean(vals))
        out.append({"velocity": v, "apparent": app, "pairs": len(vals),
                    "true": bool(k == 0 or vals)})
    # Velocities must increase with depth for the depth calculation
    for k in range(1, len(out)):
        if out[k]["velocity"] <= out[k - 1]["velocity"]:
            out[k]["velocity"] = out[k - 1]["velocity"] * 1.01
    return out


def shot_depths(branches, velocities):
    """
    Interface depths below every shot with the true velocities.

    Returns {interface index k (1 = top of layer 2): [(x shot, depth)]},
    the depths of the branches of one shot being averaged.
    """
    per_shot = {}
    for b in branches:
        if b.n_segments < 2:
            continue
        for k, lay in enumerate(b.model(velocities)[1:], start=1):
            if np.isfinite(lay["top"]) and lay["top"] > 0:
                per_shot.setdefault((k, b.x_shot), []).append(lay["top"])
    out = {}
    for (k, x), z in sorted(per_shot.items()):
        out.setdefault(k, []).append((x, float(np.mean(z))))
    return out


@dataclass
class Section:
    """Layered section: interfaces z_k(x) on a grid x, velocities."""

    x: np.ndarray
    interfaces: list
    velocities: list
    depth_points: dict
    dips: list

    def depth(self, k, x):
        """Depth of interface k (0 = surface) at x."""
        if k == 0:
            return np.zeros(np.shape(x))
        return np.interp(x, self.x, self.interfaces[k - 1])


def build_section(branches, x_min, x_max, n=300):
    """
    Section of all branches: true velocities, interfaces joining the depths
    below the shots (constant beyond the outer shots), dip of every
    interface (degrees, positive when deepening towards +x).
    """
    info = true_velocities(branches)
    vels = [d["velocity"] for d in info]
    pts = shot_depths(branches, vels)
    x = np.linspace(x_min, x_max, n)
    interfaces = []
    dips = []
    above = np.zeros_like(x)
    for k in range(1, len(vels)):
        p = pts.get(k)
        if not p:
            z = above.copy()
            dips.append(np.nan)
        else:
            px, pz = np.array(p).T
            z = np.maximum(np.interp(x, px, pz), above)
            dips.append(float(np.degrees(np.arctan(np.polyfit(px, pz, 1)[0])))
                        if len(px) > 1 else np.nan)
        interfaces.append(z)
        above = z
    return Section(x, interfaces, info, pts, dips)


def ray_path(section, x_shot, x_rec, layer, n=40):
    """
    Ray from the shot to the receiver, refracted along the top of `layer`
    (0: direct wave along the surface), following the interfaces of the
    section with the critical angles of the true velocities.

    Returns (x, z) arrays, or None if the receiver is too close to the shot
    for this refractor.
    """
    if layer == 0:
        return np.array([x_shot, x_rec]), np.zeros(2)
    d = 1. if x_rec > x_shot else -1.
    vels = [v["velocity"] for v in section.velocities]
    vk = vels[layer]

    def leg(x0, direction):
        xs, zs = [x0], [0.]
        x = x0
        for j in range(layer):
            sin = vels[j] / vk
            if sin >= 1:
                return None
            h = section.depth(j + 1, x) - section.depth(j, x)
            x = x + direction * h * sin / np.sqrt(1 - sin**2)
            xs.append(x)
            zs.append(float(section.depth(j + 1, x)))
        return xs, zs

    down = leg(x_shot, d)
    up = leg(x_rec, -d)
    if down is None or up is None or d * (up[0][-1] - down[0][-1]) <= 0:
        return None
    xr = np.linspace(down[0][-1], up[0][-1], n)
    zr = section.depth(layer, xr)
    return (np.r_[down[0], xr, up[0][::-1]],
            np.r_[down[1], zr, up[1][::-1]])


# Picks ----------------------------------------------------------------------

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
    lines = [f"{APP_NAME} intercept-time interpretation, "
             f"{datetime.now():%Y-%m-%d %H:%M:%S}", ""]
    all_res = []
    xs = [x for p in picks.values() for x in p["rec_x"]] + \
        [b.x_shot for b in branches]
    sec = build_section(branches, min(xs), max(xs))
    lines.append("Layers (true velocities from forward / reverse pairs; dip "
                 "positive when deepening towards +x)")
    for k, info in enumerate(sec.velocities):
        how = f"{info['pairs']} reciprocal pair(s)" if k else \
            "mean of the direct waves"
        if not info["true"]:
            how = "no reciprocal pair: mean of apparent velocities"
        dip = "" if k == 0 or not np.isfinite(sec.dips[k - 1]) else \
            f", dip of its top {sec.dips[k - 1]:.1f} deg"
        lines.append(f"  V{k+1} = {info['velocity']:.0f} m/s ({how}){dip}")
    lines.append("  Depths of the interfaces below the shots [m]:")
    for k, pts in sorted(sec.depth_points.items()):
        lines.append(f"    top of layer {k+1}: " + ", ".join(
            f"x {x:.2f}: {z:.2f}" for x, z in pts))
    lines.append("")
    lines.append("Hodochrones (apparent velocities; thicknesses with "
                 "horizontal layers)")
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
