"""
Plus-minus method (Hagedoorn, 1959) for two layers (no Qt).

Shots of one interpretation:
    A   end shot shooting towards +x (mandatory)
    B   end shot further right shooting towards -x (mandatory)
    A'  offset shot left of A (optional), B' offset shot right of B
        (optional): refracted times at the geophones near A (B), where the
        first arrival of A (B) is the direct wave
    C   centre shot (optional): only to check V1

A and B have a two-segment hodochrone (direct wave, refraction), drawn as in
the intercept-time window: its breakpoint is the crossover point, beyond
which its picks are refracted.

For every geophone G strictly between A and B:

    plus term   T+ = t_AG + t_BG - T_AB
    minus term  T- = t_AG - t_BG - T_AB

T_AB is the reciprocal time (A to B, = B to A). The minus terms vary with
x as 2 x / V2 (+ constant), whatever the shape of the refractor: a straight
line fit gives V2 (V2 / cos(dip) exactly). The depth of the refractor below
G (perpendicular to it) is

    h = T+ V1 V2 / (2 sqrt(V2**2 - V1**2))

V1 is the mean velocity of the direct waves of A and B.

Refracted time of A at G (same for B), in order of preference:
    measured    pick of A at G, G beyond the crossover point of A
    phantom     pick of A' at G minus delta, if the arrival of A' at G is
                refracted (offset from A' beyond the crossover distance of
                A). delta = median of t_A' - t_A over the geophones where
                both are refracted (refracted curves of A and A' parallel).
    line        refracted line of A extended (as in Sardine)
The last two only with the option `complete`.
"""

from dataclasses import dataclass, field

import numpy as np

from ..version import APP_NAME

from .intercept_times import Section

SOURCES = ("measured", "phantom", "line")


@dataclass
class Geophone:
    """Plus-minus values at one geophone."""

    x: float
    t_a: float
    t_b: float
    source_a: str = None       # one of SOURCES, None if no time
    source_b: str = None
    plus: float = np.nan
    minus: float = np.nan
    depth: float = np.nan

    @property
    def measured_a(self):
        return self.source_a == "measured"

    @property
    def measured_b(self):
        return self.source_b == "measured"

    @property
    def measured(self):
        return self.measured_a and self.measured_b

    @property
    def source(self):
        """Least reliable source of both times: measured, phantom, line."""
        rank = [SOURCES.index(s) for s in (self.source_a, self.source_b)
                if s in SOURCES]
        return SOURCES[max(rank)] if rank else None


@dataclass
class OffsetShot:
    """Offset shot A' (or B') and its shift to the end shot."""

    role: str
    shot: int
    x: float
    x_refracted: float         # its arrivals are refracted beyond this x
    delta: float = np.nan      # t_offset - t_end where both are refracted
    scatter: float = np.nan
    n_overlap: int = 0
    used: list = field(default_factory=list)   # x of the phantom times

    @property
    def usable(self):
        return np.isfinite(self.delta)


@dataclass
class PlusMinusResult:
    branch_a: object
    branch_b: object
    t_ab: float
    t_ab_picks: tuple          # (t A->B, t B->A) picks, nan if missing
    v1: float
    v2: float
    v2_from_fit: bool
    fit_points: int
    fit_rms: float
    fit_line: tuple            # (slope, intercept) of T- (s/m, s)
    geophones: list
    offsets: dict = field(default_factory=dict)   # "A'", "B'": OffsetShot
    centre: dict = None        # V1 check with the centre shot

    @property
    def valid(self):
        return [g for g in self.geophones if np.isfinite(g.depth)]

    def critical_angle(self):
        return np.arcsin(self.v1 / self.v2) if self.v2 > self.v1 else np.nan

    def section(self, x_min, x_max, n=300):
        """Two-layer Section (for drawing and rays): refractor through the
        depths below the geophones, constant beyond them."""
        val = self.valid
        x = np.linspace(x_min, x_max, n)
        if val:
            gx = np.array([g.x for g in val])
            gz = np.array([g.depth for g in val])
            z = np.interp(x, gx, gz)
            dip = float(np.degrees(np.arctan(np.polyfit(gx, gz, 1)[0]))) \
                if len(gx) > 1 else np.nan
            pts = {1: list(zip(gx, gz))}
        else:
            z = np.zeros_like(x)
            dip = np.nan
            pts = {}
        vels = [{"velocity": self.v1, "apparent": [], "pairs": 0,
                 "true": True},
                {"velocity": self.v2, "apparent": [], "pairs": 1,
                 "true": self.v2_from_fit}]
        return Section(x, [z], vels, pts, [dip])


def _pick_at(picks, x, tol):
    if picks is None or not len(picks["rec_x"]):
        return np.nan
    i = int(np.argmin(np.abs(picks["rec_x"] - x)))
    return float(picks["t"][i]) if abs(picks["rec_x"][i] - x) <= tol \
        else np.nan


def _is_refracted(branch, x):
    return branch.offsets(np.array([x]))[0] > 0 and \
        int(branch.segment_at(np.array([x]))[0]) >= 1


def _line_time(branch, x):
    """Refracted line of a branch (segment 2) at x."""
    off = branch.offsets(np.array([x]))[0]
    return float(branch.t0 + branch.intercepts()[1]
                 + branch.slownesses()[1] * off)


def crossover_distance(branch):
    """Offset of the first breakpoint (direct wave -> refraction)."""
    return float(branch.offsets(np.array([branch.points[1][0]]))[0])


def offset_shift(role, branch, picks, off_picks, off_shot, tol):
    """
    Offset shot of an end shot: where its arrivals are refracted (offset
    beyond the crossover distance of the end shot) and the time shift delta
    to the end shot over the geophones where both are refracted.
    """
    d = branch.direction
    x_ref = off_picks["x"] + d * crossover_distance(branch)
    info = OffsetShot(role, off_shot, off_picks["x"], x_ref)
    diffs = []
    for x, t in zip(off_picks["rec_x"], off_picks["t"]):
        if d * (x - x_ref) < 0 or not _is_refracted(branch, x):
            continue
        t_end = _pick_at(picks, x, tol)
        if np.isfinite(t_end):
            diffs.append(t - t_end)
    info.n_overlap = len(diffs)
    if len(diffs) >= 2:
        info.delta = float(np.median(diffs))
        info.scatter = float(np.std(diffs))
    return info


def refracted_time(branch, x, picks, tol, complete, offset=None,
                   off_picks=None):
    """Refracted time of an end shot at geophone x: (time, source)."""
    t = _pick_at(picks, x, tol)
    if np.isfinite(t) and _is_refracted(branch, x):
        return t, "measured"
    if not complete:
        return np.nan, None
    if offset is not None and offset.usable and \
            branch.direction * (x - offset.x_refracted) >= 0:
        t_off = _pick_at(off_picks, x, tol)
        if np.isfinite(t_off):
            offset.used.append(float(x))
            return t_off - offset.delta, "phantom"
    return _line_time(branch, x), "line"


def reciprocal_time(branch_a, branch_b, picks_a, picks_b, tol):
    """
    Reciprocal time T_AB: mean of the picks of A at B and of B at A when
    they exist, else of the refracted lines extended to the other shot.

    Returns (T_AB, (pick A->B, pick B->A)).
    """
    t_ab = _pick_at(picks_a, branch_b.x_shot, tol)
    t_ba = _pick_at(picks_b, branch_a.x_shot, tol)
    measured = [v for v in (t_ab, t_ba) if np.isfinite(v)]
    if measured:
        return float(np.mean(measured)), (t_ab, t_ba)
    return 0.5 * (_line_time(branch_a, branch_b.x_shot)
                  + _line_time(branch_b, branch_a.x_shot)), (t_ab, t_ba)


def centre_check(picks_c, x_max_direct, tol):
    """
    Direct-wave velocities of the centre shot on both sides, from its picks
    closer than x_max_direct (line through the shot time). For checking V1.
    """
    x0 = picks_c["x"]
    i = int(np.argmin(np.abs(picks_c["rec_x"] - x0)))
    t0 = float(picks_c["t"][i]) if abs(picks_c["rec_x"][i] - x0) <= tol \
        else 0.
    out = {}
    for side, name in ((1, "right"), (-1, "left")):
        off = side * (picks_c["rec_x"] - x0)
        use = (off > tol) & (off <= x_max_direct)
        if use.sum() >= 2:
            o, t = off[use], picks_c["t"][use] - t0
            slope = float(np.sum(o * t) / np.sum(o * o))
            out[name] = 1. / slope if slope > 0 else np.nan
        else:
            out[name] = np.nan
    return out


def plus_minus(branch_a, branch_b, picks_a, picks_b, tol=0.01,
               complete=False, offset_a=None, offset_b=None, centre=None):
    """
    Plus-minus interpretation of a reciprocal pair.

    branch_a, branch_b: two-segment Branch of A (towards +x) and of B
    (towards -x, x_B > x_A); picks_*: dicts with "x" (shot), "rec_x", "t";
    offset_a, offset_b: (shot number, picks) of A', B' or None; centre:
    (shot number, picks) or None. complete: phantom / line times where the
    refracted pick of A or B is missing.
    """
    if branch_a.n_segments < 2 or branch_b.n_segments < 2:
        raise ValueError("both hodochrones need 2 segments")
    branch_a = branch_a.truncated(2)
    branch_b = branch_b.truncated(2)
    xa, xb = branch_a.x_shot, branch_b.x_shot
    offsets = {}
    for role, br, pk, off in (("A'", branch_a, picks_a, offset_a),
                              ("B'", branch_b, picks_b, offset_b)):
        if off is not None:
            offsets[role] = offset_shift(role, br, pk, off[1], off[0], tol)
    t_ab, t_picks = reciprocal_time(branch_a, branch_b, picks_a, picks_b,
                                    tol)
    v1 = float(np.mean([branch_a.velocities()[0],
                        branch_b.velocities()[0]]))
    xs = np.unique(np.r_[picks_a["rec_x"], picks_b["rec_x"]])
    xs = xs[(xs > xa + tol) & (xs < xb - tol)]
    geos = []
    for x in xs:
        ta, sa = refracted_time(branch_a, x, picks_a, tol, complete,
                                offsets.get("A'"),
                                offset_a[1] if offset_a else None)
        tb, sb = refracted_time(branch_b, x, picks_b, tol, complete,
                                offsets.get("B'"),
                                offset_b[1] if offset_b else None)
        g = Geophone(float(x), ta, tb, sa, sb)
        if np.isfinite(ta) and np.isfinite(tb):
            g.plus = ta + tb - t_ab
            g.minus = ta - tb - t_ab
        geos.append(g)
    # True velocity from the minus terms (measured ones if enough)
    use = [g for g in geos if np.isfinite(g.minus)]
    meas = [g for g in use if g.measured]
    fit_set = meas if len(meas) >= 3 else use
    v2, from_fit, rms, line = np.nan, False, np.nan, (np.nan, np.nan)
    if len(fit_set) >= 2:
        gx = np.array([g.x for g in fit_set])
        gm = np.array([g.minus for g in fit_set])
        slope, icpt = np.polyfit(gx, gm, 1)
        line = (float(slope), float(icpt))
        rms = float(np.sqrt(np.mean((gm - (slope * gx + icpt))**2)))
        if slope > 0 and 2 / slope > v1:
            v2, from_fit = 2. / slope, True
    if not from_fit:
        va, vb = branch_a.velocities()[1], branch_b.velocities()[1]
        v2 = 2 * va * vb / (va + vb)
    if v2 > v1:
        fac = v1 * v2 / (2 * np.sqrt(v2**2 - v1**2))
        for g in geos:
            if np.isfinite(g.plus):
                g.depth = g.plus * fac
    cen = None
    if centre is not None:
        x_dir = min(crossover_distance(branch_a),
                    crossover_distance(branch_b))
        cen = {"shot": centre[0], "x": centre[1]["x"],
               **centre_check(centre[1], x_dir, tol)}
    return PlusMinusResult(branch_a, branch_b, t_ab, t_picks, v1, v2,
                           from_fit, len(fit_set), rms, line, geos, offsets,
                           cen)


def report(res):
    """Text of a plus-minus interpretation, as written to file."""
    a, b = res.branch_a, res.branch_b
    lines = [f"{APP_NAME} plus-minus interpretation (two layers)", "",
             f"Shot A: {a.shot+1} at x = {a.x_shot:.2f} m (towards +x)",
             f"Shot B: {b.shot+1} at x = {b.x_shot:.2f} m (towards -x)"]
    for role in ("A'", "B'"):
        o = res.offsets.get(role)
        if o is None:
            lines.append(f"Offset shot {role}: none")
        elif o.usable:
            lines.append(f"Offset shot {role}: {o.shot+1} at x = {o.x:.2f} m,"
                         f" refracted beyond x = {o.x_refracted:.2f} m, "
                         f"delta = {o.delta*1000:.2f} ms (scatter "
                         f"{o.scatter*1000:.2f} ms, {o.n_overlap} geophones)"
                         f", phantom times at {len(o.used)} geophones")
        else:
            lines.append(f"Offset shot {role}: {o.shot+1} at x = {o.x:.2f} m"
                         ": not usable (fewer than 2 geophones refracted "
                         "for both shots)")
    if res.centre:
        c = res.centre
        lines.append(f"Centre shot: {c['shot']+1} at x = {c['x']:.2f} m, "
                     f"direct waves: {c['left']:.0f} m/s (left), "
                     f"{c['right']:.0f} m/s (right)")
    lines += [f"Reciprocal time T_AB = {res.t_ab*1000:.2f} ms (picks A->B: "
              f"{res.t_ab_picks[0]*1000:.2f} ms, B->A: "
              f"{res.t_ab_picks[1]*1000:.2f} ms; nan = missing)",
              f"V1 = {res.v1:.0f} m/s (direct waves of A and B)",
              f"V2 = {res.v2:.0f} m/s ("
              + (f"minus-term fit, {res.fit_points} geophones, RMS "
                 f"{res.fit_rms*1000:.2f} ms" if res.v2_from_fit else
                 "harmonic mean of the apparent velocities: no fit") + ")",
              "",
              "x[m]  t_AG[s]  t_BG[s]  T+[s]  T-[s]  depth[m]  source A  "
              "source B"]
    for g in res.geophones:
        lines.append(f"{g.x:7.2f} {g.t_a:8.4f} {g.t_b:8.4f} {g.plus:8.4f} "
                     f"{g.minus:8.4f} {g.depth:7.2f}  {g.source_a or '-':8}"
                     f"  {g.source_b or '-'}")
    return "\n".join(lines) + "\n"
