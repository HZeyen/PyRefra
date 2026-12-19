"""
Plus-minus method (Hagedoorn, 1959) for two or three layers (no Qt).

Shots of one interpretation:
    A   end shot shooting towards +x (mandatory)
    B   end shot further right shooting towards -x (mandatory)
    A'  offset shot left of A (optional), B' offset shot right of B
        (optional): refracted times at the geophones near A (B), where the
        first arrival of A (B) comes from a shallower layer
    C   centre shot (optional): only to check V1

A and B have a hodochrone of n segments (n = 2 or 3 layers: direct wave,
then one refraction per interface), drawn as in the intercept-time window.
Segment k (k >= 1) is the head wave of interface k (top of layer k+1).

For interface k and every geophone G strictly between A and B where A and B
both have a time on segment k:

    plus term   T+ = t_AG + t_BG - T_AB
    minus term  T- = t_AG - t_BG - T_AB

T_AB is the reciprocal time of interface k (A to B, = B to A): the picks of
A at B and of B at A if they are on segment k, else the segments k extended
to the other shot. The minus terms vary with x as 2 x / V(k+1) (+ constant):
a straight line fit gives the velocity below the interface. The plus term
is twice the delay time of G:

    T+ / 2 = sum_{j <= k} h_j sqrt(1/V_j**2 - 1/V_(k+1)**2)

Interface 1:  h1 = T+ V1 V2 / (2 sqrt(V2**2 - V1**2))
Interface 2:  h2 = (T+/2 - h1 sqrt(1/V1**2 - 1/V3**2))
                   / sqrt(1/V2**2 - 1/V3**2)
with h1 below G from interface 1 (layer stripping). Where interface 1 has no
depth, h1 is interpolated between its depths and the intercept-time depths
below A and B, and flagged "interpolated". With A and B only, interface 1
and interface 2 are rarely both reciprocally covered at the same geophones:
interface 1 is seen from both sides near the middle of short spreads,
interface 2 in the middle of long ones.

Refracted time of A at G on segment k (same for B), in order of preference:
    measured    pick of A at G, first arrival on segment k
    phantom     pick of A' at G minus delta, if the arrival of A' at G is on
                segment k. delta = median of t_A' - t_A over the geophones
                where both are on segment k (parallel curves).
    line        segment k of A extended (as in Sardine)
The last two only with the option `complete`.

V1 is the mean velocity of the direct waves of A and B.
"""

from dataclasses import dataclass, field

import numpy as np

from ..version import APP_NAME

from .intercept_times import Section

SOURCES = ("measured", "phantom", "line")
# Where the depth of interface 1 below a geophone of interface 2 comes from
ABOVE_SOURCES = ("plus-minus", "interpolated")


@dataclass
class Geophone:
    """Plus-minus values at one geophone, for one interface."""

    x: float
    t_a: float
    t_b: float
    source_a: str = None       # one of SOURCES, None if no time
    source_b: str = None
    plus: float = np.nan
    minus: float = np.nan
    depth: float = np.nan      # of the interface
    thickness: float = np.nan  # of the layer just above the interface
    above: str = None          # interface 2: source of h1 (ABOVE_SOURCES)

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
    x_refracted: float         # its arrivals are on the segment beyond this x
    delta: float = np.nan      # t_offset - t_end where both are on it
    scatter: float = np.nan
    n_overlap: int = 0
    used: list = field(default_factory=list)   # x of the phantom times

    @property
    def usable(self):
        return np.isfinite(self.delta)


@dataclass
class Interface:
    """Plus-minus interpretation of one interface (k = 1: top of layer 2)."""

    k: int
    t_ab: float
    t_ab_picks: tuple          # (t A->B, t B->A) picks on segment k, or nan
    velocity: float            # of the layer below the interface
    from_fit: bool
    fit_points: int
    fit_rms: float
    fit_line: tuple            # (slope, intercept) of T- (s/m, s)
    geophones: list
    offsets: dict = field(default_factory=dict)   # "A'", "B'": OffsetShot
    # x ranges (x0, x1) or None: "A", "B" where the hodochrone of A (B) is
    # on segment k, "both" where both are (reciprocal coverage)
    coverage: dict = field(default_factory=dict)

    @property
    def valid(self):
        return [g for g in self.geophones if np.isfinite(g.depth)]

    @property
    def extent(self):
        """(x min, x max) of the geophones with a depth, None if none."""
        val = self.valid
        if not val:
            return None
        return min(g.x for g in val), max(g.x for g in val)

    @property
    def n_measured(self):
        return sum(g.measured for g in self.valid)


@dataclass
class PlusMinusResult:
    branch_a: object
    branch_b: object
    velocities: list           # V1, V2 (, V3)
    interfaces: list           # Interface 1 (, 2)
    centre: dict = None        # V1 check with the centre shot
    h1_anchors: list = field(default_factory=list)  # (x, h1) intercept times

    @property
    def n_layers(self):
        return len(self.velocities)

    # interface 1 (the two-layer interpretation) ------------------------------
    @property
    def first(self):
        return self.interfaces[0]

    @property
    def t_ab(self):
        return self.first.t_ab

    @property
    def t_ab_picks(self):
        return self.first.t_ab_picks

    @property
    def v1(self):
        return self.velocities[0]

    @property
    def v2(self):
        return self.velocities[1]

    @property
    def v2_from_fit(self):
        return self.first.from_fit

    @property
    def fit_points(self):
        return self.first.fit_points

    @property
    def fit_rms(self):
        return self.first.fit_rms

    @property
    def fit_line(self):
        return self.first.fit_line

    @property
    def geophones(self):
        return self.first.geophones

    @property
    def offsets(self):
        return self.first.offsets

    @property
    def valid(self):
        """Geophones with a depth of interface 1."""
        return self.first.valid

    @property
    def any_valid(self):
        return any(i.valid for i in self.interfaces)

    def critical_angle(self, k=1):
        """Critical angle of interface k, in the layer just above it:
        arcsin(V_k / V_(k+1))."""
        v_up, v_down = self.velocities[k - 1], self.velocities[k]
        return np.arcsin(v_up / v_down) if v_down > v_up else np.nan

    def section(self, x_min, x_max, n=300):
        """Layered Section (for drawing and rays): every interface through
        its depths below the geophones, constant beyond them; interface 1
        without depths: interpolated as for the layer stripping."""
        x = np.linspace(x_min, x_max, n)
        interfaces, dips, pts = [], [], {}
        above = np.zeros_like(x)
        for itf in self.interfaces:
            val = itf.valid
            if val:
                gx = np.array([g.x for g in val])
                gz = np.array([g.depth for g in val])
                z = np.interp(x, gx, gz)
                dip = float(np.degrees(np.arctan(np.polyfit(gx, gz, 1)[0]))) \
                    if len(gx) > 1 else np.nan
                pts[itf.k] = list(zip(gx, gz))
            elif itf.k == 1 and self.h1_anchors:
                ax, az = np.array(self.h1_anchors).T
                z = np.interp(x, ax, az)
                dip = np.nan
            else:
                z = above.copy()
                dip = np.nan
            z = np.maximum(z, above)
            interfaces.append(z)
            dips.append(dip)
            above = z
        vels = [{"velocity": self.velocities[0], "apparent": [], "pairs": 0,
                 "true": True}]
        for itf in self.interfaces:
            vels.append({"velocity": itf.velocity, "apparent": [],
                         "pairs": 1, "true": itf.from_fit})
        return Section(x, interfaces, vels, pts, dips)


def _pick_at(picks, x, tol):
    if picks is None or not len(picks["rec_x"]):
        return np.nan
    i = int(np.argmin(np.abs(picks["rec_x"] - x)))
    return float(picks["t"][i]) if abs(picks["rec_x"][i] - x) <= tol \
        else np.nan


def _on_segment(branch, x, k, shift=0.):
    """First arrival of the branch at x on segment k; shift: position of
    another shot (offset shot) minus the shot of the branch, which then
    has the same hodochrone shape."""
    xx = np.array([x - shift])
    return branch.offsets(xx)[0] > 0 and int(branch.segment_at(xx)[0]) == k


def _line_time(branch, x, k=1):
    """Segment k of a branch extended to x."""
    off = branch.offsets(np.array([x]))[0]
    return float(branch.t0 + branch.intercepts()[k]
                 + branch.slownesses()[k] * off)


def crossover_distance(branch, k=1):
    """Offset where segment k starts (k = 1: direct wave -> refraction)."""
    return float(branch.offsets(np.array([branch.points[k][0]]))[0])


def segment_range(branch, k, x_lo, x_hi):
    """x range (x0, x1) where the first arrival of the branch is on
    segment k, within [x_lo, x_hi]; None if empty."""
    pts = branch.points
    start = pts[k][0]
    end = pts[k + 1][0] if k + 1 < branch.n_segments else \
        branch.x_shot + branch.direction * np.inf
    lo, hi = sorted((start, end))
    lo, hi = max(lo, x_lo), min(hi, x_hi)
    return (float(lo), float(hi)) if hi > lo else None


def _overlap(r1, r2):
    if r1 is None or r2 is None:
        return None
    lo, hi = max(r1[0], r2[0]), min(r1[1], r2[1])
    return (lo, hi) if hi > lo else None


def offset_shift(role, branch, picks, off_picks, off_shot, tol, k=1):
    """
    Offset shot of an end shot for segment k: where its arrivals are on
    segment k (same hodochrone shape as the end shot) and the time shift
    delta to the end shot over the geophones where both are on it.
    """
    d = branch.direction
    shift = off_picks["x"] - branch.x_shot
    x_ref = off_picks["x"] + d * crossover_distance(branch, k)
    info = OffsetShot(role, off_shot, off_picks["x"], x_ref)
    diffs = []
    for x, t in zip(off_picks["rec_x"], off_picks["t"]):
        if not _on_segment(branch, x, k, shift) or \
                not _on_segment(branch, x, k):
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
                   off_picks=None, k=1):
    """Time of an end shot at geophone x on segment k: (time, source)."""
    t = _pick_at(picks, x, tol)
    if np.isfinite(t) and _on_segment(branch, x, k):
        return t, "measured"
    if not complete:
        return np.nan, None
    if offset is not None and offset.usable and \
            _on_segment(branch, x, k, offset.x - branch.x_shot):
        t_off = _pick_at(off_picks, x, tol)
        if np.isfinite(t_off):
            offset.used.append(float(x))
            return t_off - offset.delta, "phantom"
    return _line_time(branch, x, k), "line"


def reciprocal_time(branch_a, branch_b, picks_a, picks_b, tol, k=1):
    """
    Reciprocal time T_AB of interface k: mean of the picks of A at B and of
    B at A when they exist and are on segment k, else of the segments k
    extended to the other shot.

    Returns (T_AB, (pick A->B, pick B->A)), the picks nan if not used.
    """
    xa, xb = branch_a.x_shot, branch_b.x_shot
    t_ab = _pick_at(picks_a, xb, tol) if _on_segment(branch_a, xb, k) \
        else np.nan
    t_ba = _pick_at(picks_b, xa, tol) if _on_segment(branch_b, xa, k) \
        else np.nan
    measured = [v for v in (t_ab, t_ba) if np.isfinite(v)]
    if measured:
        return float(np.mean(measured)), (t_ab, t_ba)
    return 0.5 * (_line_time(branch_a, xb, k)
                  + _line_time(branch_b, xa, k)), (t_ab, t_ba)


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


def _terms(k, branch_a, branch_b, picks_a, picks_b, xs, tol, complete,
           offset_a, offset_b, v_above):
    """Plus and minus terms of interface k and the velocity below it."""
    offsets = {}
    for role, br, pk, off in (("A'", branch_a, picks_a, offset_a),
                              ("B'", branch_b, picks_b, offset_b)):
        if off is not None:
            offsets[role] = offset_shift(role, br, pk, off[1], off[0], tol, k)
    t_ab, t_picks = reciprocal_time(branch_a, branch_b, picks_a, picks_b,
                                    tol, k)
    geos = []
    for x in xs:
        ta, sa = refracted_time(branch_a, x, picks_a, tol, complete,
                                offsets.get("A'"),
                                offset_a[1] if offset_a else None, k)
        tb, sb = refracted_time(branch_b, x, picks_b, tol, complete,
                                offsets.get("B'"),
                                offset_b[1] if offset_b else None, k)
        g = Geophone(float(x), ta, tb, sa, sb)
        if np.isfinite(ta) and np.isfinite(tb):
            g.plus = ta + tb - t_ab
            g.minus = ta - tb - t_ab
        geos.append(g)
    # True velocity from the minus terms (measured ones if enough)
    use = [g for g in geos if np.isfinite(g.minus)]
    meas = [g for g in use if g.measured]
    fit_set = meas if len(meas) >= 3 else use
    v, from_fit, rms, line = np.nan, False, np.nan, (np.nan, np.nan)
    if len(fit_set) >= 2:
        gx = np.array([g.x for g in fit_set])
        gm = np.array([g.minus for g in fit_set])
        slope, icpt = np.polyfit(gx, gm, 1)
        line = (float(slope), float(icpt))
        rms = float(np.sqrt(np.mean((gm - (slope * gx + icpt))**2)))
        if slope > 0 and 2 / slope > v_above:
            v, from_fit = 2. / slope, True
    if not from_fit:
        va, vb = branch_a.velocities()[k], branch_b.velocities()[k]
        v = 2 * va * vb / (va + vb)
    xa, xb = branch_a.x_shot, branch_b.x_shot
    cov = {"A": segment_range(branch_a, k, xa, xb),
           "B": segment_range(branch_b, k, xa, xb)}
    cov["both"] = _overlap(cov["A"], cov["B"])
    return Interface(k, t_ab, t_picks, float(v), from_fit, len(fit_set), rms,
                     line, geos, offsets, cov)


def _h1_anchors(branch_a, branch_b, velocities):
    """Depth of interface 1 below A and B from their intercept times (true
    velocities): ends of the interpolation of h1."""
    out = []
    for b in (branch_a, branch_b):
        top = b.model(velocities)[1]["top"]
        if np.isfinite(top) and top > 0:
            out.append((float(b.x_shot), float(top)))
    return sorted(out)


def plus_minus(branch_a, branch_b, picks_a, picks_b, tol=0.01,
               complete=False, offset_a=None, offset_b=None, centre=None,
               n_layers=2):
    """
    Plus-minus interpretation of a reciprocal pair.

    branch_a, branch_b: Branch of A (towards +x) and of B (towards -x,
    x_B > x_A) with at least n_layers segments; picks_*: dicts with "x"
    (shot), "rec_x", "t"; offset_a, offset_b: (shot number, picks) of A',
    B' or None; centre: (shot number, picks) or None. complete: phantom /
    line times where the refracted pick of A or B is missing. n_layers: 2 or
    3.
    """
    if n_layers not in (2, 3):
        raise ValueError("2 or 3 layers")
    if branch_a.n_segments < n_layers or branch_b.n_segments < n_layers:
        raise ValueError(f"both hodochrones need {n_layers} segments")
    branch_a = branch_a.truncated(n_layers)
    branch_b = branch_b.truncated(n_layers)
    xa, xb = branch_a.x_shot, branch_b.x_shot
    xs = np.unique(np.r_[picks_a["rec_x"], picks_b["rec_x"]])
    xs = xs[(xs > xa + tol) & (xs < xb - tol)]
    vels = [float(np.mean([branch_a.velocities()[0],
                           branch_b.velocities()[0]]))]
    interfaces = []
    for k in range(1, n_layers):
        itf = _terms(k, branch_a, branch_b, picks_a, picks_b, xs, tol,
                     complete, offset_a, offset_b, vels[-1])
        interfaces.append(itf)
        vels.append(itf.velocity)
    # Depths. Interface 1
    v1, v2 = vels[0], vels[1]
    if v2 > v1:
        fac = v1 * v2 / (2 * np.sqrt(v2**2 - v1**2))
        for g in interfaces[0].geophones:
            if np.isfinite(g.plus):
                g.depth = g.thickness = g.plus * fac
    anchors = []
    # Interface 2: layer stripping with h1 below the geophone
    if n_layers == 3:
        v3 = vels[2]
        anchors = _h1_anchors(branch_a, branch_b, vels)
        known = {g.x: g.depth for g in interfaces[0].valid}
        pts = sorted({**dict(anchors), **known}.items())
        if v3 > v2 > v1 and pts:
            px, pz = np.array(pts).T
            q13 = np.sqrt(1 / v1**2 - 1 / v3**2)
            q23 = np.sqrt(1 / v2**2 - 1 / v3**2)
            for g in interfaces[1].geophones:
                if not np.isfinite(g.plus):
                    continue
                if g.x in known:
                    h1, g.above = known[g.x], "plus-minus"
                else:
                    h1 = float(np.interp(g.x, px, pz))
                    g.above = "interpolated"
                h2 = (0.5 * g.plus - h1 * q13) / q23
                if h2 >= 0:
                    g.thickness = h2
                    g.depth = h1 + h2
    cen = None
    if centre is not None:
        x_dir = min(crossover_distance(branch_a),
                    crossover_distance(branch_b))
        cen = {"shot": centre[0], "x": centre[1]["x"],
               **centre_check(centre[1], x_dir, tol)}
    return PlusMinusResult(branch_a, branch_b, vels, interfaces, cen,
                           anchors)


def coverage_text(itf):
    """Lines saying where interface itf is covered from A, B, both."""
    def rng(r):
        return "none" if r is None else f"x {r[0]:.1f} to {r[1]:.1f} m"
    cov = itf.coverage
    lines = [f"refracted from A: {rng(cov.get('A'))}",
             f"refracted from B: {rng(cov.get('B'))}",
             f"from both (reciprocal): {rng(cov.get('both'))}"]
    ext = itf.extent
    lines.append(f"depths computed: {rng(ext)}, {len(itf.valid)} geophones "
                 f"({itf.n_measured} with both times measured)")
    return lines


def report(res):
    """Text of a plus-minus interpretation, as written to file."""
    a, b = res.branch_a, res.branch_b
    names = {2: "two", 3: "three"}
    lines = [f"{APP_NAME} plus-minus interpretation "
             f"({names[res.n_layers]} layers)", "",
             f"Shot A: {a.shot+1} at x = {a.x_shot:.2f} m (towards +x)",
             f"Shot B: {b.shot+1} at x = {b.x_shot:.2f} m (towards -x)"]
    if res.centre:
        c = res.centre
        lines.append(f"Centre shot: {c['shot']+1} at x = {c['x']:.2f} m, "
                     f"direct waves: {c['left']:.0f} m/s (left), "
                     f"{c['right']:.0f} m/s (right)")
    lines.append(f"V1 = {res.v1:.0f} m/s (direct waves of A and B)")
    for itf in res.interfaces:
        k = itf.k
        lines += ["", f"Interface {k} (top of layer {k+1})"]
        for role in ("A'", "B'"):
            o = itf.offsets.get(role)
            if o is None:
                lines.append(f"Offset shot {role}: none")
            elif o.usable:
                lines.append(
                    f"Offset shot {role}: {o.shot+1} at x = {o.x:.2f} m, "
                    f"on segment {k} beyond x = {o.x_refracted:.2f} m, "
                    f"delta = {o.delta*1000:.2f} ms (scatter "
                    f"{o.scatter*1000:.2f} ms, {o.n_overlap} geophones)"
                    f", phantom times at {len(o.used)} geophones")
            else:
                lines.append(f"Offset shot {role}: {o.shot+1} at x = "
                             f"{o.x:.2f} m: not usable (fewer than 2 "
                             "geophones on this segment for both shots)")
        lines += ["Coverage: " + line for line in coverage_text(itf)]
        lines += [f"Reciprocal time T_AB = {itf.t_ab*1000:.2f} ms (picks "
                  f"A->B: {itf.t_ab_picks[0]*1000:.2f} ms, B->A: "
                  f"{itf.t_ab_picks[1]*1000:.2f} ms; nan = not used: "
                  "segments extended)",
                  f"V{k+1} = {itf.velocity:.0f} m/s ("
                  + (f"minus-term fit, {itf.fit_points} geophones, RMS "
                     f"{itf.fit_rms*1000:.2f} ms" if itf.from_fit else
                     "harmonic mean of the apparent velocities: no fit")
                  + ")"]
        if k == 2:
            lines.append("h1 below the geophones: depth of interface 1 "
                         "(plus-minus) where computed, else interpolated "
                         "between those depths and the intercept-time depths "
                         "below A and B: " + ", ".join(
                             f"x {x:.2f}: {z:.2f} m"
                             for x, z in res.h1_anchors))
        head = "x[m]  t_AG[s]  t_BG[s]  T+[s]  T-[s]  depth[m]  source A  " \
            "source B"
        if k == 2:
            head += "  thickness[m]  h1"
        lines.append(head)
        for g in itf.geophones:
            line = (f"{g.x:7.2f} {g.t_a:8.4f} {g.t_b:8.4f} {g.plus:8.4f} "
                    f"{g.minus:8.4f} {g.depth:7.2f}  {g.source_a or '-':8}"
                    f"  {g.source_b or '-':8}")
            if k == 2:
                line += f"  {g.thickness:7.2f}  {g.above or '-'}"
            lines.append(line.rstrip())
    return "\n".join(lines) + "\n"
