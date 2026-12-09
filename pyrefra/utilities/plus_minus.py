"""
Plus-minus method (Hagedoorn, 1959) for two layers (no Qt).

A reciprocal pair: shot A shooting towards +x and shot B, further right,
shooting towards -x. Each has a two-segment hodochrone (direct wave, then
refraction on the top of layer 2), drawn as in the intercept-time window:
its breakpoint is the crossover point, beyond which its picks are refracted.

For every geophone G strictly between A and B:

    plus term   T+ = t_AG + t_BG - T_AB
    minus term  T- = t_AG - t_BG - T_AB

T_AB is the reciprocal time (A to B, = B to A). The minus terms vary with
x as 2 x / V2 (+ constant), whatever the shape of the refractor: a straight
line fit gives the true velocity V2. The depth of the refractor below G
(perpendicular to it) is

    h = T+ V1 V2 / (2 sqrt(V2**2 - V1**2))

V1 is the mean velocity of the direct waves of both shots.

t_AG is the pick of A at G if it is refracted (beyond the crossover point).
Where it is missing (no pick, or G before the crossover point), the
refracted line of A may be extended (option `extrapolate`, as in Sardine).
"""

from dataclasses import dataclass

import numpy as np

from .intercept_times import Section


@dataclass
class Geophone:
    """Plus-minus values at one geophone."""

    x: float
    t_a: float
    t_b: float
    measured_a: bool
    measured_b: bool
    plus: float = np.nan
    minus: float = np.nan
    depth: float = np.nan

    @property
    def measured(self):
        return self.measured_a and self.measured_b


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


def _refracted_time(branch, x, rec_x, t, tol, extrapolate):
    """Refracted time of a branch at x: (time, measured?)."""
    i = int(np.argmin(np.abs(rec_x - x))) if len(rec_x) else -1
    has_pick = i >= 0 and abs(rec_x[i] - x) <= tol
    refracted = int(branch.segment_at(np.array([x]))[0]) >= 1 and \
        branch.offsets(np.array([x]))[0] > 0
    if has_pick and refracted:
        return float(t[i]), True
    if extrapolate:
        sl = branch.slownesses()[1]
        tau = branch.intercepts()[1]
        off = branch.offsets(np.array([x]))[0]
        return float(branch.t0 + tau + sl * off), False
    return np.nan, False


def reciprocal_time(branch_a, branch_b, picks_a, picks_b, tol):
    """
    Reciprocal time T_AB: mean of the picks of A at B and of B at A when
    they exist, else of the refracted lines extended to the other shot.

    Returns (T_AB, (pick A->B, pick B->A)).
    """
    t_ab, _ = _refracted_time(branch_a, branch_b.x_shot, picks_a["rec_x"],
                              picks_a["t"], tol, False)
    t_ba, _ = _refracted_time(branch_b, branch_a.x_shot, picks_b["rec_x"],
                              picks_b["t"], tol, False)
    measured = [v for v in (t_ab, t_ba) if np.isfinite(v)]
    if measured:
        return float(np.mean(measured)), (t_ab, t_ba)
    line_ab, _ = _refracted_time(branch_a, branch_b.x_shot, np.array([]),
                                 np.array([]), tol, True)
    line_ba, _ = _refracted_time(branch_b, branch_a.x_shot, np.array([]),
                                 np.array([]), tol, True)
    return 0.5 * (line_ab + line_ba), (t_ab, t_ba)


def plus_minus(branch_a, branch_b, picks_a, picks_b, tol=0.01,
               extrapolate=False):
    """
    Plus-minus interpretation of a reciprocal pair.

    branch_a, branch_b: two-segment Branch of A (towards +x) and of B
    (towards -x, x_B > x_A); picks_a, picks_b: dicts with "rec_x", "t".
    """
    if branch_a.direction < 0:
        branch_a, branch_b = branch_b, branch_a
        picks_a, picks_b = picks_b, picks_a
    if branch_a.n_segments < 2 or branch_b.n_segments < 2:
        raise ValueError("both hodochrones need 2 segments")
    branch_a = branch_a.truncated(2)
    branch_b = branch_b.truncated(2)
    xa, xb = branch_a.x_shot, branch_b.x_shot
    t_ab, t_picks = reciprocal_time(branch_a, branch_b, picks_a, picks_b,
                                    tol)
    v1 = float(np.mean([branch_a.velocities()[0],
                        branch_b.velocities()[0]]))
    xs = np.unique(np.r_[picks_a["rec_x"], picks_b["rec_x"]])
    xs = xs[(xs > xa + tol) & (xs < xb - tol)]
    geos = []
    for x in xs:
        ta, ma = _refracted_time(branch_a, x, picks_a["rec_x"], picks_a["t"],
                                 tol, extrapolate)
        tb, mb = _refracted_time(branch_b, x, picks_b["rec_x"], picks_b["t"],
                                 tol, extrapolate)
        g = Geophone(float(x), ta, tb, ma, mb)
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
    return PlusMinusResult(branch_a, branch_b, t_ab, t_picks, v1, v2,
                           from_fit, len(fit_set), rms, line, geos)


def report(res):
    """Text of a plus-minus interpretation, as written to file."""
    a, b = res.branch_a, res.branch_b
    lines = ["PyRefra plus-minus interpretation (two layers)", "",
             f"Shot A: {a.shot+1} at x = {a.x_shot:.2f} m (towards +x)",
             f"Shot B: {b.shot+1} at x = {b.x_shot:.2f} m (towards -x)",
             f"Reciprocal time T_AB = {res.t_ab*1000:.2f} ms (picks A->B: "
             f"{res.t_ab_picks[0]*1000:.2f} ms, B->A: "
             f"{res.t_ab_picks[1]*1000:.2f} ms; nan = missing)",
             f"V1 = {res.v1:.0f} m/s (direct waves)",
             f"V2 = {res.v2:.0f} m/s ("
             + (f"minus-term fit, {res.fit_points} geophones, RMS "
                f"{res.fit_rms*1000:.2f} ms" if res.v2_from_fit else
                "harmonic mean of the apparent velocities: no fit") + ")",
             "",
             "x[m]  t_AG[s]  t_BG[s]  T+[s]  T-[s]  depth[m]  "
             "measured(A,B)"]
    for g in res.geophones:
        lines.append(f"{g.x:7.2f} {g.t_a:8.4f} {g.t_b:8.4f} {g.plus:8.4f} "
                     f"{g.minus:8.4f} {g.depth:7.2f}  "
                     f"{int(g.measured_a)} {int(g.measured_b)}")
    return "\n".join(lines) + "\n"
