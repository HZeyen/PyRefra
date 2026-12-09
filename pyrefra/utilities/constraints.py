# -*- coding: utf-8 -*-
"""
A priori information for the tomography: interfaces and borehole layer
boundaries, read from a "constraints file" (CSV).

Every line of the file is built into the inversion mesh as a line of cell
edges, and the smoothness constraint across these edges is reduced (weight
between 0 and 1, 0 = no smoothing at all). The inversion is then free to put
a sharp velocity contrast there, but is not forced to.

File format (one point per line; "," ";" tab or spaces as separators; lines
starting with # are comments; a header line is allowed):

    type, name, x [m], depth [m], width [m]

    type   "interface" or "borehole"
    name   lines with the same type and name form one object
    x      horizontal position along the profile [m]
    depth  depth below the surface at x [m], positive downwards
    width  boreholes only, optional: horizontal length of the short line
           drawn at this depth (default 4 m)

Interface: the points of one name are joined in the order of the file
(a polyline). Borehole: every point gives a short horizontal line of
"width" m centred on x, at the depth where the layers change in the hole.

Example:

    # type,     name, x,   depth, width
    interface,  base_moraine, 0,   4.5
    interface,  base_moraine, 60,  6
    interface,  base_moraine, 115, 5
    borehole,   BH1,  40,  5.2,   6
    borehole,   BH1,  40,  12.0,  6

Contains the following functions:
    read_constraints
    constraint_lines
    add_constraint_lines
"""

import os
import re

import numpy as np

INTERFACE_MARKER = 11
BOREHOLE_MARKER = 12
DEFAULT_BOREHOLE_WIDTH = 4.
DEFAULT_FILE = "constraints.csv"


def read_constraints(path):
    """
    Read a constraints file.

    Returns
    -------
    list of dict with keys kind ("interface" or "borehole"), name and points
    (list of (x, depth, width)), in the order of the file.

    Raises ValueError with the line number if a line cannot be read.
    """
    objects = {}
    order = []
    with open(path, encoding="utf-8-sig") as fi:
        for nline, line in enumerate(fi, start=1):
            line = line.split("#")[0].strip()
            if not line:
                continue
            fields = [f for f in re.split(r"[,;\t ]+", line) if f]
            kind = fields[0].lower()
            if kind in ("type", "kind"):
                continue                        # header line
            if kind.startswith("interf"):
                kind = "interface"
            elif kind.startswith("bore") or kind in ("bh", "well"):
                kind = "borehole"
            else:
                raise ValueError(
                    f"{os.path.basename(path)}, line {nline}: type must be "
                    f"'interface' or 'borehole', not '{fields[0]}'")
            if len(fields) < 4:
                raise ValueError(
                    f"{os.path.basename(path)}, line {nline}: need at least "
                    "type, name, x, depth")
            try:
                x = float(fields[2])
                depth = float(fields[3])
                width = float(fields[4]) if len(fields) > 4\
                    else DEFAULT_BOREHOLE_WIDTH
            except ValueError:
                raise ValueError(
                    f"{os.path.basename(path)}, line {nline}: x, depth and "
                    "width must be numbers") from None
            key = (kind, fields[1])
            if key not in objects:
                objects[key] = {"kind": kind, "name": fields[1],
                                "points": []}
                order.append(key)
            objects[key]["points"].append((x, depth, width))
    return [objects[k] for k in order]


def constraint_lines(constraints, sensors, max_depth):
    """
    Convert the constraints into lines in mesh coordinates (x, z), z being
    the elevation (surface interpolated between the sensors).

    Points are kept strictly inside the parameter domain: x between the
    first and last sensor, depth between 0 and max_depth.

    Returns
    -------
    lines : list of dict with kind, name, marker and xz (n x 2 array)
    warnings : list of str, points or objects that were changed or ignored
    """
    s = np.asarray(sensors, dtype=float)
    s = s[np.argsort(s[:, 0])]
    sx, sz = s[:, 0], s[:, 1]
    x_lo, x_hi = sx[0], sx[-1]
    margin = 0.01*(x_hi-x_lo)
    lines = []
    warnings = []

    def surface(x):
        return np.interp(x, sx, sz)

    def inside(x, depth, label):
        if depth <= 0. or depth >= max_depth:
            warnings.append(f"{label}: depth {depth:g} m outside 0 to "
                            f"{max_depth:g} m, ignored")
            return None
        xc = min(max(x, x_lo+margin), x_hi-margin)
        if abs(xc-x) > 1e-6:
            warnings.append(f"{label}: x = {x:g} m moved to {xc:g} m (inside "
                            "the profile)")
        return xc

    for obj in constraints:
        label = f"{obj['kind']} {obj['name']}"
        if obj["kind"] == "interface":
            pts = []
            for x, depth, _ in obj["points"]:
                xc = inside(x, depth, label)
                if xc is not None:
                    pts.append((xc, surface(xc)-depth))
            if len(pts) < 2:
                warnings.append(f"{label}: less than 2 valid points, ignored")
                continue
            lines.append({"kind": "interface", "name": obj["name"],
                          "marker": INTERFACE_MARKER,
                          "xz": np.array(pts)})
        else:
            for x, depth, width in obj["points"]:
                xc = inside(x, depth, label)
                if xc is None:
                    continue
                half = max(width, 0.1)/2.
                x1 = max(xc-half, x_lo+margin)
                x2 = min(xc+half, x_hi-margin)
                if x2-x1 < 0.05:
                    warnings.append(f"{label}: line at {depth:g} m too short,"
                                    " ignored")
                    continue
                lines.append({"kind": "borehole", "name": obj["name"],
                              "marker": BOREHOLE_MARKER, "x": xc,
                              "depth": depth, "surface": surface(xc),
                              "xz": np.array([(x1, surface(x1)-depth),
                                              (x2, surface(x2)-depth)])})
    return lines, warnings


def add_constraint_lines(plc, lines):
    """
    Add the constraint lines as edges to a pyGIMLi PLC (parameter mesh
    geometry). Returns the new PLC.
    """
    import pygimli.meshtools as mt
    for line in lines:
        xz = np.asarray(line["xz"], dtype=float)
# Remove repeated vertices (createPolygon needs unique vertices)
        keep = np.r_[True, np.any(np.abs(np.diff(xz, axis=0)) > 1e-6,
                                  axis=1)]
        xz = xz[keep]
        if len(xz) < 2:
            continue
        plc += mt.createPolygon(xz.tolist(), isClosed=False,
                                boundaryMarker=line["marker"])
    return plc
