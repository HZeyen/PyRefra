"""Tests of the constraints file (a priori interfaces and borehole lines)."""
import numpy as np
import pytest

from pyrefra.utilities import constraints as cs

SENSORS = np.array([[0., 0.], [50., 2.], [100., 0.]])


def write(tmp_path, text):
    p = tmp_path / "constraints.csv"
    p.write_text(text, encoding="utf-8")
    return str(p)


def test_read_mixed_separators_header_and_comments(tmp_path):
    path = write(tmp_path, "type, name, x, depth, width\n"
                 "# a comment\n"
                 "interface; base; 0; 4\n"
                 "interface\tbase\t100\t6   # end\n"
                 "borehole BH1 40 5.5 6\n"
                 "Borehole, BH1, 40, 12\n")
    objs = cs.read_constraints(path)
    assert [(o["kind"], o["name"], len(o["points"])) for o in objs] == [
        ("interface", "base", 2), ("borehole", "BH1", 2)]
    assert objs[1]["points"][0] == (40., 5.5, 6.)
    assert objs[1]["points"][1][2] == cs.DEFAULT_BOREHOLE_WIDTH


@pytest.mark.parametrize("line", ["fault, f1, 10, 3",
                                  "interface, a, 10",
                                  "interface, a, ten, 3"])
def test_read_errors_give_line_number(tmp_path, line):
    path = write(tmp_path, "interface, a, 0, 3\n" + line + "\n")
    with pytest.raises(ValueError, match="line 2"):
        cs.read_constraints(path)


def test_lines_follow_topography_and_stay_inside():
    objs = [{"kind": "interface", "name": "base",
             "points": [(-20., 4., 4.), (50., 4., 4.), (100., 4., 4.)]},
            {"kind": "borehole", "name": "BH1",
             "points": [(50., 5., 10.), (50., 40., 10.)]}]
    lines, warn = cs.constraint_lines(objs, SENSORS, max_depth=30.)
    interface, hole = lines
    assert interface["marker"] == cs.INTERFACE_MARKER
# x moved inside the profile, depth below the local surface
    assert 0. < interface["xz"][0, 0] < 2.
    assert interface["xz"][1].tolist() == [50., -2.]
    assert hole["marker"] == cs.BOREHOLE_MARKER
    assert hole["xz"][:, 0].tolist() == [45., 55.]
    assert np.allclose(hole["xz"][:, 1], np.interp([45., 55.], SENSORS[:, 0],
                                                   SENSORS[:, 1])-5.)
# the point at 40 m depth is below the model: ignored, with a warning
    assert len(lines) == 2
    assert any("moved" in w for w in warn)
    assert any("40 m" in w and "ignored" in w for w in warn)


def test_interface_with_too_few_points_is_ignored():
    objs = [{"kind": "interface", "name": "x",
             "points": [(10., 3., 4.), (20., 50., 4.)]}]
    lines, warn = cs.constraint_lines(objs, SENSORS, max_depth=30.)
    assert lines == []
    assert any("less than 2" in w for w in warn)
