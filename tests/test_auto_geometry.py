"""
Tests for pyrefra.data.auto_geometry (creation of receivers.geo and shots.geo
from data headers). Run with:  python -m pytest tests/test_auto_geometry.py
"""

import numpy as np
import pytest
from obspy import Stream, Trace
from obspy.core import AttribDict
from obspy.io.segy.segy import SEGYTraceHeader

from pyrefra.data import auto_geometry as ag
from pyrefra.data.auto_geometry import GeometryFromHeaders


def write_segy(path, shot_ep, shot_x, rec_x, elev=0., coord_scalar=-100,
               elev_scalar=-10, npts=200, delta=0.00025):
    """
    Write a SEGY shot gather. Coordinates are given in metres and stored as
    integers using the (negative = divide) SEGY scalars.
    """
    fxy = abs(coord_scalar)
    fz = abs(elev_scalar)
    st = Stream()
    for i, xr in enumerate(rec_x):
        tr = Trace(data=np.zeros(npts, dtype=np.float32))
        tr.stats.delta = delta
        th = SEGYTraceHeader()
        th.trace_number_within_the_original_field_record = i + 1
        th.energy_source_point_number = shot_ep
        th.scalar_to_be_applied_to_all_coordinates = coord_scalar
        th.scalar_to_be_applied_to_all_elevations_and_depths = elev_scalar
        th.group_coordinate_x = int(round(xr*fxy))
        th.source_coordinate_x = int(round(shot_x*fxy))
        th.receiver_group_elevation = int(round(elev*fz))
        th.surface_elevation_at_source = int(round(elev*fz))
        th.number_of_samples_in_this_trace = npts
        th.sample_interval_in_ms_for_this_trace = int(delta*1e6)
        tr.stats.segy = AttribDict({"trace_header": th})
        st.append(tr)
    st.write(str(path), format="SEGY", data_encoding=5)


@pytest.fixture
def segy_line(tmp_path, monkeypatch):
    """
    Three shots (energy source points 0, 1, 2 -> PyRefra shot points 1 to 3)
    at x = -2.5, 11.75, 26 m on 12 receivers every 2.25 m, elevation 101.3 m
    """
    monkeypatch.chdir(tmp_path)
    rec_x = 2.25*np.arange(12)
    names = []
    for ep, xs in enumerate((-2.5, 11.75, 26.)):
        name = f"line_{ep+1:05d}.sgy"
        write_segy(tmp_path / name, ep, xs, rec_x, elev=101.3)
        names.append(name)
    return tmp_path, names, rec_x


def test_segy_numbers_and_scalars(segy_line):
    _, names, rec_x = segy_line
    g = GeometryFromHeaders().read(names, [1, 2, 3], "segy")
    assert sorted(g.receivers) == list(range(1, 13))
    assert sorted(g.shots) == [1, 2, 3]
    np.testing.assert_allclose([g.receivers[i][0] for i in range(1, 13)],
                               rec_x)
    np.testing.assert_allclose([g.shots[i] for i in (1, 2, 3)],
                               [(-2.5, 0., 101.3), (11.75, 0., 101.3),
                                (26., 0., 101.3)])
    assert g.has_coordinates and g.has_elevations and not g.problems


def test_existing_files_are_never_overwritten(segy_line):
    tmp, names, _ = segy_line
    (tmp / ag.RECEIVER_FILE).write_text("1 0 0 0\n")
    g = GeometryFromHeaders().read(names, [1, 2, 3], "segy")
    g.write(which=(ag.SHOT_FILE,))
    assert (tmp / ag.RECEIVER_FILE).read_text() == "1 0 0 0\n"
    assert len((tmp / ag.SHOT_FILE).read_text().splitlines()) == 3


def test_pyrefra_reads_generated_files(segy_line):
    """
    End to end: the generated files must be accepted by PyRefra's own
    Geometry, Data and Traces classes and give the right offsets
    """
    from pyrefra.data.data import Data
    from pyrefra.data.geometry import Geometry
    from pyrefra.data.traces import Traces

    _, names, rec_x = segy_line
    GeometryFromHeaders().read(names, [1, 2, 3], "segy").write()

    class Files:
        pass
    files = Files()
    files.names, files.numbers, files.file_type = names, [1, 2, 3], "segy"
    files.file_dict = {i: {"name": n, "traces": []}
                       for i, n in enumerate(names)}

    class Main:
        pass
    main = Main()
    main.geo = Geometry()
    main.geo.readGeom()
    main.data = Data(main)
    main.data.readData(files)
    traces = Traces(main)

    assert traces.number_of_traces == 36
    expected = np.concatenate([rec_x - xs for xs in (-2.5, 11.75, 26.)])
    np.testing.assert_allclose(traces.offset, expected, atol=1e-6)


def test_file_corrections_renumbering(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / ag.CORRECTION_FILE).write_text(
        "5 7 0 0 0. 1\n"       # file 5: shot point set to 7
        "6 0 10 2 0. 1\n"      # file 6: receivers 10, 12, 14...
        "8 3\n")               # too short: ignored, as in PyRefra
    corr = ag.read_file_corrections()
    assert corr == {5: [7, 0, 0], 6: [0, 10, 2]}

    pts = [(1, (0., 0., 0.), 4, (1., 0., 0.)),
           (2, (1., 0., 0.), 4, (1., 0., 0.))]
    assert [p[2] for p in GeometryFromHeaders._apply_corrections(
        pts, corr[5])] == [7, 7]
    assert [p[0] for p in GeometryFromHeaders._apply_corrections(
        pts, corr[6])] == [10, 12]


def test_conflicting_coordinates_are_reported(monkeypatch):
    def fake_points(name, number):
        x = 0. if name == "a.sg2" else 5.
        return [(1, (x, 0., 0.), 1, (x, 0., 0.))]
    monkeypatch.setattr(GeometryFromHeaders, "_points_seg2",
                        staticmethod(fake_points))
    g = GeometryFromHeaders().read(["a.sg2", "b.sg2"], [1, 2], "seg2")
    assert g.receivers[1] == (0., 0., 0.)          # first one kept
    assert len(g.problems) == 2                     # receiver and shot


def test_no_coordinates_detected(monkeypatch):
    monkeypatch.setattr(
        GeometryFromHeaders, "_points_seg2",
        staticmethod(lambda name, number: [(1, (0., 0., 0.), number,
                                            (0., 0., 0.))]))
    g = GeometryFromHeaders().read(["a.sg2"], [1], "seg2")
    assert not g.has_coordinates


@pytest.mark.parametrize("value, xyz", [
    ("115.00", (115., 0., 0.)),
    ("10.5 3.2", (10.5, 3.2, 0.)),
    ("1 2 3", (1., 2., 3.)),
    (["4", "5"], (4., 5., 0.)),
    (None, (0., 0., 0.)),
])
def test_seg2_location(value, xyz):
    assert ag._seg2_location(value) == xyz


@pytest.mark.parametrize("scalar, factor", [(0, 1.), (10, 10.), (-100, .01)])
def test_segy_scalar(scalar, factor):
    assert ag._segy_scalar(scalar) == pytest.approx(factor)
