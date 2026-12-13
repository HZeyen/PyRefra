"""
Automatic creation of the geometry files receivers.geo and shots.geo from the
coordinates stored in SEG2 or SEGY headers.

PyRefra numbers shot and receiver points with the same rules as
Data.readData, so that the files written here match the station numbers
PyRefra assigns to the traces when it reads the data:

SEG2
    receiver point: RECEIVER_STATION_NUMBER, else CHANNEL_NUMBER, else trace
                    index in the file
    shot point:     SOURCE_STATION_NUMBER, else SHOT_SEQUENCE_NUMBER, else
                    file number
    coordinates:    RECEIVER_LOCATION and SOURCE_LOCATION (1 to 3 values:
                    x, or x y, or x y z)
SEGY
    receiver point: trace_number_within_the_original_field_record
    shot point:     energy_source_point_number + 1
    coordinates:    group_coordinate_x/y, receiver_group_elevation,
                    source_coordinate_x/y, surface_elevation_at_source, with
                    the coordinate and elevation scalars applied

Shot and receiver renumbering given in file_corrections.dat (columns 2 to 4)
is applied in the same way as in Data.readData.

@author: written for PyRefra, following the conventions of H. Zeyen
"""

import os

import numpy as np

RECEIVER_FILE = "receivers.geo"
SHOT_FILE = "shots.geo"
CORRECTION_FILE = "file_corrections.dat"
# Two positions closer than this (in m) are considered identical
POSITION_TOLERANCE = 1.e-3


class GeometryFromHeaders():
    """
    Collect shot and receiver coordinates from data file headers.

    Attributes
    ----------
    receivers : dict
        {receiver point number: (x, y, z)}
    shots : dict
        {shot point number: (x, y, z)}
    problems : list of str
        Inconsistencies found (same point number with different
        coordinates). The first coordinates found are kept.
    has_coordinates : bool
        False if all coordinates found in the headers are zero, i.e. the
        recording system did not store any geometry.
    has_elevations : bool
        True if at least one non-zero elevation was found.
    """

    def __init__(self):
        self.receivers = {}
        self.shots = {}
        self.problems = []
        self.has_coordinates = False
        self.has_elevations = False

    def read(self, names, numbers, file_type, corrections=None):
        """
        Read the headers of all data files.

        Parameters
        ----------
        names : list of str
            Data file names (as in Files.names)
        numbers : list of int
            File numbers (as in Files.numbers)
        file_type : str
            "seg2" or "segy" (as in Files.file_type)
        corrections : dict, optional
            {file number: [shot nr, first receiver nr, receiver step, ...]}
            as read by read_file_corrections. Default: no corrections.

        Returns
        -------
        self
        """
        if corrections is None:
            corrections = {}
        for name, number in zip(names, numbers):
            if file_type == "seg2":
                points = self._points_seg2(name, number)
            else:
                points = self._points_segy(name)
            points = self._apply_corrections(points, corrections.get(number))
            for rec, rec_xyz, sht, sht_xyz in points:
                self._store(self.receivers, rec, rec_xyz, "Receiver", name)
                self._store(self.shots, sht, sht_xyz, "Shot", name)
        xyz = np.array(list(self.receivers.values())
                       + list(self.shots.values()))
        if len(xyz) > 0:
            self.has_coordinates = bool(np.any(xyz[:, :2] != 0.))
            self.has_elevations = bool(np.any(xyz[:, 2] != 0.))
        return self

    @staticmethod
    def _points_seg2(name, number):
        """
        Return [(receiver nr, (x, y, z), shot nr, (x, y, z)), ...] for all
        traces of a SEG2 file
        """
        from obspy.io.seg2 import seg2
        st = seg2._read_seg2(name)
        head0 = st[0].stats.seg2
        points = []
        for itr, tr in enumerate(st):
            h = tr.stats.seg2
            if "RECEIVER_STATION_NUMBER" in head0:
                rec = int(float(h["RECEIVER_STATION_NUMBER"]))
            elif "CHANNEL_NUMBER" in head0:
                rec = int(float(h["CHANNEL_NUMBER"]))
            else:
                rec = itr
            if "SOURCE_STATION_NUMBER" in head0:
                sht = int(float(h["SOURCE_STATION_NUMBER"]))
            elif "SHOT_SEQUENCE_NUMBER" in head0:
                sht = int(float(h["SHOT_SEQUENCE_NUMBER"]))
            else:
                sht = number
            points.append((rec, _seg2_location(h.get("RECEIVER_LOCATION")),
                           sht, _seg2_location(h.get("SOURCE_LOCATION"))))
        return points

    @staticmethod
    def _points_segy(name):
        """
        Return [(receiver nr, (x, y, z), shot nr, (x, y, z)), ...] for all
        traces of a SEGY file
        """
        from obspy.io.segy.core import _read_segy
        st = _read_segy(name, unpack_trace_headers=True, headonly=True)
        points = []
        for tr in st:
            th = tr.stats.segy.trace_header
            fxy = _segy_scalar(th.scalar_to_be_applied_to_all_coordinates)
            fz = _segy_scalar(
                th.scalar_to_be_applied_to_all_elevations_and_depths)
            rec = int(th.trace_number_within_the_original_field_record)
            sht = int(th.energy_source_point_number) + 1
            rec_xyz = (th.group_coordinate_x*fxy, th.group_coordinate_y*fxy,
                       th.receiver_group_elevation*fz)
            sht_xyz = (th.source_coordinate_x*fxy, th.source_coordinate_y*fxy,
                       th.surface_elevation_at_source*fz)
            points.append((rec, rec_xyz, sht, sht_xyz))
        return points

    @staticmethod
    def _apply_corrections(points, corr):
        """
        Apply shot and receiver renumbering of file_corrections.dat
        (same rules as Data.readData)
        """
        if corr is None:
            return points
        nsht, rec1, rec_step = corr[0], corr[1], corr[2]
        out = []
        for j, (rec, rec_xyz, sht, sht_xyz) in enumerate(points):
            if rec1 | rec_step:
                rec = rec1 + rec_step*j
            if nsht > 0:
                sht = nsht
            out.append((rec, rec_xyz, sht, sht_xyz))
        return out

    def _store(self, d, number, xyz, kind, name):
        """
        Store coordinates of a point, report if the same point number was
        found before with other coordinates
        """
        xyz = tuple(float(v) for v in xyz)
        if number not in d:
            d[number] = xyz
        elif max(abs(a-b) for a, b in zip(d[number], xyz)) >\
                POSITION_TOLERANCE:
            self.problems.append(
                f"{kind} point {number}: coordinates {_fmt(xyz)} in file "
                + f"{name} differ from {_fmt(d[number])} found before")

    def summary(self):
        """
        Short text describing the geometry found, for dialogs and console
        """
        lines = []
        for kind, d in (("Receiver", self.receivers), ("Shot", self.shots)):
            if not d:
                lines.append(f"{kind} points: none")
                continue
            xyz = np.array(list(d.values()))
            lines.append(
                f"{kind} points: {len(d)} (numbers {min(d)} to {max(d)}), "
                + f"x from {xyz[:, 0].min():g} to {xyz[:, 0].max():g} m, "
                + f"y from {xyz[:, 1].min():g} to {xyz[:, 1].max():g} m")
        if not self.has_elevations:
            lines.append("No elevations in the headers: Z set to 0 "
                         + "(edit column 4 to add topography).")
        return "\n".join(lines)

    def write(self, folder=".", which=(RECEIVER_FILE, SHOT_FILE)):
        """
        Write receivers.geo and/or shots.geo (4 columns: nr, X, Y, Z)

        Parameters
        ----------
        folder : str
            Folder where files are written
        which : tuple of str
            Files to be written
        """
        for fname, d in ((RECEIVER_FILE, self.receivers),
                         (SHOT_FILE, self.shots)):
            if fname not in which:
                continue
            with open(os.path.join(folder, fname), "w") as fo:
                for number in sorted(d):
                    x, y, z = d[number]
                    fo.write(f"{number} {x:.3f} {y:.3f} {z:.3f}\n")


def read_file_corrections(filename=CORRECTION_FILE):
    """
    Read shot and receiver renumbering from file_corrections.dat without any
    dialog. Lines are interpreted as in Data.getFileCorrections.

    Returns
    -------
    dict
        {file number: [shot nr, first receiver nr, receiver step]}
        Empty if the file does not exist.
    """
    corr = {}
    if not os.path.isfile(filename):
        return corr
    with open(filename, "r") as f:
        for line in f:
            nums = line.split()
            if len(nums) < 3:
                continue
            try:
                rec_step = int(nums[3]) if len(nums) > 3 else 0
                corr[int(nums[0])] = [int(nums[1]), int(nums[2]), rec_step]
            except ValueError:
                continue
    return corr


def create_geometry_files(files):
    """
    If receivers.geo and/or shots.geo are missing in the data folder, propose
    to create them from the data headers.

    Called by Main.file_open after the data files have been chosen (the
    working directory is then the data folder). Existing geometry files are
    never overwritten.

    Parameters
    ----------
    files : Files
        Object containing names, numbers and file_type of the chosen files

    Returns
    -------
    bool
        True if at least one file was written
    """
    from PyQt5 import QtWidgets
    missing = tuple(f for f in (RECEIVER_FILE, SHOT_FILE)
                    if not os.path.isfile(f))
    if not missing:
        return False
    geom = GeometryFromHeaders().read(files.names, files.numbers,
                                      files.file_type,
                                      read_file_corrections())
    if not geom.has_coordinates:
        print("Geometry files missing and no coordinates found in the "
              + "data headers")
        _ = QtWidgets.QMessageBox.warning(
            None, "Warning",
            f"File(s) {', '.join(missing)} not found and the data headers "
            + "contain no coordinates.\n\nPlease create the geometry files "
            + "by hand (see 2_Data_preparation.md).",
            QtWidgets.QMessageBox.Ok)
        return False
    text = (f"File(s) {', '.join(missing)} not found.\n\n"
            + "Geometry found in the data headers:\n" + geom.summary())
    if geom.problems:
        text += ("\n\nWARNING, inconsistent headers (first coordinates "
                 + "kept):\n" + "\n".join(geom.problems[:10]))
        if len(geom.problems) > 10:
            text += f"\n... and {len(geom.problems)-10} more"
    if len(missing) == 1:
        text += ("\n\nThe other geometry file exists and is kept: check that "
                 + "its point numbers match.")
    text += f"\n\nCreate {' and '.join(missing)} from these headers?"
    answer = QtWidgets.QMessageBox.question(
        None, "Create geometry files", text,
        QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
        QtWidgets.QMessageBox.Yes)
    if answer != QtWidgets.QMessageBox.Yes:
        return False
    geom.write(which=missing)
    print(f"Geometry file(s) {', '.join(missing)} created from headers:\n"
          + geom.summary())
    for p in geom.problems:
        print(f"    WARNING: {p}")
    return True


def _seg2_location(value):
    """
    Convert a SEG2 RECEIVER_LOCATION or SOURCE_LOCATION entry (1 to 3 numbers:
    x, or x y, or x y z) into (x, y, z). Missing values are set to 0.
    """
    xyz = [0., 0., 0.]
    if value is None:
        return tuple(xyz)
    if isinstance(value, (list, tuple)):
        value = " ".join(str(v) for v in value)
    for i, v in enumerate(str(value).replace(",", " ").split()[:3]):
        try:
            xyz[i] = float(v)
        except ValueError:
            pass
    return tuple(xyz)


def _segy_scalar(scalar):
    """
    SEGY coordinate/elevation scalar: positive = multiply, negative = divide,
    zero = 1
    """
    scalar = int(scalar)
    if scalar == 0:
        return 1.
    if scalar > 0:
        return float(scalar)
    return 1./abs(scalar)


def _fmt(xyz):
    return "(" + ", ".join(f"{v:g}" for v in xyz) + ")"
