"""Reading of file_corrections.dat (Data.getFileCorrections)."""
from types import SimpleNamespace

import pytest
from PyQt5 import QtWidgets

from pyrefra.data.data import Data


def read_corrections(tmp_path, monkeypatch, text, answer):
    """
    Write file_corrections.dat with text, read it and return the
    corrections. Message boxes return answer instead of showing up.
    """
    (tmp_path / "file_corrections.dat").write_text(text)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning",
                        lambda *args, **kwargs: answer)
    data = SimpleNamespace(file_corr_dict={}, tmax=0.5)
    Data.getFileCorrections(data)
    return data.file_corr_dict


def test_two_columns_correct_the_shot_number(tmp_path, monkeypatch):
    """'23 21': file 23 is shot point 21, no other correction."""
    corr = read_corrections(tmp_path, monkeypatch, "23 21\n",
                            QtWidgets.QMessageBox.Ok)
    assert corr == {23: [21, 0, 0, 0., 1]}


def test_six_columns(tmp_path, monkeypatch):
    corr = read_corrections(tmp_path, monkeypatch,
                            "6 6 0 0 -0.002 1\n23 21 0 0 0.0 1\n",
                            QtWidgets.QMessageBox.Ok)
    assert corr == {6: [6, 0, 0, -0.002, 1], 23: [21, 0, 0, 0., 1]}


def test_big_time_correction_ignore_goes_on(tmp_path, monkeypatch):
    """'Ignore' keeps the big correction and reads the following lines."""
    corr = read_corrections(tmp_path, monkeypatch,
                            "6 6 0 0 2.0 1\n23 21 0 0 0.0 1\n",
                            QtWidgets.QMessageBox.Ignore)
    assert corr == {6: [6, 0, 0, 2., 1], 23: [21, 0, 0, 0., 1]}


def test_big_time_correction_close_stops(tmp_path, monkeypatch):
    """'Close' stops: ValueError, turned into a program stop by the caller."""
    with pytest.raises(ValueError):
        read_corrections(tmp_path, monkeypatch, "6 6 0 0 2.0 1\n",
                         QtWidgets.QMessageBox.Close)
