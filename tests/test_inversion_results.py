"""Helpers of the tomography results window (plotting/inversion_results.py)."""
import numpy as np

from pyrefra.plotting.inversion_results import (_edges, coverage_alpha,
                                                polygon_area)


def test_polygon_area():
    assert np.isclose(polygon_area([[0, 0], [2, 0], [0, 1]]), 1.)
    assert np.isclose(polygon_area([[0, 0], [0, 1], [2, 0]]), 1.)
    assert np.isclose(polygon_area([[0, 0], [1, 0], [1, 1], [0, 1]]), 1.)
    assert polygon_area([[0, 0], [1, 1]]) == 0.


def test_edges():
    e = _edges([0., 1., 3.])
    assert np.allclose(e, [-0.5, 0.5, 2., 4.])
    assert np.allclose(_edges([5.]), [4.5, 5.5])


def test_coverage_alpha():
    a = coverage_alpha(np.array([2., 1., 0.75, 0., np.nan]), 1., fade=0.5)
    assert np.allclose(a, [1., 1., 0.5, 0., 0.])
