"""Smoothing of ray paths for the display (pyrefra/utilities/smooth_rays.py)."""
import numpy as np

from pyrefra.utilities.smooth_rays import smooth_path


def test_end_points_kept():
    rng = np.random.default_rng(0)
    path = np.column_stack([np.linspace(0., 10., 40),
                            -np.sin(np.linspace(0., np.pi, 40))*3.
                            + rng.normal(0., 0.2, 40)])
    out = smooth_path(path)
    assert out.shape == path.shape
    assert np.allclose(out[0], path[0])
    assert np.allclose(out[-1], path[-1])


def test_zigzag_reduced():
    x = np.linspace(0., 10., 51)
    z = np.where(np.arange(51) % 2 == 0, 0.5, -0.5)
    out = smooth_path(np.column_stack([x, z]))
    assert np.abs(out[3:-3, 1]).max() < 0.15


def test_straight_line_unchanged():
    path = np.column_stack([np.linspace(0., 5., 20), np.linspace(0., -2., 20)])
    assert np.allclose(smooth_path(path), path)


def test_short_paths():
    for n in (1, 2, 3):
        path = np.column_stack([np.arange(n, dtype=float), np.zeros(n)])
        assert np.allclose(smooth_path(path), path)
