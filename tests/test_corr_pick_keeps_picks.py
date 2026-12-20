"""
Correlation picking, as Sta_Lta, keeps the picks that already exist: a trace
with a pick is not searched again (and the search goes on from its time).
Run with: python -m pytest tests/test_corr_pick_keeps_picks.py
"""

from types import SimpleNamespace

import numpy as np

from pyrefra.plotting.picking_auto import AutoPickMixin


class Fake(AutoPickMixin):
    def __init__(self):
        dt = 0.001
        self.data = SimpleNamespace(t0=0., nsamp=1001, dt=dt)
        self.actual_traces = [0, 1]
        self.n_pick_ref = 20
        self.traces = SimpleNamespace(
            offset=np.array([10., 12.]),
            npick=np.array([1, 0]),
            pick_times=[[0.035], []])


def test_trace_with_a_pick_is_kept():
    w = Fake()
    dm, off = w.search_corr_pick(0, 0, 8.)
    # 35 ms = sample 35: 15 samples after the reference pick (sample 20)
    assert dm == 15
    assert off == 10.
    # nothing changed
    assert w.traces.pick_times == [[0.035], []]
    assert list(w.traces.npick) == [1, 0]


def test_confirmation_function_is_gone():
    assert not hasattr(AutoPickMixin, "confirmErasePicks")
