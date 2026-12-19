"""
The walk back from the STA/LTA trigger to the zero crossing is the same for a
positive and for a negative first swing. Run with:
python -m pytest tests/test_sta_lta_polarity.py
"""

import numpy as np

from pyrefra.plotting.picking_auto import AutoPickMixin

back = AutoPickMixin.zeroCrossingBefore


def swing(sign):
    x = np.zeros(100)
    x[40:60] = sign*np.sin(np.linspace(0, np.pi, 20))   # swing 40..59
    return x


def test_positive_and_negative_swing_give_the_same_sample():
    j = 50                                    # trigger in the middle
    assert back(swing(+1.), j) == back(swing(-1.), j)
    assert back(swing(+1.), j) < j


def test_walk_stops_near_the_start_of_the_swing():
    for sign in (+1., -1.):
        k = back(swing(sign), 55)
        assert 38 <= k <= 41


def test_none_if_the_signal_never_gets_small():
    assert back(np.ones(10)*5., 7) is None
