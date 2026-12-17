"""
Tests of the STA/LTA ratio used for the automatic picking (mirror padding
and optional band-pass). Run with: python -m pytest tests/test_sta_lta_ratio.py
"""

import numpy as np
from obspy.signal import trigger

from pyrefra.plotting.picking_auto import AutoPickMixin


class Dummy(AutoPickMixin):
    """Only what staLtaRatio needs."""

    def __init__(self, dt):
        class Data:
            pass
        self.data = Data()
        self.data.dt = dt


def noisy_trace(dt=0.0005, n=4000, onset=0.8, seed=1):
    rng = np.random.default_rng(seed)
    t = np.arange(n)*dt
    x = rng.normal(size=n)
    k = int(onset/dt)
    x[k:] += 8*np.sin(2*np.pi*30*(t[k:]-onset))*np.exp(-(t[k:]-onset)*8)
    return x


def test_no_jump_at_lta_length():
    dt = 0.0005
    nsta, nlta = int(0.02/dt), int(0.2/dt)
    x = noisy_trace(dt)
    old = trigger.recursive_sta_lta(x, nsta, nlta)
    new = Dummy(dt).staLtaRatio(x, nsta, nlta)
    # without padding the ratio is 0 up to the LTA length and then jumps
    assert old[:nlta].max() == 0.
    assert new[:nlta].max() > 0.
    # in pure noise the padded ratio stays moderate before the onset
    assert new[:int(0.75/dt)].max() < 3.


def test_onset_detected_after_padding():
    dt = 0.0005
    nsta, nlta = int(0.02/dt), int(0.2/dt)
    x = noisy_trace(dt, onset=0.8)
    new = Dummy(dt).staLtaRatio(x, nsta, nlta)
    j = np.where(new >= 3.)[0][0]
    assert abs(j*dt-0.8) < 0.05


def test_bandpass_option():
    dt = 0.0005
    d = Dummy(dt)
    d.sta_lta_fmin, d.sta_lta_fmax = 5., 80.
    x = noisy_trace(dt)
    r = d.staLtaRatio(x, int(0.02/dt), int(0.2/dt))
    assert r.shape == x.shape and np.all(np.isfinite(r))
