"""
Test of the SEG2 reader with a wrong "size of trace pointer sub-block" in the
file descriptor block (written by some instruments). Run with:
python -m pytest tests/test_seg2_pointer_block.py
"""

import os
import struct

import numpy as np

from pyrefra.data.seg2_overlay import seg2

EXAMPLE = os.path.join(os.path.dirname(__file__), "..", "Example",
                       "Rec_00001.seg2")


def test_oversized_pointer_block(tmp_path):
    with open(EXAMPLE, "rb") as f:
        data = bytearray(f.read())
    ref = seg2._read_seg2(EXAMPLE)
    first = struct.unpack_from("<L", data, 32)[0]
    # declared size reaches beyond the first trace
    struct.pack_into("<H", data, 4, first + 100)
    bad = tmp_path / "bad.seg2"
    bad.write_bytes(bytes(data))
    st = seg2._read_seg2(str(bad))
    assert len(st) == len(ref)
    assert np.allclose(st[0].data, ref[0].data)
    assert st[0].stats.delta == ref[0].stats.delta
