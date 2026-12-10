"""
Overlay of obspy.io.seg2.seg2 with the modified version stored in
seg2.py in this folder.

The modified file is loaded under the name "obspy.io.seg2.seg2" and replaces
the original module, so that obspy itself (e.g. obspy.read) also uses it.
If the modified file cannot be found, the original obspy module is used.
"""

import importlib.util
import sys
from pathlib import Path

MODULE_NAME = "obspy.io.seg2.seg2"
PATCHED_FILE = Path(__file__).resolve().parent / "seg2.py"


def load_seg2():
    """Return the modified seg2 module (original obspy one if not found)."""
    import obspy.io.seg2 as seg2_pkg
    current = sys.modules.get(MODULE_NAME)
    if current is not None and \
            getattr(current, "__file__", None) == str(PATCHED_FILE):
        return current
    if not PATCHED_FILE.is_file():
        from obspy.io.seg2 import seg2
        return seg2
    spec = importlib.util.spec_from_file_location(MODULE_NAME, PATCHED_FILE)
    module = importlib.util.module_from_spec(spec)
    sys.modules[MODULE_NAME] = module
    try:
        spec.loader.exec_module(module)
    except Exception:
        sys.modules.pop(MODULE_NAME, None)
        raise
    seg2_pkg.seg2 = module
    return module


seg2 = load_seg2()
