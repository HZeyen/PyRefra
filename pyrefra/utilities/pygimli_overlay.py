"""
Overlay of selected pyGIMLi functions with modified versions stored in this
folder.

    pygimli_dataview.py   -> drawDataMatrix of pygimli.viewer.mpl.dataview
    pygimli_inversion.py  -> ClassicInversion.run of pygimli.frameworks.inversion

Call apply() after pygimli has been imported. The modified files are loaded
as submodules of the original packages (so that their relative imports work)
and only the named function is replaced in the original modules.
"""

import importlib.util
import sys
import warnings
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_applied = False


def _load(name, filename):
    spec = importlib.util.spec_from_file_location(name, _HERE / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    try:
        spec.loader.exec_module(module)
    except Exception:
        sys.modules.pop(name, None)
        raise
    return module


def _patch_dataview():
    import pygimli.viewer.mpl as mpl_pkg
    import pygimli.viewer.mpl.dataview as orig
    new = _load("pygimli.viewer.mpl._pyrefra_dataview", "pygimli_dataview.py")
    func = getattr(new, "drawDataMatrix", None)
    if func is None:
        warnings.warn("pygimli_dataview.py does not define drawDataMatrix; "
                      "original pyGIMLi function is used.")
        return
    orig.drawDataMatrix = func
    mpl_pkg.drawDataMatrix = func
    import pygimli.viewer as viewer_pkg
    if hasattr(viewer_pkg, "drawDataMatrix"):
        viewer_pkg.drawDataMatrix = func


def _patch_inversion():
    import pygimli.frameworks.inversion as orig
    new = _load("pygimli.frameworks._pyrefra_inversion",
                "pygimli_inversion.py")
    orig.ClassicInversion.run = new.ClassicInversion.run


def apply():
    """Replace the pyGIMLi functions (only once per session)."""
    global _applied
    if _applied:
        return
    try:
        _patch_dataview()
    except Exception as err:
        warnings.warn(f"pygimli_dataview.py could not be used ({err}); "
                      "original drawDataMatrix is used.")
    _patch_inversion()
    _applied = True
