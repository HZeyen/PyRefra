"""Start screen: every logo is found and the screen renders."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PyQt5 import QtWidgets  # noqa: E402
from pyrefra import splash  # noqa: E402


def test_splash():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    for name in ["pyrefra_logo.png", "logo_pygimli.png", "logo_saclay.png"]:
        assert not splash._logo(name, 40, 1.0).isNull(), name
    splash.load_fonts()
    pm = splash.render_splash(2.0)
    assert pm.width() == 2*splash.WIDTH and pm.height() == 2*splash.HEIGHT
    del app
