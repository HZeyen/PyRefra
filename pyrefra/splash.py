# -*- coding: utf-8 -*-
"""
Start screen of PyRefra: authors, affiliations, logos and the references to
cite. Imports PyQt5 only, so that it can be shown before the slow imports
(obspy, matplotlib, pyGIMLi).

Usage (see pyrefra_script.py):
    app = QtWidgets.QApplication(sys.argv)
    splash = show_splash(app)
    ... slow imports ...
    close_splash(splash)          # before the file dialog opens

The logos in resources/ are the property of their owners (see
resources/NOTICE.md).
"""
import importlib.util
import time
from pathlib import Path

from PyQt5 import QtCore, QtGui, QtWidgets

from .version import APP_NAME, __version__

RESOURCES = Path(__file__).resolve().parent / "resources"

# (name, role, affiliation lines, [(logo file in resources/, height)])
AUTHORS = [
    ("Hermann Zeyen", "author", ["Université Paris-Saclay", "GEOPS - Géosciences Paris-Saclay"],
     [("logo_saclay.png", 46), ("logo_GEOPS.jpg", 78)]),
    ("Pierre Bottelin", "major contributions",
     ["Polytech Grenoble, Grenoble-INP, UGA",
      "ISTerre - Institut des Sciences de la Terre"],
     [("logo_ginp.png", 46), ("logo_isterre.png", 62)]),
]
PYREFRA_CITATION = ("Zeyen, H. and Léger, E. (2024). PyRefra - Refraction "
                    "seismic data treatment and inversion. Computers & "
                    "Geosciences, 185, 105556. doi:10.1016/j.cageo.2024.105556")
PYGIMLI_CITATION = ("Rücker, C., Günther, T., Wagner, F.M. (2017). pyGIMLi: "
                    "An open-source library for modelling and inversion in "
                    "geophysics. Computers & Geosciences, 109, 106-123. "
                    "doi:10.1016/j.cageo.2017.07.011")

FONT = "DejaVu Sans Mono"
INK, MUTED, ACCENT, LINE = "#1f2933", "#52606d", "#2b5c8a", "#c3ccd5"
WIDTH, HEIGHT = 800, 540
# The start screen stays at least this long, so that it can be read
MIN_SECONDS = 3.0
LEFT = QtCore.Qt.AlignLeft | QtCore.Qt.AlignVCenter


def load_fonts():
    """DejaVu Sans Mono from matplotlib's data folder, without importing
    matplotlib (slow)."""
    spec = importlib.util.find_spec("matplotlib")
    if spec is None or not spec.submodule_search_locations:
        return
    folder = Path(list(spec.submodule_search_locations)[0]) / "mpl-data" \
        / "fonts" / "ttf"
    for f in folder.glob("DejaVuSansMono*.ttf"):
        QtGui.QFontDatabase.addApplicationFont(str(f))


def _font(size, bold=False):
    """
    Font of size points at 96 dpi, given in pixels: the start screen is drawn
    in logical pixels, so the text must not grow with the Windows display
    scaling (125%, 150%...), or it overlaps.
    """
    f = QtGui.QFont(FONT)
    f.setPixelSize(int(round(size*96./72.)))
    f.setBold(bold)
    return f


def _logo(name, height, dpr):
    """Image of resources/ scaled to height logical pixels."""
    pm = QtGui.QPixmap(str(RESOURCES / name))
    if pm.isNull():
        return pm
    pm = pm.scaledToHeight(int(round(height*dpr)),
                           QtCore.Qt.SmoothTransformation)
    pm.setDevicePixelRatio(dpr)
    return pm


def _author(p, x, y, author, dpr, width=380):
    """Name, role, affiliation lines and institution logos of an author, from
    (x, y) downwards. The logos are on one row for all authors, below the
    longest affiliation."""
    name, role, affiliation, logos = author
    n_lines = max(len(a[2]) for a in AUTHORS)
    p.setPen(QtGui.QColor(INK))
    p.setFont(_font(14, True))
    p.drawText(QtCore.QRectF(x, y, width, 26), LEFT, name)
    p.setFont(_font(9))
    p.setPen(QtGui.QColor(ACCENT))
    p.drawText(QtCore.QRectF(x, y+24, width, 18), LEFT, role)
    p.setFont(_font(10))
    p.setPen(QtGui.QColor(MUTED))
    for k, line in enumerate(affiliation):
        p.drawText(QtCore.QRectF(x, y+44+19*k, width, 19), LEFT, line)
    lx = x
    for f, h in logos:
        lg = _logo(f, h, dpr)
        p.drawPixmap(QtCore.QPointF(lx, y+53+19*n_lines+(62-h)/2), lg)
        lx += lg.width()/dpr+22


def _header(p, dpr):
    """Top of the start screen: PyRefra logo, name, version and authors."""
    W = WIDTH
    logo = _logo("pyrefra_logo.png", 96, dpr)
    tx = 32
    if not logo.isNull():
        p.drawPixmap(QtCore.QPointF(32, 24), logo)
        tx += logo.width()/dpr+24
    p.setPen(QtGui.QColor(INK))
    p.setFont(_font(26, True))
    p.drawText(QtCore.QRectF(tx, 30, W-tx-20, 40), LEFT, APP_NAME)
    p.setFont(_font(10))
    p.setPen(QtGui.QColor(MUTED))
    p.drawText(QtCore.QRectF(tx, 68, W-tx-20, 20), LEFT,
               "Refraction seismic data treatment and tomography")
    p.drawText(QtCore.QRectF(tx, 88, W-tx-20, 20), LEFT,
               f"version {__version__}")
# Authors, in two columns
    for x, author in zip((32, 420), AUTHORS):
        _author(p, x, 132, author, dpr)


def _references(p, dpr):
    """References to cite (PyRefra, pyGIMLi) and footer."""
    W, H = WIDTH, HEIGHT
    right = QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter
    y = 302
    p.fillRect(QtCore.QRectF(20, y, W-40, 172), QtGui.QColor("#f3f5f7"))
    gim = _logo("logo_pygimli.png", 74, dpr)
    p.drawPixmap(QtCore.QPointF(36, y+88), gim)
    x_gim = 36+gim.width()/dpr+20
    for k, (head, text) in enumerate([
            (f"When using {APP_NAME}, please cite:", PYREFRA_CITATION),
            ("Tomography: pyGIMLi (www.pygimli.org). Please cite:",
             PYGIMLI_CITATION)]):
        x0 = x_gim if k else 36
        yy = y+8+82*k
        p.setPen(QtGui.QColor(INK))
        p.setFont(_font(11, True))
        p.drawText(QtCore.QRectF(x0, yy, W-x0-30, 22), LEFT, head)
        p.setFont(_font(8))
        p.setPen(QtGui.QColor(MUTED))
        p.drawText(QtCore.QRectF(x0, yy+24, W-x0-30, 52),
                   QtCore.Qt.TextWordWrap, text)
# Footer
    p.setFont(_font(8))
    p.setPen(QtGui.QColor(MUTED))
    p.drawText(QtCore.QRectF(24, H-48, W-48, 18), LEFT,
               "Free software (GNU GPL v3), WITHOUT ANY WARRANTY.")
    p.drawText(QtCore.QRectF(24, H-30, W-48, 18), LEFT,
               "Logos: property of their owners.")
    p.setPen(QtGui.QColor(ACCENT))
    p.drawText(QtCore.QRectF(24, H-30, W-48, 18), right, "loading...")


def render_splash(dpr=1.0):
    """The start screen as a pixmap (WIDTH x HEIGHT logical pixels)."""
    W, H = WIDTH, HEIGHT
    pm = QtGui.QPixmap(int(W*dpr), int(H*dpr))
    pm.setDevicePixelRatio(dpr)
    pm.fill(QtGui.QColor("white"))
    p = QtGui.QPainter(pm)
    p.setRenderHint(QtGui.QPainter.Antialiasing)
    p.setRenderHint(QtGui.QPainter.SmoothPixmapTransform)
    p.fillRect(QtCore.QRectF(0, 0, W, 6), QtGui.QColor(ACCENT))
    p.setPen(QtGui.QPen(QtGui.QColor(LINE), 1))
    p.drawRect(QtCore.QRectF(0.5, 0.5, W-1, H-1))
    _header(p, dpr)
    _references(p, dpr)
    p.end()
    return pm


def show_splash(app):
    """Show the start screen now. Returns a handle for close_splash()."""
    load_fonts()
    screen = app.primaryScreen()
    dpr = screen.devicePixelRatio() if screen is not None else 1.0
    splash = QtWidgets.QSplashScreen(render_splash(dpr),
                                     QtCore.Qt.WindowStaysOnTopHint)
    splash.show()
    for _ in range(3):
        app.processEvents()
    return splash, time.monotonic()


def close_splash(handle):
    """
    Close the start screen, but not before MIN_SECONDS. Called before the
    file dialog opens, so that the start screen never hides it. A click on
    the start screen closes it at once.
    """
    splash, t0 = handle
    while splash.isVisible() and time.monotonic()-t0 < MIN_SECONDS:
        QtWidgets.QApplication.processEvents()
        time.sleep(0.02)
    splash.close()
    QtWidgets.QApplication.processEvents()
