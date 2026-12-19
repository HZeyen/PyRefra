"""
@author: Hermann Zeyen <hermann.zeyen@universite-paris-saclay.fr>
         Universite Paris-Saclay, France

Wrapper for pyrefra program. Allows starting the program interactively from
Spyder
"""

import sys
import os
from pathlib import Path
from PyQt5 import QtWidgets
# sys.path.append("..")

# The start screen imports PyQt5 only: it is shown before the slow import of
# Pyrefra (obspy, matplotlib, pyGIMLi)
from pyrefra.splash import show_splash, close_splash

if __name__ == "__main__":
    # dir0 = r"E:/Seg2Dat/Fontaines-Salees/2021/2021-10-17_Profil5"
    # dir0 = r"E:/Seg2Dat/Brigaud/Beaufremont"
    # dir0 = r"E:/Seg2Dat/Feroes/Eidi_21_07_23"
    # dir0 = r"E:\Seg2Dat\Erreurs\Giordano"
    # dir0 = r"E:/Seg2Dat/Campus_haut"
    # dir0 = r"E:/Seg2Dat/Rouvres2"
    # dir0 = r"E:\Seg2Dat\504_nov24_actif"
    # dir0 = r"E:\Seg2Dat\Fontaines-Salees\2026\FS_passive\split2\win_whitening_10000_notch_freq_(50, 62)geo_min_0_geo_max_26\bloc01_correlation"
    # dir0 = r"E:\Seg2Dat\Erreurs\Naresh"
    # dir0 = r"E:\Seg2Dat\Normandie2026\Bloc1"
    dir0 = r"E:\Seg2Dat\Normandie\line9"

    os.chdir(dir0)

    def my_exception_hook(exctype, value, tracebk):
        """
        Not clear what it is good for.
        The problem is that usually no error messages are passed from
        QT.
        I found this in the internet, but it seems it does not work either...

        Parameters
        ----------
        exctype : TYPE
            DESCRIPTION.
        value : TYPE
            DESCRIPTION.
        tracebk : TYPE
            DESCRIPTION.

        Returns
        -------
        None.

        """
        print(exctype, value, tracebk)
        sys._excepthook(exctype, value, tracebk)
        sys.exit(1)

    if isinstance(__package__, str):
        test2 = len(__package__) == 0
    else:
        test2 = __package__ is None
    if __name__ == "__main__" and test2:
        file = Path(__file__).resolve()
        parent, top = file.parent, file.parents[0]

        sys.path.append(str(top))
        try:
            sys.path.remove(str(parent))
# Already removed
        except ValueError:
            pass
        if top not in sys.path:
            sys.path.append(top)

        __package__ = "Pyrefra"

    try:
        app = QtWidgets.QApplication(sys.argv)
        splash = show_splash(app)
        from pyrefra import Pyrefra
# Close the start screen before the file dialog opens, so it never hides it
        close_splash(splash)
        sys._excepthook = sys.excepthook
        sys.excepthook = my_exception_hook
        main = Pyrefra.Main(str(top), dir0)
        main.window.showMaximized()
        sys.exit(app.exec_())
    except Exception as error:
        print(f"An unexpected exception occurred: {error}.")
        exc_type, exc_obj, exc_tb = sys.exc_info()
        fname = os.path.split(exc_tb.tb_frame.f_code.co_filename)[1]
        print(exc_type, fname, exc_tb.tb_lineno)
        pass
