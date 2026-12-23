# -*- coding: utf-8 -*-
"""
last modified on Jan 10, 2025

@author: Hermann Zeyen, University Paris-Saclay, France
         hermann.zeyen@universite-paris-saclay.fr

Before running the program the first time, change the folders around line 95:
    sys_path is the path to the python scripts
    dir_0 is the path to the data files

Needed Python packages:
    obspy
    pygimli
        In obspy and pygimli, some changes should be done.
            See installation manual for details.
    PyQt5
    matplotlib
    numpy
    os
    sys
    copy
    struct
    signal
    scikit-learn
    datetime
    statsmodels
    colorcet

Needed private packages:

    refraData.py
    refraPlot.py
    refraWindow.ui


Contains the following classes:
    Main
        With the following functions:
            __init__
            test_function
            event_filter
            file_open
            handler
            dialog
            close_app

    Dialog
        With the following functions:
            __init__
            checked
            on_yes_button_clicked
            on_cancel_button_clicked

    Seg2_Slide
        With the following functions:
            __init__
            updateLabel

"""

import os
from signal import signal, SIGINT
from copy import deepcopy
from PyQt5 import QtWidgets, QtCore
from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import (QSlider, QLabel, QRadioButton, QButtonGroup)
from PyQt5.QtGui import QWindow
from PyQt5 import QtGui
import ctypes
import numpy as np
import sys
from .data.files import Files
from .data.data import Data
from .data.geometry import Geometry
from .data.auto_geometry import create_geometry_files
from .data.traces import Traces
from .utilities.utilities import Utilities
from .plotting.refraPlot import Window
from .plotting.render import TRACE_STYLE
from .plotting.quit_dialog import QuitDialog, save_options, save_selected
from .version import APP_NAME

# # The next two lines may have to be modified:
# #  SYS_PATH is the folder where all python program files are located
# #  DIR0 is the folder where the data are located

# # Example of paths for programs and data on HZ desktop
# SYS_PATH = r"E:/Sources_2010/Python_programs"
# # DIR0 = r"E:/Seg2Dat/Fontaines-Salees/2021/2021-10-17_Profil5"
# # DIR0 = r"E:/Seg2Dat/Brigaud/Beaufremont"
# # DIR0 = r"E:/Seg2Dat/Feroes/Eidi_21_07_23"
# # DIR0 = r"E:/Seg2Dat/Erreurs/Chidozie"
# # DIR0 = r"E:/Seg2Dat/Campus_haut"
# # DIR0 = r"E:/Seg2Dat/Rouvres2"
# DIR0 = r"E:\Seg2Dat\Alina\L3_2024"

# # Example of paths for Linux
# # sys_path = r"/home/zeyen/src/Python"
# # DIR0 = r"/home/zeyen/Seismics/Fontaines_salees/2021-10-17_Profil5"

# if SYS_PATH not in sys.path:
#     sys.path.append(SYS_PATH)

# After "application finished", the process ends at the latest after this
# delay (milliseconds), even if an interactive loop still runs
EXIT_GRACE_MS = 3000


def hard_exit(code=0):
    """End the process now (output flushed): last resort after quitting."""
    print(f"{APP_NAME}: forced end of the process (an action was still "
          "waiting for the mouse)")
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.flush()
        except Exception:
            pass
    os._exit(code)


class Main(QtWidgets.QWidget):
    """
    Main class for PyRefra

    """

    @property
    def function(self):
        """Action running ("main" if none), e.g. "manual_pick"."""
        return self.__dict__.get("_function", "main")

    @function.setter
    def function(self, value):
        self.__dict__["_function"] = value
# Picking actions get the crosshair cursor on the seismogram. Before the
# data window exists, self.window is still the QWidget method window()
        window = self.__dict__.get("window")
        if window is not None and hasattr(window, "updatePickCursor"):
            window.updatePickCursor()

    def __init__(self, top, dir0=None):
        """
        Initialization of pyrefra Main class

        Parameters
        ----------
        top : str
            Base folder for program pyrefra
        dir0 : str, optional; default: None
            Data folder if given

        Returns
        -------
        None.

        """
        super(Main, self).__init__()

        self.function = "main"
        self.top = top
        try:
            os.chdir(dir0)
            self.dir0 = dir0
            self.dir_flag = True
            # self.sys_path = SYS_PATH
        except NameError:
            self.dir0 = None
            # self.sys_path = SYS_PATH
            pass

# Input data
        self.file_open()
# Initialize main frame widget
        self.window = Window(self)
        if len(self.geo.types) > 1:
            self.window.component.setEnabled(True)
# Check whether measured picks exist and if so, activate tomography button
        sp = sum(self.traces.npick)
        if sp > 0:
            self.window.Tomography.setEnabled(True)
            print(f"\n{sp} measured picks read")
# Initialize utility routines
        self.utilities = Utilities(self)
        QtWidgets.qApp.installEventFilter(self)
        # self.key_monitor = KeyMonitor()
        # QtWidgets.QApplication.instance().installEventFilter(self.key_monitor)

# Define actions for Menu buttons
# Actions for Menu File
        self.window.openFile.triggered.connect(self.file_open)
        self.window.Save_SEGY.triggered.connect(self.data.saveSEGY)
        self.window.Save_SU.triggered.connect(self.data.saveSU)
        self.window.Save_SEG2.triggered.connect(self.data.saveSEG2)
        self.window.Save_Bin.triggered.connect(self.data.saveBinary)
        self.window.Save_ASCII.triggered.connect(self.data.saveASCII)
        self.window.Save_headers.triggered.connect(self.data.saveHeader)
        self.window.Save_plot.triggered.connect(self.window.savePlot)
        self.window.quitAction.triggered.connect(self.close_app)
# Actions for menu Display
        self.window.originalDataScreen.triggered.connect(
            self.window.originalScreen)
        self.window.originalDataAll.triggered.connect(self.window.original)
        self.window.shotGather.triggered.connect(self.window.plotSG)
        self.window.fileGather.triggered.connect(self.window.plotFG)
        self.window.receiverGather.triggered.connect(self.window.plotRG)
        self.window.distanceGather.triggered.connect(self.window.plotDG)
        self.window.component.triggered.connect(self.window.chooseComponent)
        self.window.phaseAngles.triggered.connect(self.window.phasePlot)
        self.window.NumberOrder.triggered.connect(self.window.toggleNumber)
        self.window.zoom.triggered.connect(self.window.zooming)
        self.window.zoom_Out.triggered.connect(self.window.zoomOut)
        self.window.zoom_In.triggered.connect(self.window.zoomIn)
        self.window.zoom_Initial.triggered.connect(self.window.zoomIni)
        self.window.t_Norm.triggered.connect(self.window.tNorm)
        self.window.t_Gain.triggered.connect(self.window.tGain)
        self.window.d_Gain.triggered.connect(self.window.dGain)
        self.window.Agc.triggered.connect(self.window.AGC)
# Trace style: coloured traces, or thin black traces filled black (Sardine)
        self.window.trace_style = TRACE_STYLE
        self.window.plotMenu.addSeparator()
        self.window.BlackTraces = self.window.plotMenu.addAction(
            "Black traces (Sardine style)")
        self.window.BlackTraces.setCheckable(True)
        self.window.BlackTraces.setChecked(TRACE_STYLE == "black")
        self.window.BlackTraces.setToolTip(
            "Thin black traces with the positive part filled black; "
            "unchecked: coloured traces")
        self.window.BlackTraces.toggled.connect(self.window.setTraceStyle)
# Actions for menu Utilities
        self.window.Checker.triggered.connect(self.utilities.checkerboard)
        self.window.Envelopes.triggered.connect(self.utilities.envel)
        self.window.TauP.triggered.connect(self.utilities.tauP)
        self.window.falseCol.triggered.connect(self.utilities.falseColour)
        self.window.TraceSign.triggered.connect(self.window.traceSign)
        self.window.ChangeSign.triggered.connect(self.window.changeSign)
        self.window.Animation.triggered.connect(self.window.animateLine)
        self.window.Attenuation.triggered.connect(self.utilities.atten_amp)
        self.window.Pseudo_velocity.triggered.connect(self.utilities.pseudo)
        self.window.air_wave.triggered.connect(self.utilities.air_wave)
        if self.dim_flag == 2:
            self.window.choose_positions.setIconVisibleInMenu(True)
            self.window.choose_positions.setEnabled(True)
        self.window.choose_positions.triggered.connect(self.choose_traces)
# Actions for menu Picking
        self.window.ManualPicks.triggered.connect(self.window.pickManual)
        self.window.AmpPicks.triggered.connect(self.window.ampPicks)
        self.window.StaLta.triggered.connect(self.window.Sta_Lta)
        self.window.CorrelationPicks.triggered.connect(self.window.corrPick)
        self.window.MovePicks.triggered.connect(self.window.pickMove)
        self.window.Uncertainty_change.triggered.connect(
            self.window.uncertainty)
        self.window.erasePicks.triggered.connect(self.window.erase_Picks)
        self.window.plotAllPicks.triggered.connect(self.window.plotPickSection)
        self.window.PlotCalculatedTimes.triggered.connect(
            self.window.plotCalcPicks)
        if self.traces.calc_picks:
            self.window.PlotCalculatedTimes.setEnabled(True)
        self.window.StorePicks.triggered.connect(self.traces.storePicks)
        self.window.StoreGimli.triggered.connect(self.traces.saveGimli)
# Actions for menu Interpret (the menu is defined in refraWindow.ui)
        self.window.PModel.triggered.connect(self.utilities.pModel)
        self.window.SModel.triggered.connect(self.utilities.sModel)
        self.window.InterceptTimes.triggered.connect(
            self.utilities.interceptTimes)
        self.window.PlusMinus.triggered.connect(self.utilities.plusMinus)
        self.window.Tomography.triggered.connect(self.utilities.inversion)
        self.window.Checker.triggered.connect(self.utilities.checkerboard)
# Actions for menu Filter
        self.window.FrequencyFilter.triggered.connect(self.utilities.filterAll)
        self.window.FiltTrace.triggered.connect(self.utilities.filterTrace)
        self.window.Air_wave_fk.triggered.connect(self.utilities.airWaveFilter)
        self.window.Vel_filter.triggered.connect(self.utilities.velocityFilter)
        self.window.RevertOriginal.triggered.connect(
            self.window.revertToOriginal)
# Actions for menu Mute
        self.window.MuteTrace.triggered.connect(self.window.traceMute)
        self.window.MuteAir.triggered.connect(self.window.muteAir)
        self.window.MuteBefore.triggered.connect(self.window.muteBefore)
        self.window.MuteAfter.triggered.connect(self.window.muteAfter)
# Prepare dictionary for data sets to be plotted
        self.window.fig_dict = {}

# Allow for changing of data set to be plotted
        self.window.mplfigs.itemClicked.connect(self.window.changeFig)
        # self.window.Envelopes.setEnabled(True)

# Intercept CTL-C to exit in a controlled way
        signal(SIGINT, self.handler)
        self.all_traces = True
# Plot data of first shot point
        self.window.plotSG()

    def test_function(self):
        """
        Test whether a call is made from Main or from within another function.
        The test is done on the value of self.function, which should be "main".
        If the call comes from a function that has not been correctly finished,
        the program may return to tha function to finish it correctly or reset
        the value of self.function to "main" and leave the calling function in
        an uncontrolled way.

        If calling function is a picking function, it is not allowed to leave
        the function in an uncontrolled way, since this will dammage pick
        arrays.

        Returns
        -------
        bool
            True if call is done from Main or if self.function is reset to
            "main", False else.

        """
        if self.function == "inver":
            self.function = "main"
            return True
        if not self.function == "main":
            if "pick" in self.function:
                answer = QtWidgets.QMessageBox.warning(
                    None, "Warning",
                    f"You did not finish the action {self.function}\n"
                    + "Close and finish function correctly\n",
                    QtWidgets.QMessageBox.Close, QtWidgets.QMessageBox.Close)
            else:
                answer = QtWidgets.QMessageBox.warning(
                    None, "Warning",
                    f"You did not finish the action {self.function}\n"
                    + "Close and finish function correctly or\n"
                    + "Ignore and leave function uncontrolled\n",
                    QtWidgets.QMessageBox.Ignore | QtWidgets.QMessageBox.Close,
                    QtWidgets.QMessageBox.Close)
            if answer == QtWidgets.QMessageBox.Close:
                return False
            else:
                self.function = "main"
        return True


    def eventFilter(self, obj, event):
        """
        Function interprets keyboard events. It reacts only on key release !

        Parameters
        ----------
        obj : TYPE Object
            The object that contains the window where the cursor should be so
            the keystroke is captured, i.e. Main.window

        event : Qt event
            Any QT event, although only key-release events are treated.

        Returns
        -------
        None.

        """
# In main function, only "+" and "-" keys have a meaning, changing amplitude
        if (event.type() == QtCore.QEvent.KeyRelease and obj is self.window):
            if self.function == "main":
                if event.key() == 43:
                    self.window.changeAmp(1)
                    return True
                if event.key() == 45:
                    self.window.changeAmp(-1)
                    return True
# If Left arrow is pressed, choose next block to be plotted to the left
                if event.key() == 16777234:
                    self.window.nextBlock(-1)
                    return True
# If Right arrow is pressed, choose next block to be plotted to the right
                if event.key() == 16777236:
                    self.window.nextBlock(1)
                    return True
# X toggles the display of trace numbers at the cursor position
                if event.key() == QtCore.Qt.Key_X:
                    self.window.toggleHover()
                    return True
# X toggles the display of trace numbers at the cursor position
                if event.key() == QtCore.Qt.Key_X:
                    self.window.toggleHover()
                    return True
# in pickMove function, the keyboard arrows are checkes with possible SHFT
# and CTRL
# If Left arrow is pressed, choose next trace to the left
            elif self.function == "pick_move":
                if event.key() == 16777234:
                    self.window.shiftPickTrace(-1)
                    return True
# If Right arrow is pressed, choose next trace to the right
# If Up key is pressed, move pick upwards
                if event.key() == 16777236:
                    self.window.shiftPickTrace(1)
                    return True
# With shift by 10 samples
                if event.key() == 16777235:
                    if event.modifiers() & Qt.ShiftModifier:
                        self.window.movePick(10)
                        return True
# With CTRL by 1 milisecond
                    if event.modifiers() & Qt.ControlModifier:
                        nshift = 0.001/self.data.dt
                        self.window.movePick(nshift)
                        return True
#  Without modifier by 1 sample
                    else:
                        self.window.movePick(1)
# If Down key is pressed, move pick upwards
# With shift by 10 samples
                elif event.key() == 16777237:
                    if event.modifiers() & Qt.ShiftModifier:
                        self.window.movePick(-10)
                        return True
# With CTRL by 1 milisecond
                    if event.modifiers() & Qt.ControlModifier:
                        nshift = 0.001/self.data.dt
                        self.window.movePick(-nshift)
                        return True
# Without modifier by 1 sample
                    self.window.movePick(-1)
                    return True
# in pickMove function, the keyboard arrows are checkes with possible SHFT
# and CTRL
# If Left arrow is pressed, choose next trace to the left
            elif self.function == "change_pick_uncertainty":
                if event.key() == 16777234:
                    self.window.shiftPickTrace(-1)
                    return True
# If Right arrow is pressed, choose next trace to the right
                if event.key() == 16777236:
                    self.window.shiftPickTrace(1)
                    return True
# If Up key is pressed, move pick upwards
# With shift by 10 samples
                if event.key() == 16777235:
                    if event.modifiers() & Qt.ShiftModifier:
                        self.window.changeUnc(10)
                        return True
# With CTRL by 1 milisecond
                    if event.modifiers() & Qt.ControlModifier:
                        nshift = 0.001/self.data.dt
                        self.window.changeUnc(nshift)
                        return True
# Without modifier by 1 sample
                    self.window.changeUnc(1)
                    return True
# If Down key is pressed, move pick upwards
# With shift by 10 samples
                if event.key() == 16777237:
                    if event.modifiers() & Qt.ShiftModifier:
                        self.window.changeUnc(-10)
                        return True
# With CTRL by 1 milisecond
                    if event.modifiers() & Qt.ControlModifier:
                        nshift = 0.001/self.data.dt
                        self.window.changeUnc(-nshift)
                        return True
# Without modifier by 1 sample
                    self.window.changeUnc(-1)
                    return True
            if self.function == "vfilt":
                if self.window.verticalSlider.isVisible() and \
                        event.key() == 16777220:
                    self.window.verticalSlider.setVisible(False)
                    return True
        return QtWidgets.QWidget.eventFilter(self, obj, event)

    def file_open(self):
        """
        Gets the name of all data files to be treated, opens them dans stores
        the data in list st (one Stream per data file in class Data),
        distributes trace pointers into class Traces and checks whether
        measured and calculated picks are available in file picks.dat and
        picks_calc.dat respectively. If so, picks are distributed into the
        container for traces. In addition, the function reads geometry
        information from files shots.geo and receivers.geo and stores them in
        class Geometry.

        Returns
        -------
        None.

        """
        self.direction_start = np.array(["S", "SSW", "SW", "WSW", "W", "WNW",
                                         "NW", "NNW", "N", "NNE", "NE", "ENE",
                                         "E", "ESE", "SE", "SSE"], dtype=str)
        self.direction_end = np.array(["N", "NNE", "NE", "ENE", "E", "ESE",
                                       "SE", "SSE", "S", "SSW", "SW", "WSW",
                                       "W", "WNW", "NW", "NNW"], dtype=str)
        if os.path.exists("PyRefra.config") and\
                not os.path.exists("line.config"):
            os.rename('PyRefra.config', 'line.config')

        def get_config():
            """
            Read file line.config.
            For backward compatibility, if no keywords are found, lines are
            read in the following order: Title, start_direction, color. If a
            line is missing, default values are taken

            Returns
            -------
            flag : bool
                True if keywords were found, False else.
            answer : tuple with three items:
                answer[0] : str
                    plot title
                answer[1] : str
                    geographical direction of line start
                answer[2] : int
                    Acquisition dimension: 1 (line acquisition for 2D model) or
                    2 (acquisiton on 2D surface for 3D model)
            """
            title = ""
            start = ""
            dimension = 1
            flag = True
            with open("line.config", "r") as fo:
                lines = fo.readlines()
            for i, line in enumerate(lines):
                text = line.split("\n")[0]
                t = text.split(":")
                if len(t) < 2:
                    flag = False
                    if i == 0:
                        title = t[0]
                    elif i == 1:
                        start = t[0]
                    else:
                        color = bool(t[0])
                index = t[0].lower()
                if "title" in index:
                    title = t[1].strip()
                    continue
                if "start" in index:
                    start = t[1].strip()
                    continue
                if "dimension" in index:
                    dimension =  int(t[1])
            return flag, (title, start, dimension)


        if os.path.exists("line.config"):
            ok, answer = get_config()
        else:
            answer = ("", "", 1)
            ok = False
        if ok:
            self.dir_flag = True
            self.title = answer[0]
            print(f"Title: {self.title}")
            self.dir_start = answer[1]
            self.dim_flag = answer[2]
            self.config = True
            if len(np.where(self.direction_start == self.dir_start)[0]) > 0:
                self.dir_end = self.direction_end[
                        np.where(self.direction_start == self.dir_start)[0][0]]
                print(f"Profile direction: {self.dir_start}->{self.dir_end}")
            else:
                self.dir_start = ""
                self.dir_end = ""
                print("Profile direction in file line.config incorrect: "
                      + f"*{self.dir_start}*")
            print(f"Acquisition dimension is {self.dim_flag}D")
        else:
# If line.config exists but does not have keywords, the information is asked
# again in a dialog box, where the default entries are taken from the values
# found in line.config. This is done for backward compatibility. In this
# case, line.config is rewritten with the keywords.
            if len(answer[0]) > 0:
                name = answer[0]
            else:
                path = os.path.normpath(self.dir0)
                name = path.split(os.sep)[-1]
            if len(answer[1]) > 0:
                if len(np.where(self.direction_start == answer[1])[0]) > 0:
                    d_start = np.where(self.direction_start == answer[1])[0][0]
                else:
                    d_start = 0
            else:
                d_start = 0
            print("File line.config not found")
            results, ok_button = self.dialog(
                    ["General title (name of profile...)",
                     "Geographic direction of profile start",
                     self.direction_start, "Acquisition dimension (1 or 2)"],
                    ["e", "l", "b", "e"],
                    [name, None, d_start, 1], "Line configuration")
            if ok_button:
                self.title = results[0]
                self.dir_start = self.direction_start[int(results[2])]
                self.dir_end = self.direction_end[int(results[2])]
                try:
                    self.dim_flag = int(results[3])
                    if self.dim_flag < 1 or self.dim_flag > 2:
                        print("Dimension is not defined correctly. Must be 1 "
                              + f"or 2 but is {results[3]}\n Value set to 1")
                        self.dim_flag = 1
                except:
                    print("Dimension is not defined correctly. Must be 1 or 2"
                          + f"but is {results[3]}\n Value set to 1")
                    self.dim_flag = 1
                self.config = True
                with open("line.config", "w") as fo:
                    fo.write(f"Title: {self.title}\n")
                    fo.write(f"Start: {self.dir_start}\n")
                    fo.write(f"Dimension: {self.dim_flag}\n")
                print(f"{self.title}\n"
                      + f"Profile direction: {self.dir_start}->{self.dir_end}"
                      + f"Acquisition dimension is {self.dim_flag}D")
            else:
                self.title = self.dir0
                self.dir_start = ""
                self.dir_end = ""
                self.dim_flag = 1
                self.config = False
        self.files = Files(self.dir0)
# If receivers.geo or shots.geo is missing, propose to create it from the
# coordinates stored in the data headers
        create_geometry_files(self.files)
        self.function = "file_open"
        self.files.get_files()
        self.geo = Geometry()
        self.geo.readGeom()
        self.data = Data(self)
        self.data.readData(self.files)
        self.traces = Traces(self)
        self.traces_all = Traces(self)
        self.xrec = []
        self.yrec = []
        for rec in self.traces.rec_pt_dict.keys():
            self.xrec.append(self.geo.rec_dict[rec]["x"])
            self.yrec.append(self.geo.rec_dict[rec]["y"])
        self.xrec = np.array(self.xrec)
        self.yrec = np.array(self.yrec)
        self.xrec_min = self.xrec.min()
        self.xrec_max = self.xrec.max()
        self.yrec_min = self.yrec.min()
        self.yrec_max = self.yrec.max()
        self.xsht = []
        self.ysht = []
        for sht in self.traces.sht_pt_dict.keys():
            self.xsht.append(self.geo.sht_dict[sht]["x"])
            self.ysht.append(self.geo.sht_dict[sht]["y"])
        self.xsht = np.array(self.xsht)
        self.ysht = np.array(self.ysht)
        self.xsht_min = self.xsht.min()
        self.xsht_max = self.xsht.max()
        self.ysht_min = self.ysht.min()
        self.ysht_max = self.ysht.max()
        print("")
        self.function = "main"

    def choose_traces(self):
        self.function = "choose_traces"
        results, okButton = self.dialog(
            ["Shot positions", "All shots",
             "@0:xmin [m]", "@0:xmax [m]", "@0:ymin [m]", "@0:ymax [m]",
             "\n\nReceiver positions", "All receivers",
             "@0:xmin [m]", "@0:xmax [m]", "@0:ymin [m]", "@0:ymax [m]"],
            ["l", "C", "e", "e", "e", "e", "l", "C", "e", "e", "e", "e"],
            ["b", 0, self.traces.shots_xmin, self.traces.shots_xmax,
             self.traces.shots_ymin, self.traces.shots_ymax, "b", 0,
             self.traces.recs_xmin, self.traces.recs_xmax,
             self.traces.recs_ymin, self.traces.recs_ymax],
            "Choose shots and receivers")
        if not okButton:
            print("Choosing shot and receiver points abandoned")
            return
        if int(results[1]) < 0:
            shots_xmin = float(results[2])
            shots_xmax = float(results[3])
            shots_ymin = float(results[4])
            shots_ymax = float(results[5])
            if shots_xmin > self.xsht_max or shots_xmax < self.xsht_min or\
                    shots_ymin > self.ysht_max or shots_ymax < self.ysht_min:
                choice = QtWidgets.QMessageBox.warning(
                    None, "Warning",
                    "No shots in given range.\n"
                    f"Shots beween x=({self.xsht_min},{self.xsht_max}), "
                    f"y=({self.ysht_min},{self.ysht_max})",
                    QtWidgets.QMessageBox.Close)
                return
            all_shots_flag = False
        else:
            shots_xmin = self.traces.shots_xmin_all
            shots_xmax = self.traces.shots_xmax_all
            shots_ymin = self.traces.shots_ymin_all
            shots_ymax = self.traces.shots_ymax_all
            all_shots_flag = True
        if int(results[7]) < 0:
            recs_xmin = float(results[8])
            recs_xmax = float(results[9])
            recs_ymin = float(results[10])
            recs_ymax = float(results[11])
            if recs_xmin > self.xrec_max or recs_xmax < self.xrec_min or\
                    recs_ymin > self.yrec_max or recs_ymax < self.yrec_min:
                choice = QtWidgets.QMessageBox.warning(
                    None, "Warning",
                    "No receivers in given range.\n"
                    f"Receivers beween x=({self.xrec_min},{self.xrec_max}), "
                    f"y=({self.yrec_min},{self.yrec_max})",
                    QtWidgets.QMessageBox.Close)
                return
            self.all_traces = False
        else:
            recs_xmin = self.traces.recs_xmin_all
            recs_xmax = self.traces.recs_xmax_all
            recs_ymin = self.traces.recs_ymin_all
            recs_ymax = self.traces.recs_ymax_all
            self.all_traces = all_shots_flag
        self.traces = Traces(self,
            (shots_xmin, shots_xmax, shots_ymin, shots_ymax,
             recs_xmin, recs_xmax, recs_ymin, recs_ymax))
        pxmax = max(shots_xmax, recs_xmax)
        pymax = max(shots_ymax, recs_ymax)
        pxmin = max(shots_xmin, recs_xmin)
        pymin = max(shots_ymin, recs_ymin)
        if pxmax-pxmin >= pymax-pymin:
            self.geo.x_dir = True
        else:
            self.geo.x_dir = False
        self.function = "main"
        self.window.traces = self.traces
        self.utilities.traces = self.traces
        self.window.sg_flag = True
        self.window.fg_flag = False
        self.window.dg_flag = False
        self.window.rg_flag = False
        # for w in QtWidgets.QApplication.topLevelWidgets():
        #     if isinstance(w, QtWidgets.QMenu):
        #         w.close()
        # self.window.raise_()
        # self.window.activateWindow()
        self.window.plotSG()

    def refresh_shortcuts(self, window):
        """
        Reinstalls all keyboard shortcuts.

        Parameters
        ----------
        window : Class Window
            Main window where the menus are attached to

        Returns
        -------
        None
        """
        actions = window.findChildren(QtWidgets.QAction)
        for action in actions:
            shortcuts = action.shortcuts()
            if shortcuts:
                action.setShortcuts([])
                action.setShortcuts(shortcuts)

    def handler(self, signal_received, frame):
        """
        Handles CTRL-C key stroke

        Parameters
        ----------
        signal_received : CTRL-C keystroke
        frame : No idea

        Returns
        -------
        None.

        """
        self.close_app()

    def dialog(self, labels, types, values, title="Title"):
        """
          Wrapper for class Dialog. Two buttons are shown for finishing: Ok and
          Cancel

          Parameters
          ----------
          labels : list of strings
              Explanatory text put beside the fields foe data entrance.
              If values==None, label is interpreted as information/Warning text
              For a series of radiobuttons or Comboboxes, all corresponding labels
              are given as a list within the list.
          types : list of strings (length as labels).
              Possible values:
                  "c": to define a check box
                  "e": to define an editable box (lineEdit)
                  "l": To define a simple label, comment text
                  'r': to define a series of radiobuttons (the corresponding list
                       of labels is considered as one single label for the
                       numbering of labels, types and values)
                  "b": to define a combobox (dropdown menu)
            values (list, string, float or int): initial values for LineEdit
                - Initial values for LineEdit fields (float, int or str)
                - None for comboboxes
                - >0 for check box if it should be checked from the beginning,
                  0 else.
                - Number of radiobutton to be activated by default (natural
                  numbering, starting at 1, not at 0).
                - For labels, it may be "b" (bold text), "i" (italic) or anything
                  else, including None, for standard text.
          title : str, default: "Title"
              Title of the dialog box.

          -------
          results : list of bool
              Response of each data entrance field. Should be transformed to the
              needed data format (int, float...) in the calling function
              For radiobuttons, the returned value indicates the number of the
              active button (counting starts at 0). For checkboxes, the returned
              value is -1 if the box was not checked and the order at which
              the box was checked (starting at 0) if it has been checked (i.e. if
              a check box is the first one of a list of boxes that has been checked,
              the return value for this box is "0". If one other check box had been
              activated before this one, the return value is 1, etc)
          Dbutton: bool
              If True, "Apply" button has been pressed to finish dialog, if False
              "Cancel" button has been pressed.

        """
        from PyQt5.QtWidgets import QApplication
        from PyQt5 import QtCore
        import sys
        _ = QApplication(sys.argv)
        while True:
            c_flag = -1
            r_flag = -1
            lab = []
            typ = []
            val = []
            field = []
            radio = []
            check = []
            for i, t in enumerate(types):
                icolon = 0
                if t == "C":
                    lab.append(labels[i])
                    typ.append(t)
                    val.append(values[i])
                    field.append(i)
                    radio.append(None)
                    check.append(values[i])
                    c_flag = len(lab)-1
                    r_flag = -1
                elif t == "R":
                    lab.append(labels[i])
                    typ.append(t)
                    val.append(values[i])
                    field.append(i)
                    radio.append(values[i])
                    check.append(None)
                    r_flag = len(lab)-1
                    c_flag = -1
                else:
                    if r_flag > -1 and labels[i][0] == "@":
                        icolon = labels[i].index(":")
                        if icolon < 2:
                            print(f"Error: Field {i}: Colon missing")
                            _ = QtWidgets.QMessageBox.warning(
                                None, "Warning", "the radio button indicator is "
                                f"capitalized but field {i} does not start with @."
                                "\n\nCapitalization is removed.",
                                QtWidgets.QMessageBox.Close,
                                QtWidgets.QMessageBox.Close)
                            r_flag = -1
                            lab.append(labels[i])
                            typ.append(types[i])
                            val.append(values[i])
                            field.append(i)
                            radio.append(None)
                            check.append(None)
                            continue
                        index = int(labels[i][1:icolon])
                        icolon += 1
                        if val[r_flag] == index:
                            lab.append(labels[i][icolon:])
                            typ.append(types[i])
                            val.append(values[i])
                            field.append(i)
                            radio.append(None)
                            check.append(None)
                        continue
                    if c_flag > -1 and labels[i][0] == "@":
                        icolon = labels[i].index(":")
                        if icolon < 2:
                            print(f"Error: Field {i}: Colon missing")
                            _ = QtWidgets.QMessageBox.warning(
                                None, "Warning", "The check box indicator is "
                                f"capitalized but field {i} does not start with @."
                                "\n\nCapitalization is removed.",
                                QtWidgets.QMessageBox.Close,
                                QtWidgets.QMessageBox.Close)
                            r_flag = -1
                            lab.append(labels[i])
                            typ.append(types[i])
                            val.append(values[i])
                            field.append(i)
                            radio.append(None)
                            check.append(None)
                            continue
                        index = int(labels[i][1:icolon])
                        if val[c_flag] > 0:
                            vv = 1
                        else:
                            vv = 0
                        icolon += 1
                        if vv == index:
                            lab.append(labels[i][icolon:])
                            typ.append(types[i])
                            val.append(values[i])
                            field.append(i)
                            radio.append(None)
                            check.append(None)
                        continue
                    lab.append(labels[i][icolon:])
                    typ.append(types[i])
                    val.append(values[i])
                    field.append(i)
                    radio.append(None)
                    check.append(None)
                    c_flag = -1
                    r_flag = -1

            D = Dialog(lab, typ, val, title)
            result = D.exec_()
# For some reason, Dialog breaks all keyboard shortcuts. Install them again
            self.refresh_shortcuts(self.window)
            QtWidgets.qApp.installEventFilter(self)

            results = []
            for i in range(len(labels)):
                results.append(None)
            iline = 0
            lv = len(values)
            if lv > 0:
                for it, t in enumerate(typ):
                    if t.lower() == "e":
                        results[field[it]] = D.dlines[iline].text()
                        values[field[it]] = D.dlines[iline].text()
                        iline += 1
                    elif t.lower() == "r":
                        for i in range(len(lab[it])):
                            iline += 1
                            if D.rbtn[it][i].isChecked():
                                results[field[it]] = i
                                values[field[it]] = i+1
                    elif t.lower() == 'c':
                        results[field[it]] = D.ck_order[it]-1
                        if results[field[it]] < 0:
                            values[field[it]] = 0
                        else:
                            values[field[it]] = 1
                        iline += 1
                    elif t.lower() == "b":
                        results[field[it]] = D.combo[it].currentIndex()
                        iline += 1
                    else:
                        iline += 1
            if D.radio is False and D.check is False:
                break
            it = D.checked_field
            if D.radio:
                D.radio = False
                values[field[it]] = results[field[it]]+1
            if D.check:
                D.check = False
                if results[field[it]] < 0:
                    values[field[it]] = 0
                else:
                    values[field[it]] = results[field[it]]+1
        return results, D.Dbutton

    def close_app(self):
        """
        Finishes application (File > Quit, close button of the window,
        CTRL-C), after the dialog "Are you sure you want to quit?" in which
        the user chooses what to save:
            picks (picks.dat, picks.sgt), modified traces (muted or
            sign-inversed, receivers_modify.dat), the current plot, the
            intercept-time and plus-minus interpretations
        Then deletes the unneeded folder if tomography was calculated and
        closes the windows.

        Returns True if the application was closed, False if cancelled.
        """
        if getattr(self, "quitting", False):
            return False
        dlg = QuitDialog(save_options(self), self.window)
        choice = dlg.exec_()
        if choice == QuitDialog.SAVE_QUIT:
            errors = save_selected(self, dlg.selected())
            if errors:
                again = QtWidgets.QMessageBox.warning(
                    self.window, f"Quit {APP_NAME}",
                    "Some files could not be saved:\n\n" + "\n".join(errors)
                    + "\n\nQuit anyway?",
                    QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
                    QtWidgets.QMessageBox.No)
                if again != QtWidgets.QMessageBox.Yes:
                    return False
        if choice in (QuitDialog.SAVE_QUIT, QuitDialog.QUIT):
            self.quitting = True
            print("application finished")
            if self.utilities.w_tau:
                self.utilities.w_tau.close()
            if self.utilities.w_env:
                self.utilities.w_env.close()
            if self.utilities.w_tomo:
                self.utilities.w_tomo.close()
            if self.utilities.w_fcol:
                self.utilities.w_fcol.close()
            if self.utilities.w_amp:
                self.utilities.w_amp.close()
            if self.window.w_anim:
                self.window.w_anim.close()
            if self.window.w_picks:
                self.window.w_picks.close()
# Other windows that may have been opened (pseudo-velocities, checkerboard
# test, ShaVi model) and any figure opened through matplotlib.pyplot, so that
# no empty matplotlib window stays on the screen
            for name in ("w_pseudo", "w_check", "w_shavi"):
                w = getattr(self.utilities, name, None)
                if w is not None:
                    w.close()
            try:
                import matplotlib.pyplot as plt
                plt.close("all")
            except Exception:
                pass
            try:
                os.rmdir(self.utilities.path)
            except:
                pass
            self.window.close()
            QtWidgets.QApplication.quit()
            self.stop_interactive_loops()
# Safety net: an interactive loop of PyRefra that is still running keeps the
# process (and the terminal, e.g. Git Bash) blocked after "application
# finished". Its processEvents() still runs timers: end the process if it is
# still alive after a few seconds (picks and files are already saved).
            QtCore.QTimer.singleShot(EXIT_GRACE_MS, hard_exit)
            return True
        return False

    def stop_interactive_loops(self):
        """
        End the waiting loops of the interactive actions (picking, moving
        picks, rectangle, line, click waits: "while self.end is False:
        processEvents()"), which would otherwise keep running after the
        application has been closed.
        """
        for obj, flags in ((self.window, ("end", "released", "clicked")),
                           (self.utilities, ("end",))):
            for flag in flags:
                setattr(obj, flag, True)
        self.function = "main"


class Dialog(QtWidgets.QDialog):
    """
    Created on Tue Sep 13 12:50:26 2022
    @author: Hermann
    General purpose dialog box

    Input:
        parent (Class object):
            Certain values are needed from the parent class usually, the call
            will thus be:
                Dialog(self,labels,types,values,title)
        labels (list, string): labels explaining the different fields
            Explanatory text put beside the fields for data entrance.
            If values==None, label is interpreted as information/Warning text.
            For a series of Radiobuttons or Comboboxes, all corresponding
            labels are given as a list within the list. See descriptionof
            "types" for specific formats.
        types (list,string): In the order of "labels", indicates the type
            of field the label belongs to.  If labels[i] is itself  a list,
            this is considered as one single label. May have the following
            values:
            - "c": to define a check box;
            - "e": to define an editable box (lineEdit);
            - "l": To define a simple label, comment text;
            - "r": to define a series of radiobuttons (the corresponding list
              of labels is considered as one single label for the numbering of
              labels, types and values);
            - "b": to define a combobox (dropdown menu).

            For 'l', 'e' and 'b', capitalization does not matter. However for
            'c' and 'r' it does:
            For these two types, if capital letter is used, this means that the
            fields change when the corresponding button is clicked. Usually,
            one or more widgets will be added to the dialog box or removed from
            it. If this is the case, the label(s) (and type(s) and value(s)) of
            the optional fields must follow immediately the definition of the
            check box/radio button and the label must have the following form:
            @n:text. "@" is the sign for "optional", n is the value of the
            controlling button (may be several ciffers). The colon separates
            number and label text (itself is not written). For check box, n=0
            means that the optional field is activated if the combo box is
            deactivated, if n=1, the field is activated if the box is
            activated. For radio buttons, n is the number of the radio button
            (starting at 0) which must be checked for the optional field to be
            activated.
            Example:
                label="check", type="C", value=0
                label="@1:optional1", type="e", value=100.
                label="@1:optional2", type="e", value=-1.
                label="@0:no entry", type="l", value=None
            In this case, if the check box is checked, two lineEdit boxes will
            be shown with labels "optional1" and "optional2" and default values
            100. and -1. If the check box is unchecked, a text line will be
            shown "no entry". It is, however, not necessary to give a field for
            both cases (checked and unchecked). Usually, the optional
            fields will only be shown after checking a box.
        values (list, string, float or int): initial values for LineEdit
            - Initial values for LineEdit fields (float, int or str)
            - None or number of default field starting with 0 for comboboxes
            - >0 for check box if it should be checked from the beginning,
              0 or None else.
            - Number of radiobutton to be activated by default (natural
              numbering, starting at 1, not at 0).
            - For labels, it may be "b" (bold text), "i" (italic) or anything
              else, including None, for standard text.
        title (string): Title of the dialog window
                            Optional, default value: "Title"
    """
# Create window

    def __init__(self, labels, types, values=None, title="Title", parent=None):
        import numpy as np
        # super(Dialog, self).__init__()
        super().__init__(parent)
        nlab = len(labels)
        self.labels = labels
        self.types = types
        self.values = values
        self.ck_order = np.zeros(nlab, dtype=int)
        self.n_checked = 0
        self.Dfinish = False
        self.Dbutton = False
        self.dlabels = []
        self.dlines = []
        self.ckState = []
        self.ckb = []
        self.rbtn = []
        self.btngroup = []
        self.combo = []
        self.radio = False
        self.check = False
        nlab = len(self.types)
        for i in range(nlab):
            self.ckState.append(False)
        self.YesBtn = QtWidgets.QPushButton('Ok', self)
        self.YesBtn.move(10, 20*(nlab+3))
        self.CancelBtn = QtWidgets.QPushButton('Cancel', self)
        self.CancelBtn.move(150, 20*(nlab+3))
        self.mainLayout = QtWidgets.QGridLayout()
        self.setLayout(self.mainLayout)
        il_add = 0
        ilin = 0
        for i, t in enumerate(self.types):
            il = ilin + il_add
            if t.lower() == 'l':
                if self.values[i]:
                    if self.values[i].lower() == 'b':
                        self.dlabels.append(QtWidgets.QLabel
                                            ("<b>"+self.labels[i]+"</b>"))
                    elif self.values[i].lower() == 'i':
                        self.dlabels.append(QtWidgets.QLabel
                                            ("<i>"+self.labels[i]+"</i>"))
                    else:
                        self.dlabels.append(QtWidgets.QLabel(self.labels[i]))
                else:
                    self.dlabels.append(QtWidgets.QLabel(self.labels[i]))
                self.dlines.append(None)
                self.ckb.append(None)
                self.rbtn.append(None)
                self.btngroup.append(None)
                self.combo.append(None)
                self.mainLayout.addWidget(self.dlabels[ilin], il, 0, 1, 2)
                ilin += 1
            elif t.lower() == 'e':
                self.dlabels.append(QtWidgets.QLabel(self.labels[i]))
                self.dlines.append(QtWidgets.QLineEdit())
                self.ckb.append(None)
                self.rbtn.append(None)
                self.btngroup.append(None)
                self.combo.append(None)
                self.mainLayout.addWidget(self.dlabels[ilin], il, 0, 1, 1)
                self.mainLayout.addWidget(self.dlines[ilin], il, 1, 1, 1)
                try:
                    s = str(self.values[i])
                    self.dlines[-1].setText(s)
                except:
                    pass
                ilin += 1
            elif t.lower() == 'r':
                self.ckb.append(None)
                self.combo.append(None)
                self.rbtn.append([])
                self.btngroup.append(QtWidgets.QButtonGroup())
                rck = int(self.values[i])-1
                if rck < 0 or rck >= len(self.labels[i]):
                    rck = 0
                for ir, lab in enumerate(self.labels[i]):
                    self.dlabels.append(None)
                    self.dlines.append(None)
                    self.rbtn[i].append(QtWidgets.QRadioButton(lab))
                    self.rbtn[i][-1].setProperty("groupName", str(i))
                    self.btngroup[-1].addButton(self.rbtn[i][-1])
                    self.mainLayout.addWidget(self.rbtn[i][-1], il, 0, 1, 2)
                    if ir == rck:
                        self.rbtn[i][-1].setChecked(True)
                    else:
                        self.rbtn[i][-1].setChecked(False)
                    il += 1
                    ilin += 1
                if t == "R":
                    self.btngroup[-1].buttonClicked.connect(self.radio_checked)
            elif t.lower() == 'c':
                self.dlabels.append(None)
                self.dlines.append(None)
                self.rbtn.append(None)
                self.btngroup.append(None)
                self.combo.append(None)
                self.ckb.append(QtWidgets.QCheckBox(self))
                self.ckb[i].setText(self.labels[i])
                self.mainLayout.addWidget(self.ckb[i], il, 0, 1, 2)
                self.ckb[i].stateChanged.connect(self.checked)
                if values[i]:
                    self.ckb[i].setChecked(True)
                    self.ckState[i] = True
                    self.ck_order[i] = max(self.ck_order) + 1
                    self.check = False
                ilin += 1
            elif types[i].lower() == 'b':
                self.dlabels.append(None)
                self.dlines.append(None)
                self.ckb.append(None)
                self.rbtn.append(None)
                self.btngroup.append(None)
                self.combo.append(QtWidgets.QComboBox())
                for il, lab in enumerate(self.labels[i]):
                    self.combo[i].addItem(lab)
                ilin += 1
                self.mainLayout.addWidget(self.combo[i], ilin, 0, 1, 1)
                il_add += 1
        ilin += 2
        il = ilin + il_add
        self.mainLayout.addWidget(self.YesBtn, il, 0)
        self.mainLayout.addWidget(self.CancelBtn, il, 1)
        self.YesBtn.setDefault(True)
        self.YesBtn.clicked.connect(self.on_YesButton_clicked)
        self.CancelBtn.clicked.connect(self.on_CancelButton_clicked)
        self.setWindowFlags(QtCore.Qt.WindowStaysOnTopHint)
#        self.setModal(True)
        self.setWindowTitle(title)
        # self.show()

    def radio_checked(self, button):
        self.radio = True
        self.checked_field = int(button.property("groupName"))
        self.on_YesButton_clicked()

    def checked(self, checked):
        """
        Actions executed if a check box has changed its state.
        if a box has been checked, the function searches the one which was
        checked using self.ckState as indicator (this variable contains the
        state of all check boxes before the click) Its click-order is stored
        and self.ckState is changed. In addition, for check boxes, the
        explanation text is changed and the order of checking is indicated.
        If a box is unchecked, this is stored in self.ckState and the order
        numbers indicated are changed if necessary.

        Parameters
        ----------
        checked : QtWidget.QCheckBox.checkState
            state of a checkbox after clicking into it

        Returns
        -------
        None.

        """
        from PyQt5.QtCore import Qt
# If a check box is checked, search the one which has been checked and
# do necessary changes
# If self.ckb has None value, the corresponding entry is not a checkbox
        if checked == Qt.Checked:
            for i, ck in enumerate(self.ckb):
                if not ck:
                    continue
# If self.ckb.checkState is checked after click, set ckState to True and do
# changes
                if ck.checkState() == Qt.Checked:
                    self.ckState[i] = True
# If checkbox nr i was not checked, increase the number of checked boxes
#    (n_checked) and store the order of checkin in self.ck_order
                    if self.ck_order[i] == 0:
                        self.n_checked += 1
                        self.ck_order[i] = self.n_checked
# if checkboxis checked, change the label, indicating the order in which it was
#    checked.
                        # self.ckb[i].setText(f"{self.labels[i]} "
                        #                     f"({self.ck_order[i]})")
                        if self.types[i] == "C":
                            self.check = True
                            self.checked_field = i
                            self.on_YesButton_clicked()
                        # break
# If self.ckb.checkState is still unchecked, set ckState to Falsee
                else:
                    self.ckState[i] = False
# If click has unchecked a checkbox, do necessary changes
# If self.ckb has None value, the corresponding entry is not a checkbox
        else:
            for i, ck in enumerate(self.ckb):
                if not ck:
                    continue
# If self.ckb.checkState is still checked, set ckState to True
                if ck.checkState() == Qt.Checked:
                    self.ckState[i] = True
# If checkbox is no longer checked but it was (self.ckState), the unchecked box
#    is found
                else:
                    if self.ckState[i] is True:
                        self.ckState[i] = False
                        n = self.ck_order[i]
# reset ck_order to 0 (indicating also unchecked box)
                        self.ck_order[i] = 0
# Reset label to initial value (changes only for function "False_Color")
                        self.ckb[i].setText(self.labels[i])
# For all boxes that were checked later than the unchecked one, reduce their
#    checking order by 1
                        for j in range(len(self.ck_order)):
                            if self.ck_order[j] > n:
                                self.ck_order[j] -= 1
                                # self.ckb[j].setText(f"{self.labels[j]} "
                                #                     f"({self.ck_order[j]})")
                        self.n_checked -= 1
                        if self.types[i] == "C":
                            self.check = True
                            self.checked_field = i
                            self.on_YesButton_clicked()
                        # break
        self.show()

    def on_YesButton_clicked(self):
        from PyQt5.QtCore import Qt
        n_checked = 0
        for ck in self.ckb:
            if not ck:
                continue
            if ck.checkState() == Qt.Checked:
                n_checked += 1
        self.Dfinish = True
        self.Dbutton = True
        # self.close()
        self.accept()

    def on_CancelButton_clicked(self):
        self.Dfinish = True
        self.Dbutton = False
        # self.close()
        self.reject()


class Seg2_Slide(QtWidgets.QSlider):
    """
    Created on Mon Dec 28 12:50:26 2020
    @author: Hermann
    Funtion calls a slider to define cut-off velocity in an f-k spectrum
    A line indicating the actaul velocity with the value is plotted on the
    spectrum, following the slider.

    Input:
        parent class, should be self in the call
        Initial cut-off velocity [m/s]
    """

    def __init__(self, parent, pos_ini):
        super(Seg2_Slide, self).__init__()
#        vmin = -2000
        vmin = 0
        vmax = 2000
# In this application, the sliding bar is only called from the FK-filter module
# which is located in the Utility class. Therefore, "parent" is Main.utility.
        self.main = parent
        self.fig = self.main.window.fig_plotted
        self.figure = self.main.window.figs[self.fig]
# copy background picture
        self.background = self.figure.canvas.copy_from_bbox(self.figure.bbox)
        self.ax = self.main.window.axes[self.fig]
        self.setMouseTracking(True)
        self.position = pos_ini
# fmax_plot and kmax_plot are maximum frequency and spatial frequency plotted
#    in the window. xmax and ymax, as well as x and y are used for plotting the
#    f-k line of the actual cutting velocity
        self.xmax = self.main.kmax_plot
        self.ymax = self.main.fmax_plot
        y1 = self.xmax*abs(self.position)
        if y1 <= self.ymax:
            if self.position > 0:
                x = [0, self.xmax]
            else:
                x = [0, -self.xmax]
            y = [0, y1]
        else:
            x = [0, self.ymax/self.position]
            y = [0, self.ymax]
# xt and yt are the positions where to plot the actual velocity value beside
# the line [x,y]
        if self.position > 0:
            xt = x[1]-self.xmax*0.05
        else:
            xt = x[1]+self.xmax*0.25
        yt = y[1]-self.ymax*0.01
# Plot initial velocity and activate animated line in f-k plot
        self.line, = self.ax.plot(x, y)
        self.text = self.ax.text(xt, yt, f"{self.position:0.0f} m/s",
                                 ha='right', va='top', fontsize='xx-large')
        self.canvas = self.line.figure.canvas
        self.axl = self.line.axes
        self.axl.draw_artist(self.line)
        self.ax.draw_artist(self.text)
# Activate slider
        self.sld = QSlider(Qt.Horizontal, self)
        self.sld = self.main.window.verticalSlider
        self.sld.setVisible(True)
# Set the maximum available cutting velocity to arbitrary 2000 m/s
        self.sld.setRange(vmin, vmax)
        self.sld.setValue(int(pos_ini))
        self.sld.setTickPosition(QSlider.TicksBothSides)
        self.sld.setTickInterval(100)
        self.sld.setSingleStep(10)
        self.sld.setPageStep(100)
        self.label = QLabel(f"{int(vmin)}", self)
        self.label.setAlignment(Qt.AlignTop | Qt.AlignHCenter)
        self.sld.valueChanged.connect(self.updateLabel)
        self.sld.sliderReleased.connect(self.released)

    def updateLabel(self):
        """
        Rewrite label written along the velocity line

        Returns
        -------
        None.

        """
        self.label.setText(str(self.sld.value()))
        self.position = self.sld.value()
        y1 = self.xmax*abs(self.position)
        if y1 <= self.ymax:
            if self.position > 0:
                x = [0, self.xmax]
            else:
                x = [0, self.xmax]
            y = [0, y1]
        else:
            x = [0, self.ymax/self.position]
            y = [0, self.ymax]
        if self.position > 0:
            xt = x[1]-self.xmax*0.05
        else:
            xt = x[1]+self.xmax*0.25
        yt = y[1]-self.ymax*0.01
        self.text.set_position([xt, yt])
        self.text.set_text(f"{self.position:0.0f} m/s")
        self.axl = self.line.axes
        self.line.set_data(x, y)
        self.figure.canvas.restore_region(self.background)
        self.axl.draw_artist(self.line)
        self.ax.draw_artist(self.text)
        self.canvas.blit(self.axl.bbox)

    def released(self):
        """
        Close slider when mouse button released
        """
        self.sld.setVisible(False)


class KeyMonitor(QtCore.QObject):

    def eventFilter(self, obj, event):
        if event.type() in (
            QtCore.QEvent.KeyPress,
            QtCore.QEvent.KeyRelease
        ):
            print("KEY EVENT:",
                  event.type(),
                  event.key(),
                  event.modifiers(),
                  type(obj).__name__)

        return False