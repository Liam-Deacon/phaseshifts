"""
The window for the settings.

Created on 31st January 2014.

@author: Liam Deacon

@contact: liam.deacon@diamond.ac.uk

@copyright: Copyright 2014 Liam Deacon

@license: MIT License

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, and to permit persons to whom the Software is furnished to
do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""

# pylint: disable=invalid-name,super-with-arguments,consider-using-f-string

import configparser
import io
import os
import sys
from time import gmtime, strftime

from qtpy import PYSIDE6, QtCore, QtWidgets, uic

from ..utils import write_text
from .settings import (
    ERROR_LOADING_CONFIG,  # noqa: F401 - an old name of this module
    Settings,
    load_options,
    read_config,
    text_for_file,
)

ERROR_TITLE = "Error!"
UNABLE_CREATE_DIR = "Unable to create directory '%s'"


def _load_pyside6_ui(dialog, path):
    """Transfer the loaded form to its real dialog without an unsafe base instance."""
    source = uic.loadUi(path)
    if source is None:
        raise RuntimeError("Unable to load SettingsDialog.ui")
    try:
        if not isinstance(source, QtWidgets.QDialog) or source.layout() is None:
            raise RuntimeError("SettingsDialog.ui needs a dialog with a root layout")
        dialog.setObjectName(source.objectName())
        dialog.setWindowTitle(source.windowTitle())
        dialog.setWindowIcon(source.windowIcon())
        dialog.resize(source.size())
        dialog.setLayout(source.layout())
        for name in (
            "buttonBoxApply",
            "buttonBoxSave",
            "checkDelete",
            "checkLog",
            "checkRelativistic",
            "checkWriteFiles",
            "comboFormat",
            "comboMethod",
            "comboPath",
            "lineLogFile",
            "lineWritePath",
            "radioCavendish",
            "radioRelativistic",
            "radioWilliams",
            "spinAlpha",
            "spinEch",
            "spinExchange",
            "spinGrid",
            "spinMixing",
            "spinMuffinTinZero",
            "spinRelic",
            "spinTolerence",
            "toolLogFile",
            "toolWritePath",
        ):
            child = dialog.findChild(QtWidgets.QWidget, name)
            if child is None or hasattr(dialog, name):
                raise RuntimeError(f"Missing or conflicting widget {name} in SettingsDialog.ui")
            setattr(dialog, name, child)
    finally:
        source.deleteLater()
    return dialog


class SettingsDialog(QtWidgets.QDialog):
    """Dialog class for updating sequences."""

    def __init__(self, parent=None):
        super().__init__(parent)

        # dynamically load ui
        path = os.path.join(os.path.dirname(__file__), "SettingsDialog.ui")
        self.ui = _load_pyside6_ui(self, path) if PYSIDE6 else uic.loadUi(path, self)

        # settings default
        self.settings = Settings()

        # initialise ui
        self.initUi()

        self.ui.show()

    def initUi(self):
        """Initialise user interface."""
        # Setup slots and signals
        self.ui.spinGrid.valueChanged.connect(self.updateGrid)
        self.ui.spinMixing.valueChanged.connect(self.updateMixing)
        self.ui.spinTolerence.valueChanged.connect(self.updateTolerence)
        self.ui.spinEch.valueChanged.connect(self.updateEch)
        self.ui.spinRelic.valueChanged.connect(self.updateRelic)
        self.ui.spinExchange.valueChanged.connect(self.updateExchange)
        self.ui.checkRelativistic.stateChanged.connect(self.updateRelativistic)
        self.ui.comboMethod.currentIndexChanged.connect(self.updateMethod)
        self.ui.checkWriteFiles.stateChanged.connect(self.updateWriteFiles)
        self.ui.checkDelete.stateChanged.connect(self.updateDeleteFiles)
        self.ui.checkLog.stateChanged.connect(self.updateLogging)
        self.ui.comboPath.currentIndexChanged.connect(self.updateWritePath)
        self.ui.lineWritePath.editingFinished.connect(self.updateWritePath)
        self.ui.toolWritePath.pressed.connect(self.getWritePath)
        self.ui.lineLogFile.editingFinished.connect(self.updateLogPath)
        self.ui.toolLogFile.pressed.connect(self.getLogPath)
        self.ui.buttonBoxSave.clicked[QtWidgets.QAbstractButton].connect(self.adjustSettings)
        self.ui.buttonBoxApply.clicked[QtWidgets.QAbstractButton].connect(self.adjustSettings)

        self.ui.spinAlpha.valueChanged.connect(self.updateAlpha)
        self.ui.spinMuffinTinZero.valueChanged.connect(self.updateNh)
        self.ui.radioCavendish.clicked.connect(self.updatePhaseMethod)
        self.ui.radioWilliams.clicked.connect(self.updatePhaseMethod)
        self.ui.radioRelativistic.clicked.connect(self.updatePhaseMethod)
        self.ui.comboFormat.currentIndexChanged.connect(self.updateFormat)

        self.resetSettings()

    def adjustSettings(self, button):
        """Determine whether to apply settings and respond accordingly."""
        action = str(button.text()).lower()
        if action == "apply":
            # apply settings, but do not close dialog
            self.applySettings()

        elif action == "cancel":
            # do not apply settings & close dialog
            self.ui.close()

        elif action == "reset":
            self.resetSettings()

        elif action == "ok":
            self.ui.close()

        elif action == "open":
            # open settings ini file
            self.loadConfig()

        elif action == "save":
            # save settings ini file
            self.saveConfig()

    def applySettings(self):
        """Update Settings class."""
        self.settings = Settings(
            grid=self.ui.spinGrid.value(),
            mixing=self.ui.spinMixing.value(),
            tolerence=self.ui.spinTolerence.value(),
            ech=self.ui.spinEch.value(),
            relic=self.ui.spinRelic.value(),
            atorb_exchange=self.ui.spinExchange.value(),
            relativistic_atorb=self.ui.checkRelativistic.isChecked(),
            write_files=self.ui.checkWriteFiles.isChecked(),
            delete_files_after_use=self.ui.checkDelete.isChecked(),
            filepath=str(self.ui.lineWritePath.text()),
            mufpot_exchange=self.ui.spinAlpha.value(),
            mufpot_nh=self.ui.spinMuffinTinZero.value(),
            phsh_method=self.phaseMethod,
            phsh_format=str(self.ui.comboFormat.currentText()),
            logfile=str(self.ui.lineLogFile.text()),
            logging=self.ui.checkLog.isChecked(),
        )

    def getLogPath(self):
        """Use file dialog to set path to log file."""
        logfile, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save Log File...", "log.txt", "Text document (*.txt)")

        if logfile != "":  # check for empty path
            if os.path.isfile(logfile):
                reply = QtWidgets.QMessageBox.warning(
                    self,
                    "Warning!",
                    "File already exists! Do you wish to overwrite?",
                    QtWidgets.QMessageBox.Yes,
                    QtWidgets.QMessageBox.No,
                )
                if reply == QtWidgets.QMessageBox.No:
                    # get current time-stamp
                    timestamp = strftime("%Y-%m-%d_%H%M", gmtime())
                    logfile, extension = os.path.splitext(logfile)
                    # append time-stamp to filename
                    logfile = logfile + "_" + timestamp + extension

            elif not os.path.exists(os.path.dirname(logfile)):
                # no parent directory
                reply = QtWidgets.QMessageBox.warning(
                    self,
                    "Warning!",
                    "'%s' directory does not exist! " "Do you wish to create it?" % os.path.dirname(logfile),
                    QtWidgets.QMessageBox.Yes,
                    QtWidgets.QMessageBox.No,
                )
                if reply == QtWidgets.QMessageBox.Yes:
                    # create parent directory
                    os.makedirs(os.path.dirname(logfile))
                else:
                    return  # do not modify log file

            self.ui.lineLogFile.setText(logfile)

    def loadConfig(self):
        """Load the settings from a file."""
        default = os.path.join(
            str(QtCore.QStandardPaths.standardLocations(QtCore.QStandardPaths.StandardLocation.AppConfigLocation)[0]),
            ".phaseshifts",
            "config.ini",
        )
        filepath, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Open ini file...", default)

        if filepath == "":
            return  # user abort

        try:
            config = read_config(filepath)
        except (OSError, UnicodeError, configparser.Error) as err:
            QtWidgets.QMessageBox.critical(self, ERROR_TITLE, "Unable to read ini file '%s'\n\n%s" % (filepath, err))
            return

        load_options(
            config,
            "GENERAL",
            {
                "write_files": (bool, self.ui.checkWriteFiles.setChecked),
                "delete_files": (bool, self.ui.checkDelete.setChecked),
                "path": (str, self.ui.lineWritePath.setText),
                "logging": (bool, self.ui.checkLog.setChecked),
                "logfile": (str, self.ui.lineLogFile.setText),
            },
        )
        load_options(
            config,
            "ATORB",
            {
                "grid": (int, self.ui.spinGrid.setValue),
                "mixing": (float, self.ui.spinMixing.setValue),
                "tolerence": (float, self.ui.spinTolerence.setValue),
                "ech": (float, self.ui.spinEch.setValue),
                "relic": (float, self.ui.spinRelic.setValue),
                "exchange": (float, self.ui.spinExchange.setValue),
                "relativistic": (bool, self.ui.checkRelativistic.setChecked),
            },
        )
        load_options(
            config,
            "PHASESHIFTS",
            {
                "alpha_exchange": (float, self.ui.spinAlpha.setValue),
                "phase_method": (str, self.updatePhaseMethod),
                "nh": (int, self.ui.spinMuffinTinZero.setValue),
                "phase_format": (str, self.updateFormat),
            },
        )

    def saveConfig(self):
        """Save the settings to a file."""
        config = configparser.ConfigParser(interpolation=None)  # a path can have the sign %
        default = os.path.join(
            str(QtCore.QStandardPaths.standardLocations(QtCore.QStandardPaths.StandardLocation.AppConfigLocation)[0]),
            ".phaseshifts",
            "config.ini",
        )
        filepath, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save ini file...", default)

        if filepath == "":
            return  # user abort

        # try to create parent directory if it doesn't exist
        if not os.path.exists(os.path.dirname(filepath)):
            try:
                os.makedirs(os.path.dirname(filepath))
            except OSError:
                QtWidgets.QMessageBox.critical(self, ERROR_TITLE, UNABLE_CREATE_DIR % os.path.dirname(filepath))
                return

        config.add_section("GENERAL")
        config.add_section("ATORB")
        config.add_section("PHASESHIFTS")
        config.add_section("HISTORY")

        atorb_dict = {
            "grid": self.ui.spinGrid.value(),
            "mixing": self.ui.spinMixing.value(),
            "tolerence": self.ui.spinTolerence.value(),
            "ech": self.ui.spinEch.value(),
            "relic": self.ui.spinRelic.value(),
            "method": self.ui.comboMethod.currentText(),
            "exchange": self.ui.spinExchange.value(),
            "relativistic": self.ui.checkRelativistic.isChecked(),
        }

        general_dict = {
            "write_files": self.ui.checkWriteFiles.isChecked(),
            "delete_files": self.ui.checkDelete.isChecked(),
            "path": self.ui.lineWritePath.text(),
            "logging": self.ui.checkLog.isChecked(),
            "logfile": self.ui.lineLogFile.text(),
        }

        phsh_dict = {
            "alpha_exchange": self.ui.spinAlpha.value(),
            "phase_method": self.phaseMethod,
            "nh": self.ui.spinMuffinTinZero.value(),
            "phase_format": self.ui.comboFormat.currentText(),
        }

        for option in atorb_dict:
            value = atorb_dict.get(option)
            config.set("ATORB", option, str(value))

        for option in general_dict:
            value = general_dict.get(option)
            config.set("GENERAL", option, text_for_file(str(value)))

        for option in phsh_dict:
            value = phsh_dict.get(option)
            config.set("PHASESHIFTS", option, str(value))

        try:
            configfile = io.StringIO()
            config.write(configfile)
            write_text(filepath, configfile.getvalue(), encoding="utf-8")
        except OSError:
            QtWidgets.QMessageBox.critical(self, ERROR_TITLE, "Unable to write settings file '%s'" % filepath)

    def getWritePath(self):
        """Use file dialog to set path to generated files."""
        path = str(
            QtWidgets.QFileDialog.getExistingDirectory(self, "Specify File Directory", self.ui.lineWritePath.text())
        )

        if path != "":  # check for empty path
            if not os.path.exists(path):
                reply = QtWidgets.QMessageBox.warning(
                    self,
                    "Warning!",
                    "'%s' directory does not exist! " "Do you wish to create it?" % path,
                    QtWidgets.QMessageBox.Yes,
                    QtWidgets.QMessageBox.No,
                )
                if reply == QtWidgets.QMessageBox.Yes:
                    try:
                        os.makedirs(path)
                    except OSError:
                        QtWidgets.QMessageBox.critical(self, ERROR_TITLE, UNABLE_CREATE_DIR % path)
                        return
                else:
                    return  # do not create directory, nor store new path

            self.ui.lineWritePath.setText(path)

    def resetSettings(self):
        # reset to original values
        self.ui.spinGrid.setValue(self.settings.grid)
        self.ui.spinMixing.setValue(self.settings.mixing)
        self.ui.spinTolerence.setValue(self.settings.tolerence)
        self.ui.spinEch.setValue(self.settings.ech)
        self.ui.spinRelic.setValue(self.settings.relic)
        self.ui.spinExchange.setValue(self.settings.atorb_exchange)
        self.ui.checkRelativistic.setChecked(self.settings.relativistic_atorb)

        # debugging
        self.ui.checkWriteFiles.setChecked(self.settings.write_files)
        self.ui.checkDelete.setChecked(self.settings.delete_files_after_use)
        self.ui.lineWritePath.setText(self.settings.filepath)
        self.ui.lineLogFile.setText(self.settings.logfile)
        self.ui.checkLog.setChecked(self.settings.logging)

        # muffin-tin potential and phase shifts
        self.updatePhaseMethod(method=self.settings.phsh_method)
        self.updateFormat(formatting=self.settings.phsh_format)
        self.ui.spinAlpha.setValue(self.settings.mufpot_exchange)
        self.ui.spinMuffinTinZero.setValue(self.settings.mufpot_nh)

    def updateAlpha(self):
        """Update Hartree exchange term for muffin tin potential."""
        self.alpha = self.sender().value()

    def updateDeleteFiles(self):
        """Update whether to delete files when done."""
        self.deleteFiles = self.sender().isChecked()

    def updateEch(self):
        """Update atorb ech value."""
        self.ech = self.sender().value()

    def updateExchange(self):
        """Update exchange correlation value and show its method."""
        self.exchange = self.ui.spinExchange.value()
        method = 0 if self.exchange == 0.0 else 1 if self.exchange > 0.0 else 2
        self.ui.comboMethod.blockSignals(True)  # else updateMethod() replaces the value by the usual one of the method
        self.ui.comboMethod.setCurrentIndex(method)
        self.ui.comboMethod.blockSignals(False)

    def updateFormat(self, formatting=None):
        """Update formatting of phase shift files."""
        if isinstance(self.sender(), QtWidgets.QComboBox):
            self.format = self.sender().currentText()
            return

        if isinstance(formatting, str):
            for i in range(self.ui.comboFormat.count()):
                if formatting == self.ui.comboFormat.itemText(i):
                    self.ui.comboFormat.setCurrentIndex(i)
                    return

            sys.stderr.write("Invalid phaseshift format '%s'\n" % formatting)
            sys.stderr.flush()

    def updateGrid(self):
        """Update atorb grid value."""
        self.grid = self.sender().value()

    def updateLogging(self):
        """Update whether to store logs to file or to stdout."""
        self.logging = self.sender().isChecked()
        self.ui.lineLogFile.setEnabled(self.logging)
        self.ui.toolLogFile.setEnabled(self.logging)

    def updateLogPath(self):
        """Update path to log file."""
        self.logfile = self.sender().text()

    def updateMethod(self):
        """Update calculation method (LDA, xalpha...)."""
        if self.sender().currentText() == "Hartree-Fock":
            self.ui.spinExchange.setValue(0.0)

        elif self.sender().currentText() == "LDA":
            self.ui.spinExchange.setValue(1.0)

        elif self.sender().currentText() == "xalpha":
            self.ui.spinExchange.setValue(-1.0)

    def updateMixing(self):
        """Update atorb mixing value."""
        self.mixing = self.sender().value()

    def updateNh(self):
        """Update term for estimating muffin tin zero."""
        self.nh = self.sender().value()

    def updatePhaseMethod(self, method=None):
        """Update method for calculating phase shifts."""
        if isinstance(self.sender(), QtWidgets.QRadioButton):
            self.phaseMethod = str(self.sender().text())
            return

        # manual update using str
        if isinstance(method, str):
            method = str(method).capitalize()
            if method == str(self.ui.radioCavendish.text()):
                self.phaseMethod = method
                self.ui.radioCavendish.click()
            elif method == str(self.ui.radioWilliams.text()):
                self.phaseMethod = method
                self.ui.radioWilliams.click()
            elif method == str(self.ui.radioRelativistic.text()):
                self.phaseMethod = method
                self.ui.radioRelativistic.click()
            else:
                sys.stderr.write("Invalid phase shift method '%s'\n" % method)
                sys.stderr.flush()

    def updateRelativistic(self):
        """Update whether atorb calculations are relativistic."""
        self.relativistic = self.sender().isChecked()

    def updateRelic(self):
        """Update Relic level value."""
        self.relic = self.sender().value()

    def updateTolerence(self):
        """Update atorb tolerance value."""
        self.tolerence = self.sender().value()

    def updateWriteFiles(self):
        """Update whether to permanently store intermediate files."""
        self.writeFiles = self.sender().isChecked()
        self.ui.checkDelete.setEnabled(self.writeFiles)
        self.ui.comboPath.setEnabled(self.writeFiles)
        self.ui.toolWritePath.setEnabled(self.writeFiles)
        self.ui.lineWritePath.setEnabled(self.writeFiles)

    def updateWritePath(self):
        """Update directory where intermediate files will be stored."""
        path = self.ui.lineWritePath.text()
        if isinstance(self.sender(), QtWidgets.QComboBox):
            text = str(self.sender().currentText()).upper()
            app = "phaseshifts"
            if text == "DOCUMENTS":
                path = os.path.join(
                    str(
                        QtCore.QStandardPaths.standardLocations(
                            QtCore.QStandardPaths.StandardLocation.DocumentsLocation
                        )[0]
                    ),
                    app,
                )
            elif text == "APPDATA":
                path = os.path.join(
                    str(
                        QtCore.QStandardPaths.standardLocations(QtCore.QStandardPaths.StandardLocation.AppDataLocation)[
                            0
                        ]
                    ),
                    app,
                )
            elif text == "TEMP":
                path = os.path.join(
                    str(
                        QtCore.QStandardPaths.standardLocations(QtCore.QStandardPaths.StandardLocation.TempLocation)[0]
                    ),
                    app,
                )
            elif text == "HOME":
                app = "." + str(app)
                path = os.path.join(
                    str(
                        QtCore.QStandardPaths.standardLocations(QtCore.QStandardPaths.StandardLocation.HomeLocation)[0]
                    ),
                    app,
                )
            else:  # enable custom path
                path = os.path.join(".", app)

        path = os.path.abspath(os.path.expandvars(path))

        # try to write path if it doesn't already exist
        if not os.path.exists(path):
            try:
                os.makedirs(path)
            except OSError:
                QtWidgets.QMessageBox.critical(self, ERROR_TITLE, UNABLE_CREATE_DIR % path)
                return

        self.ui.lineWritePath.setText(path)
        self.writePath = path
