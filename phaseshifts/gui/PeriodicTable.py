#!/usr/bin/env python3
# encoding: utf-8
"""
atorb.py

@author: Liam Deacon

@contact: liam.m.deacon@gmail.com

@copyright: Copyright (C) 2014 Liam Deacon

@license: MIT License (see LICENSE file for details)

@summary: Periodic Table using Qt

"""

# pylint: disable=invalid-name,super-with-arguments,consider-using-f-string

# Import standard libraries
import os
import re
import sys
from collections import OrderedDict

from qtpy import API_NAME, QtCore, QtWidgets, uic

from phaseshifts._compat import renamed, warn_renamed
from phaseshifts.elements import ELEMENTS

# Load resources & local modules
from .. import elements

ELEMENTS_DICT = OrderedDict([(element.symbol, element.name) for element in ELEMENTS])


# Create a class for our main window
class PeriodicTableDialog(QtWidgets.QFrame):
    """Periodic table dialog class"""

    def __init__(self, parent=None, toggle=True):  # pylint: disable=unused-argument
        super(PeriodicTableDialog, self).__init__(parent)

        # Or more dynamically
        self.ui = uic.loadUi(os.path.join(os.path.dirname(__file__), "PeriodicTable.ui"), self)
        self.ui.show()

        self.selectedElement = "H"  # default is Hydrogen

        # self.init()
        self.initUi()

    # Overload exit event to write configuration before exiting app
    def closeEvent(self, event):  # pylint: disable=unused-argument
        print(self.selectedElement)
        sys.exit(0)

    # Setup extra UI elements
    def initUi(self):
        self.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)

        # Setup slots

        # set defaults for each element
        for i in range(1, len(elements.ELEMENTS)):
            symbol = elements.ELEMENTS[i].symbol
            element = elements.ELEMENTS[symbol]  # type: elements.Element

            config = re.sub(r"([spdf])", r"\1<sup>", element.eleconfig)
            config = config.replace(" ", "</sup>&nbsp;") + "</sup>"
            tooltip = ""
            tooltip = (
                tooltip
                + """
                <html>
                    <span style=" font-weight:600;">{name}</span><br/>
                    Z={protons}<br/>
                    {mass}&nbsp;amu<br/>
                    {config}<br/>
                    T<sub>melt</sub>={tmelt}&nbsp;K<br/>
                    T<sub>boil</sub>={tboil}&nbsp;K<br/>
                    &#961;={density}&nbsp;g/L<br/>
                    &#967;={eleneg}
                </html>""".format(
                    protons=element.protons,
                    name=element.name,
                    tmelt=element.tmelt,
                    tboil=element.tboil,
                    config=config,
                    mass=element.mass,
                    density=element.density,
                    eleneg=element.eleneg,
                )
            )

            button = getattr(self, "element_%i" % i)
            button.clicked.connect(self.buttonClick)
            button.setToolTip(tooltip)

    def buttonClick(self):
        self.selectedElement = elements.ELEMENTS[str(self.sender().text())]
        self.ui.labelMass.setText("""<html><sup>%.1f</sup></html>""" % float(self.selectedElement.mass))
        self.ui.labelZ.setText("""<html><sup>%s</sup></html>""" % self.selectedElement.protons)
        self.ui.labelElement.setText(
            """<html><head/><body><p><span style="
                                        font-size:12pt;">%s</span></p></body>
                                        </html>"""
            % self.selectedElement.symbol
        )


__getattr__ = renamed(__name__, {"elements_dict": (__name__ + ".ELEMENTS_DICT", lambda: ELEMENTS_DICT)})


def determineGuiFrontend():
    """Return the name of the Qt package. An old function, use qtpy.API_NAME."""
    warn_renamed("phaseshifts.gui.PeriodicTable.determineGuiFrontend", "qtpy.API_NAME")
    return API_NAME


def main():
    """Show only the periodic table. An old function, use PeriodicTableDialog."""
    warn_renamed("phaseshifts.gui.PeriodicTable.main", "phaseshifts.gui.PeriodicTable.PeriodicTableDialog")
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
    dialog = PeriodicTableDialog()  # noqa: F841 - the window must stay alive
    return app.exec_()
