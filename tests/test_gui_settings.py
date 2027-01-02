"""The settings of the graphical program. No text from a settings file or from a tree is run as code."""

import configparser
import re

import pytest

from phaseshifts.gui.settings import Settings, load_options, read_config, text_for_file

CODE = "__import__('pathlib').Path('was_run').touch()"
FILE = """
[GENERAL]
write_files = True
delete_files = False
path = C:\\Users\\new "folder"
logging = False
logfile = log.txt
[ATORB]
grid = 1500
mixing = 0.25
tolerence = 0.0001
ech = 50
relic = 1
exchange = 1.0
relativistic = False
[PHASESHIFTS]
alpha_exchange = 0.5
phase_method = Cavendish
nh = 12
phase_format = CLEED
"""


@pytest.fixture(autouse=True)
def folder(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    yield
    assert not (tmp_path / "was_run").exists()


def load(text, kind):
    """Return the values which the window gets for this text in the file."""
    config, values = configparser.ConfigParser(), []
    config.read_string("[PART]\nname = %s\n" % text)
    load_options(config, "PART", {"name": (kind, values.append)})
    return values


@pytest.mark.parametrize(
    "text, kind, value",
    [
        ("True", bool, True),
        ("False", bool, False),
        ("0", bool, False),
        ("1500", int, 1500),
        ("1e3", int, 1000),
        ("-0.5", float, -0.5),
        ("'2.5'", float, 2.5),
        ('C:\\new "x"', str, 'C:\\new "x"'),
        (CODE, str, CODE),
    ],
)
def test_values(text, kind, value):
    assert load(text, kind) == [value]
    assert type(load(text, kind)[0]) is kind


@pytest.mark.parametrize("text", [CODE, "1) or %s or (1" % CODE, "true", "one", "", "[]", "None", "''"])
@pytest.mark.parametrize("kind", [bool, int, float])
def test_code_and_wrong_values_are_a_message(text, kind, capsys):
    assert load(text, kind) == []
    assert capsys.readouterr().err.startswith("Error loading name in config file - ")


@pytest.mark.parametrize("text", ["'False'", "2", "1e3"])
def test_a_truth_value_is_true_or_false(text, capsys):
    """The text 'False' was read as True."""
    assert load(text, bool) == []
    assert "is not True or False" in capsys.readouterr().err


# paths with the signs of the settings file, of Python and of other languages
TEXTS = [
    "",
    ".",
    "50% done",
    "%USERPROFILE%\\new",
    "%(grid)s",
    "$HOME/a",
    "~/a b",
    "# a",
    ";a",
    "[a]",
    "a = b: c",
    "a ; b",
]
TEXTS += [
    " a",
    "a ",
    "\ta",
    "a\nb = c",
    "a\r",
    "\xa0a",
    "'a'",
    '"a"',
    '"C:\\new"',
    "'",
    "''",
    "''" + "'a",
    "ö/λ/原子",
    "True",
    CODE,
]


@pytest.mark.parametrize("text", TEXTS)
def test_a_text_comes_back_the_same(text, tmp_path, capsys):
    config, values = configparser.ConfigParser(interpolation=None), []
    config["PART"] = {"name": text_for_file(text), "last": "1"}
    with open("own.ini", "w", encoding="utf-8") as handle:
        config.write(handle)
    load_options(read_config("own.ini"), "PART", {"name": (str, values.append), "last": (int, values.append)})
    assert values == [text, 1] and capsys.readouterr().err == ""


@pytest.mark.parametrize("text", ['"C:\\old"', "'C:\\new'", '"a"', '"a', '"a", "b"', "'a'", "'a"])
def test_quotation_marks_in_a_file_from_an_editor_stay(text):
    assert load(text, str) == [text]


def test_a_wrong_value_does_not_stop_the_others(capsys):
    config, values = configparser.ConfigParser(), []
    config.read_string("[PART]\nfirst = x\nlast = 2\n")
    load_options(config, "PART", {name: (int, values.append) for name in ("first", "missing", "last")})
    assert values == [2]
    assert capsys.readouterr().err.count("Error loading") == 2


def test_settings():
    settings = Settings(grid=500, colour="red")
    assert (settings.grid, settings.mixing, settings.phsh_method, settings.colour) == (500, 0.5, "Relativistic", "red")
    assert set(settings.members_dict) <= set(vars(settings))
    settings.update(grid=700, mixing=1, colour="blue", logging=False)
    assert (settings.grid, settings.mixing, settings.colour, settings.logging) == (700, 0.5, "blue", False)
    settings.update(grid="800", colour=3)  # another type changes nothing
    assert (settings.grid, settings.colour) == (700, "blue")
    with pytest.raises(TypeError, match="no setting with the name 'color'"):
        settings.update(color="red")


# ---------------------------------------------------------------------------------------------------------------------
# with Qt


@pytest.fixture
def qt(monkeypatch):
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    widgets = pytest.importorskip("qtpy.QtWidgets", reason="needs Qt", exc_type=ImportError)
    monkeypatch.setattr(widgets.QMessageBox, "critical", lambda *args: pytest.fail(str(args[1:])))
    application = widgets.QApplication.instance() or widgets.QApplication([])
    yield widgets
    application.processEvents()


@pytest.fixture
def dialog(qt):
    from phaseshifts.gui.SettingsDialog import SettingsDialog

    return SettingsDialog()


def values(dialog):
    dialog.applySettings()
    return {name: getattr(dialog.settings, name) for name in dialog.settings.members_dict}


def test_the_dialog_is_the_form_and_closes_as_one(qt):
    from qtpy import QtCore

    from phaseshifts.gui.SettingsDialog import SettingsDialog

    parent = qt.QWidget()
    dialog = SettingsDialog(parent=parent)
    qt.QApplication.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
    assert dialog.ui is dialog and dialog.parent() is parent
    assert dialog.windowTitle() == "Settings"
    assert dialog.ui.spinGrid.window() is dialog
    dialog.ui.spinGrid.setValue(1500)
    assert dialog.grid == 1500 and values(dialog)["grid"] == 1500
    finished = []
    dialog.finished.connect(finished.append)
    watchdog = QtCore.QTimer(dialog)
    watchdog.setSingleShot(True)
    timed_out = []
    watchdog.timeout.connect(lambda: timed_out.append(True))
    watchdog.timeout.connect(dialog.reject)
    watchdog.start(2000)
    QtCore.QTimer.singleShot(0, dialog.ui.close)
    try:
        result = dialog.exec_()
    finally:
        watchdog.stop()
    assert not timed_out and finished == [result]


def test_open_and_save_a_settings_file(qt, dialog, tmp_path, monkeypatch, capsys):
    """The dialog of Qt returns the name and the filter."""
    (tmp_path / "old.ini").write_text(FILE)
    monkeypatch.setattr(qt.QFileDialog, "getOpenFileName", lambda *args: (str(tmp_path / "old.ini"), "All files (*)"))
    monkeypatch.setattr(qt.QFileDialog, "getSaveFileName", lambda *args: (str(tmp_path / "new.ini"), "All files (*)"))
    dialog.loadConfig()
    loaded = values(dialog)
    assert loaded["filepath"] == 'C:\\Users\\new "folder"' and loaded["logfile"] == "log.txt"
    assert (loaded["write_files"], loaded["delete_files_after_use"], loaded["logging"]) == (True, False, False)
    assert (loaded["grid"], loaded["mixing"], loaded["tolerence"], loaded["ech"]) == (1500, 0.25, 0.0001, 50)
    assert (loaded["relic"], loaded["atorb_exchange"], loaded["relativistic_atorb"]) == (1, 1.0, False)
    assert (loaded["mufpot_exchange"], loaded["mufpot_nh"]) == (0.5, 12)
    assert (loaded["phsh_method"], loaded["phsh_format"]) == ("Cavendish", "CLEED")
    dialog.saveConfig()
    assert sorted(path.name for path in tmp_path.iterdir()) == ["new.ini", "old.ini"]
    dialog.ui.spinGrid.setValue(300)
    monkeypatch.setattr(qt.QFileDialog, "getOpenFileName", lambda *args: (str(tmp_path / "new.ini"), ""))
    dialog.loadConfig()
    assert values(dialog) == loaded
    assert "Error" not in capsys.readouterr().err


def use_file(qt, monkeypatch, name):
    for function in ("getOpenFileName", "getSaveFileName"):
        monkeypatch.setattr(qt.QFileDialog, function, lambda *args: (str(name), ""))


def messages(qt, monkeypatch):
    texts = []
    monkeypatch.setattr(qt.QMessageBox, "critical", lambda *args: texts.append(args[-1]))
    return texts


@pytest.mark.parametrize("exchange", [-100.0, -1.0, -0.7, -0.67, -0.01, 0.0, 0.01, 0.5, 1.0, 100.0])
def test_the_exchange_comes_back_the_same(qt, dialog, tmp_path, monkeypatch, exchange):
    """A saved -0.7 came back as -1.0, because the method X-alpha has this usual value."""
    use_file(qt, monkeypatch, tmp_path / "own.ini")
    dialog.ui.spinExchange.setValue(exchange)
    assert values(dialog)["atorb_exchange"] == exchange  # also for a number which the user types
    dialog.saveConfig()
    for other in (0.0, 2.0, -2.0):
        dialog.ui.spinExchange.setValue(other)
        dialog.loadConfig()
        assert values(dialog)["atorb_exchange"] == exchange
        method = "Hartree-Fock" if exchange == 0 else "LDA" if exchange > 0 else "xalpha"
        assert dialog.ui.comboMethod.currentText() == method
    dialog.ui.spinExchange.setValue(2.0)
    dialog.resetSettings()  # to the values of the last "Apply"
    assert values(dialog)["atorb_exchange"] == exchange


def test_the_method_gives_its_usual_exchange(dialog):
    for method, exchange in (("LDA", 1.0), ("xalpha", -1.0), ("Hartree-Fock", 0.0)):
        dialog.ui.comboMethod.setCurrentText(method)
        assert values(dialog)["atorb_exchange"] == exchange


@pytest.mark.parametrize("method", ["Cavendish", "William's", "Relativistic"])
@pytest.mark.parametrize("path", ["50% done", "%USERPROFILE%", " a ", "ö/λ"])
def test_each_field_comes_back_the_same(qt, dialog, tmp_path, monkeypatch, capsys, method, path):
    from phaseshifts.gui.SettingsDialog import SettingsDialog

    use_file(qt, monkeypatch, tmp_path / "own.ini")
    flag = method == "Cavendish"
    ui = dialog.ui
    ui.spinGrid.setValue(2300)
    ui.spinMuffinTinZero.setValue(7)
    for number, field in enumerate((ui.spinMixing, ui.spinTolerence, ui.spinEch, ui.spinRelic, ui.spinAlpha)):
        field.setValue(0.37 + number)
    ui.spinExchange.setValue(-0.7)
    for field in (ui.checkRelativistic, ui.checkWriteFiles, ui.checkDelete, ui.checkLog):
        field.setChecked(flag)
        flag = not flag
    ui.lineWritePath.setText(path)
    ui.lineLogFile.setText(path + ".log")
    dialog.updatePhaseMethod(method)
    ui.comboFormat.setCurrentText("None" if flag else "CLEED")
    saved = values(dialog)
    assert (saved["mixing"], saved["tolerence"], saved["mufpot_exchange"]) == (0.37, 1.37, 4.37)
    assert (saved["phsh_method"], saved["filepath"], saved["logfile"]) == (method, path, path + ".log")
    dialog.saveConfig()
    other = SettingsDialog()
    assert values(other) != saved
    other.loadConfig()
    assert values(other) == saved and capsys.readouterr().err == ""


DAMAGED = [
    b"no section\n",
    b"[GENERAL\npath = a\n",
    b"[GENERAL]\npath = a\npath = b\n",
    b"\xff\xfe[\x00G\x00",
    b"[GENERAL]\nxy\n",
]


@pytest.mark.parametrize("content", DAMAGED)
def test_a_damaged_file_is_a_message(qt, dialog, tmp_path, monkeypatch, content):
    before, texts = values(dialog), messages(qt, monkeypatch)
    (tmp_path / "own.ini").write_bytes(content)
    use_file(qt, monkeypatch, tmp_path / "own.ini")
    dialog.loadConfig()
    assert len(texts) == 1 and texts[0].startswith("Unable to read ini file '%s'" % (tmp_path / "own.ini"))
    assert values(dialog) == before and (tmp_path / "own.ini").read_bytes() == content


def test_a_missing_file_is_a_message(qt, dialog, tmp_path, monkeypatch):
    before, texts = values(dialog), messages(qt, monkeypatch)
    use_file(qt, monkeypatch, tmp_path / "none.ini")
    dialog.loadConfig()
    assert len(texts) == 1 and values(dialog) == before and list(tmp_path.iterdir()) == []


def test_a_file_stays_if_the_new_one_cannot_be_written(qt, dialog, tmp_path, monkeypatch):
    from phaseshifts import utils

    texts = messages(qt, monkeypatch)
    (tmp_path / "own.ini").write_bytes(DAMAGED[0])
    use_file(qt, monkeypatch, tmp_path / "own.ini")

    def full(*args):
        raise OSError("no space")

    monkeypatch.setattr(utils.os, "replace", full)
    dialog.saveConfig()
    assert len(texts) == 1 and "Unable to write settings file" in texts[0]
    assert (tmp_path / "own.ini").read_bytes() == DAMAGED[0]


def test_an_unknown_method_or_format_is_a_message(qt, dialog, tmp_path, monkeypatch, capsys):
    before = values(dialog)
    (tmp_path / "own.ini").write_text(FILE.replace("Cavendish", "own").replace("CLEED", "own"))
    use_file(qt, monkeypatch, tmp_path / "own.ini")
    dialog.loadConfig()
    assert [values(dialog)[name] == before[name] for name in ("phsh_method", "phsh_format")] == [True, True]
    err = capsys.readouterr().err
    assert "Invalid phase shift method 'Own'" in err and "Invalid phaseshift format 'own'" in err


def test_code_in_a_settings_file(qt, dialog, tmp_path, monkeypatch, capsys):
    before = values(dialog)
    lines = [line.split("=")[0] + "= " + CODE if "=" in line else line for line in FILE.splitlines()]
    (tmp_path / "bad.ini").write_text("\n".join(lines))
    monkeypatch.setattr(qt.QFileDialog, "getOpenFileName", lambda *args: (str(tmp_path / "bad.ini"), ""))
    dialog.loadConfig()
    after = values(dialog)
    assert after.pop("filepath") == after.pop("logfile") == CODE
    assert {name: before[name] for name in after} == after
    assert capsys.readouterr().err.count("Error loading") == 12


def test_no_file_was_chosen(qt, dialog, tmp_path, monkeypatch):
    before = values(dialog)
    for name in ("getOpenFileName", "getSaveFileName"):
        monkeypatch.setattr(qt.QFileDialog, name, lambda *args: ("", ""))
    dialog.loadConfig()
    dialog.saveConfig()
    assert values(dialog) == before and list(tmp_path.iterdir()) == []


def test_names_of_files(qt, dialog, tmp_path, monkeypatch):
    """A new folder is made for the settings, and an old log is not replaced."""
    (tmp_path / "log.txt").touch()
    names = iter([str(tmp_path / "log.txt"), str(tmp_path / "new" / "config.ini")])
    monkeypatch.setattr(qt.QFileDialog, "getSaveFileName", lambda *args: (next(names), ""))
    monkeypatch.setattr(qt.QMessageBox, "warning", lambda *args: qt.QMessageBox.No)
    dialog.getLogPath()
    assert re.search(r"log_\d{4}-\d\d-\d\d_\d{4}\.txt$", dialog.ui.lineLogFile.text())
    dialog.saveConfig()
    assert (tmp_path / "new" / "config.ini").is_file()


def test_entries_of_a_tree(qt):
    from phaseshifts.gui.MainWindow import MainWindow

    tree = qt.QTreeWidget()
    for text in ("Name = Cu", CODE, "nh"):
        tree.addTopLevelItem(qt.QTreeWidgetItem([text]))
    assert MainWindow.getChildItemsDict(None, tree) == {"Name = Cu": 0, CODE: 1, "nh": 2}
    tree.topLevelItem(2).addChild(qt.QTreeWidgetItem(["x"]))
    assert MainWindow.getChildItemsDict(None, tree.topLevelItem(2)) == {"x": 0}
