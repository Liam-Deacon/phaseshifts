"""The settings of the graphical program. No text from a settings file or from a tree is run as code."""

import configparser
import re

import pytest

from phaseshifts.gui.settings import Settings, load_options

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


@pytest.mark.parametrize("text", [CODE, "1) or %s or (1" % CODE, "true", "one", ""])
@pytest.mark.parametrize("kind", [bool, int, float])
def test_code_and_wrong_values_are_a_message(text, kind, capsys):
    assert load(text, kind) == []
    assert capsys.readouterr().err.startswith("Error loading name in config file - ")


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
