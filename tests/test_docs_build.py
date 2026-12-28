import os
import subprocess
import sys
import pytest
import importlib

DOCS_DIR = os.path.join(os.path.dirname(__file__), "..", "docs")
HTML_INDEX = os.path.join(DOCS_DIR, "_build", "html", "index.html")
# the sphinx-build of this Python, because another one can have another version of the package
ENVIRONMENT = dict(os.environ, PATH=os.path.dirname(sys.executable) + os.pathsep + os.environ.get("PATH", ""))


def sphinx_installed():
    try:
        subprocess.run(
            ["sphinx-build", "--version"],
            check=True,
            capture_output=True,
            env=ENVIRONMENT,
        )
        return True
    except (subprocess.CalledProcessError, FileNotFoundError):
        return False


def numpydoc_installed():
    try:
        importlib.import_module("numpydoc")
        return True
    except ImportError:
        return False


def docs_build_available():
    return sphinx_installed() and numpydoc_installed()


@pytest.mark.skipif(not docs_build_available(), reason="Sphinx/numpydoc is not installed")
def test_docs_html_build():
    result = subprocess.run(["make", "html"], check=False, cwd=DOCS_DIR, capture_output=True, env=ENVIRONMENT)
    assert result.returncode == 0, f"make html failed: {result.stderr.decode()}"
    assert os.path.isfile(HTML_INDEX), "HTML index file not found after build"
    assert "[numpydoc]" not in result.stderr.decode(), "a docstring on the page modules.rst is not complete"
