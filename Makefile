# Makefile for assisting with some common development activities

SHELL = /bin/sh
PYTHON ?= $(shell command -v python3 2>/dev/null || echo python)
DOCKER ?= docker

.PHONY: build check check-archives check-types clean docker docs fetch-bvh phshift2007 pip-install sdist test venv wheel

#: Create the pure Python wheel
wheel:
	$(PYTHON) -m build --wheel

#: Create the source distribution
sdist:
	$(PYTHON) -m build --sdist

#: Create both archives in dist/
build:
	$(PYTHON) -m build

#: Check that no file or text of the old programs is in the archives
check-archives:
	$(PYTHON) tools/check_archives.py

#: Install the package into the current environment
pip-install:
	$(PYTHON) -m pip install .

#: Perform the tests. Those which need the programs are skipped if the programs are not installed
check:
	$(PYTHON) -m pytest tests/ --verbose

test: check

#: Check the types
check-types:
	$(PYTHON) -m mypy phaseshifts

#: Build the documentation in docs/_build/html
docs:
	$(MAKE) -C docs html

#: Fetch, correct and compile the programs of Barbieri and Van Hove for the package
fetch-bvh:
	$(PYTHON) -m phaseshifts fetch-bvh

#: Put these programs into the folder bin, to use them without the package
phshift2007:
	$(PYTHON) -m phaseshifts.phshift2007 --output-dirpath bin

#: Create a virtual environment and install the package in editable mode
venv:
	$(PYTHON) -m venv venv
	venv/bin/python -m pip install -e '.[dev,test,docs,input]'
	@echo "Activate it with: source venv/bin/activate"

#: Build the docker image. It has only the Python part and a compiler, see docs/running.rst
docker:
	$(DOCKER) build -t "phaseshifts:$${DOCKER_TAG:-latest}" -f dockerfiles/phaseshifts-phsh.dockerfile .

#: Remove any artifacts
clean:
	rm -rf build dist docs/_build .pytest_cache
