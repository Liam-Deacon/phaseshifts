# PHASESHIFTS PACKAGE

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/Liam-Deacon/phaseshifts/HEAD?labpath=tutorial.ipynb)
![PyPI - Version](https://img.shields.io/pypi/v/phaseshifts?logo=pypi&logoColor=white)
![Python](https://img.shields.io/badge/python-3.9%20--%203.14-blue?logo=python&logoColor=white)
![PyPI - Status](https://img.shields.io/pypi/status/phaseshifts?logo=pypi&logoColor=white)
![GitHub License](https://img.shields.io/github/license/Liam-Deacon/phaseshifts?logo=github)
[![Read the Docs](https://img.shields.io/readthedocs/phaseshifts?logo=readthedocs&logoColor=white)](https://phaseshifts.readthedocs.io/en/latest/)
![GitHub Release](https://img.shields.io/github/v/release/Liam-Deacon/phaseshifts?logo=github)
[![GitHub issues](https://img.shields.io/github/issues/Liam-Deacon/phaseshifts?logo=github)](https://github.com/Liam-Deacon/phaseshifts/issues)
[![PyPI - Downloads](https://img.shields.io/pypi/dm/phaseshifts?logo=pypi&logoColor=white)](https://pypi.org/project/phaseshifts/)

[![Test Package](https://github.com/Liam-Deacon/phaseshifts/actions/workflows/test-package.yml/badge.svg)](https://github.com/Liam-Deacon/phaseshifts/actions/workflows/test-package.yml)
[![Documentation](https://github.com/Liam-Deacon/phaseshifts/actions/workflows/docs.yml/badge.svg)](https://github.com/Liam-Deacon/phaseshifts/actions/workflows/docs.yml)
[![Publish Package](https://github.com/Liam-Deacon/phaseshifts/actions/workflows/publish-to-pypi.yaml/badge.svg)](https://github.com/Liam-Deacon/phaseshifts/actions/workflows/publish-to-pypi.yaml)

[![Star on GitHub](https://img.shields.io/github/stars/Liam-Deacon/phaseshifts.svg?style=social)](https://github.com/Liam-Deacon/phaseshifts/stargazers)
[![Watch on GitHub](https://img.shields.io/github/watchers/Liam-Deacon/phaseshifts.svg?style=social)](https://github.com/Liam-Deacon/phaseshifts/watchers)

This package is a Python interface to the Barbieri/Van Hove
phase shift (a.k.a. _phshift_) calculation package needed to produce
elastic electron atom scattering (EEAS) phase shifts for modelling
within various LEED packages (including CLEED), as well as for certain
XPD packages.

```bash
pip install "phaseshifts>=1.0.1"
phaseshifts fetch-bvh
```

The second command gets the programs from the page of their authors. It needs the compiler `gfortran`. Please type the number as shown. Then `pip` does not take or keep an old version. These give wrong phase shifts and do
not have the second command. [First steps](#first-steps) has all commands up to the first phase shifts.

> [!IMPORTANT]
> **Version 1.0 is new, and the numbers are different.** The versions 0.1.2-dev to 0.1.9 gave wrong phase
> shifts, see [issue 1](https://github.com/Liam-Deacon/phaseshifts/issues/1). Please calculate them again.
> The programs of Barbieri and Van Hove are not a part of this package any more, because their authors ask that
> everybody gets them from their page. The second command does this. After it, your old scripts, commands and
> input files work as before.
> [Changes in version 1](https://phaseshifts.readthedocs.io/en/latest/changes_in_version_1.html) says what stays,
> what is different and what to do.
> The [changelog](https://github.com/Liam-Deacon/phaseshifts/blob/master/CHANGELOG.md) has all versions, and says for
> each if you have to calculate again.
>
> **Version 1.0.1 changes the numbers again.** If one atom of your structure has a partly filled shell, and its density
> is from `phsh0` with the exchange of Hartree and Fock (the default), calculate all phase shifts of the structure
> again. It corrects one more fault of the original programs. In our examples the phases change by up to 0.17 rad in
> crystals and by up to about 0.5 rad for atoms on a surface, and these are not upper limits. After the update type
> `phaseshifts fetch-bvh` again, and delete the densities `at_*.i` which are from `phsh0` of an older version. Densities
> of other programs are not meant.
> A structure which was fitted with a free inner potential often does not have to be determined again: in ten examples
> its distances changed by at most 0.006 Angstrom. The page above says when to look again. This is only about this
> fault, not about the wrong phase shifts of the versions before 1.0.

The aim of this package is to both automate and simplify the generation of
phase shift files in a manner that is easy for the computational hitch-hiker,
but powerful for those that wish to extend the package for particular needs.
The eventual goal is to integrate with LEED-IV/XPD computational packages to
iteratively generate phase shifts during model optimisation.

## First steps

You need Python 3.9 or newer and the Fortran compiler `gfortran`. On macOS you get the compiler with `brew install gcc`,
on Debian and Ubuntu with `sudo apt install gfortran`. Windows is described [below](#windows-installation).

Make a new environment for Python in the current folder, and install this package in it:

```bash
python3 -m venv phaseshifts-env
source phaseshifts-env/bin/activate
pip install "phaseshifts>=1.0.1"
```

Get the programs. This command shows the terms of their authors and asks. Type `y` if you agree:

```bash
phaseshifts fetch-bvh
```

If the answer is `invalid choice: 'fetch-bvh'`, your shell still uses an older `phaseshifts` from another place. Type
`hash -r` and try again.

Calculate the example for nickel, Ni(111), with one layer of copper:

```bash
python -c "import shutil, phaseshifts; shutil.copytree(phaseshifts.__path__[0] + '/examples', 'examples')"
cd examples/CLEED/nicu
phsh -b Ni111_Cu.bul -s Ni111_Cu.inp -f cleed
```

This takes some seconds. The results are the files `Ni_metal.phs` and `Cu_top.phs` in the same folder, with the phase
shifts for l = 0 to 10 and for 117 energies from 20 to 600 eV. CLEED reads them as they are. Their names are those of the
atoms in the two input files. If the environment variable `CLEED_PHASE` names the folder in which CLEED looks for phase
shifts, `phsh` writes them there. For your own surface, change the two input files. They have comments, and
[Running](https://phaseshifts.readthedocs.io/en/latest/running.html) says more.

## Contributing

Contributions are welcome. Please see the contribution requirements and
workflow in [CONTRIBUTING.md](https://github.com/Liam-Deacon/phaseshifts/blob/master/CONTRIBUTING.md),
and review the [Code of Conduct](https://github.com/Liam-Deacon/phaseshifts/blob/master/CODE_OF_CONDUCT.md).

## Backends

This package uses the programs of A. Barbieri and M. A. Van Hove as the calculation backend. There is also
support for John Rundgren's EEASiSSS, as the version of 2021 or through an installed ViPErLEED. These are programs of
other authors and not a part of this package. The Python modules provide a more user-friendly
interface to automate a lot of the work for the end user.

**Which one?** For most calculations take the programs of Barbieri and Van Hove with our corrections, the normal way.
[Which phase shifts to choose?](https://phaseshifts.readthedocs.io/en/latest/choosing.html) compares all ways, with reasons.

### Barbieri/Van Hove backend

The original phase shift package developed by A. Barbieri & M. A. Van Hove
during the 1970's & 1980's. It works in four steps:

1. The density of the electrons in a free atom, once for each element.
2. The potential inside of a sphere around each atom of the crystal, and the
   constant value between the spheres. A surface is a slab with empty space
   above and below, which is repeated in all three directions.
3. The phase shifts of each sphere for a range of energies.
4. Phase shifts without the jumps by pi.

`phaseshifts fetch-bvh` shows the terms of the authors and asks. Then it gets the official archive, checks it,
corrects known faults on your computer, compiles the programs and tests them. You need a Fortran compiler. Nothing
is fetched or compiled without this command. Without the programs you can still read and write all input files, and a
calculation says what to type. More is on the page
[Fetching the programs](https://phaseshifts.readthedocs.io/en/latest/fetching_the_programs.html).

<!--lint disable no-unused-definitions-->

> [!NOTE]
> You can learn more about the _phshift_ programs from Michel Van Hove's LEED Calculation Home Page:
>
> <https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html>
>
> `phaseshifts fetch-bvh --uncorrected` builds the untouched programs, to compare results.

<!--lint enable no-unused-definitions-->

Please ask questions about this package in our
[issues](https://github.com/Liam-Deacon/phaseshifts/issues) and not the authors of the programs.

### EEASiSSS backend

The Elastic Electron-Atom Scattering in Solids and Surface Slabs (EEASiSSS)
package [^1] [^2] [^3] can also calculate phase shifts and has been used
in several works on oxides from the mid-2000s to early-2010s [^4] [^5]. It differs
from the first backend in these points:

- The densities of the atoms come from an atomic program of E. L. Shirley [^6].
- The potential for the scattered electron depends on its energy, because the
  exchange and the correlation with the other electrons do.
- The potential has no step at the edge of a sphere. Such a step can give
  resonances which are not in the real crystal.
- The program chooses the muffin-tin radii with a search [^7].

There are two versions which give different numbers. `phaseshifts fetch-eeasisss` says how to get the version of 2021
from the supplement of an article, and then `phsh.py --backend eeasisss --backend-mode native` uses it.
[ViPErLEED](https://www.viperleed.org) has the version of 2006, and `phsh.py --backend viperleed` starts it. See the
[EEASiSSS page](https://phaseshifts.readthedocs.io/en/latest/eeasisss_package.html) of the documentation.

[^1]: J Rundgren, Phys. Rev. B 68, 125405 (2003).

[^2]: J Rundgren, Phys. Rev. B 76, 195441 (2007).

[^3]:
    E. A. Soares, C. M. C. De Castillho, and V. E. Carvalho, J. Phys.: Condens. Matter
    23,303001 (2011).

[^4]:
    R. Pentcheva, W. Moritz, J. Rundgren, S. Frank, D. Schrupp, and M. Scheffler, Surf. Sci
    602, 1299 (2008).

[^5]:
    V.B. Nascimento, R.G. Moore, J. Rundgren, J. Zhang, L. Cai, R. Jin, D.G. Mandrus,
    and E.W. Plummer, Phys. Rev. B 75, 035408 (2007).

[^6]:
    S. Kotochigova, Z. H. Levine, E. L. Shirley, M. D. Stiles, and C. W. Clark, Phys. Rev. B
    55, 191 (1997).

[^7]: R Storn and K. Price, J. Global Optimization 11, 341 (1997).

## Notebooks

Start with [aluminium from the free atom to a CLEED file](https://github.com/Liam-Deacon/phaseshifts/blob/master/tutorial.ipynb).
The [illustrated explanation](https://phaseshifts.readthedocs.io/en/latest/how_it_works.html) compares the equations and the results.
All three notebooks can use recorded calculations without fetching the programs.

| Notebook                                                                                                                                       | Run on Binder                                                                                                                                                                        |
| ---------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| [Original Barbieri and Van Hove programs](https://github.com/Liam-Deacon/phaseshifts/blob/master/notebooks/original_programs.ipynb)            | [![Launch the original programs notebook](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/Liam-Deacon/phaseshifts/HEAD?labpath=notebooks%2Foriginal_programs.ipynb) |
| [EEASiSSS with ViPErLEED and the 2021 version](https://github.com/Liam-Deacon/phaseshifts/blob/master/notebooks/eeasisss_with_viperleed.ipynb) | [![Launch the EEASiSSS notebook](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/Liam-Deacon/phaseshifts/HEAD?labpath=notebooks%2Feeasisss_with_viperleed.ipynb)    |

## Running

### Command Line Interface (CLI)

After the [first steps](#first-steps) you can use these commands:

- Run the main CLI (default phase shift calculation):

  ```bash
  python -m phaseshifts --help
  # or, with your own files
  python -m phaseshifts phsh -b model.bul -s model.inp -f cleed
  ```

- Run the atomic orbital generator subcommand:

  ```bash
  python -m phaseshifts atorb --output-dir ./atorb_lib --rel --ngrid 2000 --method HF
  ```

- You can also invoke the CLI subpackage directly:

  ```bash
  python -m phaseshifts.cli --help
  ```

- If installed as a script (via pip/uv), you can use:

  ```bash
  phaseshifts --help
  phaseshifts phsh [args]
  phaseshifts atorb [args]
  ```

The CLI provides four main subcommands:

- `phsh` (default): Phase shift calculation (see `phsh.py` for details)
- `atorb`: Generate atomic orbital input files for all known elements
- `fetch-bvh`: Get, correct and compile the programs of Barbieri and Van Hove
- `fetch-eeasisss`: Say how to get EEASiSSS of 2021, and correct and compile it

For more information please read the documentation at
<https://phaseshifts.readthedocs.io> or [GitHub
Pages](https://liam-deacon.github.io/phaseshifts/) (latest master)

If you do not want a Fortran compiler on your computer, docker is another way. You build the image yourself, because
no image of version 1.0 is published. It has the Python part and a compiler, but not the programs. So the second
command puts them into a volume:

```bash
# build the image, in the folder of this repository
docker build -t phaseshifts -f dockerfiles/phaseshifts-phsh.dockerfile .

# obtain the programs, only once
docker run -it -v phaseshifts-programs:/programs --entrypoint phaseshifts phaseshifts fetch-bvh

# display the usage
docker run phaseshifts

# or more generally (adjust as needed)
docker run -v phaseshifts-programs:/programs -v /path/to/host/input/data:/data phaseshifts [<phsh-args> ...]
```

Alternatively, if you have [uv](https://docs.astral.sh/uv/) installed, you can use the following commands:

```bash
# run directly from uv
uvx --from "phaseshifts>=1.0.1" phaseshifts fetch-bvh
uvx --from "phaseshifts>=1.0.1" phsh.py --help
```

<!--lint disable no-unused-definitions-->

> [!NOTE]
> Calculations at the same time do not disturb each other. Each call of a program has its own process and its own
> folder. Only the result files have fixed names, so use different folders for structures with the same atoms.
> The library in the versions before 1.0 was not thread-safe.

<!--lint enable no-unused-definitions-->

## Install

<!-- markdownlint-disable MD026 -->

### TLDR;

<!--lint enable MD026 -->

For Python 3.9 or newer:

```bash
pip install "phaseshifts>=1.0.1"
phaseshifts fetch-bvh
```

This is best in a new environment, as in the [first steps](#first-steps). Optional parts:

| Command                                       | For                                                   |
| --------------------------------------------- | ----------------------------------------------------- |
| `pip install "phaseshifts[viperleed]>=1.0.1"` | EEASiSSS of 2006 through ViPErLEED                    |
| `pip install "phaseshifts[input]>=1.0.1"`     | structured input files (YAML or JSON) and their check |
| `pip install "phaseshifts[atorb]>=1.0.1"`     | more helpers for elements in `atorb`                  |
| `pip install "phaseshifts[gui]>=1.0.1"`       | the graphical program (Qt)                            |
| `pip install "phaseshifts[docs]>=1.0.1"`      | to build the documentation                            |
| `pip install "phaseshifts[test]>=1.0.1"`      | to run the tests                                      |
| `pip install "phaseshifts[dev]>=1.0.1"`       | tools for development                                 |

For development, get the repository and install it in its own environment (here with `uv`, on Linux and macOS):

```bash
git clone https://github.com/Liam-Deacon/phaseshifts
cd phaseshifts
uv venv --seed venv
source venv/bin/activate
pip install -e '.[gui,dev,test]'
phsh --help
```

To enable pre-commit hooks (recommended for local development):

```bash
pre-commit install
pre-commit run --all-files
```

> [!NOTE]
> The calculator for the browser is not a part of version 1.0. It returns with version 2.0, which has own programs.

### Windows Installation

For Windows users, here's a step-by-step guide to install phaseshifts with all necessary build dependencies:

#### Prerequisites

1. **Install Python 3.9 or newer** from [python.org](https://www.python.org/downloads/windows/)
   - Make sure to check "Add Python to PATH" during installation

2. **Install the Fortran compiler `gfortran`** for `phaseshifts fetch-bvh`. One of these ways is enough:
   - [Chocolatey](https://chocolatey.org/): `choco install mingw`
   - [MSYS2](https://www.msys2.org/): `pacman -S mingw-w64-ucrt-x86_64-gcc-fortran`
   - Conda, see the tip below
   - By hand from <https://www.mingw-w64.org/downloads/>

#### Installation Steps

1. **Create a virtual environment and activate it** (recommended), in Command Prompt or PowerShell:

   ```cmd
   python -m venv phaseshifts-env
   phaseshifts-env\Scripts\activate
   ```

2. **Install phaseshifts**:

   ```cmd
   pip install "phaseshifts>=1.0.1"
   ```

   Or for development:

   ```cmd
   git clone https://github.com/Liam-Deacon/phaseshifts.git
   cd phaseshifts
   pip install -e ".[dev,test]"
   ```

3. **Get the programs of Barbieri and Van Hove**:

   ```cmd
   phaseshifts fetch-bvh
   ```

4. **Verify installation**:

   ```cmd
   python -c "import phaseshifts; print('Success!')"
   python -m phaseshifts.bvh status
   phsh.py --help
   ```

   The first calculation is the same as in the [first steps](#first-steps).

#### Troubleshooting Windows Issues

- **"gfortran not found"**: Ensure MinGW-w64 is installed and `gfortran.exe` is in your PATH

<!--lint disable no-unused-definitions-->

> [!TIP]
> Windows users can also use [Anaconda](https://www.anaconda.com/download) or [Miniconda](https://docs.conda.io/en/latest/miniconda.html) which has a Fortran compiler:
>
> ```cmd
> conda create -n phaseshifts -c conda-forge python=3.12 numpy gfortran
> conda activate phaseshifts
> pip install "phaseshifts>=1.0.1"
> phaseshifts fetch-bvh
> ```

<!--lint enable no-unused-definitions-->

### Details

The [phaseshifts](https://pypi.org/project/phaseshifts/) package needs Python 3.9 or newer and
[numpy](https://numpy.org). It is pure Python, so `pip` compiles nothing and does not fetch the programs.
The programs of Barbieri and Van Hove, and a Fortran compiler, are only needed for calculations.

A simple check may suffice using an interactive session of the python interpreter:

```python
>>> import phaseshifts
>>> from phaseshifts import bvh
>>> bvh.installed() is not None
True
```

If these execute without errors then it is likely that all is
well, but in case of problems or bugs please use the contact
provided below and I will do my best to address the problem
quickly.

<!--lint disable no-unused-definitions-->

> [!TIP]
> Mac OS X users can get the compiler with `brew install gcc` and Debian/Ubuntu users can do
> `sudo apt-get install -y gfortran`.

<!--lint enable no-unused-definitions-->

## About the code

The example source codes provided in this package are intended to be
instructional in calculating phase shifts. While it is not recommended
to use the example code in production, the code should be sufficient to
explain the general use of the library.

If you aren't familiar with the phase shift calculation process, you can
read further information in the `docs/` folder:

- [The Barbieri/Van Hove package](https://phaseshifts.readthedocs.io/en/latest/bvh_package.html) - a brief description of the
  programs and their input files.
- [phaseshifts API](https://phaseshifts.readthedocs.io/en/latest/modules.html) - a more detailed overview of the library functions
  and how to calculate phase shifts using the convenience functions in
  this package. This is not yet finished and so the reader is referred
  to the above document for the time being.

For those wanting a crash course of the Van Hove / Tong programs, I
advise reading the document `phshift2007.txt`. It is in the archive which `phaseshifts fetch-bvh` gets.

The input files can also have the format of the programs. The package has such files for some elements. These commands
copy the examples into a new folder and calculate the phase shifts for a slab of tungsten. If you did the
[first steps](#first-steps), the folder `examples` is there already. Then go back to the folder above it and leave out the
first command:

```bash
python -c "import shutil, phaseshifts; shutil.copytree(phaseshifts.__path__[0] + '/examples', 'examples')"
cd examples/input_files
phsh -b cluster_W.i -s cluster_W_slab.i -f cleed
```

The results are the files `A1.phs` and `A2.phs`, one for each kind of atom, in the format of the program CLEED. The same
in Python:

```python
from phaseshifts.phsh import Wrapper

files = Wrapper.autogen_from_input("cluster_W.i", "cluster_W_slab.i", format="cleed", range=(20, 600, 5))
print(files)
```

For your own surface, write one file for the bulk and one for the slab. The file `cluster_Ni.i` has comments for each
line. The positions of the atoms are in units of the lattice parameter _a_ in the second line, not in fractions of the
cell. With `-f none`, or in Python without `format`, the files `.phs` have only the numbers, without the first line which
CLEED needs. All options are in [the documentation](https://phaseshifts.readthedocs.io/en/latest/scripts.html).

<!--lint disable no-unused-definitions-->

> [!TIP]
> A standalone command line utility **phsh.py** is provided as a way of
> automating the generation of phase shifts as part of a script. For
> more information use:
>
> ```bash
> phsh.py --help
> ```

<!--lint enable no-unused-definitions-->

<!--lint disable no-unused-definitions-->

<!--lint disable no-inline-html>

> [!NOTE]
> The <span class="title-ref">phaseshifts.leed</span> module provides a
> conversion class for CLEED `.inp` and `.bul` files. This is included
> as part of the <span class="title-ref">phsh.py</span> module, however
> the file extension is important (needs `.inp`, `.pmin`, `.bul`, or
> `.bmin`) and error checking is limited. There are also plans to
> include a validator to check the files for malformatted input at some
> point in the future.

<!--lint enable no-unused-definitions-->

## Terms of Use

This package has two parts with different terms.

- **This package** is the own work of its authors and is under the [MIT License](https://github.com/Liam-Deacon/phaseshifts/blob/master/LICENSE.txt). Some files of other
  authors have their own free licences, see
  [LICENSE-THIRD-PARTY.txt](https://github.com/Liam-Deacon/phaseshifts/blob/master/LICENSE-THIRD-PARTY.txt).
  [ORIGIN.md](https://github.com/Liam-Deacon/phaseshifts/blob/master/ORIGIN.md) says where each file is from.
- **The programs of A. Barbieri and M. A. Van Hove** are not under this licence and not in this package. You get them from
  [the page of the authors](https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html), and their terms are there.
  `phaseshifts fetch-bvh` shows them before it does anything. Please do not give the programs to others, and also no
  package, container or notebook with them inside. The authors do not support this package.

**Citation:** If you publish results which you calculated with these programs, please acknowledge their authors, as they
ask for it, and tell the version of this package:

```raw
The phase shifts were calculated with the Barbieri/Van Hove phase shift package
(A. Barbieri and M. A. Van Hove, private communication), through the Python package phaseshifts 1.1.0.
```

**Warranty:** This software is provided without warranty of any kind. Please compare your results with an
independent calculation or with published phase shifts.

### Alternatives

[Which phase shifts to choose?](https://phaseshifts.readthedocs.io/en/latest/choosing.html) compares the ways to phase
shifts which this package offers, with reasons, and names other methods. These programs of others also calculate phase
shifts, or need them:

- EEASiSSS by John Rundgren takes another approach: optimised muffin-tin potentials for surface slabs. The source code of
  the version of 2021 is public, in the [supplement](https://iopscience.iop.org/article/10.1088/2399-6528/ac2c31/data) of
  _J. Rundgren, B. E. Sernelius and W. Moritz, J. Phys. Commun. 5, 105012 (2021)_. `phaseshifts fetch-eeasisss` corrects
  and compiles it, see [EEASiSSS](https://phaseshifts.readthedocs.io/en/latest/eeasisss_package.html).
- [ViPErLEED](https://www.viperleed.org) is a LEED I(V) workflow from the images of the spots to the structure. It makes
  its phase shifts with EEASiSSS of 2006.
- [AQuaLEED](https://jan.lachnitt.cz/aqualeed.en.html) by Jan Lachnitt determines structures from I(V) curves. It has
  adjusted versions of the programs of Barbieri and Van Hove.
- [CLEED](https://github.com/Liam-Deacon/CLEED) and [cleedpy](https://github.com/empa-scientific-it/cleedpy) calculate
  I(V) curves and need phase shifts from another program, for example from this package.

If you know another one, please [open an issue](https://github.com/Liam-Deacon/phaseshifts/issues) or change this list
with a pull request.

## Acknowledgements

As with all scientific progress, we stand on the shoulders of giants. If
this package is of use to you in publishing papers then please
acknowledge the following people who have made this package a reality:

- **A. Barbieri** and **M.A. Van Hove** - who developed most of the
  original fortran code. Use _A. Barbieri and M.A. Van Hove, private
  communication._ (see [their page](https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html)).
- **E.L. Shirley** - who developed part of the fortran code during
  work towards his PhD thesis (refer to the thesis: _E.L. Shirley,
  "Quasiparticle calculations in atoms and many-body core-valence
  partitioning", University of Illinois, Urbana, 1991_).
- **Christoph Gohlke** - who developed the elements.py module used
  extensively throughout for the modelling convenience functions (see
  'elements.py' for license details).

I would also be grateful if you acknowledge this python package
(_phaseshifts_) as: _L.M. Deacon, private communication._

[![FOSSA Status](https://app.fossa.com/api/projects/git%2Bgithub.com%2FLiam-Deacon%2Fphaseshifts.svg?type=large)](https://app.fossa.com/projects/git%2Bgithub.com%2FLiam-Deacon%2Fphaseshifts?ref=badge_large)

### Thanks

I wish to personally add a heart-felt thanks to both Eric Shirley and
Michel Van Hove who have kindly allowed the use of their code in the
`libphsh.f` file of the versions before 1.0. Since version 1.0 their
programs are not part of this package. It fetches them from the page of
the authors if you ask for it.

## Tests

`pytest tests` runs the tests. Those which need the programs of Barbieri and Van Hove are skipped if you have not
installed them. With the environment variable `PHASESHIFTS_REQUIRE_PROGRAMS=1` they are errors.
`python tools/check_archives.py` builds the wheel and the source archive, and checks that no file or text of the programs
of other authors is inside.

## Contact

This package is developed/maintained in my spare time so any bug
reports, patches, or other feedback are very welcome.

Anyone who wishes to get involved is most welcome. Please either
[create an issue](https://github.com/Liam-Deacon/phaseshifts/issues/new) or (better yet) submit a [pull request](https://github.com/Liam-Deacon/phaseshifts/pulls).

<!--lint disable no-unused-definitions-->

> [!TIP]
> Please [star](https://github.com/Liam-Deacon/phaseshifts) it on GitHub as this will help
> to easily indicate that others find the package useful.

<!--lint enable no-unused-definitions-->

## Copilot & Agentic Coding Instructions

For agentic coding guidelines, Copilot instructions, and best practices, please see [AGENTS.md](https://github.com/Liam-Deacon/phaseshifts/blob/master/AGENTS.md) in the root of this repository. The file `.github/copilot-instructions.md` is a pointer to AGENTS.md for compatibility with GitHub and Copilot workflows.

## To Do

> 1. Documentation - the manual has been started, but is not complete
>    and thus is a high priority. The current aim is to use sphinx to
>    generate html and latex documents for semi-automated generation of
>    both the tutorial and supporting website. If you have the
>    phaseshifts source and the
>    [sphinx](https://pypi.python.org/pypi/Sphinx) and the
>    [numpydoc](https://pypi.python.org/pypi/numpydoc) PyPi packages
>    then you can try making html or latex manuals using `make html` or
>    `make latexpdf` commands from the `docs/` directory.
> 2. Version 2.0 with own programs, written new from the published theory.
> 3. GUI frontend (Qt ui files are provided in the `gui/` directory for
>    anyone wishing to undertake this challenge). Other front ends are
>    welcome (I use Qt due to familiarity/experience). For those
>    wishing a sneak preview, try executing `main.pyw`

See either [todo issues](https://github.com/Liam-Deacon/phaseshifts/issues?q=is%3Aopen+is%3Aissue+label%3A%22todo+%3Aspiral_notepad%3A%22) or [TODO.rst](https://github.com/Liam-Deacon/phaseshifts/blob/master/TODO.rst) for more information.

## Contacts

- [Liam Deacon](mailto:liam.m.deacon@gmail.com) - _current maintainer_
