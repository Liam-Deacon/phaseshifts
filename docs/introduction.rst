.. _introduction:

************
Introduction
************

This package is a Python package which produces atomic phase shifts for
various LEED packages (including CLEED), as well as for certain XPD packages.

Its own library ``phaseshifts-core`` calculates them. ``pip`` installs it
together with this package. The package can also use the older programs of
A. Barbieri and M. A. Van Hove, as version 1 did, and John Rundgren's EEASiSSS.
These are programs of other authors and not a part of the package. The Python
part provides a user-friendly object-orientated interface for the end user.

.. important:: Version 2.0 gives other numbers than version 1, see
   :ref:`from_version_1`. The versions 0.1.2-dev to 0.1.9 gave wrong phase
   shifts. Please calculate these again, see :doc:`changes_in_version_1`.

The aim of this package is to both automate and simplify the generation of
phase shift files in a manner that is easy for the computational hitch-hiker,
but powerful for those that wish to extend the package for particular needs.

The :ref:`phsh` script unifies many of the steps needed for the phase
shift calculations into a single command intended for the end-user. For more
information please read the documentation at
`<https://phaseshifts.readthedocs.io/en/latest/>`_

----------------------------
The library phaseshifts-core
----------------------------

This is the default since version 2.0, ``phsh --backend core``. It was written
new from publications, and has no code of the older programs. It calculates free
atoms, the potential of the crystal or of a surface, and the phase shifts with
the Dirac equation. It needs no compiler. :doc:`new_library` says what it
calculates, how large the differences to version 1 are, and what it cannot do.
`Its own guide <https://liam-deacon.github.io/phaseshifts/library/>`_ is for people who
want to learn how the calculation works, or use the library from their own
programs.

-------------------------
Barbieri/Van Hove backend
-------------------------

``phsh --backend bvh`` uses the original phase shift package developed by
A. Barbieri & M. A. Van Hove during the 1970's & 1980's. This was the default
before version 2.0. It works in four steps,
and the library has the same ones:

1. The density of the electrons in a free atom, once for each element.

2. The potential inside of a sphere around each atom of the crystal, and the
   constant value between the spheres. A surface is a slab with empty space
   above and below, which is repeated in all three directions.

3. The phase shifts of each sphere for a range of energies.

4. Phase shifts without the jumps by pi.

:doc:`bvh_package` describes the steps and their files.

.. note:: The programs are on `the page of the authors
   <https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html>`_, and are not
   a part of this package. ``phaseshifts fetch-bvh`` gets them from there, see
   :doc:`fetching_the_programs`.

Please ask questions about this package `here
<https://github.com/Liam-Deacon/phaseshifts/issues>`_ and not the authors of the
programs, because the programs are changed on your computer to correct some faults.

----------------
EEASiSSS backend
----------------

The EEASiSSS package [#]_ [#]_ [#]_ can also calculate phase shifts and has been used
in several works on oxides from the mid-2000s to early-2010s [#]_ [#]_. It differs
from the programs of Barbieri and Van Hove in these points:

+ The densities of the atoms come from an atomic program of E. L. Shirley [#]_ .
+ The potential for the scattered electron depends on its energy, because the
  exchange and the correlation with the other electrons do.
+ The potential has no step at the edge of a sphere. Such a step can give
  resonances which are not in the real crystal.
+ The program chooses the muffin-tin radii with a search [#]_ .

.. note:: Please refer to :ref:`EEASiSSS_Phase_Shift_Package_Guide` for how to use it with this
          package.

.. [#] J Rundgren, Phys. Rev. B 68, 125405 (2003).
.. [#] J Rundgren, Phys. Rev. B 76, 195441 (2007).
.. [#] E. A. Soares, C. M. C. De Castillho, and V. E. Carvalho, J. Phys.: Condens. Matter
   23,303001 (2011).
.. [#] R. Pentcheva, W. Moritz, J. Rundgren, S. Frank, D. Schrupp, and M. Scheffler, Surf. Sci
   602, 1299 (2008).
.. [#] V.B. Nascimento, R.G. Moore, J. Rundgren, J. Zhang, L. Cai, R. Jin, D.G. Mandrus,
   and E.W. Plummer, Phys. Rev. B 75, 035408 (2007).
.. [#] S. Kotochigova, Z. H. Levine, E. L. Shirley, M. D. Stiles, and C. W. Clark, Phys. Rev. B
   55, 191 (1997).
.. [#] R Storn and K. Price, J. Global Optimization 11, 341 (1997).

.. include:: included/about_the_code.rst

.. include:: included/alternatives.rst
