.. _introduction:

************
Introduction
************

This package is a Python package which produces atomic phase shifts for
various LEED packages (including CLEED), as well as for certain XPD packages.

It uses the phase shift programs of A. Barbieri and M. A. Van Hove, which you
fetch from the page of the authors with the command ``phaseshifts fetch-bvh``.
There is also support for John Rundgren's EEASiSSS, as the version of 2021 or
through an installed ViPErLEED. The Python part provides a user-friendly
object-orientated interface for the end user.

.. important:: The versions 0.1.2-dev to 0.1.9 of this package gave wrong phase
   shifts. Please calculate them again, see :doc:`changes_in_version_1`.

The aim of this package is to both automate and simplify the generation of
phase shift files in a manner that is easy for the computational hitch-hiker,
but powerful for those that wish to extend the package for particular needs.

The :ref:`phsh` script unifies many of the steps needed for the phase
shift calculations into a single command intended for the end-user. For more
information please read the documentation at
`<https://phaseshifts.readthedocs.io/en/latest/>`_

-------------------------
Barbieri/Van Hove backend
-------------------------

The original phase shift package developed by A. Barbieri & M. A. Van Hove
during the 1970's & 1980's. It works in four steps:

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
from the first backend in these points:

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
