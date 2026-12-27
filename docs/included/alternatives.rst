Alternatives
------------

:doc:`/choosing` compares the ways to phase shifts which this package offers, with reasons, and names other methods. That
page also has the terms and the limits of each way. These programs of others also calculate phase shifts, or need them:

* EEASiSSS by John Rundgren takes another approach: optimised muffin-tin potentials for surface slabs. The source code of
  the version of 2021 is public, in the `supplement <https://iopscience.iop.org/article/10.1088/2399-6528/ac2c31/data>`__
  of *J. Rundgren, B. E. Sernelius and W. Moritz, J. Phys. Commun. 5, 105012 (2021)*. ``phaseshifts fetch-eeasisss``
  corrects and compiles it, see :doc:`/eeasisss_package`. The first description is *J. Rundgren, Phys. Rev. B 68, 125405
  (2003)*.
* `ViPErLEED <https://www.viperleed.org>`__ is a LEED I(V) workflow from the images of the spots to the structure. It makes
  its phase shifts with EEASiSSS of 2006. See the articles `Package I <https://doi.org/10.1103/PhysRevResearch.7.013005>`__
  and `Package II <https://doi.org/10.1103/PhysRevResearch.7.013006>`__.
* `AQuaLEED <https://jan.lachnitt.cz/aqualeed.en.html>`__ by Jan Lachnitt determines structures from I(V) curves. It has
  adjusted versions of the programs of Barbieri and Van Hove for the phase shifts and for the I(V) curves.
* `CLEED <https://github.com/Liam-Deacon/CLEED>`__ and `cleedpy <https://github.com/empa-scientific-it/cleedpy>`__
  calculate I(V) curves and need phase shifts from another program, for example from this package.
* *E. McGreevy and A. L. Stewart, Computer Physics Communications 14, 99 (1978)* describe a program for the scattering of
  electrons at a target with one electron (`entry in INIS
  <https://inis.iaea.org/search/search.aspx?orig_q=RN:9399501>`__).

.. note:: If you know another one, please `open an issue <https://github.com/Liam-Deacon/phaseshifts/issues>`__ or
          change this page with a pull request.
