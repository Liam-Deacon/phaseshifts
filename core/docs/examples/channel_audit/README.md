# Were enough angular momenta used, at every energy?

You calculated phase shifts up to a highest `l`. This example says how large the ones above it are, at all energies of
a table. The option `lmax="auto"` of `phsh` judges this at the highest energy only. High `l` usually grow with the
energy, but a resonance at a lower energy does not show there.

## The table

The table must be wider than the `l` in question. Calculate it with a larger highest `l`, for example
`phsh ... --lmax 18 --tmpdir tables`. The folder `tables` then has a file `*.ph` for each atom type.

The script reads these tables with the reader of the package (`phaseshifts.conphas.Conphas.load_data`). It does not
read the files `*.phs`. For other sources call `audit(energies_ev, phases_rad, l, tolerance)` with arrays, for example
with `mean_rad` of `phaseshifts_core.phases`.

## A worked example

The table `invented.ph` is invented. It is not a calculation. It has a peak of `l = 3` at 60 eV which the last row, at
100 eV, does not show. We ask about `l = 2` with a tolerance of 0.01 rad:

```sh
python channel_audit.py invented.ph 2 0.01
```

```text
above the tolerance (tolerance 0.01 rad)
largest left out phase, all energies: 0.150000 rad at 60 eV, l = 3
largest left out phase, highest energy: 0.004000 rad at 100 eV, l = 3
```

## The three answers

- `below the tolerance at all given energies`
- `above the tolerance`, with the largest phase, its energy and its `l`
- `cannot say`: the table has no `l` above the one in question, it has fewer than two energies, or a value is not finite

The size of a phase is taken modulo pi. A size equal to the tolerance counts as above, also if it is less than
1e-12 rad below it because of rounding. A file has rounded numbers, so near the tolerance their last digit matters.

## What the answer does not say

- The energies between the given ones are unknown. A narrow resonance can hide between two energies.
- The phases of `l` above the highest one of the table are unknown.
- A small phase is not a proof that a LEED curve does not change.
