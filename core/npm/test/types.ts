import {
  Atom,
  Potential,
  Site,
  crystal,
  freeAtom,
  phases,
  makeContinuous,
  type Phases,
} from "../.work/package/dist/index.js";

// Checked by tsc against the emitted declarations. This file is never executed.
const atom = freeAtom(29).atom();
const sites = [new Site([0, 0, 0], 0)];
const cell = [
  [0, 3, 3],
  [3, 0, 3],
  [3, 3, 0],
] as const;
const solid = crystal([atom], cell, sites, { lengthUnit: "bohr" });
const potential = solid.potential(0);
const table: Phases = phases(potential, [1, 2], 2, { energyUnit: "rydberg" });
makeContinuous(table)[0].upRad.subarray(0, 3);
// @ts-expect-error A length is not an energy unit.
phases(potential, [1, 2], 2, { energyUnit: "bohr" });
// @ts-expect-error Vacuum energies need an explicit energy unit.
solid.energiesHartree([50]);
// @ts-expect-error The lattice needs a length unit.
crystal([atom], cell, sites, {});
// @ts-expect-error The density and mesh use a length unit.
new Atom([], [], 1, 1, { lengthUnit: "ev" });
// @ts-expect-error Only supported energy units are accepted.
new Potential([], [], 1, { lengthUnit: "bohr", energyUnit: "joule", charge: 0 });
