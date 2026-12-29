import { init, freeAtom, Site, crystal, phases } from "phaseshifts";

await init();
const h = 3.615 / 2;
const cell = [[0, h, h], [h, 0, h], [h, h, 0]];
const solid = crystal(
  [freeAtom(29).atom()], cell, [new Site([0, 0, 0], 0)],
  { lengthUnit: "angstrom" },
);
for (const [code, message] of solid.warnings) {
  console.warn(code, message);
}
const inside = solid.energiesHartree([100], { energyUnit: "ev" });
const table = phases(solid.potential(0), inside, 3, { energyUnit: "hartree" });
export const row = Array.from(table.meanRad, x => x.toFixed(5)).join(" ");
console.log(row);
