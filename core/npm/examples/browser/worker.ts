import { init, freeAtom, Site, crystal, phases, makeContinuous } from "../../dist/index.js";

export interface Request {
  protons: number;
  lattice: number;
}

export type Result =
  | { error: string }
  | {
      energiesEv: number[];
      meanRad: Float64Array;
      warnings: string[];
    };

let ready: Promise<void> | undefined;

async function calculate({ protons, lattice }: Request): Promise<Result> {
  try {
    await (ready ??= init());
    const h = lattice / 2;
    const solid = crystal(
      [freeAtom(protons).atom()],
      [
        [0, h, h],
        [h, 0, h],
        [h, h, 0],
      ],
      [new Site([0, 0, 0], 0)],
      { lengthUnit: "angstrom" },
    );
    const energiesEv = Array.from({ length: 26 }, (_, i) => 50 + i * 10);
    const energies = solid.energiesHartree(energiesEv, { energyUnit: "ev" });
    const [table, step] = makeContinuous(
      phases(solid.potential(0), energies, 3, { energyUnit: "hartree" }),
    );
    const warnings = Array.from(solid.warnings.values());
    if (step >= Math.PI / 4)
      warnings.push("A phase changes by at least π/4 in one step. Try a finer energy grid.");
    return { energiesEv, meanRad: table.meanRad, warnings };
  } catch (error) {
    return { error: error instanceof Error ? error.message : "The calculation failed." };
  }
}

globalThis.onmessage = (event: MessageEvent<Request>) => {
  void calculate(event.data).then((result) => {
    globalThis.postMessage(result);
  });
};
