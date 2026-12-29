import { layout, maxLevels, maxShells } from "./abi.js";
import { checkOptions } from "./options.js";
import { keep } from "./copies.js";
import { bohr, choice, integer, number, numbers, type LengthUnit, type Numbers } from "./units.js";
import { calculate, type Frame } from "./wasm.js";

/** Principal and orbital quantum numbers, followed by the occupation of the shell. */
export type Shell = readonly [n: number, l: number, electrons: number];

/** Options for the density of an isolated atom or ion. */
export interface AtomOptions {
  /** Local density by default. Hartree-Fock uses exact exchange. Neither model is always better. */
  model?: "relativistic" | "local" | "exchange_only" | "hartree_fock";
  /** Local exchange factor, 0 to 1.5. Defaults to 2/3. Hartree-Fock ignores this for the density. */
  exchange?: number;
  /** Positive charge and radius in Bohr of a Watson sphere. At most 5 Bohr for Hartree-Fock. */
  sphereBohr?: readonly [charge: number, radius: number];
  /** Speed of light in atomic units, at least 1.1 times the nuclear charge. Defaults to 137.035999177. */
  speedOfLight?: number;
  /** Largest step of log radius, 0.002 to 0.05. At most 0.025 for Hartree-Fock. Defaults to 0.0125. */
  step?: number;
  /** Stop after this many iterations, 1 to 10000. Defaults to 100. */
  maxIterations?: number;
}

/** Energies and error estimates for a free atom. */
export interface AtomSummary {
  /** Nuclear charge. */
  readonly charge: number;
  /** Number of electrons. */
  readonly electrons: number;
  /** Total energy excluding rest energy and the Watson sphere. */
  readonly totalHartree: number;
  /** Kinetic energy. */
  readonly kineticHartree: number;
  /** Interaction with the nucleus. */
  readonly nuclearHartree: number;
  /** Electrostatic interaction between electrons. */
  readonly coulombHartree: number;
  /** Exchange and correlation energy, exchange alone for Hartree-Fock. */
  readonly exchangeCorrelationHartree: number;
  /** Interaction with the Watson sphere. */
  readonly sphereHartree: number;
  /** Sum of the squared radii over all electrons. */
  readonly squareRadiusBohr2: number;
  /** Difference between the two sides of the virial theorem. */
  readonly virialHartree: number;
  /** Estimated numerical error of the total energy. */
  readonly totalErrorHartree: number;
  /** Estimated numerical error of the levels. Excited states can have larger errors. */
  readonly levelErrorHartree: number;
  /** Number of iterations to convergence. */
  readonly iterations: number;
}

/** One occupied level of a free atom. */
export interface Level {
  /** Principal quantum number. */
  readonly n: number;
  /** Orbital angular momentum. */
  readonly l: number;
  /** Twice the total angular momentum j. */
  readonly twoJ: number;
  /** Occupation of this level. */
  readonly electrons: number;
  /** Energy excluding rest energy. */
  readonly energyHartree: number;
}

/** Density and levels from {@link freeAtom}. */
export interface FreeAtom {
  /** Energies, electron count and convergence. */
  readonly summary: AtomSummary;
  /** Levels in the order of the configuration table. */
  readonly levels: readonly Level[];
  /** Radial mesh. */
  readonly rBohr: Float64Array;
  /** Electron density, both spins together. */
  readonly densityPerBohr3: Float64Array;
  /** Copy the density into an input for {@link crystal}. */
  atom(): Atom;
}

/** A density table for one kind of atom in a crystal. */
export class Atom {
  /** Radial mesh. */
  readonly rBohr: Float64Array;
  /** Electrons per cubic Bohr. */
  readonly densityPerBohr3: Float64Array;
  /** Nuclear charge. */
  readonly protons: number;
  /** Number of electrons. */
  readonly electrons: number;

  /**
   * Copy radii and density in electrons per cube of the same unit.
   * Use the density itself, without a factor of 4πr².
   */
  constructor(
    r: Numbers,
    density: Numbers,
    protons: number,
    electrons: number,
    options: { lengthUnit: LengthUnit },
  ) {
    checkOptions(options, ["lengthUnit"]);
    const unit = bohr(options.lengthUnit);
    this.rBohr = numbers(r, unit);
    this.densityPerBohr3 = numbers(density, 1 / (unit * unit * unit), this.rBohr.length);
    this.protons = number(protons);
    this.electrons = number(electrons);
    keep(this);
  }
}

/** Look up the ground-state shells. Returns null for ions absent from the table. */
export function configuration(protons: number, charge = 0): Shell[] | null {
  const s = layout.shell;
  return calculate((f) => {
    const p = f.alloc(maxShells * s.size);
    const count = f.core.phaseshifts_configuration(
      integer(protons, "protons"),
      integer(charge, "charge"),
      p,
    );
    if (!count) return null;
    return Array.from({ length: count }, (_, i): Shell => {
      const at = p + i * s.size;
      return [f.int(at + s.n), f.int(at + s.l), f.float(at + s.electrons)];
    });
  });
}

function writeOptions(f: Frame, options: AtomOptions): number {
  const o = layout.free_atom_options;
  const p = f.alloc(o.size);
  f.core.phaseshifts_free_atom_defaults(p);
  const { model, exchange, sphereBohr, speedOfLight, step, maxIterations } = options;
  if (model !== undefined)
    f.putInt(
      p + o.model,
      choice("model", model, ["relativistic", "local", "exchange_only", "hartree_fock"]),
    );
  if (exchange !== undefined) f.putFloat(p + o.exchange, exchange);
  if (speedOfLight !== undefined) f.putFloat(p + o.speed_of_light, speedOfLight);
  if (step !== undefined) f.putFloat(p + o.step, step);
  if (maxIterations !== undefined)
    f.putInt(p + o.max_iterations, integer(maxIterations, "maxIterations"));
  if (sphereBohr !== undefined) {
    const [charge, radius] = numbers(sphereBohr, 1, 2);
    // A zero charge signals an absent sphere to the C interface.
    if (charge === 0) throw new RangeError("A Watson sphere needs a positive charge");
    f.putFloat(p + o.sphere_charge, charge);
    f.putFloat(p + o.sphere_radius, radius);
  }
  return p;
}

function readSummary(f: Frame, p: number): AtomSummary {
  const s = layout.free_atom_summary;
  return {
    charge: f.float(p + s.charge),
    electrons: f.float(p + s.electrons),
    totalHartree: f.float(p + s.total),
    kineticHartree: f.float(p + s.kinetic),
    nuclearHartree: f.float(p + s.nuclear),
    coulombHartree: f.float(p + s.hartree),
    exchangeCorrelationHartree: f.float(p + s.exchange_correlation),
    sphereHartree: f.float(p + s.sphere),
    squareRadiusBohr2: f.float(p + s.square_radius),
    virialHartree: f.float(p + s.virial),
    totalErrorHartree: f.float(p + s.total_error),
    levelErrorHartree: f.float(p + s.level_error),
    iterations: f.int(p + s.iterations),
  };
}

/**
 * Calculate a free atom with 1 to 103 protons and protons minus charge electrons.
 * Omit shells or pass null for the ground state. Fractional charges need explicit shells.
 */
export function freeAtom(
  protons: number,
  charge = 0,
  shells: readonly Shell[] | null = null,
  options: AtomOptions = {},
): FreeAtom {
  checkOptions(options, ["model", "exchange", "sphereBohr", "speedOfLight", "step", "maxIterations"]);
  return calculate((f) => {
    const s = layout.shell;
    const count = shells?.length ?? 0;
    const given = shells === null ? 0 : f.alloc(count * s.size);
    if (shells !== null) {
      for (let i = 0; i < count; i++) {
        const [n, l, electrons] = numbers(shells[i], 1, 3);
        const at = given + i * s.size;
        f.putInt(at + s.n, integer(n, "n"));
        f.putInt(at + s.l, integer(l, "l"));
        f.putFloat(at + s.electrons, electrons);
      }
    }
    const po = writeOptions(f, options);
    const a = layout.free_atom_summary;
    const level = layout.level;
    const p = f.alloc(a.size);
    const pl = f.alloc(level.size * maxLevels);
    const capacity = 12500; // Header guarantee, including refined meshes.
    const r = f.alloc(8 * capacity);
    const density = f.alloc(8 * capacity);
    const fault = f.alloc(layout.fault.size);
    f.check(
      f.core.phaseshifts_free_atom(
        integer(protons, "protons"),
        number(charge),
        given,
        count,
        po,
        p,
        pl,
        r,
        density,
        capacity,
        fault,
      ),
      fault,
    );
    const points = f.int(p + a.points);
    const summary = Object.freeze(readSummary(f, p));
    const levels = Array.from({ length: f.int(p + a.levels) }, (_, i) => {
      const at = pl + i * level.size;
      return Object.freeze({
        n: f.int(at + level.n),
        l: f.int(at + level.l),
        twoJ: f.int(at + level.two_j),
        electrons: f.float(at + level.electrons),
        energyHartree: f.float(at + level.energy),
      });
    });
    const rBohr = f.copy(r, points);
    const densityPerBohr3 = f.copy(density, points);
    return Object.freeze({
      summary,
      levels: Object.freeze(levels),
      rBohr: rBohr.slice(),
      densityPerBohr3: densityPerBohr3.slice(),
      atom: () =>
        new Atom(rBohr, densityPerBohr3, summary.charge, summary.electrons, { lengthUnit: "bohr" }),
    });
  });
}
