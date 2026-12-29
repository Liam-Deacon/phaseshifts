import { layout } from "./abi.js";
import { checkKeys, checkOptions } from "./options.js";
import { keep, original } from "./copies.js";
import {
  bohr,
  flag,
  hartree,
  integer,
  number,
  numbers,
  type EnergyUnit,
  type LengthUnit,
  type Numbers,
} from "./units.js";
import { calculate, type Frame } from "./wasm.js";

/** Units and behaviour at the ends of a potential table. */
export interface PotentialOptions {
  /** Nuclear charge in V(r) approaching -Z/r, or zero for a finite potential at the origin. */
  charge: number;
  /** Unit of both mesh and sphere radius. */
  lengthUnit: LengthUnit;
  /** Unit of V. */
  energyUnit: EnergyUnit;
  /** Allow the radius to exceed the last mesh point by up to one interval. */
  extend?: boolean;
}

/** Potential inside a sphere relative to the constant between spheres. */
export class Potential {
  /** Increasing positive radii. */
  readonly rBohr: Float64Array;
  /** Potential energy. Negative means attraction. */
  readonly vHartree: Float64Array;
  /** Radius at which the potential is cut. */
  readonly radiusBohr: number;
  /** Nuclear charge at the origin. */
  readonly charge: number;
  /** Whether to allow extension by one mesh interval. */
  readonly extend: boolean;

  /** Copy a smooth potential V(r) with at least seven samples. */
  constructor(r: Numbers, v: Numbers, radius: number, options: PotentialOptions) {
    checkOptions(options, ["charge", "lengthUnit", "energyUnit", "extend"]);
    const { charge, lengthUnit, energyUnit, extend = false } = options;
    const unit = bohr(lengthUnit);
    this.rBohr = numbers(r, unit);
    this.vHartree = numbers(v, hartree(energyUnit), this.rBohr.length);
    this.radiusBohr = number(radius) / unit;
    this.charge = number(charge);
    this.extend = extend;
    keep(this);
  }
}

/** Controls for the radial equation. */
export interface PhaseOptions {
  /** Unit of the supplied energies. */
  energyUnit: EnergyUnit;
  /** Speed of light in atomic units, larger than the absolute nuclear charge. Defaults to 137.035999177. */
  speedOfLight?: number;
  /** Use the relativistic wave number outside the sphere. Defaults to true. */
  relativisticOutside?: boolean;
  /** Numerical tolerance, 1e-15 to 1e-3. Defaults to 1e-13. */
  tolerance?: number;
}

/** Caller-owned phase tables. The index for energy i and angular momentum l is i * (lMax + 1) + l. */
export interface Phases {
  /** One energy per row, relative to the constant between the spheres. */
  energiesHartree: Float64Array;
  /** Highest angular momentum included. */
  lMax: number;
  /** Phase for j = l + 1/2. */
  upRad: Float64Array;
  /** Phase for j = l - 1/2. Equal to upRad for l = 0. */
  downRad: Float64Array;
  /** Half the angle of the spin-averaged scattering matrix. */
  meanRad: Float64Array;
  /** Magnitude of the spin average. One for equal phases. */
  coherence: Float64Array;
  /** Numerical error bound excluding interpolation. */
  errorRad: Float64Array;
  /** Estimated effect of interpolating the mesh. */
  meshErrorRad: Float64Array;
}

function size(f: Frame, count: number, lMax: number): number {
  if (integer(lMax, "lMax") < 0) throw new RangeError("lMax must be 0 to 100");
  if (lMax > 100) f.check(9);
  return count * (lMax + 1);
}

const phase = layout.phase;
const columns = {
  upRad: phase.up,
  downRad: phase.down,
  meanRad: phase.mean,
  coherence: phase.coherence,
  errorRad: phase.error,
  meshErrorRad: phase.mesh_error,
} as const;

function read(f: Frame, p: number, energiesHartree: Float64Array, lMax: number): Phases {
  const count = energiesHartree.length * (lMax + 1);
  const table = new Float64Array(f.buffer, p, (count * phase.size) / 8);
  const column = (offset: number) => {
    const values = new Float64Array(count);
    for (let i = 0; i < count; i++) values[i] = table[(i * phase.size + offset) / 8];
    return values;
  };
  return {
    energiesHartree,
    lMax,
    upRad: column(columns.upRad),
    downRad: column(columns.downRad),
    meanRad: column(columns.meanRad),
    coherence: column(columns.coherence),
    errorRad: column(columns.errorRad),
    meshErrorRad: column(columns.meshErrorRad),
  };
}

/**
 * Solve for l = 0 to lMax (at most 100). Energies are positive and measured
 * from the constant between the spheres. Use {@link Crystal.energiesHartree} for vacuum energies.
 */
export function phases(
  potential: Potential,
  energies: Numbers,
  lMax: number,
  options: PhaseOptions,
): Phases {
  checkOptions(options, ["energyUnit", "speedOfLight", "tolerance", "relativisticOutside"]);
  checkKeys(potential, ["rBohr", "vHartree", "radiusBohr", "charge", "extend"]);
  const { energyUnit, speedOfLight, tolerance, relativisticOutside } = options;
  const { rBohr, vHartree, charge, radiusBohr, extend } = original(potential);
  const values = numbers(energies, hartree(energyUnit));
  if (
    !(rBohr instanceof Float64Array) ||
    !(vHartree instanceof Float64Array) ||
    rBohr.length !== vHartree.length
  )
    throw new TypeError("Expected one potential value for each radius");
  return calculate((f) => {
    const count = size(f, values.length, lMax);
    const o = layout.options;
    const po = f.alloc(o.size);
    f.core.phaseshifts_defaults(po);
    if (speedOfLight !== undefined) f.putFloat(po + o.speed_of_light, speedOfLight);
    if (tolerance !== undefined) f.putFloat(po + o.tolerance, tolerance);
    if (relativisticOutside !== undefined)
      f.putInt(po + o.relativistic_outside, flag(relativisticOutside));
    f.putInt(po + o.extend_potential, flag(extend));
    const r = f.doubles(rBohr);
    const v = f.doubles(vHartree);
    const pe = f.doubles(values);
    const out = f.alloc(count * phase.size);
    const solve = (start: number, n: number) =>
      f.core.phaseshifts_solve(
        r,
        v,
        rBohr.length,
        number(charge),
        number(radiusBohr),
        pe + 8 * start,
        n,
        lMax,
        po,
        out,
      );
    const code = solve(0, values.length);
    // The C function returns only a status. Ask the same solver for the first bad energy.
    if (code === 6 || code === 10) {
      for (let i = 0; i < values.length; i++) {
        const single = solve(i, 1);
        if (single === 13) f.check(single);
        if (single === code) f.check(code, 0, [i]);
      }
    }
    f.check(code);
    return read(f, out, values, lMax);
  });
}

/**
 * Add multiples of π to each phase curve in order of increasing energy.
 * Reads the current columns, including edits, and returns a new table and
 * the largest remaining step in radians. Use closer energies
 * if the step is not much smaller than π/2.
 */
export function makeContinuous(input: Phases): [phases: Phases, largestChangeRad: number] {
  checkKeys(input, [
    "energiesHartree",
    "lMax",
    "upRad",
    "downRad",
    "meanRad",
    "coherence",
    "errorRad",
    "meshErrorRad",
  ]);
  const { lMax } = input;
  const energies = numbers(input.energiesHartree, 1);
  if (!energies.every(Number.isFinite)) throw new RangeError("Expected finite energies");
  return calculate((f) => {
    const count = size(f, energies.length, lMax);
    const pe = f.doubles(energies);
    const change = f.alloc(8);
    const out = f.alloc(count * phase.size);
    for (const key of Object.keys(columns) as (keyof typeof columns)[]) {
      const values = input[key];
      if (!(values instanceof Float64Array) || values.length !== count || !values.every(Number.isFinite))
        throw new RangeError(`Expected ${String(count)} finite values in ${key}`);
      const table = new Float64Array(f.buffer, out, (count * phase.size) / 8);
      for (let i = 0; i < count; i++) table[(i * phase.size + columns[key]) / 8] = values[i];
    }
    f.check(f.core.phaseshifts_make_continuous(out, pe, energies.length, lMax, change));
    return [read(f, out, energies, lMax), f.float(change)];
  });
}
