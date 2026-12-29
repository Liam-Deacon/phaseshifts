import { layout } from "./abi.js";
import { checkKeys, checkOptions } from "./options.js";
import { original } from "./copies.js";
import type { Atom } from "./atom.js";
import { Potential } from "./phases.js";
import {
  bohr,
  choice,
  flag,
  hartree,
  integer,
  number,
  numbers,
  type EnergyUnit,
  type LengthUnit,
  type Numbers,
  type Vector,
} from "./units.js";
import { calculate, type Frame } from "./wasm.js";

/** One atom in the cell. All lengths use the unit passed to {@link crystal}. */
export class Site {
  /** Cartesian coordinates. */
  readonly position: Vector;
  /** Zero-based index into the atom list. */
  readonly kind: number;
  /** Muffin-tin radius, or zero to choose it from the atomic potentials. */
  readonly radius: number;

  /** Place one atom of the given kind. */
  constructor(position: Vector, kind: number, radius = 0) {
    const [x, y, z] = numbers(position, 1, 3);
    this.position = [x, y, z];
    this.kind = integer(kind, "kind");
    this.radius = number(radius);
    Object.freeze(this.position);
    Object.freeze(this);
  }
}

/** Parameters for a crystal or slab. */
export interface CrystalOptions {
  /** Common unit of the lattice vectors, site positions and site radii. */
  lengthUnit: LengthUnit;
  /** Matching bulk calculation for a slab with the same list of atoms. */
  bulk?: Crystal;
  /** Exchange factor for the scattered electron, 0 to 1.5. Defaults to 2/3. */
  exchange?: number;
  /** Radii per sphere, 7 to 1000000. Defaults to 600. */
  points?: number;
  /** First output radius, within the density table. Defaults to 1e-5 Bohr. */
  firstRadiusBohr?: number;
  /** Maximum estimated error, 1e-12 to 1 Hartree. Defaults to 1e-5. */
  maxErrorHartree?: number;
  /** Use mean exchange (default) or exchange at the mean density. */
  constant?: "mean" | "mean_density";
  /** Use the bulk constant (default) or the mean between the outer planes. */
  slab?: "bulk" | "planes";
  /** Accept overlapping spheres with a warning. */
  allowOverlap?: boolean;
}

/** Values for the whole cell. Error estimates do not account for the choice of model. */
export interface Summary {
  /** Potential between spheres, already subtracted from V. */
  readonly constantHartree: number;
  /** Constant for mean exchange. */
  readonly meanHartree: number;
  /** Constant for exchange at the mean density. */
  readonly meanDensityHartree: number;
  /** Mean Coulomb potential between spheres. */
  readonly coulombHartree: number;
  /** Mean electron density between spheres. */
  readonly densityPerBohr3: number;
  /** Volume between spheres, zero for slabs using the bulk constant. */
  readonly volumeBohr3: number;
  /** Neighbour cutoff. */
  readonly cutoffBohr: number;
  /** Estimated error of the constant and the potential beyond 0.5 Bohr. */
  readonly errorHartree: number;
  /** Error from the density tables. */
  readonly tableErrorHartree: number;
  /** Error from distant neighbours. */
  readonly cutoffErrorHartree: number;
  /** Error from integration between spheres. */
  readonly integralErrorHartree: number;
  /** Difference between independent calculations. */
  readonly checkErrorHartree: number;
  /** Error from the ends of the density tables. */
  readonly endsErrorHartree: number;
  /** Estimated error over all radii. */
  readonly innerErrorHartree: number;
  /** Difference between the slab and its bulk. */
  readonly slabErrorHartree: number;
  /** Electron potential above the slab minus that below it. */
  readonly dipoleHartree: number;
  /** Upper bound on the distance to the nearest sphere. */
  readonly gapBohr: number;
  /** Lattice vectors, with a zero third vector for slabs. */
  readonly cellBohr: readonly [Vector, Vector, Vector];
}

/** Values at one site. */
export interface Sphere {
  /** Cartesian coordinates. */
  readonly positionBohr: Vector;
  /** Muffin-tin radius. */
  readonly radiusBohr: number;
  /** Nuclear charge. */
  readonly charge: number;
  /** Potential at the sphere boundary. */
  readonly stepHartree: number;
  /** Coulomb potential at the boundary before subtracting the constant. */
  readonly coulombHartree: number;
  /** Electron density at the boundary. */
  readonly densityPerBohr3: number;
  /** Last usable radius of the density table. */
  readonly tableEndBohr: number;
  /** Index into the list of atoms. */
  readonly kind: number;
  /** First site of the same kind with this potential. */
  readonly sameAs: number;
}

/** Samples inside one sphere. */
export interface Curves {
  /** Radial mesh ending at the sphere radius. */
  readonly rBohr: Float64Array;
  /** Potential relative to the constant. */
  readonly vHartree: Float64Array;
  /** Coulomb part before subtraction of the constant. */
  readonly coulombHartree: Float64Array;
  /** Electron density. */
  readonly densityPerBohr3: Float64Array;
}

/** Crystal or slab result. Site indices start at zero. */
export interface Crystal {
  /** Cell constants and error estimates. */
  readonly summary: Summary;
  /** One entry per site, in input order. */
  readonly spheres: readonly Sphere[];
  /** Read these warnings after each calculation. The library does not log them. */
  readonly warnings: ReadonlyMap<number, string>;
  /** Get the radial tables for a site. */
  curves(site: number): Curves;
  /** Get an input for {@link phases}. */
  potential(site: number): Potential;
  /** Convert vacuum energies to Hartree and subtract the constant once. */
  energiesHartree(vacuum: Numbers, options: { energyUnit: EnergyUnit }): Float64Array;
}

// Only these two records are needed by the slab calculation. Keep private, immutable
// copies so editing a result cannot change the site count sent to the core.
const bulkData = new WeakMap<Crystal, { summary: Uint8Array; spheres: Uint8Array }>();

function writeOptions(f: Frame, options: CrystalOptions) {
  const o = layout.crystal_options;
  const p = f.alloc(o.size);
  f.core.phaseshifts_crystal_defaults(p);
  const { exchange, firstRadiusBohr, maxErrorHartree, constant, slab, allowOverlap, points } = options;
  if (exchange !== undefined) f.putFloat(p + o.exchange, exchange);
  if (firstRadiusBohr !== undefined) f.putFloat(p + o.first_radius, firstRadiusBohr);
  if (maxErrorHartree !== undefined) f.putFloat(p + o.max_error, maxErrorHartree);
  if (points !== undefined) {
    if (integer(points, "points") < 7 || points > 1000000) f.check(31);
    f.putInt(p + o.points, points);
  }
  if (constant !== undefined)
    f.putInt(p + o.constant, choice("constant", constant, ["mean", "mean_density"]));
  if (slab !== undefined) f.putInt(p + o.slab, choice("slab", slab, ["bulk", "planes"]));
  if (allowOverlap !== undefined) f.putInt(p + o.allow_overlap, flag(allowOverlap));
  return p;
}

function writeAtoms(f: Frame, atoms: readonly Atom[]) {
  const a = layout.atom;
  const p = f.alloc(a.size * atoms.length);
  for (let i = 0; i < atoms.length; i++) {
    const { rBohr, densityPerBohr3, protons, electrons } = original(atoms[i]);
    if (
      !(rBohr instanceof Float64Array) ||
      !(densityPerBohr3 instanceof Float64Array) ||
      rBohr.length !== densityPerBohr3.length
    )
      throw new TypeError("Expected one density value for each radius");
    const at = p + i * a.size;
    f.putInt(at + a.r, f.doubles(rBohr));
    f.putInt(at + a.density, f.doubles(densityPerBohr3));
    f.putInt(at + a.points, rBohr.length);
    f.putFloat(at + a.charge, protons);
    f.putFloat(at + a.electrons, electrons);
  }
  return p;
}

function writeSites(f: Frame, sites: readonly Site[], unit: number) {
  const s = layout.site;
  const p = f.alloc(s.size * sites.length);
  for (let i = 0; i < sites.length; i++) {
    const { position, radius, kind } = sites[i];
    const at = p + i * s.size;
    const xyz = numbers(position, unit, 3);
    new Float64Array(f.buffer, at + s.position, 3).set(xyz);
    f.putFloat(at + s.radius, number(radius) / unit);
    f.putInt(at + s.kind, integer(kind, "kind"));
  }
  return p;
}

function vector(f: Frame, p: number): Vector {
  return Object.freeze([f.float(p), f.float(p + 8), f.float(p + 16)] as const);
}

function readSummary(f: Frame, p: number): Summary {
  const s = layout.summary;
  const cell = p + s.cell;
  return {
    constantHartree: f.float(p + s.constant),
    meanHartree: f.float(p + s.mean),
    meanDensityHartree: f.float(p + s.mean_density),
    coulombHartree: f.float(p + s.coulomb),
    densityPerBohr3: f.float(p + s.density),
    volumeBohr3: f.float(p + s.volume),
    cutoffBohr: f.float(p + s.cutoff),
    errorHartree: f.float(p + s.error),
    tableErrorHartree: f.float(p + s.table_error),
    cutoffErrorHartree: f.float(p + s.cutoff_error),
    integralErrorHartree: f.float(p + s.integral_error),
    checkErrorHartree: f.float(p + s.check_error),
    endsErrorHartree: f.float(p + s.ends_error),
    innerErrorHartree: f.float(p + s.inner_error),
    slabErrorHartree: f.float(p + s.slab_error),
    dipoleHartree: f.float(p + s.dipole),
    gapBohr: f.float(p + s.gap),
    cellBohr: [vector(f, cell), vector(f, cell + 24), vector(f, cell + 48)],
  };
}

function readSphere(f: Frame, p: number): Sphere {
  const s = layout.sphere;
  return {
    positionBohr: vector(f, p + s.position),
    radiusBohr: f.float(p + s.radius),
    charge: f.float(p + s.charge),
    stepHartree: f.float(p + s.step),
    coulombHartree: f.float(p + s.coulomb),
    densityPerBohr3: f.float(p + s.density),
    tableEndBohr: f.float(p + s.table_end),
    kind: f.int(p + s.kind),
    sameAs: f.int(p + s.same_as),
  };
}

function result(
  summary: Summary,
  spheres: Sphere[],
  warnings: Map<number, string>,
  tables: Curves[],
): Crystal {
  const curves = (site: number) => {
    if (!Number.isInteger(site) || site < 0 || site >= tables.length)
      throw new RangeError("Invalid site index");
    return tables[site];
  };
  Object.freeze(summary.cellBohr);
  spheres.forEach(Object.freeze);
  const copies: Curves[] = [];
  return Object.freeze<Crystal>({
    summary: Object.freeze(summary),
    spheres: Object.freeze(spheres),
    warnings,
    curves(site) {
      const table = curves(site);
      copies[site] ??= Object.freeze(structuredClone(table));
      return copies[site];
    },
    potential(site) {
      const { rBohr, vHartree } = curves(site);
      const { radiusBohr, charge } = spheres[site];
      return new Potential(rBohr, vHartree, radiusBohr, {
        charge,
        lengthUnit: "bohr",
        energyUnit: "hartree",
      });
    },
    energiesHartree(vacuum, options) {
      checkOptions(options, ["energyUnit"]);
      return numbers(vacuum, hartree(options.energyUnit)).map((e) => e - summary.constantHartree);
    },
  });
}

/**
 * Form muffin-tin potentials in a neutral cell. Give three Cartesian lattice
 * vectors for a bulk crystal or two for a slab. Check the bulk cell yourself.
 */
export function crystal(
  atoms: readonly Atom[],
  cell: readonly Vector[],
  sites: readonly Site[],
  options: CrystalOptions,
): Crystal {
  checkOptions(options, [
    "lengthUnit",
    "bulk",
    "exchange",
    "points",
    "firstRadiusBohr",
    "maxErrorHartree",
    "constant",
    "slab",
    "allowOverlap",
  ]);
  const unit = bohr(options.lengthUnit);
  if (!Array.isArray(atoms) || !Array.isArray(sites))
    throw new TypeError("Expected lists of atoms and sites");
  for (const atom of atoms) checkKeys(atom, ["rBohr", "densityPerBohr3", "protons", "electrons"]);
  for (const site of sites) checkKeys(site, ["position", "kind", "radius"]);
  if (cell.length !== 2 && cell.length !== 3)
    throw new RangeError("Expected two or three lattice vectors");
  const vectors = new Float64Array(3 * cell.length);
  for (let i = 0; i < cell.length; i++) vectors.set(numbers(cell[i], unit, 3), 3 * i);
  return calculate((f) => {
    const o = writeOptions(f, options);
    const points = f.int(o + layout.crystal_options.points);
    const input = layout.crystal_input;
    const p = f.alloc(input.size);
    f.putInt(p + input.atoms, writeAtoms(f, atoms));
    f.putInt(p + input.atom_count, atoms.length);
    f.putInt(p + input.cell, f.doubles(vectors));
    f.putInt(p + input.vector_count, cell.length);
    f.putInt(p + input.sites, writeSites(f, sites, unit));
    f.putInt(p + input.site_count, sites.length);
    f.putInt(p + input.options, o);
    const bulk = options.bulk === undefined ? undefined : bulkData.get(options.bulk);
    if (options.bulk !== undefined && !bulk) throw new TypeError("bulk must be a crystal result");
    const copy = (data: Uint8Array) => {
      const dest = f.alloc(data.length);
      new Uint8Array(f.buffer, dest, data.length).set(data);
      return dest;
    };
    f.putInt(p + input.bulk, bulk ? copy(bulk.summary) : 0);
    f.putInt(p + input.bulk_spheres, bulk ? copy(bulk.spheres) : 0);
    const ps = f.alloc(layout.summary.size);
    const sphereBytes = layout.sphere.size * sites.length;
    const list = f.alloc(sphereBytes);
    const count = 4 * points * sites.length;
    const out = f.alloc(8 * count);
    const fault = f.alloc(layout.fault.size);
    f.check(f.core.phaseshifts_crystal(p, ps, list, out, count, fault), fault);
    const mask = f.int(ps + layout.summary.warnings);
    const warnings = new Map<number, string>();
    for (let bit = 1; bit <= mask; bit *= 2) {
      if (mask & bit) warnings.set(bit, f.text(f.core.phaseshifts_warning(bit)));
    }
    const spheres = sites.map((_, i) => readSphere(f, list + i * layout.sphere.size));
    const tables = sites.map((_, i) => {
      const part = (k: number) => f.copy(out + 8 * (4 * i + k) * points, points);
      return { rBohr: part(0), vHartree: part(1), coulombHartree: part(2), densityPerBohr3: part(3) };
    });
    const solid = result(readSummary(f, ps), spheres, warnings, tables);
    bulkData.set(solid, {
      summary: new Uint8Array(f.buffer, ps, layout.summary.size).slice(),
      spheres: new Uint8Array(f.buffer, list, sphereBytes).slice(),
    });
    return solid;
  });
}
