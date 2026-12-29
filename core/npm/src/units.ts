/** Length unit for all distances in a cell, density table or potential. */
export type LengthUnit = "bohr" | "angstrom";
/** Unit for a list of energies or potential values. */
export type EnergyUnit = "hartree" | "rydberg" | "ev";
/** One-dimensional list or typed array of real numbers. */
export type Numbers =
  | readonly number[]
  | Float32Array
  | Float64Array
  | Int8Array
  | Int16Array
  | Int32Array
  | Uint8Array
  | Uint8ClampedArray
  | Uint16Array
  | Uint32Array;
/** Three Cartesian components, in the order x, y, z. */
export type Vector = readonly [number, number, number];

// Divisors and order of operations match the Python interface (CODATA 2022).
/** @internal */
export function bohr(unit: unknown): number {
  if (unit === "bohr") return 1;
  if (unit === "angstrom") return 0.529177210544;
  throw new TypeError('lengthUnit must be "bohr" or "angstrom"');
}

/** @internal */
export function hartree(unit: unknown): number {
  if (unit === "hartree") return 1;
  if (unit === "rydberg") return 2;
  if (unit === "ev") return 27.211386245981;
  throw new TypeError('energyUnit must be "hartree", "rydberg" or "ev"');
}

/** @internal */
export function number(x: unknown): number {
  if (typeof x !== "number") throw new TypeError("Expected a number");
  return x;
}

/** @internal */
export function integer(x: number, name: string): number {
  if (!Number.isInteger(x) || x < -2147483648 || x > 2147483647)
    throw new RangeError(name + " must be a signed 32-bit integer");
  return x;
}

/** @internal */
export function flag(x: boolean): number {
  if (typeof x !== "boolean") throw new TypeError("Expected a boolean");
  return Number(x);
}

/** @internal */
export function choice(name: string, value: string, choices: readonly string[]): number {
  const index = choices.indexOf(value);
  if (index === -1) throw new TypeError(name + " must be one of " + choices.join(", "));
  return index;
}

/** @internal */
export function numbers(values: Numbers, unit: number, expected?: number): Float64Array<ArrayBuffer> {
  if (!Array.isArray(values) && !ArrayBuffer.isView(values))
    throw new TypeError("Expected an array or typed array");
  const count = integer(values.length, "Array length");
  if (expected !== undefined && count !== expected) throw new RangeError("Wrong array length");
  const result = new Float64Array(count);
  for (let i = 0; i < count; i++) result[i] = number(values[i]) / unit;
  return result;
}
