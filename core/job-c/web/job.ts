// phsh-job in WebAssembly for a browser and Node. You give the bytes of phsh_job_c.wasm, this file
// starts nothing and loads nothing by itself. The bytes of requests and results are in
// ../include/phsh_job.h.

export type Vector = readonly [number, number, number];

export interface Site {
  /** 1 to 24 letters, digits or _. */
  label: string;
  /** Nuclear charge, 1 to 103. */
  z: number;
  /** Cartesian coordinates in Å. */
  position: Vector;
  /** Muffin-tin radius in Å. */
  radius: number;
}

export interface Request {
  /** a1 and a2 in the surface plane (z = 0) and a3 into the bulk (z < 0), in Å. */
  a: readonly [Vector, Vector, Vector];
  /** b1 = m11 a1 + m12 a2 and b2 = m21 a1 + m22 a2, without unit. Default 1 x 1. */
  superstructure?: readonly [readonly [number, number], readonly [number, number]];
  /** Copies of the bulk atoms along a3 below the overlayer. */
  repeats: number;
  bulk: readonly Site[];
  overlayer: readonly Site[];
  /** First energy, step and vr in eV against the vacuum. */
  energies: { start: number; step: number; count: number; vr: number };
  lMax: number;
  /** Constant between the spheres of the bulk in Hartree. `seal` fills it. */
  constant?: number;
}

export interface Row {
  /** Largest change of a phase between two energies in rad. */
  step: number;
  /** Smallest coherence of the two spins, without unit. */
  coherence: number;
  /** Largest estimate of an error in rad. */
  error: number;
  /** Six numbers for each energy and l, l running first: up, down, mean (rad), coherence, error, mesh error (rad). */
  phases: Float64Array;
}

export interface Tables {
  /** All bytes `PSR1`. */
  bytes: Uint8Array;
  /** The request with the positions of this trial, bytes `PSQ1` (Å, eV, Hartree). */
  request: Uint8Array;
  /** Constant between the spheres of the bulk in Hartree. */
  constant: number;
  /** Energies inside in Hartree, one more below and one above the requested ones. */
  energies: Float64Array;
  /** The bulk rows, then the overlayer rows. */
  rows: Row[];
  /** Sum of the numbers of the warnings of the core for the bulk, 0 without a warning. */
  bulkWarnings: number;
  /** The same sum for the slab of this trial. */
  slabWarnings: number;
}

/** There is no result. */
export class JobError extends Error {
  readonly code: string;
  readonly stage: string;
  /** Rows which it is about, `B0` is the first bulk row and `O0` the first overlayer row. */
  readonly ids: readonly string[];
  /** Number of the error of phaseshifts-core, if there is one. */
  readonly core: number | null;
  /** True if the spheres overlap: the structure is not allowed, nothing went wrong. */
  readonly forbidden: boolean;

  constructor(bytes: Uint8Array) {
    const r = new Reader(bytes, "PSF1");
    const code = r.text();
    const stage = r.text();
    const ids = Array.from({ length: r.int() }, () => r.text());
    const core = r.byte() === 1 ? r.signed() : null;
    super(r.text());
    this.name = "JobError";
    this.code = code;
    this.stage = stage;
    this.ids = ids;
    this.core = core;
    this.forbidden = r.byte() === 1;
  }
}

class Reader {
  private readonly bytes: Uint8Array;
  private readonly view: DataView;
  private at = 4;

  constructor(bytes: Uint8Array, name: string) {
    this.bytes = bytes;
    this.view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    if (new TextDecoder().decode(bytes.subarray(0, 4)) !== name) throw new Error(`These are not the bytes ${name}.`);
  }

  private next(count: number): number {
    this.at += count;
    return this.at - count;
  }

  byte(): number {
    return this.view.getUint8(this.next(1));
  }
  int(): number {
    return this.view.getUint32(this.next(4));
  }
  signed(): number {
    return this.view.getInt32(this.next(4));
  }
  float(): number {
    return this.view.getFloat64(this.next(8));
  }
  floats(count: number): Float64Array {
    return Float64Array.from({ length: count }, () => this.float());
  }
  blob(): Uint8Array {
    const length = this.int();
    const start = this.next(length);
    return this.bytes.slice(start, start + length);
  }
  left(): number {
    return this.view.byteLength - this.at;
  }
  text(): string {
    return new TextDecoder().decode(this.blob());
  }
}

// A caller without types can give another value. A short or long row would move all numbers behind
// it, and text or null would become a number. NaN and infinity are numbers, the job judges them.
function number(name: string, value: unknown): number {
  if (typeof value !== "number") throw new TypeError(`${name} must be a number.`);
  return value;
}

function vector(name: string, value: unknown): number[] {
  const row: unknown[] =
    Array.isArray(value) && value.length === 3 ? [value[0], value[1], value[2]] : [];
  if (row.length !== 3 || !row.every((x) => typeof x === "number"))
    throw new TypeError(`${name} must be three numbers.`);
  return row as number[];
}

// m11, m12, m21 and m22 of an array of two arrays of two numbers.
function matrix(value: unknown): number[] {
  const pair = (x: unknown): unknown[] => {
    if (!Array.isArray(x) || x.length !== 2)
      throw new TypeError("superstructure must be two rows of two numbers.");
    return [x[0], x[1]];
  };
  return pair(value)
    .flatMap(pair)
    .map((x) => number("each entry of superstructure", x));
}

/**
 * The canonical bytes `PSQ1` of a request (Å, eV, Hartree). The job checks the values. A cell vector
 * or a position which is not an array of three numbers is a `TypeError`, and so are another
 * superstructure than two rows of two numbers, a label which is not a string and a radius, energy or
 * constant which is not a number.
 */
export function encodeRequest(request: Request): Uint8Array {
  const out: number[] = [];
  const view = new DataView(new ArrayBuffer(8));
  const push = (count: number): void => {
    for (let i = 0; i < count; i++) out.push(view.getUint8(i));
  };
  const int = (x: number): void => {
    if (!Number.isInteger(x) || x < 0 || x > 0xffffffff) throw new RangeError(`${String(x)} is not a u32.`);
    view.setUint32(0, x);
    push(4);
  };
  const signed = (x: number): void => {
    if (x !== (x | 0)) throw new RangeError(`${String(x)} is not an i32.`);
    view.setInt32(0, x);
    push(4);
  };
  const floats = (...values: number[]): void => {
    for (const x of values) {
      view.setFloat64(0, x + 0);
      push(8);
    }
  };
  const text = (value: string): void => {
    const bytes = new TextEncoder().encode(value);
    int(bytes.length);
    for (const byte of bytes) out.push(byte);
  };

  for (const byte of new TextEncoder().encode("PSQ1")) out.push(byte);
  const a: unknown = request.a;
  if (!Array.isArray(a) || a.length !== 3) throw new TypeError("a must be three vectors.");
  for (const i of [0, 1, 2]) floats(...vector(`a[${String(i)}]`, a[i]));
  const superstructure =
    request.superstructure === undefined
      ? [
          [1, 0],
          [0, 1],
        ]
      : request.superstructure;
  for (const m of matrix(superstructure)) signed(m);
  int(request.repeats);
  for (const list of ["bulk", "overlayer"] as const) {
    int(request[list].length);
    for (const [i, site] of request[list].entries()) {
      const label: unknown = site.label;
      if (typeof label !== "string")
        throw new TypeError(`${list}[${String(i)}].label must be a string.`);
      text(label);
      int(site.z);
      floats(...vector(`${list}[${String(i)}].position`, site.position));
      floats(number(`${list}[${String(i)}].radius`, site.radius));
    }
  }
  const { start, step, count, vr } = request.energies;
  floats(number("energies.start", start), number("energies.step", step));
  int(count);
  floats(number("energies.vr", vr));
  int(request.lMax);
  if (request.constant === undefined) out.push(0);
  else {
    out.push(1);
    floats(number("constant", request.constant));
  }
  return Uint8Array.from(out);
}

function decodeTables(bytes: Uint8Array): Tables {
  const r = new Reader(bytes, "PSR1");
  const request = r.blob();
  const constant = r.float();
  const energies = r.floats(r.int());
  const rows = Array.from({ length: r.int() }, () => ({
    step: r.float(),
    coherence: r.float(),
    error: r.float(),
    phases: r.floats(6 * r.int()),
  }));
  // tables of interface 1 end behind the rows, then the warnings are not known, which is not 0
  if (r.left() !== 8) throw new Error("These bytes PSR1 are not the ones of interface 2.");
  return { bytes, request, constant, energies, rows, bulkWarnings: r.int(), slabWarnings: r.int() };
}

interface Exports extends WebAssembly.Exports {
  memory: WebAssembly.Memory;
  phsh_job_interface(): number;
  phsh_job_seal(request: number, length: number, result: number): number;
  phsh_job_prepare(request: number, length: number, prepared: number, failure: number): number;
  phsh_job_evaluate(prepared: number, positions: number, atoms: number, result: number): number;
  phsh_job_data(bytes: number): number;
  phsh_job_length(bytes: number): number;
  phsh_job_free_bytes(bytes: number): void;
  phsh_job_free_prepared(prepared: number): void;
  phsh_job_alloc(bytes: number): number;
  phsh_job_free(pointer: number, bytes: number): void;
}

/** One instance of the module. */
export class Job {
  private readonly wasm: Exports;
  private stopped = false;

  private constructor(wasm: Exports) {
    this.wasm = wasm;
  }

  /** `module` has the bytes of phsh_job_c.wasm. */
  static async create(module: BufferSource): Promise<Job> {
    const { instance } = await WebAssembly.instantiate(module, {});
    const wasm = instance.exports as Exports;
    if (typeof wasm.phsh_job_interface !== "function" || wasm.phsh_job_interface() !== 2)
      throw new Error("Incompatible WebAssembly module. Expected interface 2.");
    return new Job(wasm);
  }

  /** The request with the constant of its bulk, as bytes `PSQ1`. */
  seal(request: Request | Uint8Array): Uint8Array {
    const bytes = request instanceof Uint8Array ? request : encodeRequest(request);
    return this.call(bytes, 4, (at, out) => this.wasm.phsh_job_seal(at, bytes.length, out), (out) => this.take(out));
  }

  /** What all trials of a sealed request share. Call `free` when you have finished. */
  prepare(request: Uint8Array): Prepared {
    const pointer = this.call(
      request,
      8,
      (at, out) => this.wasm.phsh_job_prepare(at, request.length, out, out + 4),
      (out) => this.pointer(out),
      4,
    );
    return new Prepared(this, pointer);
  }

  /** For `Prepared`. */
  evaluate(prepared: number, positions: readonly Vector[]): Tables {
    if (!Array.isArray(positions)) throw new TypeError("positions must be a list of vectors.");
    // Array.from also visits a hole in the list, which map and flat leave out
    const rows = Array.from(positions, (row, i) => vector(`positions[${String(i)}]`, row));
    const bytes = new Uint8Array(24 * rows.length);
    const view = new DataView(bytes.buffer);
    rows.flat().forEach((x, i) => {
      view.setFloat64(8 * i, x, true);
    });
    return decodeTables(
      this.call(
        bytes,
        4,
        (at, out) => this.wasm.phsh_job_evaluate(prepared, at, rows.length, out),
        (out) => this.take(out),
      ),
    );
  }

  /** For `Prepared`. */
  release(prepared: number): void {
    this.cleanup(() => this.wasm.phsh_job_free_prepared(prepared), false);
  }

  // Each call of the module goes through here. The module has no imports, so what a call throws is a
  // trap: its memory can be in any state, and it is not called again.
  private enter<T>(call: () => T): T {
    if (this.stopped) throw new Error("The module stopped before. Make a new Job.");
    try {
      return call();
    } catch (error) {
      this.stopped = true;
      throw error;
    }
  }

  // Frees something, but nothing after a trap. If this traps while there is a failure already
  // (`failed`), the instance stops and that failure stays the error.
  private cleanup(free: () => void, failed: boolean): void {
    if (this.stopped) return;
    try {
      this.enter(free);
    } catch (error) {
      if (!failed) throw error;
    }
  }

  // Each view is made anew, because a call can make the memory larger and then the old one is empty.
  private buffer(): ArrayBuffer {
    return this.wasm.memory.buffer;
  }

  private pointer(at: number): number {
    return new DataView(this.buffer()).getUint32(at, true);
  }

  /** Copies and frees the result whose pointer is at `out`. `failed`: the result is a failure. */
  private take(out: number, failed = false): Uint8Array {
    const result = this.pointer(out);
    const start = this.enter(() => this.wasm.phsh_job_data(result));
    const length = this.enter(() => this.wasm.phsh_job_length(result));
    const copy = new Uint8Array(this.buffer()).slice(start, start + length);
    this.cleanup(() => this.wasm.phsh_job_free_bytes(result), failed);
    return copy;
  }

  /** If there is no memory, `held`, the block which the caller already has, is freed. */
  private alloc(bytes: number, held?: readonly [pointer: number, bytes: number]): number {
    const pointer = this.enter(() => this.wasm.phsh_job_alloc(bytes));
    if (pointer === 0) {
      if (held) this.cleanup(() => this.wasm.phsh_job_free(...held), true);
      throw new RangeError("There is not enough memory.");
    }
    return pointer;
  }

  /**
   * Puts `input` into the module, calls `run` with its address and the one of `size` bytes for
   * pointers, and reads the result. The failure of status 1 is at `failure` bytes after `out`.
   */
  private call<T>(
    input: Uint8Array,
    size: number,
    run: (input: number, out: number) => number,
    read: (out: number) => T,
    failure = 0,
  ): T {
    const at = this.alloc(input.length);
    const out = this.alloc(size, [at, input.length]);
    let failed = true; // until the result is read
    try {
      new Uint8Array(this.buffer()).set(input, at);
      const status = this.enter(() => run(at, out));
      if (status === 1) throw new JobError(this.take(out + failure, true));
      if (status !== 0) throw new Error(`phsh-job: status ${String(status)}.`);
      const result = read(out);
      failed = false;
      return result;
    } finally {
      this.cleanup(() => this.wasm.phsh_job_free(at, input.length), failed);
      this.cleanup(() => this.wasm.phsh_job_free(out, size), failed);
    }
  }
}

/** A prepared surface inside of the module. */
export class Prepared {
  private readonly job: Job;
  private pointer: number;

  constructor(job: Job, pointer: number) {
    this.job = job;
    this.pointer = pointer;
  }

  /** The tables of one trial: the position of each overlayer row in Å, in the order of the request. */
  evaluate(positions: readonly Vector[]): Tables {
    if (this.pointer === 0) throw new Error("This surface was freed.");
    return this.job.evaluate(this.pointer, positions);
  }

  free(): void {
    if (this.pointer !== 0) this.job.release(this.pointer);
    this.pointer = 0;
  }
}
