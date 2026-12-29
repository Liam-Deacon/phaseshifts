import { layout, version } from "./abi.js";
import { number } from "./units.js";

/** A calculation failed. The result of that call cannot be used. */
export class PhaseShiftError extends Error {
  /** C status code. Code 13 means the module stopped. */
  readonly code: number;
  /** Zero-based indices of the affected inputs, or n and l of a level. Empty if unknown. */
  readonly which: readonly number[];
  /** Related charge, distance in Bohr, energy in Hartree or other detail. Zero if absent. */
  readonly value: number;

  /** Construct an error with details from the calculation. */
  constructor(message: string, code: number, which: number[] = [], value = 0) {
    super(message);
    this.name = "PhaseShiftError";
    this.code = code;
    this.which = which;
    this.value = value;
  }
}

interface Core extends WebAssembly.Exports {
  memory: WebAssembly.Memory;
  phaseshifts_interface(): number;
  phaseshifts_message(code: number): number;
  phaseshifts_warning(bit: number): number;
  phaseshifts_alloc(bytes: number): number;
  phaseshifts_free(pointer: number, bytes: number): void;
  phaseshifts_configuration(z: number, charge: number, shells: number): number;
  phaseshifts_free_atom_defaults(options: number): void;
  phaseshifts_free_atom(
    z: number,
    charge: number,
    shells: number,
    count: number,
    options: number,
    summary: number,
    levels: number,
    r: number,
    density: number,
    points: number,
    fault: number,
  ): number;
  phaseshifts_crystal_defaults(options: number): void;
  phaseshifts_crystal(
    input: number,
    summary: number,
    spheres: number,
    curves: number,
    count: number,
    fault: number,
  ): number;
  phaseshifts_defaults(options: number): void;
  phaseshifts_solve(
    r: number,
    v: number,
    points: number,
    charge: number,
    radius: number,
    energies: number,
    count: number,
    lMax: number,
    options: number,
    phases: number,
  ): number;
  phaseshifts_make_continuous(
    phases: number,
    energies: number,
    count: number,
    lMax: number,
    change: number,
  ): number;
}

let compiled: WebAssembly.Module | undefined;
let active: Core | undefined;

function start(module: WebAssembly.Module): Core {
  const core = new WebAssembly.Instance(module).exports as Core;
  if (typeof core.phaseshifts_interface !== "function" || core.phaseshifts_interface() !== version)
    throw new Error(`Incompatible WebAssembly module. Expected interface ${String(version)}.`);
  return core;
}

async function load(url: URL | string): Promise<ArrayBuffer | Uint8Array> {
  if (typeof process !== "undefined" && typeof process.getBuiltinModule === "function") {
    // Avoid an import of a Node built-in in browser bundles.
    const file =
      typeof url === "string" && URL.canParse(url) && !/^[a-z]:[\\/]/i.test(url) ? new URL(url) : url;
    if (typeof file === "string" || file.protocol === "file:")
      return process.getBuiltinModule("fs").promises.readFile(file);
  }
  const response = await fetch(url);
  if (!response.ok)
    throw new Error(
      `Cannot load the WebAssembly module (HTTP ${String(response.status)}). Check the .wasm URL passed to init().`,
    );
  return response.arrayBuffer();
}

/**
 * Load the release module once per page, worker or Node process before calculating.
 * Pass a URL, a URL string or the bytes to use another copy of the same interface.
 * Relative strings use the page or worker URL in a browser and the working directory in Node.
 */
export async function init(
  source: string | URL | ArrayBuffer | Uint8Array = new URL("./core.wasm", import.meta.url),
): Promise<void> {
  if (new Uint8Array(new Uint16Array([1]).buffer)[0] !== 1)
    throw new Error("A little-endian host is required");
  const data: unknown =
    typeof source === "string" || source instanceof URL ? await load(source) : source;
  if (
    !(
      data instanceof Uint8Array ||
      data instanceof ArrayBuffer ||
      (typeof SharedArrayBuffer !== "undefined" && data instanceof SharedArrayBuffer)
    )
  )
    throw new TypeError("Pass a .wasm URL, string, ArrayBuffer or Uint8Array to init().");
  const bytes = data instanceof Uint8Array ? new Uint8Array(data) : new Uint8Array(data).slice();
  let module: WebAssembly.Module;
  try {
    module = await WebAssembly.compile(bytes);
  } catch (cause) {
    if (!(cause instanceof WebAssembly.CompileError)) throw cause;
    if (/content security policy|\bCSP\b|unsafe-eval|code generation disallowed/i.test(cause.message))
      throw Object.assign(
        new WebAssembly.CompileError(
          `${cause.message} Check the page's Content Security Policy for 'wasm-unsafe-eval'.`,
        ),
        { cause },
      );
    const head = new TextDecoder().decode(bytes.subarray(0, 256)).trimStart();
    const kind = head.startsWith("<") ? "HTML or markup" : "invalid WebAssembly";
    throw Object.assign(
      new WebAssembly.CompileError(
        `Received ${kind} (${String(bytes.length)} bytes). Check that the bundler emits core.wasm and pass its URL to init().`,
      ),
      { cause },
    );
  }
  active = start(module);
  compiled = module;
}

// Each calculation owns its allocations until its result has been copied. Never
// retain a view across an allocation or a Rust call, either can grow the memory.
/** @internal */
export class Frame {
  readonly core: Core;
  readonly blocks: [number, number][] = [];

  constructor(core: Core) {
    this.core = core;
  }

  get buffer(): ArrayBuffer {
    return this.core.memory.buffer;
  }

  alloc(bytes: number): number {
    const p =
      Number.isSafeInteger(bytes) && bytes >= 0 && bytes < 2 ** 31
        ? this.core.phaseshifts_alloc(bytes) >>> 0
        : 0;
    if (!p) throw new PhaseShiftError("Not enough WebAssembly memory. Try a smaller calculation.", 34);
    this.blocks.push([p, bytes]);
    return p;
  }

  doubles(values: Float64Array): number {
    const p = this.alloc(values.byteLength);
    new Float64Array(this.buffer, p, values.length).set(values);
    return p;
  }

  copy(p: number, count: number): Float64Array<ArrayBuffer> {
    return new Float64Array(this.buffer, p, count).slice();
  }

  float(p: number): number {
    return new DataView(this.buffer).getFloat64(p, true);
  }

  int(p: number): number {
    return new DataView(this.buffer).getInt32(p, true);
  }

  putFloat(p: number, value: number): void {
    new DataView(this.buffer).setFloat64(p, number(value), true);
  }

  putInt(p: number, value: number): void {
    new DataView(this.buffer).setInt32(p, value, true);
  }

  text(p: number): string {
    const bytes = new Uint8Array(this.buffer, p >>> 0);
    return new TextDecoder().decode(bytes.subarray(0, bytes.indexOf(0)));
  }

  check(code: number, fault = 0, which: number[] = []): void {
    if (code === 0) return;
    if (code === 13) throw new WebAssembly.RuntimeError("Internal error");
    const { first, second, value } = layout.fault;
    if (fault) which = [this.int(fault + first), this.int(fault + second)].filter((i) => i >= 0);
    throw new PhaseShiftError(
      this.text(this.core.phaseshifts_message(code)),
      code,
      which,
      fault ? this.float(fault + value) : 0,
    );
  }
}

/** @internal */
export function calculate<T>(run: (frame: Frame) => T): T {
  if (!compiled) throw new Error("Call await init() before calculating.");
  active ??= start(compiled);
  const frame = new Frame(active);
  try {
    try {
      return run(frame);
    } catch (error) {
      // Only a returned status guarantees that Rust unwound normally. Stack
      // exhaustion can escape as a JS RangeError with a suspended allocator.
      if (!(error instanceof PhaseShiftError)) active = undefined;
      throw error;
    } finally {
      if (active === frame.core) {
        for (const [p, bytes] of frame.blocks.reverse()) frame.core.phaseshifts_free(p, bytes);
      }
    }
  } catch (error) {
    // This also covers exceptions from the allocator during cleanup.
    if (error instanceof PhaseShiftError) throw error;
    active = undefined;
    if (!(error instanceof WebAssembly.RuntimeError)) throw error;
    throw new PhaseShiftError(
      "Internal error. WebAssembly stopped. The next call will start a fresh instance.",
      13,
    );
  }
}
