// What job.ts does before and around a call, with a stand-in for the module. No calculation.
// node --experimental-strip-types --test job-c/tests/input.test.mjs
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { test } from "node:test";
import { encodeRequest, Job, JobError, Prepared } from "../web/job.ts";

// bytes "PSR1" with no request, no energies, no rows and no warnings
const TABLES = Buffer.concat([Buffer.from("PSR1"), Buffer.alloc(28)]);
const text = (value) => Buffer.concat([Buffer.from([0, 0, 0, value.length]), Buffer.from(value)]);
// bytes "PSF1": code, stage, no ids, no core number, message, not forbidden
const FAILURE = Buffer.concat([
  Buffer.from("PSF1"),
  text("count"),
  text("input"),
  Buffer.alloc(5),
  text("bad"),
  Buffer.alloc(1),
]);

/**
 * Exports like those of phsh_job_c.wasm. `calls` has each call, `live` each block which is not freed.
 * `nulls` are the numbers of the allocations which give null, the first one is 1. `status` is what
 * seal, prepare and evaluate give. The call number `trap.at` (from 0) or the calls with the name
 * `trap.name` throw `trap.error`.
 */
function standIn({ nulls = [], status = 0, at: trapAt, tables = TABLES } = {}) {
  const memory = new WebAssembly.Memory({ initial: 1 });
  const view = () => new DataView(memory.buffer);
  const calls = [];
  const live = new Map();
  const seen = {};
  const trap = { at: trapAt, name: undefined, error: new WebAssembly.RuntimeError("unreachable") };
  let next = 1024;
  let allocations = 0;

  const result = status === 1 ? FAILURE : tables;
  new Uint8Array(memory.buffer).set(result, 16);
  const call = (name) => {
    calls.push(name);
    if (calls.length - 1 === trap.at || name === trap.name) throw trap.error;
  };
  const give = (out) => {
    if (status === 0 || status === 1) view().setUint32(out, 8, true);
    return status;
  };
  const exports = {
    memory,
    phsh_job_alloc(bytes) {
      call("alloc");
      if (nulls.includes(++allocations)) return 0;
      const pointer = next;
      next += Math.ceil(Math.max(bytes, 1) / 8) * 8;
      live.set(pointer, bytes);
      return pointer;
    },
    phsh_job_free(pointer, bytes) {
      call("free");
      assert.equal(live.get(pointer), bytes, "freed with the size of its allocation, once");
      live.delete(pointer);
    },
    phsh_job_seal(input, length, out) {
      call("seal");
      return give(out);
    },
    phsh_job_prepare(input, length, prepared, failure) {
      call("prepare");
      return give(status === 1 ? failure : prepared);
    },
    phsh_job_evaluate(prepared, input, atoms, out) {
      call("evaluate");
      seen.atoms = atoms;
      seen.numbers = Array.from({ length: 3 * atoms }, (_, i) => view().getFloat64(input + 8 * i, true));
      return give(out);
    },
    phsh_job_data: () => (call("data"), 16),
    phsh_job_length: () => (call("length"), result.length),
    phsh_job_free_bytes: () => call("free_bytes"),
    phsh_job_free_prepared: () => call("free_prepared"),
  };
  return { job: new Job(exports), calls, live, seen, trap };
}

const request = () => ({
  a: [
    [2.9, 0, 0],
    [0, 2.7, 0],
    [0, 0, -2.5],
  ],
  repeats: 3,
  bulk: [{ label: "Al", z: 13, position: [0, 0, 0], radius: 1.1 }],
  overlayer: [
    { label: "Ni", z: 28, position: [0, 0, 2.5], radius: 1.1 },
    { label: "O", z: 8, position: [0, 0, 4.5], radius: 0.8 },
  ],
  energies: { start: 40, step: 10, count: 2, vr: -9 },
  lMax: 2,
});

// Each of these is not three numbers.
const badRows = {
  "two numbers": [1, 2],
  "four numbers": [1, 2, 3, 4],
  "a text": [1, "2", 3],
  "an empty text": [1, "", 3],
  null: [1, null, 3],
  undefined: [1, undefined, 3],
  "a boolean": [1, true, 3],
  "a bigint": [1, 2n, 3],
  "a Number object": [1, new Number(2), 3],
  "an array of one": [1, [2], 3],
  "a hole": [1, , 3], // eslint-disable-line no-sparse-arrays
  "no array": "123",
  "an object": { 0: 1, 1: 2, 2: 3, length: 3 },
  "a typed array": Float64Array.of(1, 2, 3),
  "no row": undefined,
};

test("evaluate gives the numbers to the module, also NaN, infinity and -0", () => {
  const { job, live, seen } = standIn();
  job.prepare(new Uint8Array(4)).evaluate([
    [1, NaN, Infinity],
    [-Infinity, -0, 2.5],
  ]);
  assert.equal(seen.atoms, 2);
  assert.deepEqual(seen.numbers, [1, NaN, Infinity, -Infinity, -0, 2.5]);
  assert.equal(live.size, 0);
});

test("evaluate refuses a row which is not three numbers, without a call", () => {
  for (const [what, row] of Object.entries(badRows)) {
    const { job, calls, seen } = standIn();
    const surface = job.prepare(new Uint8Array(4));
    const before = calls.length;
    assert.throws(
      () => surface.evaluate([[0, 0, 1], row]),
      { name: "TypeError", message: /^positions\[1\] / },
      what,
    );
    assert.equal(calls.length, before, what);
    surface.evaluate([[0, 0, 1]]); // the surface is still good
    assert.deepEqual(seen.numbers, [0, 0, 1], what);
  }
});

test("evaluate refuses rows whose lengths only add up", () => {
  const { job, calls } = standIn();
  assert.throws(
    () =>
      job.evaluate(7, [
        [1, 2],
        [3, 4, 5, 6],
      ]),
    { name: "TypeError", message: /^positions\[0\] / },
  );
  assert.deepEqual(calls, []);
});

test("evaluate refuses a list which is no array or has a hole", () => {
  const bad = [
    [/^positions\[0\] /, [, [1, 2, 3]]], // eslint-disable-line no-sparse-arrays
    [/^positions /, { 0: [1, 2, 3], length: 1 }],
    [/^positions /, new Set([[1, 2, 3]])],
    [/^positions /, undefined],
  ];
  for (const [message, positions] of bad) {
    const { job, calls } = standIn();
    assert.throws(() => job.evaluate(7, positions), { name: "TypeError", message });
    assert.deepEqual(calls, []);
  }
});

test("a request with a wrong cell or site position is refused, without a call", () => {
  const places = {
    "a[1]": (r, row) => (r.a[1] = row),
    "bulk[0].position": (r, row) => (r.bulk[0].position = row),
    "overlayer[1].position": (r, row) => (r.overlayer[1].position = row),
  };
  for (const [place, put] of Object.entries(places)) {
    for (const [what, row] of Object.entries(badRows)) {
      const r = request();
      put(r, row);
      const { job, calls } = standIn();
      const error = { name: "TypeError", message: `${place} must be three numbers.` };
      assert.throws(() => encodeRequest(r), error, `${place}: ${what}`);
      assert.throws(() => job.seal(r), error, `${place}: ${what}`);
      assert.deepEqual(calls, [], `${place}: ${what}`);
    }
  }
});

// The request is refused, also by seal, and nothing reaches the module.
function refused(r, message, what) {
  const { job, calls } = standIn();
  const error = { name: "TypeError", message };
  assert.throws(() => encodeRequest(r), error, what);
  assert.throws(() => job.seal(r), error, what);
  assert.deepEqual(calls, [], what);
}

test("a cell which does not have three vectors is refused", () => {
  const { a } = request();
  for (const cell of [a.slice(0, 2), [...a, [0, 0, 1]], undefined]) {
    refused({ ...request(), a: cell }, "a must be three vectors.");
  }
});

test("an object which is only like an array of three vectors is no cell", () => {
  const { a } = request();
  refused({ ...request(), a: { 0: a[0], 1: a[1], 2: a[2], length: 3 } }, "a must be three vectors.");
});

test("a superstructure which is not two rows of two numbers is refused", () => {
  const shapes = {
    null: null,
    "no row": [],
    "one row": [[1, 0]],
    "three rows": [
      [1, 0],
      [0, 1],
      [0, 0],
    ],
    "a short row": [[1], [0, 1]],
    "a long row": [
      [1, 0, 0],
      [0, 1],
    ],
    "four numbers without rows": [1, 0, 0, 1],
    "rows of text": ["10", "01"],
    "a hole for a row": [, [0, 1]], // eslint-disable-line no-sparse-arrays
    "an object like two rows": { 0: [1, 0], 1: [0, 1], length: 2 },
    "an object like a row": [{ 0: 1, 1: 0, length: 2 }, [0, 1]],
    "typed rows": [Int32Array.of(1, 0), Int32Array.of(0, 1)],
    "a set": new Set([
      [1, 0],
      [0, 1],
    ]),
  };
  for (const [what, superstructure] of Object.entries(shapes)) {
    const message = "superstructure must be two rows of two numbers.";
    refused({ ...request(), superstructure }, message, what);
  }
  for (const value of ["1", "", null, undefined, true, 1n, new Number(1), [1]]) {
    for (const [i, j] of [
      [0, 0],
      [1, 1],
    ]) {
      const superstructure = [
        [1, 0],
        [0, 1],
      ];
      superstructure[i][j] = value;
      const message = "each entry of superstructure must be a number.";
      refused({ ...request(), superstructure }, message, `${typeof value} ${String(value)}`);
    }
  }
});

test("a superstructure of numbers keeps its bytes, the job judges the matrix", () => {
  const written = (superstructure) => {
    const view = new DataView(encodeRequest({ ...request(), superstructure }).buffer);
    return [76, 80, 84, 88].map((at) => view.getInt32(at));
  };
  assert.deepEqual(written(undefined), [1, 0, 0, 1]);
  assert.deepEqual(
    written([
      [2, 1],
      [-1, 3],
    ]),
    [2, 1, -1, 3],
  );
  assert.deepEqual(
    written([
      [-0, 0],
      [0, 0],
    ]),
    [0, 0, 0, 0],
  );
  for (const value of [1.5, NaN, Infinity, 2 ** 31]) {
    const superstructure = [
      [value, 0],
      [0, 1],
    ];
    assert.throws(() => written(superstructure), {
      name: "RangeError",
      message: `${value} is not an i32.`,
    });
  }
});

test("a label which is not a string is refused", () => {
  const values = [5, null, undefined, true, new String("Al"), ["Al"], { toString: () => "Al" }];
  for (const [list, i] of [
    ["bulk", 0],
    ["overlayer", 1],
  ]) {
    for (const value of values) {
      const r = request();
      r[list][i].label = value;
      refused(r, `${list}[${i}].label must be a string.`, `${typeof value} ${String(value)}`);
    }
  }
});

test("a string label is written as it is, the job judges it", () => {
  for (const label of ["Al", "", "\u00e5 1", "x".repeat(30)]) {
    const r = request();
    r.bulk[0].label = label;
    const bytes = encodeRequest(r);
    const utf8 = Buffer.from(label);
    assert.equal(new DataView(bytes.buffer).getUint32(100), utf8.length);
    assert.deepEqual(Buffer.from(bytes.subarray(104, 104 + utf8.length)), utf8);
  }
});

test("a radius, energy or constant which is not a number is refused, without a call", () => {
  const places = {
    "bulk[0].radius": (r, value) => (r.bulk[0].radius = value),
    "overlayer[1].radius": (r, value) => (r.overlayer[1].radius = value),
    "energies.start": (r, value) => (r.energies.start = value),
    "energies.step": (r, value) => (r.energies.step = value),
    "energies.vr": (r, value) => (r.energies.vr = value),
    constant: (r, value) => (r.constant = value),
  };
  const bad = ["40", "", " 1 ", null, undefined, true, 1n, new Number(1), [1]];
  for (const [place, put] of Object.entries(places)) {
    for (const value of bad) {
      if (place === "constant" && value === undefined) continue; // a request which is not sealed
      const r = request();
      put(r, value);
      const { job, calls } = standIn();
      const error = { name: "TypeError", message: `${place} must be a number.` };
      assert.throws(() => encodeRequest(r), error, `${place}: ${typeof value} ${String(value)}`);
      assert.throws(() => job.seal(r), error, place);
      assert.deepEqual(calls, [], place);
    }
  }
});

test("NaN and infinity are written for the job to judge, -0 is written as 0", () => {
  const r = request();
  r.a[0] = [NaN, Infinity, -Infinity];
  r.a[1] = [-0, -0, -0];
  r.bulk[0].radius = NaN;
  r.energies = { start: Infinity, step: -Infinity, count: 2, vr: -0 };
  r.constant = -0;
  const view = new DataView(encodeRequest(r).buffer);
  const at = (...offsets) => offsets.map((offset) => view.getFloat64(offset));
  assert.deepEqual(at(4, 12, 20), [NaN, Infinity, -Infinity]);
  assert.deepEqual(at(28, 36, 44), [0, 0, 0]);
  // radius of the bulk atom, first energy, step, vr, constant
  assert.deepEqual(at(134, 229, 237, 249, 262), [NaN, Infinity, -Infinity, 0, 0]);
});

const operations = {
  seal: (job) => job.seal(request()),
  prepare: (job) => job.prepare(new Uint8Array(40)),
  evaluate: (job) => job.evaluate(7, [[0, 0, 1]]),
};

test("if the second allocation gives null, the first block is freed and nothing runs", () => {
  for (const [name, run] of Object.entries(operations)) {
    const { job, calls, live } = standIn({ nulls: [2] });
    assert.throws(() => run(job), { name: "RangeError", message: "There is not enough memory." }, name);
    assert.deepEqual(calls, ["alloc", "alloc", "free"], name);
    assert.equal(live.size, 0, name);
    run(job); // the module is still good
    assert.equal(live.size, 0, name);
  }
});

test("if the first allocation gives null, nothing is freed and nothing runs", () => {
  for (const [name, run] of Object.entries(operations)) {
    const { job, calls } = standIn({ nulls: [1] });
    assert.throws(() => run(job), RangeError, name);
    assert.deepEqual(calls, ["alloc"], name);
  }
});

// The instance made its last call. Nothing else reaches the module, and `free` is silent.
function stopped({ job, calls }, count, what) {
  assert.equal(calls.length, count, `${what}: a call after the trap`);
  for (const run of Object.values(operations)) assert.throws(() => run(job), /Make a new Job/, what);
  new Prepared(job, 7).free();
  assert.equal(calls.length, count, `${what}: a call after the trap`);
}

function thrown(run) {
  try {
    run();
  } catch (error) {
    return error;
  }
  throw new Error("nothing was thrown");
}

// status 0: tables. 1: a failure of the job. 2: bytes which cannot be read.
for (const status of [0, 1, 2]) {
  const what = ["a result", "a failure of the job", "bad bytes"][status];
  test(`a trap in any call stops the instance, with ${what}`, () => {
    const all = { ...operations, release: (job) => new Prepared(job, 7).free() };
    for (const [name, run] of Object.entries(all)) {
      const clean = standIn({ status });
      if (status === 0 || name === "release") run(clean.job);
      else thrown(() => run(clean.job));
      assert.equal(clean.live.size, 0, name);

      for (const [at, call] of clean.calls.entries()) {
        const broken = standIn({ status, at });
        const error = thrown(() => run(broken.job));
        const where = `${name}, trap in call ${at} (${call})`;
        // a trap while something is freed does not hide the failure which was there before
        if (status !== 0 && name !== "release" && (call === "free" || call === "free_bytes")) {
          if (status === 1) assert(error instanceof JobError && error.code === "count", where);
          else assert.equal(error.message, "phsh-job: status 2.", where);
        } else assert.equal(error, broken.trap.error, where);
        stopped(broken, at + 1, where);
      }
    }
  });
}

test("a trap after a null allocation does not hide that there is no memory", () => {
  for (const [name, run] of Object.entries(operations)) {
    const broken = standIn({ nulls: [2], at: 2 });
    assert.throws(() => run(broken.job), { message: "There is not enough memory." }, name);
    assert.deepEqual(broken.calls, ["alloc", "alloc", "free"], name);
    stopped(broken, 3, name);
  }
});

test("a trap which is not a RuntimeError, such as a full stack, stops the instance too", () => {
  const broken = standIn();
  broken.trap.name = "evaluate";
  broken.trap.error = new RangeError("Maximum call stack size exceeded");
  assert.equal(
    thrown(() => operations.evaluate(broken.job)),
    broken.trap.error,
  );
  stopped(broken, 3, "evaluate");
});

test("free of a surface in a finally block keeps the trap as the error", () => {
  const broken = standIn();
  const surface = broken.job.prepare(new Uint8Array(4));
  broken.trap.name = "evaluate";
  const error = thrown(() => {
    try {
      surface.evaluate([[0, 0, 1]]);
    } finally {
      surface.free();
    }
  });
  assert.equal(error, broken.trap.error);
  assert(!broken.calls.includes("free_prepared"));
});

// the tables of tests/schema.rs, with invented numbers
const golden = Buffer.from(readFileSync(new URL("psr1.hex", import.meta.url), "utf8").replace(/\s/g, ""), "hex");

test("the tables of interface 2 have two warning numbers behind the rows", () => {
  const tables = standIn({ tables: golden }).job.evaluate(7, [[0, 0, 1]]);
  assert.deepEqual([tables.bulkWarnings, tables.slabWarnings], [24, 258]);
  assert.equal(tables.constant, -0.5);
  assert.deepEqual([...tables.energies], [1.5, 2.5]);
  assert.equal(tables.rows.length, 1);
  assert.deepEqual([...tables.rows[0].phases], [1, 2, 3, 4, 5, 6]);
  assert.equal(tables.bytes.length, golden.length);
});

test("tables of interface 1, or with other bytes behind the rows, are refused", () => {
  const wrong = [golden.subarray(0, -8), golden.subarray(0, -4), Buffer.concat([golden, Buffer.alloc(1)])];
  for (const tables of wrong) {
    const { job, live } = standIn({ tables });
    assert.throws(() => job.evaluate(7, [[0, 0, 1]]), /not the ones of interface 2/);
    assert.equal(live.size, 0);
  }
});

test("only a module of interface 2 is taken", async () => {
  const instantiate = WebAssembly.instantiate;
  try {
    for (const number of [1, 2, 3, undefined]) {
      const exports = number === undefined ? {} : { phsh_job_interface: () => number };
      WebAssembly.instantiate = async () => ({ instance: { exports } });
      const made = Job.create(new Uint8Array());
      if (number === 2) assert((await made) instanceof Job);
      else await assert.rejects(made, /Expected interface 2/, String(number));
    }
  } finally {
    WebAssembly.instantiate = instantiate;
  }
  const header = readFileSync(new URL("../include/phsh_job.h", import.meta.url), "utf8");
  assert.match(header, /^#define PHSH_JOB_INTERFACE 2$/m);
});
