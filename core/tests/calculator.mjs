// Small DOM for the first calculation only. Run with calculator.py --native.
// Exercise the shipped controls, worker and downloads without starting a browser in the docs build.
import assert from "node:assert/strict";
import { resolveObjectURL } from "node:buffer";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { pathToFileURL } from "node:url";

const folder = join(process.argv[2], "_static");
const { fields, build } = JSON.parse(readFileSync(0, "utf8"));
const hash = bytes => createHash("sha256").update(bytes).digest("hex");
const saved = new Map();

function element(value) {
  return {
    value, valueAsNumber: Number(value), validity: { valid: true }, parentElement: {},
    options: [], selectedIndex: -1, get length() { return this.options.length; },
    add(option) {
      if (option.selected || !this.length) {
        this.selectedIndex = this.length;
        this.value = option.value;
      }
      this.options.push(option);
    },
    replaceChildren(...items) {
      this.options = items;
      this.selectedIndex = items.length ? 0 : -1;
    },
    click() { saved.set(this.download, resolveObjectURL(this.href)); },
    querySelectorAll() { return []; }, querySelector() { return null; },
    insertRow() { return { insertCell: () => ({}) }; },
    clientWidth: 600, clientHeight: 200,
    addEventListener() {}, reset() {}, append() {}, setAttribute() {}
  };
}

const nodes = new Map();
const get = id => {
  if (!nodes.has(id)) nodes.set(id, element(fields[id]));
  return nodes.get(id);
};
get("crystal").form = element();
get("view").options = [{}, {}];
get("view").selectedIndex = 0;
get("model").selectedOptions = [{ text: fields.model }];
get("receipt").disabled = true;
globalThis.Option = class {
  constructor(text, value, selected) { Object.assign(this, { text, value, selected }); }
};
globalThis.document = {
  getElementById: get, createElement: element, createElementNS: element,
  querySelector: selector => selector === "script[data-wasm]" && { dataset: build }
};
globalThis.getComputedStyle = () => ({ fontSize: "16px" });
globalThis.ResizeObserver = class { observe() {} };
globalThis.fetch = async url => {
  assert.equal(url.href, pathToFileURL(join(folder, "solver/core.wasm")).href);
  return new Response(readFileSync(url));
};

// Use the worker's own module and browser fetch path. Capture untouched doubles before display rounding.
let phases;
globalThis.Worker = class {
  constructor(url) {
    globalThis.self = { postMessage: data => {
      assert.equal(data.error, undefined);
      phases = data.phases.slice();
      this.onmessage({ data });
    } };
    this.loaded = import(url);
  }
  terminate() {}
  async postMessage(data) {
    await this.loaded;
    await self.onmessage({ data });
  }
};
await import(pathToFileURL(join(folder, "calculator.js")));
while (get("receipt").disabled) {
  assert.ok(!get("receipt-error").textContent, get("receipt-error").textContent);
  assert.ok(!get("progress").textContent || /Calculating|Result ready/.test(get("progress").textContent),
            get("progress").textContent);
  await new Promise(resolve => setTimeout(resolve, 5));
}

// The page keeps its download URLs alive for a minute. Do not keep Node running for cleanup.
const timer = setTimeout;
globalThis.setTimeout = (...args) => timer(...args).unref();
get("inputs").onclick();
get("receipt").onclick();
for (const [name, id] of [["phases.csv", "csv"], ["phases.py", "python"]])
  saved.set(name, resolveObjectURL(get(id).href));
const receipt = JSON.parse(await saved.get("receipt.json").text());
const inputs = JSON.parse(await saved.get("inputs.json").text());
assert.equal(receipt.program, "phaseshifts-core");
assert.equal(receipt.version, build.version);
assert.equal(receipt.commit, build.commit || null);
assert.equal(receipt.schema, "leed.run/1");
assert.equal(receipt.providers[0].sha256, hash(readFileSync(join(folder, "solver/core.wasm"))));
assert.deepEqual(receipt.files.map(entry => entry.file), ["inputs.json", "phases.csv", "phases.py"]);
for (const { file, sha256 } of receipt.files)
  assert.equal(sha256, hash(new Uint8Array(await saved.get(file).arrayBuffer())));
assert.equal(receipt.inputs.input, receipt.files[0].sha256);
assert.equal(receipt.settings.wave, 2);
assert.equal(inputs.settings.zero, "interstitial");
assert.equal(inputs.previous, null);
assert.deepEqual(inputs.current.elements, [29]);
assert.deepEqual(inputs.current.sites, [[[0, 0, 0], 0, 0]]);
assert.equal(inputs.current.site, 0);
assert.equal(inputs.current.source, "Cu");
assert.equal(inputs.current.model, "relativistic");
assert.equal(inputs.current.exchange, 2/3);
assert.equal(inputs.current.highest, 3);
const csv = (await saved.get("phases.csv").text()).split("\n").filter(line => !line.startsWith("#")).slice(1);
const rows = csv.map(line => line.split(",").map(Number));
assert.equal(rows.length, 57);
assert.deepEqual(rows.map(row => row[0]), Array.from({ length: 57 }, (_, i) => 20 + 5*i));
assert.ok(rows.every(row => row.length === 5));
assert.deepEqual(rows.flatMap(row => row.slice(1)), Array.from(phases));
process.stdout.write(Buffer.from(phases.buffer, phases.byteOffset, phases.byteLength).toString("hex"));
