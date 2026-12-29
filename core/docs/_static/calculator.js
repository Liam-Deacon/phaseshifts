const get = id => document.getElementById(id);
const crystal = get("crystal"), site = get("site"), wave = get("wave"), view = get("view");
const answer = get("answer"), progress = get("progress"), retry = get("retry");
const element = /[A-Z][a-z]?/g;
const symbols = ("HHeLiBeBCNOFNeNaMgAlSiPSClArKCaScTiVCrMnFeCoNiCuZnGaGeAsSeBrKr" +
  "RbSrYZrNbMoTcRuRhPdAgCdInSnSbTeIXeCsBaLaCePrNdPmSmEuGdTbDyHoErTmYbLu" +
  "HfTaWReOsIrPtAuHgTlPbBiPoAtRnFrRaAcThPaUNpPuAmCmBkCfEsFmMdNoLr").match(element);
const edges = { Al: 4.050, Ni: 3.524, Cu: 3.615, W: 3.165, Pt: 3.924, MgO: 4.212, NaCl: 5.640 };
for (const [name, a] of Object.entries(edges))
  crystal.add(new Option(`${name} · ${a.toFixed(3)} Å`, name, name === "Cu"));
crystal.add(new Option("My own element", "own"));
for (const atom of symbols) get("element").add(new Option(atom, atom, atom === "Cu"));

function invalid(id, message) {
  get("calc").ariaBusy = "false";
  const field = get(id);
  field.setAttribute("aria-invalid", "true");
  field.setAttribute("aria-describedby", "progress");
  throw new RangeError(message);
}

function settings() {
  const name = crystal.value, own = name === "own";
  get("own").hidden = get("edge").disabled = !own;
  const names = own ? [get("element").value] : name.match(element);
  if (site.length !== names.length || site.options[0]?.text !== names[0])
    site.replaceChildren(...names.map(s => new Option(s)));
  site.parentElement.hidden = names.length === 1;
  const read = id => {
    const input = get(id);
    if (!input.validity.valid) {
      const unit = id === "edge" ? " Å" : id === "highest" ? "" : " eV";
      const type = input.step === "any" ? "a number" : "a whole number";
      invalid(id, `${input.parentElement.firstChild.data}. Enter ${type} from ${input.min} to ${input.max}${unit}.`);
    }
    return input.valueAsNumber;
  };
  const a = own ? read("edge") : edges[name], h = a / 2;
  const kind = own ? get("cell").value : name === "W" ? "bcc" : names.length === 2 ? "rock salt" : "fcc";
  const limit = { fcc: h / Math.SQRT2, bcc: h * Math.sqrt(3) / 2, hcp: h, "rock salt": h / 2 }[kind];
  const radius = get("radius").valueAsNumber, sites = [[[0, 0, 0], 0, radius]];
  if (radius !== 0 && !(radius >= .265 && radius <= limit))
    invalid("radius", `Use 0 for automatic or 0.265 to ${Math.floor(limit * 1e6) / 1e6} Å. Larger spheres overlap.`);
  const b = kind === "bcc" ? -h : 0;
  let cell = [[b,h,h], [h,b,h], [h,h,b]];
  if (kind === "rock salt") sites.push([[h, h, h], 1, radius]);
  if (kind === "hcp") {
    const c = a * Math.sqrt(8 / 3);
    cell = [[a,0,0], [-h,h*Math.sqrt(3),0], [0,0,c]];
    sites.push([[h, h / Math.sqrt(3), c / 2], 0, radius]);
  }
  const factor = get("exchange").value.trim();
  const exchange = factor === "2/3" ? 2/3 : Number(factor);
  if (!factor || !(exchange >= 0 && exchange <= 1.5))
    invalid("exchange", "Enter 2/3 or an exchange factor from 0 to 1.5.");
  const low = read("low");
  get("high").min = low + 1;
  const high = read("high");
  const span = high - low;
  get("step").max = span;
  const step = read("step");
  if (span % step || span / step > 300) {
    let first = Math.ceil(span / 300);
    while (span % first) first++;
    invalid("step", `Use a step that divides ${span} eV exactly, from ${first} to ${span} eV (301 energies at most).`);
  }
  const energies = Array.from({ length: 1 + (high - low) / step }, (_, i) => low + i * step);
  const model = get("model"), highest = read("highest");
  const title = names.length === 2 ? `${site.value} in ${name}` : names[0];
  const label = `${title} (${kind}), ${a} Å, ${model.selectedOptions[0].text}, exchange ${factor}, ` +
    `radius ${radius ? radius + " Å" : "automatic"}, l = 0 to ${highest}, ${low} to ${high} eV by ${step} eV`;
  return { label, elements: names.map(s => symbols.indexOf(s) + 1), cell, sites, site: site.selectedIndex,
           model: model.value, exchange, highest, energies };
}

function tick(range, count) {
  const raw = range / count, power = 10 ** Math.floor(Math.log10(raw));
  return power * [1, 2, 5, 10].find(n => n * power >= raw);
}

const plot = get("plot");
function graph(rows, l, unit, difference) {
  plot.replaceChildren();
  function draw(tag, attributes, label = "") {
    const el = document.createElementNS(plot.namespaceURI, tag);
    for (const [key, value] of Object.entries(attributes)) el.setAttribute(key, value);
    el.textContent = label;
    plot.append(el);
  }
  const values = rows.map(row => row[1 + l]), first = rows[0][0], last = rows.at(-1)[0];
  const at = Math.max(0, rows.findIndex(row => row[0] === 100));
  get("readout").textContent = `${difference ? "Difference" : "Mean phase"} · ${values[at].toFixed(5)} rad at ${rows[at][0]} eV`;
  plot.setAttribute("aria-label", `${unit} for l = ${l}. Energy in the crystal (eV). See the table for numbers.`);
  const min = Math.min(...values, difference ? 0 : Infinity);
  const span = Math.max(difference ? .01 : .0001, Math.max(...values, difference ? 0 : -Infinity) - min);
  const dy = tick(span, 4), bottom = Math.floor(min / dy), top = Math.ceil((min + span) / dy);
  const label = i => String(Number((i * dy).toFixed(5)));
  const em = parseFloat(getComputedStyle(plot).fontSize);
  const left = em * (.7 + .58 * Math.max(label(top).length, label(bottom).length));
  const width = plot.clientWidth - left - 1.4 * em;
  const dx = Math.max(1, tick(last - first, Math.max(2, width / (3.6 * em))));
  const sparse = Math.floor(last / dx) <= Math.ceil(first / dx);
  const start = sparse ? Math.floor(first / dx) * dx : first;
  const end = sparse ? Math.ceil(last / dx) * dx : last;
  const x = e => left + width * (e - start) / (end - start);
  const y = v => em + (plot.clientHeight - 3 * em) * (top - v / dy) / (top - bottom);
  for (let i = bottom; i <= top; i++) {
    draw("path", { d: `M${left} ${y(i * dy)}h${width}`, stroke: "currentColor", opacity: i ? .22 : .8 });
    draw("text", { x: left - .5 * em, y: y(i * dy) + .3 * em, "text-anchor": "end" }, label(i));
  }
  for (let e = Math.ceil(start / dx) * dx; e <= end; e += dx)
    draw("text", { x: x(e), y: plot.clientHeight - .4 * em, "text-anchor": "middle" }, e);
  draw("polyline", { points: values.map((v, i) => `${x(rows[i][0])},${y(v)}`).join(" ") });
  draw("circle", { cx: x(rows[at][0]), cy: y(values[at]), r: 4 });
}
new ResizeObserver(() => wave.oninput?.()).observe(plot);


function script(now, old, energies, count) {
  const grid = e => `np.arange(${e[0]}, ${e.at(-1) + 1}, ${e[1] - e[0]})`;
  function call(s, operator) {
    const { elements, model, cell, sites, site, exchange, highest, energies } = s;
    const json = JSON.stringify;
    return `# ${s.label}
values ${operator} calculate(
    elements=${json(elements)}, model=${json(model)},
    cell=${json(cell)},
    sites=${json(sites)}, site=${site},
    exchange=${exchange}, highest=${highest}, grid=${grid(energies)})`;
  }
  return `# Mean phases for l = 0 to ${count - 1}. Energy inside the crystal in eV.
import sys
import numpy as np
import phaseshifts_core as ps

def calculate(elements, model, cell, sites, site, exchange, highest, grid):
    atoms = [ps.free_atom(z, model=model).atom() for z in elements]
    solid = ps.crystal(atoms, cell, [ps.Site(*s) for s in sites],
                       length_unit="angstrom", exchange=exchange)
    print("Constant (eV)", solid.summary.constant_hartree * 27.211386245981)
    print("Radius (Bohr)", solid.spheres[site].radius_bohr)
    result = ps.phases(solid.potential(site), grid, highest, energy_unit="ev")
    table, _ = ps.make_continuous(result)
    return table.mean_rad[np.isin(grid, energies), :${count}]

energies = ${grid(energies)}
${call(now, "=")}
${old ? call(old, "-=") + `
for l, column in enumerate(values.T):
    k = int(np.floor(-np.median(column) / np.pi))
    shift = min((k, k + 1), key=lambda n: np.mean(abs(column + n * np.pi)))
    column += shift * np.pi
    if shift:
        print(f"l = {l}, added {shift} times pi")` : ""}
print("Energy (eV), ${old ? "difference" : "phase"} (rad)")
np.savetxt(sys.stdout, np.column_stack((energies, values)), fmt="%.5f")
`;
}

// The median minimises the mean absolute distance. Try its two neighbouring multiples.
function align(rows, column) {
  const values = rows.map(row => row[column]).sort((a, b) => a - b);
  const mid = Math.floor(values.length / 2);
  const k = Math.floor(-(values[mid] + values[values.length - 1 - mid]) / (2 * Math.PI));
  const distance = n => values.reduce((sum, v) => sum + Math.abs(v + n * Math.PI), 0);
  const shift = distance(k) <= distance(k + 1) ? k : k + 1;
  for (const row of rows) row[column] += shift * Math.PI;
  return shift;
}

let current, previous;
function display() {
  get("calc").ariaBusy = "false";
  const { energies, phases, highest, constant, radius, automatic, warnings } = current;
  get("automatic").textContent = `Auto ${(automatic * .529177210544).toFixed(5)} Å`;
  progress.textContent = ["Result ready.", ...warnings].join(" ");
  answer.hidden = false;
  const common = previous && energies.filter(e => previous.energies.includes(e));
  view.options[1].disabled = !common || common.length < 2;
  if (view.options[1].disabled) view.selectedIndex = 0;
  const old = view.selectedIndex ? previous : null;
  const count = 1 + (old ? Math.min(highest, old.highest) : highest);
  const l = Math.min(count - 1, wave.selectedIndex < 0 ? 2 : wave.selectedIndex);
  if (wave.length !== count) {
    wave.replaceChildren(...Array.from({ length: count }, (_, i) => new Option(i + " " + ("spdf"[i] || ""))));
  }
  wave.selectedIndex = l;
  const grid = old ? common : energies;
  const rows = grid.map(e => {
    const i = energies.indexOf(e) * (highest + 1);
    const values = Array.from(phases.subarray(i, i + count));
    if (!old) return [e, ...values];
    const j = old.energies.indexOf(e) * (old.highest + 1);
    return [e, ...values.map((v, k) => v - old.phases[j + k])];
  });
  const shifts = Array.from({ length: count }, (_, i) => old ? align(rows, i + 1) : 0);
  const unit = old ? "Difference (rad)" : "Mean phase (rad)";
  get("facts").textContent = `Constant between spheres ${constant.toFixed(5)} eV · Radius ${(radius * .529177210544).toFixed(5)} Å (${radius.toFixed(5)} Bohr)`;
  const body = get("numbers");
  body.replaceChildren();
  const head = ["Energy in the crystal (eV)", ...Array.from({ length: count }, (_, i) => `${unit}, l = ${i}`)];
  const csv = [head.map(title => `"${title}"`).join(",")];
  if (old) csv.unshift("# Before: " + old.label, "# Added multiples of pi by l: " + shifts.join(", "));
  csv.unshift("# Crystal: " + current.label);
  const cells = rows.map(row => {
    const tr = body.insertRow();
    tr.insertCell().textContent = row[0];
    csv.push(row.join(","));
    return tr.insertCell();
  });
  // Keep the table narrow even for many waves. Both files include every wave.
  function showWave() {
    const column = wave.selectedIndex + 1;
    const shift = shifts[column - 1];
    get("before").textContent = old ? "Change from " + old.label + "." +
      (shift ? ` Added ${shift}π to this difference curve.` : "") : "";
    graph(rows, column - 1, unit, old);
    get("phase").textContent = head[column];
    cells.forEach((cell, i) => cell.textContent = rows[i][column].toFixed(5));
  }
  wave.oninput = showWave;
  showWave();
  get("csv").href = URL.createObjectURL(new Blob([csv.join("\n")], { type: "text/csv" }));
  get("python").href = URL.createObjectURL(new Blob([script(current, old, grid, count)], { type: "text/plain" }));
}

const form = crystal.form, stop = get("stop"), fixed = get("fixed");
let worker, slow, deadline, editing;
function finish(cancel = false) {
  clearTimeout(slow);
  clearTimeout(deadline);
  stop.hidden = true;
  if (cancel) {
    worker?.terminate();
    worker = null;
  }
  deadline = null;
}

function fail(message, again = true, offline = false) {
  finish(true);
  get("calc").ariaBusy = "false";
  progress.textContent = message;
  retry.hidden = !again;
  fixed.hidden = !offline;
  form.hidden = offline;
  if (offline) get("loading").textContent = "The fixed graph shows copper.";
}
stop.onclick = () => { fail("Calculation stopped."); retry.focus({ preventScroll: true }); };

function calculate(input) {
  progress.textContent = "Calculating…";
  slow = setTimeout(() => stop.hidden = false, 2000);
  deadline = setTimeout(() => fail("No answer after 60 seconds. The module may still be loading or the calculation took too long.", true, !current), 60000);
  const active = worker ??= new Worker(new URL("./phase-worker.js", import.meta.url), { type: "module" });
  active.onerror = active.onmessageerror = () => {
    if (worker === active) fail("The calculation worker stopped or could not load.", true, !current);
  };
  active.onmessage = ({ data }) => {
    if (worker !== active) return;
    finish();
    if (data.unavailable) {
      const reason = data.error.split(" Check ")[0];
      return fail("Could not start WebAssembly. " + reason, !/policy|incompatible/i.test(reason), true);
    }
    if (data.error) return fail(data.error, data.retry);
    previous = current;
    current = { ...input, ...data };
    display();
  };
  active.postMessage(input);
}

function update(event) {
  const field = event?.target;
  if (field === wave) return;
  if (field === retry) progress.focus({ preventScroll: true });
  if (deadline) finish(true);
  for (const a of answer.querySelectorAll("a[href]")) {
    URL.revokeObjectURL(a.href);
    a.removeAttribute("href");
  }
  const bad = form.querySelector("[aria-invalid]");
  bad?.removeAttribute("aria-invalid");
  bad?.removeAttribute("aria-describedby");
  wave.oninput = null;
  get("calc").ariaBusy = "true";
  if ([crystal, site, get("edge"), get("cell"), get("element"), get("model")].includes(field))
    get("automatic").textContent = "";
  retry.hidden = answer.hidden = fixed.hidden = true;
  form.hidden = false;
  get("loading").textContent = "";
  editing = field?.tagName === "INPUT";
  if (editing) {
    progress.textContent = "Press Enter or leave the field to calculate.";
    return;
  }
  try {
    const input = settings();
    input.key = JSON.stringify({ ...input, label: undefined });
    if (current?.key === input.key) {
      current.label = input.label;
      return display();
    }
    calculate(input);
  } catch (error) {
    if (error instanceof RangeError) progress.textContent = error.message;
    else fail(error.message, true, true);
  }
}

if (typeof WebAssembly !== "object" || typeof Worker !== "function") {
  get("loading").textContent = "This browser cannot run WebAssembly in a worker. The fixed graph shows copper.";
} else {
  get("calc").hidden = false;
  form.oninput = retry.onclick = update;
  form.addEventListener("focusout", () => { if (editing) update(); });
  form.onkeydown = e => {
    if (e.key === "Enter" && e.target.tagName === "INPUT") { e.preventDefault(); update(); }
  };
  get("restart").onclick = () => {
    form.reset();
    wave.selectedIndex = -1;
    update();
  };
  form.reset();
  update();
}
