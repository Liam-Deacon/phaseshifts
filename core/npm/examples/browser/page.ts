import type { Request, Result } from "./worker.js";

function element(selector: string) {
  const node = document.querySelector(selector);
  if (!node) throw new Error("Missing element " + selector);
  return node;
}

const symbols = (
  "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr " +
  "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu " +
  "Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr"
).split(" ");
const select = element("#element") as HTMLSelectElement;
symbols.forEach((symbol, i) => {
  select.add(new Option(symbol + " (Z = " + String(i + 1) + ")", symbol));
});
select.value = "Cu";
const lattice = element("#lattice") as HTMLInputElement;
const status = element("#status");
const result = element("#result") as HTMLElement;
const warnings = element("#warnings");
const cancel = element("#cancel") as HTMLButtonElement;

function svg(name: string, attrs: Record<string, string | number>, text = "") {
  const node = document.createElementNS("http://www.w3.org/2000/svg", name);
  for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, String(value));
  node.textContent = text;
  return node;
}

function display(energy: number[], values: Float64Array) {
  const body = element("tbody");
  const plot = element("#plot");
  const legend = element("#legend");
  body.replaceChildren();
  plot.replaceChildren();
  legend.replaceChildren();
  const low = Math.floor(Math.min(0, ...values));
  const high = Math.ceil(Math.max(0, ...values)) || 1;
  const x = (ev: number) => 70 + (620 * (ev - 50)) / 250;
  const y = (rad: number) => 24 + (235 * (high - rad)) / (high - low);
  for (let i = 0; i <= 4; i++) {
    const rad = low + ((high - low) * i) / 4;
    plot.append(
      svg("line", { x1: 70, x2: 690, y1: y(rad), y2: y(rad), stroke: "#cdd9dd" }),
      svg("text", { x: 58, y: y(rad) + 6, "text-anchor": "end" }, rad.toFixed(2)),
    );
  }
  for (let ev = 50; ev <= 300; ev += 50)
    plot.append(svg("text", { x: x(ev), y: 286, "text-anchor": "middle" }, String(ev)));
  plot.append(svg("text", { x: 380, y: 315, "text-anchor": "middle" }, "Vacuum energy (eV)"));
  const styles = [
    ["#006454", "none"],
    ["#ac4200", "9 5"],
    ["#3449ac", "2 4"],
    ["#882772", "12 4 2 4"],
  ];
  styles.forEach(([stroke, dash], l) => {
    const style = { stroke, "stroke-dasharray": dash, "stroke-width": 3, fill: "none" };
    const points = energy.map((ev, i) => [x(ev), y(values[4 * i + l])].join(",")).join(" ");
    plot.append(svg("polyline", { ...style, points }));
    const key = document.createElement("span");
    const sample = svg("svg", { viewBox: "0 0 32 8", "aria-hidden": "true" });
    sample.append(svg("line", { ...style, x1: 0, x2: 32, y1: 4, y2: 4 }));
    key.append(sample, "l = " + String(l));
    legend.append(key);
  });
  energy.forEach((ev, i) => {
    const row = document.createElement("tr");
    const label = document.createElement("th");
    label.scope = "row";
    label.textContent = String(ev);
    row.append(label);
    for (let l = 0; l < 4; l++) row.insertCell().textContent = values[4 * i + l].toFixed(5);
    body.append(row);
  });
}

let worker: Worker | undefined;
function stop() {
  worker?.terminate();
  worker = undefined;
  cancel.hidden = true;
}

cancel.addEventListener("click", () => {
  stop();
  status.textContent = "Calculation cancelled.";
  lattice.focus();
});

lattice.addEventListener("invalid", (event) => {
  event.preventDefault();
  stop();
  result.hidden = true;
  warnings.replaceChildren();
  status.textContent = "Enter 1.5 to 12 Angstrom. Check whether your value is in nanometres or Bohr.";
  lattice.focus();
});

function run() {
  stop();
  if (!lattice.checkValidity()) return;
  result.hidden = true;
  warnings.replaceChildren();
  const title = [select.value, lattice.value, "Å"].join(" ");
  status.textContent = "Calculating " + title + "…";
  const current = new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
  worker = current;
  cancel.hidden = false;
  current.onerror = () => {
    if (worker !== current) return;
    stop();
    status.textContent =
      "Cannot start the calculation. Check that the example was built and served over HTTP.";
  };
  current.onmessage = ({ data }: MessageEvent<Result>) => {
    if (worker !== current) return;
    stop();
    if ("error" in data) {
      status.textContent = data.error;
      return;
    }
    element("#title").textContent = title;
    for (const text of data.warnings) {
      const p = document.createElement("p");
      p.textContent = text;
      warnings.append(p);
    }
    display(data.energiesEv, data.meanRad);
    result.hidden = false;
    status.textContent = "Calculated " + title + ". The plot and table are ready.";
  };
  current.postMessage({
    protons: select.selectedIndex + 1,
    lattice: lattice.valueAsNumber,
  } satisfies Request);
}

element("form").addEventListener("submit", (event) => {
  event.preventDefault();
  run();
});
run();
