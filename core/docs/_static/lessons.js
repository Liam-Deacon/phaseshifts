// Python's itertools.product varies the last menu fastest.
for (const box of document.querySelectorAll(".explorer")) {
  const menus = [...box.querySelectorAll("select")];
  const cases = box.querySelectorAll(".case");
  function show() {
    const selected = menus.reduce((i, menu) => i * menu.length + menu.selectedIndex, 0);
    cases.forEach((panel, i) => { panel.hidden = i !== selected; });
  }
  box.addEventListener("change", show);
  show();
  box.classList.add("interactive");
}

// An equation reference can lead into a closed derivation.
function revealEquation() {
  if (!location.hash) return;
  const equation = document.getElementById(location.hash.slice(1));
  const panel = equation?.closest("details");
  if (panel && !panel.open) {
    panel.open = true;
    equation.scrollIntoView();
  }
}
window.addEventListener("hashchange", revealEquation);
revealEquation();

// The trial angle changes only the exterior solution. The copper data are in the SVG.
const phaseLab = document.getElementById("phase-lab");
if (phaseLab) {
  const trace = document.querySelector("path[data-phase]");
  const slider = phaseLab.querySelector("input");
  const k = Number(trace.dataset.k), r = Number(trace.dataset.r);
  function turn() {
    const phase = Number(slider.value);
    const points = Array.from({length: 201}, (_, i) => {
      const y = 149 - 60 * Math.sin(k * (r + i / 40) + phase);
      return (30 + 2.3 * i).toFixed(2) + "," + y.toFixed(2);
    });
    trace.setAttribute("d", "M" + points.join(" "));
    phaseLab.querySelector("output").value =
      phase.toFixed(5) + " rad, crest displacement " + (-phase / k).toFixed(5) + " Bohr";
  }
  function resetPhase() {
    slider.value = trace.dataset.phase;
    turn();
  }
  slider.addEventListener("input", turn);
  phaseLab.querySelector("button").addEventListener("click", resetPhase);
  resetPhase();
  phaseLab.hidden = false;
}

const exchangeLab = document.getElementById("exchange-lab");
if (exchangeLab) {
  const slider = exchangeLab.querySelector("input");
  function exchange() {
    const alpha = Number(slider.value);
    const v = -1.5 * alpha * Math.cbrt(3 * 0.029266250419534276 / Math.PI);
    exchangeLab.querySelector("output").value =
      "α = " + alpha.toFixed(4) + ", exchange " + v.toFixed(6) + " Hartree";
    exchangeLab.querySelector("progress").value = -v;
  }
  function resetExchange() {
    slider.value = slider.min;
    exchange();
  }
  slider.addEventListener("input", exchange);
  exchangeLab.querySelector("button").addEventListener("click", resetExchange);
  resetExchange();
  exchangeLab.hidden = false;
}
