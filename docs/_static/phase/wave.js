// The same exterior s wave as make_curves.py. The starting phase comes from phsh_rel.
(() => {
  const wave = document.getElementById("shifted-wave");
  const control = document.getElementById("phase-control");
  const slider = document.getElementById("phase-offset");
  const output = document.getElementById("wave-result");
  const k = Math.sqrt(100 / 13.6);

  function draw() {
    const phase = Number(wave.dataset.phase) + Number(slider.value) * Math.PI / 100;
    const points = [];
    for (let i = 0; i <= 240; i++) {
      const r = 2.4 + 4.8 * i / 240;
      const u = Math.sin(k * r + phase);
      points.push((58 + 412 * i / 240).toFixed(2) + "," + (131 - 70 * u).toFixed(2));
    }
    wave.setAttribute("d", "M" + points.join(" "));
    const s = Math.sin(phase);
    const sigma = 4 * Math.PI * (s / k) ** 2;
    slider.setAttribute("aria-valuetext", phase.toFixed(5) + " radians");
    output.value = "δ = " + phase.toFixed(5) + " rad, σ₀ = " + sigma.toFixed(5) + " Bohr²";
  }

  slider.addEventListener("input", draw);
  control.querySelector("button").addEventListener("click", () => {
    slider.value = 0;
    draw();
  });
  draw();
  control.hidden = false;
})();
