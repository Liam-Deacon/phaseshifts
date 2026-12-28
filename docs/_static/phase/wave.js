// Trial phases change the exterior sine. The interior is known only for aluminium.
(() => {
  const wave = document.getElementById('shifted-wave');
  const inside = document.getElementById('inside-wave');
  const control = document.getElementById('phase-control');
  const slider = document.getElementById('phase-offset');
  const output = document.getElementById('wave-result');
  const [guides, arrow] = document.querySelectorAll('#crest-arrow path');
  const distance = document.getElementById('crest-distance');
  const k = Math.sqrt(100 / 13.6);
  // Coordinates of make_curves.wave, 68 pixels per Bohr and per unit amplitude.
  const x = (r) => 66 + 68 * r;
  const free = x((4.5 * Math.PI) / k);

  function draw() {
    const turns = Number(slider.value) / 100;
    const phase = Number(wave.dataset.phase) + turns * Math.PI;
    const points = [];
    for (let i = 0; i <= 180; i++) {
      const r = 2.4 + 0.02 * i;
      const u = Math.sin(k * r + phase);
      points.push(x(r).toFixed(2) + ',' + (173 - 68 * u).toFixed(2));
    }
    wave.setAttribute('d', 'M' + points.join(' '));
    inside.style.display = Number.isInteger(turns) ? '' : 'none';
    inside.setAttribute(
      'transform',
      turns === 1 ? 'translate(0 346) scale(1 -1)' : '',
    );

    const shift = -phase / k;
    const crest = free + 68 * shift;
    const head = Math.sign(shift) * Math.min(9, Math.abs(crest - free) / 2);
    guides.setAttribute('d', `M${free} 78V105M${crest} 78V105`);
    arrow.setAttribute(
      'd',
      `M${free} 78H${crest}m${-head} -6 ${head} 6 ${-head} 6`,
    );
    distance.textContent =
      Math.abs(shift).toFixed(3) +
      ' Bohr ' +
      (shift < 0 ? 'inwards' : 'outwards');

    const sigma = 4 * Math.PI * (Math.sin(phase) / k) ** 2;
    slider.setAttribute('aria-valuetext', phase.toFixed(3) + ' radians');
    output.value =
      'δ = ' + phase.toFixed(3) + ' rad, σ₀ = ' + sigma.toFixed(3) + ' Bohr²';
  }

  slider.addEventListener('input', draw);
  control.querySelector('button').addEventListener('click', () => {
    slider.value = slider.defaultValue;
    draw();
  });
  draw();
  control.hidden = false;
})();
