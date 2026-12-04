'use strict';
const { simulate } = require('./sim.js');
const N = 19, RMIN = 0.135, RMAX = 1, SUM = 7.88; // Fraternali/Porter/Daraio 2010, Sec. 3.2, in striker radii
const designs = {
  uniform: Array(N).fill(SUM / N),
  taper_down_q0p1: Array.from({ length: N }, (_, i) => Math.pow(0.9, i + 1)),
  taper_up_q0p1: Array.from({ length: N }, (_, i) => Math.pow(0.9, N - i)),
  uniform_max: Array(N).fill(1).map((x, i) => i < 7 ? 1 : RMIN), // big beads at the striker end
};
for (const [name, r] of Object.entries(designs)) {
  const s = r.reduce((a, b) => a + b, 0);
  const out = [];
  for (const h of [0.04, 0.02, 0.01, 0.005]) {
    const t0 = Date.now();
    const res = simulate(r, { h });
    out.push(`h=${h}: J=${res.ok ? res.J.toFixed(7) : res.reason} steps=${res.steps} T=${res.t.toFixed(1)} dE=${res.energyErr?.toExponential(1)} ${Date.now() - t0}ms`);
  }
  console.log(`${name} (sum r=${s.toFixed(3)})\n  ` + out.join('\n  '));
}
