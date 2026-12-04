'use strict';
// Local refinement (coordinate pattern search) of a P1-19 design at h = 0.01.
// Usage: node refine.js <in.json with field r> <out.json>
const fs = require('fs');
const { simulate } = require('./sim.js');
const RMIN = 0.135, RMAX = 1, SUM = 7.88;
const src = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
let r = src.r.map(x => Math.min(RMAX, Math.max(RMIN, x)));
const J = x => { const s = simulate(x, { h: 0.01, maxSteps: 6e6 }); return s.ok ? s.J : Infinity; };
const sum = x => x.reduce((a, b) => a + b, 0);
let best = J(r), step = 0.05;
console.log('start', best.toFixed(7));
while (step > 2e-5) {
  let improved = false;
  for (let i = 0; i < r.length; i++) for (const sgn of [1, -1]) {
    const y = r.slice();
    y[i] = Math.min(RMAX, Math.max(RMIN, y[i] + sgn * step));
    if (y[i] === r[i] || sum(y) > SUM) continue;
    const jy = J(y);
    if (jy < best - 1e-9) { best = jy; r = y; improved = true; }
  }
  if (!improved) step /= 2;
  process.stdout.write(`step ${step.toExponential(1)} J=${best.toFixed(7)}\n`);
}
fs.writeFileSync(process.argv[3], JSON.stringify({ J: best, r }, null, 1));
console.log('final', best.toFixed(7), JSON.stringify(r.map(x => +x.toFixed(5))));
