'use strict';
// Best member of the classical design families under the P1-19 constraints (grid search, h = 0.02).
// Usage: node families.js <out.json>
const fs = require('fs');
const { simulate } = require('./sim.js');
const N = 19, RMIN = 0.135, RMAX = 1, SUM = 7.88, EPS = 1e-12;
const feasible = r => r.every(x => x >= RMIN - EPS && x <= RMAX + EPS) && r.reduce((a, b) => a + b, 0) <= SUM + EPS;
const J = r => { const s = simulate(r, { h: 0.02, maxSteps: 3e6 }); return s.ok ? s.J : Infinity; };
const best = {};
function consider(fam, r, params) {
  if (!feasible(r)) return;
  const j = J(r);
  if (!best[fam] || j < best[fam].J) best[fam] = { J: j, params, r };
}
const grid = (a, b, n) => Array.from({ length: n }, (_, i) => a + (b - a) * i / (n - 1));
// 1. uniform chains (any radius that fits)
for (const x of grid(RMIN, SUM / N, 60)) consider('uniform', Array(N).fill(x), { r: x });
// 2. geometric tapers r_i = r1 * q^(i-1), both directions (q < 1: shrinking towards the wall)
for (const q of grid(0.80, 1.12, 129)) for (const r1 of grid(RMIN, RMAX, 88)) {
  const r = Array.from({ length: N }, (_, i) => r1 * Math.pow(q, i));
  consider(q < 1 ? 'taper_down' : 'taper_up', r, { q, r1 });
}
// 3. decorated chains: large L on odd sites (1,3,..,19), small s = f*L on even sites, and the reverse
for (const L of grid(RMIN, RMAX, 70)) for (const f of grid(0.135, 1, 70)) {
  const s = f * L;
  consider('decorated', Array.from({ length: N }, (_, i) => i % 2 === 0 ? L : s), { L, f });
  consider('decorated_rev', Array.from({ length: N }, (_, i) => i % 2 === 0 ? s : L), { L, f });
}
// 4. decorated tapered chains (Doney & Sen): large sites r1*q^j, interstitials f * (last large radius)
for (const q of grid(0.80, 1.0, 41)) for (const r1 of grid(0.3, RMAX, 15)) for (const f of grid(0.2, 1, 17)) {
  const lastLarge = r1 * Math.pow(q, 9);
  const r = Array.from({ length: N }, (_, i) => i % 2 === 0 ? r1 * Math.pow(q, i / 2) : f * lastLarge);
  consider('decorated_tapered', r, { q, r1, f });
}
for (const [k, v] of Object.entries(best)) console.log(k.padEnd(18), v.J.toFixed(6), JSON.stringify(v.params));
if (process.argv[2]) fs.writeFileSync(process.argv[2], JSON.stringify(best, null, 1));
