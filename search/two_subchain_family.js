'use strict';
// Ordered two-subchain family in the spirit of Zhou et al. (2023): n_h "heavy" beads of radius a at the
// impacted end, then 19 - n_h "light" beads of radius b <= a in front of the wall, under the P1-19 bounds.
// Grid search with the exploration simulator; the best design is then evaluated with check.py.
// Usage: node search/two_subchain_family.js [out.json]
const fs = require('fs');
const { simulate } = require('./sim.js');
const N = 19, RMIN = 0.135, RMAX = 1, SUM = 7.88;
const A = Array.from({ length: 21 }, (_, i) => RMIN + (RMAX - RMIN) * i / 20);
const B = [0.135, 0.15, 0.175, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5];
const rows = [], unfinished = [];
let best = { J: Infinity };
for (let nh = 1; nh < N; nh++) for (const a of A) for (const b of B) {
  if (b > a) continue;
  const r = Array.from({ length: N }, (_, i) => (i < nh ? a : b));
  if (r.reduce((x, y) => x + y, 0) > SUM + 1e-12) continue;
  // generous limits: events with heavy beads can last long
  const s = simulate(r, { h: 0.02, tmax: 1e7, maxSteps: 5e7 });
  if (!s.ok) { unfinished.push({ nh, a, b, t: s.t, steps: s.steps }); continue; }
  rows.push({ J: s.J, nh, a, b });
  if (s.J < best.J) best = { J: s.J, nh, a, b, r };
}
rows.sort((x, y) => x.J - y.J);
console.log('designs evaluated:', rows.length, '| unfinished within the limits:', unfinished.length);
unfinished.forEach(x => console.log('  unfinished: n_h', x.nh, 'a', x.a.toFixed(4), 'b', x.b, 't', x.t.toFixed(0), 'steps', x.steps));
console.log('best 10 (J at h = 0.02):');
rows.slice(0, 10).forEach(x => console.log(x.J.toFixed(5), 'n_h', x.nh, 'a', x.a.toFixed(4), 'b', x.b));
const out = process.argv[2];
if (out) fs.writeFileSync(out, JSON.stringify({ best, top: rows.slice(0, 20) }, null, 1));
