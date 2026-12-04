'use strict';
// Simple structured family suggested by the DE results: bead 1 = a, a block of b beads of radius 1
// starting at site p, everything else at r_min. Is the DE optimum just this family?
const { simulate } = require('./sim.js');
const N = 19, RMIN = 0.135, SUM = 7.88;
let best = { J: Infinity };
const rows = [];
for (let p = 1; p <= 12; p++) for (let b = 1; b <= 8; b++) for (let ai = 0; ai <= 20; ai++) {
  const a = RMIN + (1 - RMIN) * ai / 20;
  const r = Array(N).fill(RMIN);
  r[0] = a;
  for (let i = p; i < Math.min(N, p + b); i++) r[i] = 1;
  if (r.reduce((x, y) => x + y, 0) > SUM + 1e-12) continue;
  const s = simulate(r, { h: 0.02, maxSteps: 3e6 });
  if (!s.ok) continue;
  rows.push({ J: s.J, p, b, a });
  if (s.J < best.J) best = { J: s.J, p, b, a, r };
}
rows.sort((x, y) => x.J - y.J);
console.log('best 8:'); rows.slice(0, 8).forEach(x => console.log(x.J.toFixed(5), 'p', x.p, 'b', x.b, 'a', x.a.toFixed(3)));
console.log(JSON.stringify(best.r.map(x => +x.toFixed(4))));
