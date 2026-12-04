'use strict';
// Differential evolution (rand/1/bin) for the P1 instance. Usage: node opt.js <seed> <gens> <out.json> [N RMIN RMAX SUM]
const fs = require('fs');
const { simulate } = require('./sim.js');
const seed = +process.argv[2] || 1, GENS = +process.argv[3] || 200, OUT = process.argv[4];
const N = +(process.argv[5] || 19), RMIN = +(process.argv[6] || 0.135), RMAX = +(process.argv[7] || 1), SUM = +(process.argv[8] || 7.88);
let s = seed >>> 0;
const rnd = () => { s = (s + 0x6D2B79F5) >>> 0; let t = s; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
function decode(x) {
  let r = x.map(xi => RMIN + Math.min(1, Math.max(0, xi)) * (RMAX - RMIN));
  const tot = r.reduce((a, b) => a + b, 0);
  if (tot > SUM) { const lam = (SUM - N * RMIN) / (tot - N * RMIN); r = r.map(ri => RMIN + lam * (ri - RMIN)); }
  return r;
}
function cost(x) {
  const res = simulate(decode(x), { h: 0.02, maxSteps: 3e6 });
  return res.ok ? res.J : 10 + (res.J || 0);
}
const NP = 40, F = 0.6, CR = 0.9;
let pop = Array.from({ length: NP }, () => Array.from({ length: N }, rnd));
// seed a few structured guesses: decreasing tapers
for (let q = 0; q < 4; q++) pop[q] = Array.from({ length: N }, (_, i) => Math.max(0, (Math.pow(0.85 + 0.03 * q, i + 1) - RMIN) / (RMAX - RMIN)));
let fit = pop.map(cost);
let best = fit.indexOf(Math.min(...fit));
for (let g = 0; g < GENS; g++) {
  for (let i = 0; i < NP; i++) {
    let a, b, c;
    do { a = Math.floor(rnd() * NP); } while (a === i);
    do { b = Math.floor(rnd() * NP); } while (b === i || b === a);
    do { c = Math.floor(rnd() * NP); } while (c === i || c === a || c === b);
    const jr = Math.floor(rnd() * N);
    const y = pop[i].map((xi, j) => (rnd() < CR || j === jr) ? Math.min(1, Math.max(0, pop[a][j] + F * (pop[b][j] - pop[c][j]))) : xi);
    const fy = cost(y);
    if (fy <= fit[i]) { pop[i] = y; fit[i] = fy; if (fy < fit[best]) best = i; }
  }
  if (g % 10 === 0 || g === GENS - 1) {
    const out = { seed, gen: g, N, RMIN, RMAX, SUM, J: fit[best], r: decode(pop[best]) };
    if (OUT) fs.writeFileSync(OUT, JSON.stringify(out, null, 1));
    console.log(`gen ${g} best J=${fit[best].toFixed(6)}`);
  }
}
