'use strict';
// Collect the comparison designs for vergleich.py. Usage: node make_designs.js <families.json> <record.json> <out.json>
const fs = require('fs');
const [famPath, recPath, outPath] = process.argv.slice(2);
const fam = JSON.parse(fs.readFileSync(famPath, 'utf8'));
const rec = JSON.parse(fs.readFileSync(recPath, 'utf8'));
const N = 19, RMIN = 0.135;
const round = r => r.map(x => +x.toFixed(6));
const block = Array(N).fill(RMIN); block[0] = 0.827; for (let i = 4; i < 9; i++) block[i] = 1; // block_family.js best (h = 0.02)
const d = {
  uniform_full_length: { r: Array(N).fill(Math.floor(7.88 / N * 1e6) / 1e6), note: 'all r_i = 0.414736 (just below 7.88/19, length bound active)' },
  fpd_tapered_q09: { r: round(Array.from({ length: N }, (_, i) => Math.pow(0.9, i + 1))), note: 'r_i = 0.9^i, the tapered chain of Fraternali et al. Sec. 3.2 (5 mm striker, 10 % taper)' },
  best_taper_down: { r: round(fam.taper_down.r), note: `best geometric taper r_1 q^(i-1) with q<1 on a grid (q=${fam.taper_down.params.q.toFixed(4)}, r_1=${fam.taper_down.params.r1.toFixed(4)})` },
  best_decorated_tapered: { r: round(fam.decorated_tapered.r), note: `best decorated tapered chain on a grid (q=${fam.decorated_tapered.params.q.toFixed(3)}, r_1=${fam.decorated_tapered.params.r1.toFixed(3)}, f=${fam.decorated_tapered.params.f.toFixed(3)})` },
  all_minimum: { r: Array(N).fill(RMIN), note: 'all r_i = 0.135; also the best uniform, geometric-taper-up and decorated chain on the grids' },
  block_family_best: { r: block, note: 'best of: bead 1 = a, block of b beads r=1 from site p, rest 0.135 (a=0.827, p=5, b=5)' },
  record: { r: round(rec.r), note: 'differential evolution (6 runs x 400 generations) + coordinate search; own calculation' },
};
fs.writeFileSync(outPath, JSON.stringify(d, null, 1));
console.log(Object.keys(d).join(', '));
