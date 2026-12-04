| Design | J (certified) | error estimate | sum r_i | note |
|---|---|---|---|---|
| record | 0.069905 | 3e-08 | 6.3158 | differential evolution (6 runs x 400 generations) + coordinate search; own calculation |
| block_family_best | 0.075516 | 2e-07 | 7.5820 | best of: bead 1 = a, block of b beads r=1 from site p, rest 0.135 (a=0.827, p=5, b=5) |
| all_minimum | 0.107100 | 1e-06 | 2.5650 | all r_i = 0.135; also the best uniform, geometric-taper-up and decorated chain on the grids |
| best_taper_down | 0.114120 | 1e-06 | 2.6928 | best geometric taper r_1 q^(i-1) with q<1 on a grid (q=0.9975, r_1=0.1449) |
| best_decorated_tapered | 0.133315 | 1e-06 | 3.5451 | best decorated tapered chain on a grid (q=0.905, r_1=0.350, f=0.950) |
| fpd_tapered_q09 | 0.229841 | 1e-07 | 7.7842 | r_i = 0.9^i, the tapered chain of Fraternali et al. Sec. 3.2 (5 mm striker, 10 % taper) |
| uniform_full_length | 0.390698 | 3e-07 | 7.8800 | all r_i = 0.414736 (just below 7.88/19, length bound active) |
