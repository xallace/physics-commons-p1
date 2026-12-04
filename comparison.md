| Design | J (benchmark) | error estimate | sum r_i | length (mm, 5 mm striker) | note |
|---|---|---|---|---|---|
| record | 0.069905 | 3e-08 | 6.3158 | 63.1584 | differential evolution (6 runs x 400 generations) + coordinate search; own calculation |
| block_family_best | 0.075516 | 2e-07 | 7.5820 | 75.8200 | best of: bead 1 = a, block of b beads r=1 from site p, rest 0.135 (a=0.827, p=5, b=5) |
| fpd_ga_journal | 0.085235 | 7e-08 | 7.7066 | 77.0656 | GA design of Fraternali et al. 2010 Sec. 3.2 (journal version): printed genes x_opt, r_i = (0.675 + 4.325 x_i) mm / 5 mm; length 77.0656 mm |
| two_subchain_best | 0.106412 | 1e-06 | 5.1600 | 51.6000 | best ordered heavy/light two-subchain design on a grid (Zhou et al. 2023 family): 3 x 1.0, then 16 x 0.135 |
| all_minimum | 0.107100 | 1e-06 | 2.5650 | 25.6500 | all r_i = 0.135; also the best uniform, geometric-taper-up and decorated chain on the grids |
| best_taper_down | 0.114120 | 1e-06 | 2.6928 | 26.9281 | best geometric taper r_1 q^(i-1) with q<1 on a grid (q=0.9975, r_1=0.1449) |
| best_decorated_tapered | 0.133315 | 1e-06 | 3.5451 | 35.4506 | best decorated tapered chain on a grid (q=0.905, r_1=0.350, f=0.950) |
| fpd_tapered_q09 | 0.229841 | 1e-07 | 7.7842 | 77.8423 | r_i = 0.9^i, the 10 % tapered chain of Fraternali et al. Sec. 3.2 (5 mm striker, length 77.84 mm) |
| uniform_full_length | 0.390698 | 3e-07 | 7.8800 | 78.7998 | all r_i = 0.414736 (just below 7.88/19, length bound active) |
