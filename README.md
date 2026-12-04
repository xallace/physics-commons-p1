# Size-optimal Hertzian granular protector (P1-19)

These are the materials for a problem proposed to Physics Commons in [issue #178](https://github.com/OpenRSI-Foundation/physics-commons/issues/178): the checker, an example submission, certified comparison values, and the search code that found the current record. The issue links commit `c3a97dd`.

## Problem

A striker hits a straight chain of 19 elastic spheres that rests against a rigid wall. The task is to choose the sphere radii so that the largest force the wall ever feels is as small as possible.

The model is dimensionless:

- **Striker:** radius 1, mass 1, speed 1 towards the wall.
- **Beads:** radii r_1 … r_19, made of the same material, so their masses are r_i³. At the start the beads are at rest and touch each other, the striker and the wall, without precompression.
- **Contacts:** tensionless Hertz contacts, F = κ δ₊^{3/2}.
  - Between spheres: κ = sqrt(r_i r_j / (r_i + r_j)).
  - Against the rigid wall: κ = 2 sqrt(r_19).
- **Excluded effects:** no dissipation, no gravity.
- **Objective:** J is the maximum wall force over the whole event (until no further contact is possible), divided by the peak force of the striker on the bare wall, F_ref = 2 (5/8)^{3/5}. J does not depend on impact speed, modulus or density.
- **Instance P1-19:** 0.135 ≤ r_i ≤ 1 and Σ r_i ≤ 7.88. In physical units this is the size-optimisation setting of Fraternali, Porter & Daraio (2010, Sec. 3.2): a 5 mm striker, radii from 0.675 to 5 mm, and a chain length of at most 78.8 mm.

## Check a design

You need Python 3.8 or later and the standard library only.

```console
python check.py --selftest
python check.py example_submission.json
```

The submission format is `{"instance": "P1-19", "radii": [r_1, …, r_19], "claimed_J": …}`. Here r_1 touches the striker and r_19 the wall, and `claimed_J` is optional.

The checker works in these steps:

1. It verifies the bounds and the length constraint.
2. It integrates with velocity Verlet at two step sizes, h = 0.01 and h = 0.005 of the smallest contact time scale. Free flight between contacts is advanced exactly.
3. It refines the wall-force peak with a parabola and combines the two runs by Richardson extrapolation.

A value counts as certified only if both runs finish within the step budget and differ by at most 10⁻⁵. A claim must match the certified value to within 10⁻⁵, and a new record must beat the old one by at least 10⁻⁴.

The 15 self-tests check the following:

- the bare wall gives J = 1;
- the two-sphere Hertz peak matches the closed form;
- J is invariant to speed and modulus;
- energy is conserved;
- an independent RK4 integrator gives the same result;
- nine constructed false submissions are rejected;
- one valid design is accepted.

## Certified values (own calculation, 2026-12-04)

| Design | J |
|---|---|
| uniform chain at full length (r_i = 0.414736) | 0.390698 |
| tapered chain of Fraternali et al. (r_i = 0.9^i) | 0.229841 |
| best decorated tapered chain on a grid | 0.133315 |
| best geometric taper on a grid | 0.114120 |
| all beads minimal (r_i = 0.135) | 0.107100 |
| best "block" design (one front bead, a block of r = 1 beads, the rest minimal) | 0.075516 |
| **record** ([`example_submission.json`](example_submission.json)) | **0.069905** |

Full output: [`comparison.md`](comparison.md) and [`comparison.json`](comparison.json), produced by `python -I compare.py designs.json`.

## How the record was found

The scripts in [`search/`](search/) need Node.js:

- `sim.js`: the same model as `check.py`.
- `opt.js`: differential evolution, run as `node search/opt.js <seed> 400 out.json`.
- `refine.js`: coordinate search, run as `node search/refine.js out.json refined.json`.
- `families.js`, `block_family.js`: grid searches over the classical designs.
- `baselines.js`: step-size convergence.

For the record, six differential-evolution runs of 400 generations each ended between J = 0.0701 and 0.0795. Local refinement of the best gave 0.0699047. The refined results are in `search/de*_refined.json`.

The record is a numerically certified value from our own search. It is not a proof of optimality, and better designs very likely exist.

## Sources

- F. Fraternali, M. A. Porter, C. Daraio, *Optimal design of composite granular protectors*, Mech. Adv. Mater. Struct. 17(1), 1–19 (2010). https://doi.org/10.1080/15376490802710779, arXiv:0802.1451.
- M. Espinosa, E. P. Calius, A. J. Hall, G. Dodd, R. K. Das, *Pulse mitigation in ordered granular structures: from granular chains to granular networks*, Nonlinear Dynamics 112, 15671–15699 (2024). https://doi.org/10.1007/s11071-024-09853-9.
- R. Doney, S. Sen, *Decorated, tapered, and highly nonlinear granular chain*, Phys. Rev. Lett. 97, 155502 (2006). https://doi.org/10.1103/PhysRevLett.97.155502.

## Credits

Walter Lehn (independent researcher, GitHub `xallace`) is the proposer and the checker author. The checker and the computations were prepared with the help of Claude (Anthropic).
