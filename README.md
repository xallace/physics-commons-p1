# Size-optimal Hertzian granular protector (P1-19)

These are the materials for a problem proposed to Physics Commons in [issue #178](https://github.com/OpenRSI-Foundation/physics-commons/issues/178): the checker, an example submission, benchmark values for comparison designs, the full diagnostics of the record, and the search code that found it.

Revision 1 (2026-12-04) answers the review of the first version. It corrects the Fraternali et al. baseline from the journal version, benchmarks their printed design and an ordered two-subchain design after Zhou et al. (2023), and calls all values numerical benchmarks instead of "certified". It also adds stopping and wall-contact diagnostics to the checker.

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
- **Instance P1-19:** 0.135 ≤ r_i ≤ 1 and Σ r_i ≤ 7.88.

In physical units, P1-19 builds on the size-optimisation setting of Fraternali, Porter & Daraio (2010, Sec. 3.2): a 5 mm striker and radii from 0.675 to 5 mm. The journal version fixes the chain length at 7.78 cm; the arXiv preprint v2 gives 7.88 cm for the same constraint. P1-19 uses 78.8 mm as an upper bound. This bound contains both of their designs, the 10 % tapered chain (77.84 mm) and the printed genetic-algorithm design (77.0656 mm).

## Check a design

You need Python 3.8 or later and the standard library only.

```console
python check.py --selftest
python check.py example_submission.json
```

The submission format is `{"instance": "P1-19", "radii": [r_1, …, r_19], "claimed_J": …}`. Here r_1 touches the striker and r_19 the wall, and `claimed_J` is optional.

The checker works in these steps:

1. It verifies the bounds and the length constraint.
2. It integrates with velocity Verlet at two step sizes, h = 0.01 and h = 0.005 of the smallest contact time scale. Free flight between contacts is advanced exactly. The run ends when no further contact is possible: all overlaps ≤ 0 and v_0 ≤ v_1 ≤ … ≤ v_19 ≤ 0.
3. It refines the wall-force peak with a parabola and combines the two runs by Richardson extrapolation.

A design gets a benchmark value only if both runs finish within the step budget and differ by at most 10⁻⁵. A claim must match the benchmark value to within 10⁻⁵, and a new record must beat the old one by at least 10⁻⁴.

**Status of the values.** J is a numerical benchmark, not a validated enclosure. The whole event is integrated, including late recontacts, but step refinement does not prove an upper bound on the continuous-time supremum of the wall force. For this reason the verdict reports these diagnostics for both runs (key `runs`):

- final time, step count and number of exact free-flight jumps;
- largest final overlap and largest final approach speed, both ≤ 0 at the end;
- relative energy drift;
- the impulse taken by the wall;
- the time and pair of the last contact;
- the number of wall-contact episodes, the five largest episode peaks, and the largest peak outside the main episode.

The 16 self-tests check the following:

- the bare wall gives J = 1;
- the two-sphere Hertz peak matches the closed form;
- J is invariant to speed and modulus;
- energy is conserved;
- the stopping diagnostics are consistent;
- an independent RK4 integrator gives the same result;
- nine constructed false submissions are rejected;
- one valid design is accepted.

## Benchmark values (own calculation, 2026-12-04)

| Design | J | length (mm, 5 mm striker) |
|---|---|---|
| uniform chain at full length (r_i = 0.414736) | 0.390698 | 78.80 |
| tapered chain of Fraternali et al. (r_i = 0.9^i) | 0.229841 | 77.84 |
| best decorated tapered chain on a grid | 0.133315 | 35.45 |
| best geometric taper on a grid | 0.114120 | 26.93 |
| all beads minimal (r_i = 0.135) | 0.107100 | 25.65 |
| best ordered heavy/light two-subchain design on a grid (3 × 1.0, then 16 × 0.135) | 0.106412 | 51.60 |
| genetic-algorithm design of Fraternali et al., printed genes of the journal version | 0.085235 | 77.0656 |
| best "block" design (one front bead, a block of r = 1 beads, the rest minimal) | 0.075516 | 75.82 |
| **record** ([`example_submission.json`](example_submission.json)) | **0.069905** | 63.16 |

Full output: [`comparison.md`](comparison.md) and [`comparison.json`](comparison.json), produced by `python -I compare.py designs.json`. The full verdict for the record, with both runs and the final velocities, is in [`record_verdict.json`](record_verdict.json) (`python -I check.py example_submission.json`).

The Fraternali design uses r_i = (0.675 + 4.325 x_i) mm / 5 mm with their printed genes x_opt = {0.605, 0.584, 0.570, 0.677, 0.009, 0.021, 0.506, 0.988, 0.875, 0.012, 0.006, 0.469, 0.015, 0.568, 0.018, 0.007, 0.001, 0.002, 0.011} (journal version, Sec. 3.2). Their reported 0.42 kN refers to a finite observation window and an impact speed of 10 m/s and cannot be compared with J directly.

## The record

The record is exactly the 19 decimal numbers in `example_submission.json`. They are the design itself; there are no further digits. The search output before rounding to six decimals is in `search/de5_refined.json` and gives J = 0.0699046 as well (difference 6·10⁻⁸).

Its wall is loaded in a single episode in both runs (t ≈ 5.85 to 53.58, peak at t = 18.81). After that the wall is never touched again. The event continues with contacts between beads, and the last one is near the impacted end: beads 2 and 3 at h = 0.01, beads 3 and 4 at h = 0.005. The timing of these late contacts depends on the step size, so the end of the event is not a converged quantity: t_end = 1033.07 at h = 0.01 and 9438.71 at h = 0.005. J does not depend on it.

## How the record was found

The scripts in [`search/`](search/) need Node.js:

- `sim.js`: the same model as `check.py`.
- `opt.js`: differential evolution, run as `node search/opt.js <seed> 400 out.json`.
- `refine.js`: coordinate search, run as `node search/refine.js out.json refined.json`.
- `families.js`, `block_family.js`, `two_subchain_family.js`: grid searches over the classical designs, the block family and the ordered two-subchain family.
- `baselines.js`: step-size convergence.

For the record, six differential-evolution runs of 400 generations each ended between J = 0.0701 and 0.0795. Local refinement of the best gave 0.0699047. The refined results are in `search/de*_refined.json`.

The record is a numerical benchmark from our own search. It is not a proof of optimality, and better designs very likely exist.

## Sources

- F. Fraternali, M. A. Porter, C. Daraio, *Optimal design of composite granular protectors*, Mech. Adv. Mater. Struct. 17(1), 1–19 (2010). https://doi.org/10.1080/15376490802710779. Journal version read in the copy on M. A. Porter's website, https://www.math.ucla.edu/~mason/papers/opt_fernando.pdf; preprint arXiv:0802.1451.
- Z. Zhou, D. M. McFarland, X. Cheng, H. Lu, A. F. Vakakis, *One-dimensional granular chains as transmitted force attenuators*, Nonlinear Dyn. 111, 14713–14730 (2023). https://doi.org/10.1007/s11071-023-08658-6 (abstract read).
- M. Espinosa, E. P. Calius, A. J. Hall, G. Dodd, R. K. Das, *Pulse mitigation in ordered granular structures: from granular chains to granular networks*, Nonlinear Dynamics 112, 15671–15699 (2024). https://doi.org/10.1007/s11071-024-09853-9.
- R. Doney, S. Sen, *Decorated, tapered, and highly nonlinear granular chain*, Phys. Rev. Lett. 97, 155502 (2006). https://doi.org/10.1103/PhysRevLett.97.155502.

## Credits

Walter Lehn (independent researcher, GitHub `xallace`) is the proposer and the checker author. The checker and the computations were prepared with the help of Claude (Anthropic).
