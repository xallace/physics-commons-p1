#!/usr/bin/env python3
"""Checker (draft) for the proposed Physics Commons problem
"Size-optimal Hertzian granular protector" (working name P1).

Model (dimensionless, see problem statement):
  * body 0 is the striker: radius 1, mass 1, initial speed 1 towards the wall;
  * bodies 1..N are beads of radii r_1..r_N (same material, mass r_i^3), initially at rest,
    touching each other, the striker and the wall, without precompression;
  * contacts are Hertzian and tensionless: F = kappa * delta^(3/2) for overlap delta > 0,
    kappa = sqrt(R_i R_j / (R_i + R_j)) between spheres and kappa = 2 sqrt(R_N) against the
    rigid flat wall (rigid wall: twice the effective modulus of a sphere-sphere contact);
  * no dissipation, no gravity, motion along the chain axis only.
  The objective J is the largest wall force over the whole event (from the impact until no
  further contact is possible), divided by F_ref = 2 (5/8)^(3/5), the peak force of the
  striker hitting the bare wall. J does not depend on impact speed, elastic modulus or density.

Usage:
  python check.py submission.json            check a submission, print a JSON verdict
  python check.py --selftest                 run the self-tests
Submission format:
  {"instance": "P1-19", "radii": [r_1, ..., r_N], "claimed_J": 0.0699047}
  r_1 is the bead touching the striker, r_N the bead touching the wall. claimed_J is optional.

Pure Python 3.8+, no dependencies. Walter Lehn (xallace), 2026-12-04, written with the help of
Claude (Anthropic).
"""
import json
import math
import sys

F_REF = 2.0 * (5.0 / 8.0) ** 0.6

# Instance data. record_J is the best certified value known to the proposer when the problem
# was submitted (own calculation, see the issue text); improvements must beat it by RECORD_MARGIN.
INSTANCES = {
    # Size-optimization setting of Fraternali, Porter & Daraio (2010), Sec. 3.2, in units of the
    # striker radius: 19 beads, radii in [0.675 mm, 5 mm] / 5 mm, total length <= 78.8 mm.
    # record_J: certified J = 0.0699047 of the proposer's design (example_submission.json), rounded up.
    "P1-19": {"N": 19, "rmin": 0.135, "rmax": 1.0, "sum_max": 7.88, "record_J": 0.069905},
}

H_COARSE = 0.01        # time step as a fraction of the smallest contact time scale
H_FINE = 0.005
MAX_STEPS = 6_000_000  # per run; designs that do not finish within this are not certified
TOL_CONV = 1e-5        # max |J(h) - J(h/2)| for a certified value
TOL_CLAIM = 1e-5       # max |claimed_J - J| for the claim to be accepted
RECORD_MARGIN = 1e-4   # a new record must be below the old one by at least this much
BOUND_TOL = 1e-12      # tolerance on the box and length constraints


def _setup(radii, v0=1.0, kscale=1.0):
    R = [1.0] + [float(x) for x in radii]
    n = len(R)
    m = [x * x * x for x in R]
    k = [0.0] * n
    for j in range(1, n):
        k[j] = kscale * math.sqrt(R[j - 1] * R[j] / (R[j - 1] + R[j]))
    kw = 2.0 * kscale * math.sqrt(R[-1])
    # contact time scale (mu/kappa)^(2/5) w^(-1/5), w bounds the approach speed (energy v0^2/2)
    vmax = [v0 / math.sqrt(x) for x in m]
    tau = math.inf
    for j in range(1, n):
        mu = m[j - 1] * m[j] / (m[j - 1] + m[j])
        tau = min(tau, (mu / k[j]) ** 0.4 * (vmax[j - 1] + vmax[j]) ** -0.2)
    tau = min(tau, (m[-1] / kw) ** 0.4 * vmax[-1] ** -0.2)
    return R, m, k, kw, tau


def f_ref(v0=1.0, kscale=1.0):
    """Peak force of the striker (mass 1) hitting the rigid wall at speed v0."""
    kw = 2.0 * kscale
    dmax = (5.0 * v0 * v0 / (4.0 * kw)) ** 0.4
    return kw * dmax ** 1.5


def simulate(radii, h, v0=1.0, kscale=1.0, max_steps=MAX_STEPS):
    """Velocity Verlet with exact free-flight jumps. Returns a dict with J and diagnostics."""
    R, m, k, kw, tau = _setup(radii, v0, kscale)
    n = len(R)
    N = n - 1
    dt = h * tau
    hdt2 = 0.5 * dt * dt
    invm = [1.0 / x for x in m]
    u = [0.0] * n
    v = [0.0] * n
    v[0] = v0
    a = [0.0] * n
    t = 0.0
    steps = 0
    fmax = 0.0
    tpeak = 0.0
    fw1 = fw2 = 0.0
    contact = False
    sqrt = math.sqrt
    while True:
        if not contact:
            tn = math.inf
            for j in range(1, n):
                c = v[j - 1] - v[j]
                if c > 0.0:
                    tj = -(u[j - 1] - u[j]) / c
                    if tj < tn:
                        tn = tj
            if v[N] > 0.0:
                tj = -u[N] / v[N]
                if tj < tn:
                    tn = tj
            if tn == math.inf:
                break  # every gap is open and non-decreasing: no further contact
            if tn > 0.0:
                for i in range(n):
                    u[i] += v[i] * tn
                t += tn
        for i in range(n):
            u[i] += v[i] * dt + a[i] * hdt2
        f = [0.0] * n
        contact = False
        for j in range(1, n):
            d = u[j - 1] - u[j]
            if d > 0.0:
                F = k[j] * d * sqrt(d)
                f[j - 1] -= F
                f[j] += F
                contact = True
        fw = 0.0
        d = u[N]
        if d > 0.0:
            fw = kw * d * sqrt(d)
            f[N] -= fw
            contact = True
        for i in range(n):
            an = f[i] * invm[i]
            v[i] += 0.5 * (a[i] + an) * dt
            a[i] = an
        t += dt
        steps += 1
        # peak of the sampled wall force, refined by a parabola through three samples
        if fw1 > 0.0 and fw1 >= fw2 and fw1 >= fw:
            den = 2.0 * fw1 - fw2 - fw
            pk = fw1 + (fw - fw2) ** 2 / (8.0 * den) if den > 0.0 else fw1
            if pk > fmax:
                fmax = pk
                tpeak = t - dt
        fw2, fw1 = fw1, fw
        if steps >= max_steps:
            return {"ok": False, "reason": "event not finished within %d steps" % max_steps,
                    "J_so_far": fmax / f_ref(v0, kscale), "t": t, "steps": steps}
    ke = 0.5 * sum(mi * vi * vi for mi, vi in zip(m, v))
    e0 = 0.5 * v0 * v0
    return {"ok": True, "J": fmax / f_ref(v0, kscale), "t_peak": tpeak, "t_end": t,
            "steps": steps, "energy_error": abs(ke - e0) / e0, "v_final": v}


def certify(radii, max_steps=MAX_STEPS):
    """J at two step sizes; certified if both runs finish and agree within TOL_CONV."""
    c = simulate(radii, H_COARSE, max_steps=max_steps)
    if not c["ok"]:
        return {"certified": False, "reason": "coarse run: " + c["reason"]}
    f = simulate(radii, H_FINE, max_steps=2 * max_steps)
    if not f["ok"]:
        return {"certified": False, "reason": "fine run: " + f["reason"]}
    diff = abs(c["J"] - f["J"])
    # Velocity Verlet is second order: Richardson extrapolation of the two runs
    out = {"J": f["J"] + (f["J"] - c["J"]) / 3.0, "J_h": c["J"], "J_h2": f["J"], "error_estimate": diff / 3.0,
           "t_peak": f["t_peak"], "t_end": f["t_end"], "steps_fine": f["steps"],
           "energy_error": f["energy_error"]}
    if diff > TOL_CONV:
        out.update(certified=False, reason="J changes by %.3g between h and h/2 (limit %.1g)" % (diff, TOL_CONV))
    else:
        out["certified"] = True
    return out


def validate(sub):
    """Return (instance, radii, claimed, problems)."""
    problems = []
    if not isinstance(sub, dict):
        return None, None, None, ["submission must be a JSON object"]
    name = sub.get("instance")
    if name not in INSTANCES:
        return None, None, None, ["unknown instance %r (known: %s)" % (name, ", ".join(INSTANCES))]
    inst = INSTANCES[name]
    radii = sub.get("radii")
    if not isinstance(radii, list) or len(radii) != inst["N"]:
        return inst, None, None, ["radii must be a list of exactly %d numbers" % inst["N"]]
    clean = []
    for i, x in enumerate(radii):
        if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x):
            problems.append("radius %d is not a finite number" % (i + 1))
            continue
        x = float(x)
        if x < inst["rmin"] - BOUND_TOL or x > inst["rmax"] + BOUND_TOL:
            problems.append("radius %d = %.12g outside [%g, %g]" % (i + 1, x, inst["rmin"], inst["rmax"]))
        clean.append(x)
    if not problems:
        total = math.fsum(clean)
        if total > inst["sum_max"] + BOUND_TOL:
            problems.append("sum of radii %.12g exceeds %g" % (total, inst["sum_max"]))
    claimed = sub.get("claimed_J")
    if claimed is not None and (isinstance(claimed, bool) or not isinstance(claimed, (int, float))
                                or not math.isfinite(claimed)):
        problems.append("claimed_J must be a finite number")
    return inst, clean, claimed, problems


def check(sub, max_steps=MAX_STEPS):
    inst, radii, claimed, problems = validate(sub)
    verdict = {"valid": False, "instance": sub.get("instance") if isinstance(sub, dict) else None}
    if problems:
        verdict["reasons"] = problems
        return verdict
    cert = certify(radii, max_steps=max_steps)
    verdict.update({k: v for k, v in cert.items() if k not in ("certified", "reason")})
    if not cert["certified"]:
        verdict["reasons"] = ["not certified: " + cert["reason"]]
        return verdict
    reasons = []
    if claimed is not None and abs(claimed - cert["J"]) > TOL_CLAIM:
        reasons.append("claimed_J %.8g does not match the computed J %.8g (tolerance %.0e)"
                       % (claimed, cert["J"], TOL_CLAIM))
    verdict["valid"] = not reasons
    rec = inst.get("record_J")
    verdict["record_J"] = rec
    verdict["improves_record"] = bool(verdict["valid"] and rec is not None and cert["J"] <= rec - RECORD_MARGIN)
    if reasons:
        verdict["reasons"] = reasons
    return verdict


# ----------------------------------------------------------------------------- self-tests

def _rk4_peak(radii, h):
    """Independent fixed-step RK4 (no free-flight jumps), used only by the self-test."""
    R, m, k, kw, tau = _setup(radii)
    n = len(R)
    dt = h * tau

    def acc(u):
        f = [0.0] * n
        for j in range(1, n):
            d = u[j - 1] - u[j]
            if d > 0.0:
                F = k[j] * d ** 1.5
                f[j - 1] -= F
                f[j] += F
        fw = kw * u[-1] ** 1.5 if u[-1] > 0.0 else 0.0
        f[-1] -= fw
        return [fi / mi for fi, mi in zip(f, m)], fw

    u = [0.0] * n
    v = [0.0] * n
    v[0] = 1.0
    fs = []
    for _ in range(int(400.0 / dt)):  # fixed window long enough for the first wall loading
        a1, fw = acc(u)
        fs.append(fw)
        u2 = [x + 0.5 * dt * y for x, y in zip(u, v)]
        v2 = [x + 0.5 * dt * y for x, y in zip(v, a1)]
        a2, _ = acc(u2)
        u3 = [x + 0.5 * dt * y for x, y in zip(u, v2)]
        v3 = [x + 0.5 * dt * y for x, y in zip(v, a2)]
        a3, _ = acc(u3)
        u4 = [x + dt * y for x, y in zip(u, v3)]
        v4 = [x + dt * y for x, y in zip(v, a3)]
        a4, _ = acc(u4)
        u = [x + dt / 6.0 * (p + 2 * q + 2 * r + s) for x, p, q, r, s in zip(u, v, v2, v3, v4)]
        v = [x + dt / 6.0 * (p + 2 * q + 2 * r + s) for x, p, q, r, s in zip(v, a1, a2, a3, a4)]
    i = max(range(1, len(fs) - 1), key=lambda j: fs[j])
    y0, y1, y2 = fs[i - 1], fs[i], fs[i + 1]
    den = 2 * y1 - y0 - y2
    return (y1 + (y2 - y0) ** 2 / (8 * den) if den > 0 else y1) / F_REF


def selftest():
    results = []

    def rec(name, ok, detail):
        results.append((name, bool(ok), detail))

    # 1. bare wall: J must be 1
    r = certify([])
    rec("bare wall gives J = 1", r["certified"] and abs(r["J"] - 1) < 1e-6,
        "J = %.9f (h: %.9f, h/2: %.9f)" % (r.get("J", float("nan")), r.get("J_h", 0), r.get("J_h2", 0)))
    # 2. two equal spheres, no wall in the way of the first contact: closed-form Hertz peak
    #    (striker on one free bead of radius 1: reduced mass 1/2, kappa sqrt(1/2))
    mu, kap = 0.5, math.sqrt(0.5)
    fpk = kap * (5 * mu / (4 * kap)) ** 0.6
    R, m, k, kw, tau = _setup([1.0])
    # integrate only the striker-bead contact, wall removed
    dt = H_FINE * tau
    u0 = u1 = 0.0
    v0_, v1_ = 1.0, 0.0
    a0 = a1 = 0.0
    best = 0.0
    while True:
        u0 += v0_ * dt + 0.5 * a0 * dt * dt
        u1 += v1_ * dt + 0.5 * a1 * dt * dt
        d = u0 - u1
        F = k[1] * d ** 1.5 if d > 0 else 0.0
        n0, n1 = -F / m[0], F / m[1]
        v0_ += 0.5 * (a0 + n0) * dt
        v1_ += 0.5 * (a1 + n1) * dt
        a0, a1 = n0, n1
        best = max(best, F)
        if d <= 0 and v0_ <= v1_:
            break
    rec("two-sphere Hertz peak vs closed form", abs(best / fpk - 1) < 1e-5,
        "sim %.9f, exact %.9f; velocities after %.6f, %.6f (exact 0, 1)" % (best, fpk, v0_, v1_))
    # 3. invariance: J does not depend on impact speed or stiffness scale
    design = [0.9, 0.5, 0.8, 0.3, 0.6]
    base = simulate(design, H_FINE)["J"]
    other = simulate(design, H_FINE, v0=0.37, kscale=4.2)["J"]
    rec("J independent of v0 and modulus", abs(base - other) < 1e-6, "%.9f vs %.9f" % (base, other))
    # 4. energy conservation and termination
    rr = simulate(design, H_FINE)
    vf = rr["v_final"]
    ordered = all(vf[i] <= vf[i + 1] + 1e-12 for i in range(len(vf) - 1)) and vf[-1] <= 1e-12
    rec("energy conserved, final velocities ordered away from the wall",
        rr["energy_error"] < 1e-6 and ordered, "energy error %.2e" % rr["energy_error"])
    # 5. independent RK4 integrator agrees (first wall loading dominates for this design)
    j_rk4 = _rk4_peak(design, 0.01)
    rec("RK4 cross-check", abs(j_rk4 - base) < 2e-5, "Verlet %.8f, RK4 %.8f" % (base, j_rk4))
    # 6. rejections
    inst = INSTANCES["P1-19"]
    good = [inst["sum_max"] / inst["N"]] * inst["N"]
    bad_cases = {
        "too few radii": {"instance": "P1-19", "radii": good[:-1]},
        "radius below rmin": {"instance": "P1-19", "radii": [0.1] + good[1:]},
        "radius above rmax": {"instance": "P1-19", "radii": [1.2] + good[1:]},
        "length exceeded": {"instance": "P1-19", "radii": [0.5] * 19},
        "NaN radius": {"instance": "P1-19", "radii": [float("nan")] + good[1:]},
        "string radius": {"instance": "P1-19", "radii": ["0.4"] + good[1:]},
        "unknown instance": {"instance": "P1-99", "radii": good},
        "false claim": {"instance": "P1-19", "radii": good, "claimed_J": 0.2},
    }
    for name, sub in bad_cases.items():
        v = check(sub)
        rec("rejects: " + name, not v["valid"], "; ".join(v.get("reasons", [])))
    v = check({"instance": "P1-19", "radii": good}, max_steps=2000)
    rec("rejects: event not finished within the step budget", not v["valid"], "; ".join(v.get("reasons", [])))
    v = check({"instance": "P1-19", "radii": good})
    rec("accepts the uniform chain", v["valid"], "J = %.8f" % v.get("J", float("nan")))
    width = max(len(n) for n, _, _ in results)
    for name, ok, detail in results:
        print("%s  %-*s  %s" % ("PASS" if ok else "FAIL", width, name, detail))
    failed = sum(not ok for _, ok, _ in results)
    print("%d/%d passed" % (len(results) - failed, len(results)))
    return failed == 0


def main(argv):
    if len(argv) == 2 and argv[1] == "--selftest":
        return 0 if selftest() else 1
    if len(argv) != 2:
        print(__doc__)
        return 2
    with open(argv[1], encoding="utf-8") as fh:
        sub = json.load(fh)
    verdict = check(sub)
    print(json.dumps(verdict, indent=1))
    return 0 if verdict["valid"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
