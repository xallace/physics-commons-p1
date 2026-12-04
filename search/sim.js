// Dimensionless Hertz chain against a rigid wall (exploration copy of the check.py model).
// Body 0 = striker (radius 1, mass 1, speed 1 towards the wall), bodies 1..N = beads, then the wall.
// Same material everywhere: sphere-sphere stiffness sqrt(Ri*Rj/(Ri+Rj)), sphere-wall 2*sqrt(R).
'use strict';
const F_REF = 2 * Math.pow(5 / 8, 0.6); // peak force of the striker hitting the wall directly

function setup(r) {
  const N = r.length, R = [1, ...r], n = N + 1;
  const m = R.map(x => x * x * x);
  const k = new Float64Array(n); // k[j]: contact between j-1 and j (j=1..N)
  for (let j = 1; j < n; j++) k[j] = Math.sqrt(R[j - 1] * R[j] / (R[j - 1] + R[j]));
  const kw = 2 * Math.sqrt(R[N]);
  // time scale: (mu/kappa)^(2/5) * w^(-1/5), w = bound on the approach speed from energy 1/2
  let tau = Infinity;
  const vmax = m.map(x => 1 / Math.sqrt(x));
  for (let j = 1; j < n; j++) {
    const mu = m[j - 1] * m[j] / (m[j - 1] + m[j]);
    tau = Math.min(tau, Math.pow(mu / k[j], 0.4) * Math.pow(vmax[j - 1] + vmax[j], -0.2));
  }
  tau = Math.min(tau, Math.pow(m[N] / kw, 0.4) * Math.pow(vmax[N], -0.2));
  return { N, n, R, m, k, kw, tau };
}

function simulate(r, opt = {}) {
  const h = opt.h ?? 0.02, tmax = opt.tmax ?? 1e5, maxSteps = opt.maxSteps ?? 5e7;
  const S = setup(r), { N, n, m, k, kw } = S, dt = h * S.tau;
  const u = new Float64Array(n), v = new Float64Array(n), a = new Float64Array(n), f = new Float64Array(n);
  v[0] = 1;
  let t = 0, steps = 0, jumps = 0, fmax = 0, tpeak = 0, fwPrev2 = 0, fwPrev1 = 0;
  const forces = () => { // returns wall force, fills f
    f.fill(0);
    let any = false;
    for (let j = 1; j < n; j++) {
      const d = u[j - 1] - u[j];
      if (d > 0) { const F = k[j] * d * Math.sqrt(d); f[j - 1] -= F; f[j] += F; any = true; }
    }
    let fw = 0;
    const dw = u[N];
    if (dw > 0) { fw = kw * dw * Math.sqrt(dw); f[N] -= fw; any = true; }
    return { fw, any };
  };
  let st = forces();
  for (let i = 0; i < n; i++) a[i] = f[i] / m[i];
  while (true) {
    if (!st.any) {
      // free flight: find the next contact onset, or stop if none can occur
      let tn = Infinity;
      for (let j = 1; j < n; j++) {
        const c = v[j - 1] - v[j];
        if (c > 0) tn = Math.min(tn, Math.max(0, -(u[j - 1] - u[j]) / c));
      }
      if (v[N] > 0) tn = Math.min(tn, Math.max(0, -u[N] / v[N]));
      if (tn === Infinity) break; // no further contact possible
      if (tn > 0) { for (let i = 0; i < n; i++) u[i] += v[i] * tn; t += tn; jumps++; }
    }
    for (let i = 0; i < n; i++) u[i] += v[i] * dt + 0.5 * a[i] * dt * dt;
    st = forces();
    for (let i = 0; i < n; i++) { const an = f[i] / m[i]; v[i] += 0.5 * (a[i] + an) * dt; a[i] = an; }
    t += dt; steps++;
    const fw = st.fw;
    if (fwPrev1 > 0 && fwPrev1 >= fwPrev2 && fwPrev1 >= fw) {
      const den = 2 * fwPrev1 - fwPrev2 - fw;
      const pk = den > 0 ? fwPrev1 + (fw - fwPrev2) ** 2 / (8 * den) : fwPrev1;
      if (pk > fmax) { fmax = pk; tpeak = t - dt; }
    }
    fwPrev2 = fwPrev1; fwPrev1 = fw;
    if (t > tmax || steps > maxSteps) return { ok: false, reason: 'tmax', t, steps };
  }
  let ke = 0;
  for (let i = 0; i < n; i++) ke += 0.5 * m[i] * v[i] * v[i];
  return { ok: true, J: fmax / F_REF, fmax, tpeak, t, steps, jumps, energyErr: Math.abs(ke - 0.5) / 0.5, vfinal: Array.from(v) };
}

module.exports = { simulate, setup, F_REF };
