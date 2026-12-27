// Runs every check shown on the page and writes checks.json. Usage: node checks.js
// Theoretical checks only: the expected values are exact solutions or published equations and correlations.
'use strict';
const F = require('./flow.js'), P = require('./piv.js'), S = require('./swarm.js'), LB = require('./lbm.js');
const fs = require('fs');
const rows = [];
const add = (group, label, expected, normal, fine, source) => {
  rows.push({ group, label, expected, normal, fine, source });
  console.log(group, '|', label, '|', expected, '|', normal, '|', fine);
};
const fx = (x, d) => Number(x).toFixed(d);
const sup = (s) => `<sup>${s}</sup>`;
const sci = (x, d) => { const e = Math.floor(Math.log10(Math.abs(x))); return `${(x / 10 ** e).toFixed(d)}\u00a0×\u00a010${sup(String(e).replace('-', '−'))}`; };
const pct = (a, b) => { const v = 100 * (a / b - 1); return `${v < 0 ? '−' : '+'}${Math.abs(v).toFixed(2)}\u00a0%`; };
const RATIO = 'd<sub>p</sub>/d<sub>b</sub>';
const cache = new Map();
const solve = (Re, surf, q) => {
  const key = `${Re}|${surf}|${q}`;
  if (!cache.has(key)) cache.set(key, F.solveFlow(Re, surf, Object.assign({ tol: 1e-9, maxIt: 100000 }, F.gridFor(Re, surf, q))));
  return cache.get(key);
};

// ---- flow, immobile surface ----
const G1 = 'Flow past a sphere with an immobile surface';
for (const Re of [0.1, 50, 100, 150]) {
  const a = solve(Re, 'rigid', 'normal'), b = solve(Re, 'rigid', 'fine');
  const ca = F.dragCoefficient(a).cd, cb = F.dragCoefficient(b).cd;
  if (Re === 0.1) {
    const pp = 24 / Re * (1 + 3 * Re / 16 + 9 / 160 * Re * Re * Math.log(Re / 2));
    add(G1, `Drag coefficient, Re = ${Re}`, fx(pp, 1), fx(ca, 1), fx(cb, 1), 'Proudman and Pearson (1957) expansion');
    continue;
  }
  const jp = { 50: [1.57, 0.40], 100: [1.08, 0.88], 150: [0.90, 1.20] }[Re];
  add(G1, `Drag coefficient, Re = ${Re}`, fx(jp[0], 2), fx(ca, 3), fx(cb, 3), 'Johnson and Patel (1999)');
  add(G1, `Wake length / diameter, Re = ${Re}`, fx(jp[1], 2), fx(F.wakeLength(a), 2), fx(F.wakeLength(b), 2), 'Johnson and Patel (1999)');
  add(G1, `Separation angle from the rear, Re = ${Re}`, fx(180 - F.sepAngleClift(Re), 1) + '°', fx(180 - F.separationAngle(a), 1) + '°', fx(180 - F.separationAngle(b), 1) + '°',
    Re === 100 ? 'Clift, Grace and Weber (1978); Johnson and Patel (1999): 53°' : 'Clift, Grace and Weber (1978)');
}

// ---- flow, mobile surface ----
const G2 = 'Flow past a spherical bubble with a clean (mobile) surface';
for (const Re of [0.1, 10, 50, 100]) {
  const a = solve(Re, 'free', 'normal'), b = solve(Re, 'free', 'fine');
  const d = Re < 1 ? 1 : 3;
  add(G2, `Drag coefficient, Re = ${Re}`, fx(F.cdClean(Re), d), fx(F.dragCoefficient(a).cd, d), fx(F.dragCoefficient(b).cd, d),
    Re < 1 ? 'Mei, Klausner and Lawrence (1994); Hadamard-Rybczynski limit 16/Re = 160' : 'Mei, Klausner and Lawrence (1994)');
}

// ---- stagnant cap: mixed surface condition ----
// No slip for theta below the cap angle (counted from the rear stagnation point), shear-free above it. A cap of 0°
// has to give the clean bubble and a cap of 180° the immobile surface, on the same grid, to the last digit.
{
  const G = 'Stagnant cap: no slip at the rear up to the cap angle, shear-free in front of it';
  const capSolve = (Re, deg, q) => {
    const key = `${Re}|cap${deg}|${q}`;
    if (!cache.has(key)) cache.set(key, F.solveFlow(Re, 'cap', Object.assign({ tol: 1e-9, maxIt: 100000, capDeg: deg }, F.gridFor(Re, 'cap', q, deg))));
    return cache.get(key);
  };
  const same = (a, b) => a.psi.every((v, k) => v === b.psi[k]) && a.zeta.every((v, k) => v === b.zeta[k]);
  let bad = false;
  for (const Re of [50, 100]) {
    for (const [deg, surf, name] of [[0, 'free', 'clean (mobile) surface'], [180, 'rigid', 'immobile surface']]) {
      const ref = (q) => solve(Re, surf, q), cap = (q) => capSolve(Re, deg, q);
      const show = (st) => surf === 'rigid' ? `${fx(F.dragCoefficient(st).cd, 4)}, ${fx(F.wakeLength(st), 3)}` : fx(F.dragCoefficient(st).cd, 4);
      add(G, `Cap angle ${deg}°, Re = ${Re}: drag coefficient${surf === 'rigid' ? ' and wake length / diameter' : ''} against the ${name}`,
        `${show(ref('normal'))}; fine grid: ${show(ref('fine'))}`, show(cap('normal')), show(cap('fine')), 'Limit of the stagnant cap model (Sadhal and Johnson 1983); identical fields on the same grid');
      for (const q of ['normal', 'fine']) if (!same(ref(q), cap(q)) || F.dragCoefficient(ref(q)).cd !== F.dragCoefficient(cap(q)).cd) bad = true;
    }
  }
  // a half-covered bubble lies between the two: drag on both grids, against the clean and the immobile values
  for (const Re of [50]) {
    const lo = F.dragCoefficient(solve(Re, 'free', 'fine')).cd, hi = F.dragCoefficient(solve(Re, 'rigid', 'fine')).cd;
    const a = F.dragCoefficient(capSolve(Re, 90, 'normal')).cd, b = F.dragCoefficient(capSolve(Re, 90, 'fine')).cd;
    add(G, `Cap angle 90°, Re = ${Re}: drag coefficient between the clean and the immobile surface`, `${fx(lo, 3)} to ${fx(hi, 3)}`, fx(a, 4), fx(b, 4),
      'Bounds from the two limits; Cuenot, Magnaudet and Spennato (1997)');
    if (!(a > lo && a < hi && b > lo && b < hi) || Math.abs(a / b - 1) > 0.02) bad = true;
  }
  if (bad) { console.error('stagnant cap checks failed'); process.exitCode = 1; }
}

// ---- collision, exact limits (analytic stream functions) ----
const G3 = 'Collision efficiency, exact limits';
{
  const rp = 0.05, r = 1 + rp;
  add(G3, `Stokes flow, interception, ${RATIO} = 0.05`, sci(r * r - 1.5 * r + 0.5 / r, 4), sci(F.collisionStream(F.ANALYTIC.stokesRigid, rp, 0).E, 4), '', 'Exact for Stokes flow; Gaudin (1957) for small particles');
  add(G3, `Potential flow, interception, ${RATIO} = 0.05`, fx(r * r - 1 / r, 5), fx(F.collisionStream(F.ANALYTIC.potential, rp, 0).E, 5), '', 'Exact for potential flow; Sutherland (1948) for small particles');
  const ws = 0.1;
  add(G3, 'Stokes flow, settling only (point particle, settling speed 0.1 U)', fx(ws / (1 + ws), 5), fx(F.collisionStream(F.ANALYTIC.stokesRigid, 1e-6, ws).E, 5), '', 'Exact: w<sub>s</sub> / (U + w<sub>s</sub>)');
}

// ---- generalised Sutherland equation (mobile surface, inertia) ----
{
  const G = 'Generalised Sutherland equation, mobile surface';
  const rp = 0.01;
  const a = F.ecGSE(rp, 1e-6);
  add(G, `Limit of a Stokes number K<sub>3</sub> → 0 (10${sup('−6')}), ${RATIO} = 0.01: E against Sutherland, 3 d<sub>p</sub>/d<sub>b</sub>`, fx(3 * rp, 5), fx(a.E, 5), '',
    'Dai et al. (1998): the angle of tangency goes to 90° and the GSE to Sutherland (1948)');
  // the same equation as printed by Sajjad and Otsuki (2022), eqs. 3 to 6, with sin^4 in the second term
  const K3 = 0.01, Esu = 3 * rp, beta = 4 * Esu / (9 * K3);
  const tt = Math.asin(Math.sqrt(2 * beta * (Math.sqrt(1 + beta * beta) - beta))), c = Math.cos(tt), sn = Math.sin(tt);
  const Eso = Esu * sn * sn * Math.exp((3 * K3 * (Math.log(3 / Esu) - 1.8) - 4 * (2 / 3 + c ** 3 / 3 - c) / sn ** 4) * c);
  const b = F.ecGSE(rp, K3);
  add(G, `Same, K<sub>3</sub> = 0.01: written with 2 E<sub>Su</sub> sin²θ<sub>t</sub> in the last term against the form printed by Sajjad and Otsuki (2022), and the angle of tangency`,
    `${fx(Eso, 6)}, ${fx(tt * 180 / Math.PI, 2)}°`, `${fx(b.E, 6)}, ${fx(b.thetaT * 180 / Math.PI, 2)}°`, '', 'The two forms are equal because sin²θ<sub>t</sub> = 2β cos θ<sub>t</sub>');
  // inertial trajectories in potential flow, Stokes drag only, Stokes number K3: Dukhin's model problem
  let bad = Math.abs(a.E / (3 * rp) - 1) > 1e-3 || Math.abs(b.E / Eso - 1) > 1e-12;
  for (const K of [0.001, 0.003, 0.01, 0.1]) {
    const g = F.ecGSE(rp, K), t = F.collisionInertial(F.potentialSampler, F.ANALYTIC.potential, { rp, ws: 0, St: K, beta: 0 }, { z0: -10 });
    const lim = K <= 0.01;
    add(G, `Potential flow, particle with Stokes drag only, ${RATIO} = 0.01, K<sub>3</sub> = ${K}: GSE against integrated paths` + (lim ? '' : ' (a large Stokes number, where the two part)'),
      fx(g.E, 5), fx(t.E, 5), '', `Dukhin's model problem, solved here by bisection on the paths; difference ${pct(t.E, g.E)}`);
    if (lim && Math.abs(t.E / g.E - 1) > 0.05) bad = true;
  }
  if (bad) { console.error('generalised Sutherland checks failed'); process.exitCode = 1; }
}

// ---- generalised Sutherland equation against the computed flow around a clean bubble ----
// Same particle as in Dukhin's model problem (Stokes drag only, no settling, no added mass, Stokes number K3),
// but in the Navier-Stokes flow at Re = 10, 50 and 100. The computed flow has a lower interception efficiency than
// potential flow, so the comparison is made on the loss by inertia: E with inertia divided by E without it, against
// E_GSE / E_Su. Potential flow is the limit at high Re, so the gap has to close as Re rises.
{
  const G = 'Generalised Sutherland equation against the computed flow, clean bubble';
  const rp = 0.01;
  let bad = false;
  for (const K of [0.003, 0.01]) {
    const g = F.ecGSE(rp, K).E / F.ecSutherland(rp);
    let prevGap = Infinity;
    for (const Re of [10, 50, 100]) {
      const ratio = (q) => {
        const st = solve(Re, 'free', q), ev = F.psiEvaluator(st), sample = F.flowSampler(st);
        return F.collisionInertial(sample, ev, { rp, ws: 0, St: K, beta: 0 }, { z0: -10 }).E / F.collisionStream(ev, rp, 0).E;
      };
      const a = ratio('normal'), b = ratio('fine');
      add(G, `Re = ${Re}, ${RATIO} = 0.01, K<sub>3</sub> = ${K}: E with inertia / E without, against E<sub>GSE</sub> / E<sub>Su</sub>`,
        fx(g, 4), fx(a, 4), fx(b, 4), Re === 100 ? 'Dai et al. (1998); potential flow is the limit at high Re, and the gap closes as Re rises' : 'Dai et al. (1998)');
      const gap = Math.abs(a - g);
      if (!(a < 1) || !(gap < prevGap) || Math.abs(a / b - 1) > 0.01) bad = true;
      prevGap = gap;
    }
  }
  if (bad) { console.error('generalised Sutherland against the computed flow failed'); process.exitCode = 1; }
}

// ---- collision, computed flows ----
const G4 = 'Collision efficiency, immobile surface, interception only';
for (const Re of [1, 10, 50, 100]) {
  const a = solve(Re, 'rigid', 'normal'), b = solve(Re, 'rigid', 'fine');
  const rp = 0.005;
  const ea = F.collisionStream(F.psiEvaluator(a), rp, 0).E / (rp * rp), eb = F.collisionStream(F.psiEvaluator(b), rp, 0).E / (rp * rp);
  const wp = 1.5 * (1 + (3 / 16) * Re / (1 + 0.249 * Math.pow(Re, 0.56)));
  const yl = 1.5 + 4 * Math.pow(Re, 0.72) / 15;
  add(G4, `E / (${RATIO})² for small particles, Re = ${Re}`, `${fx(wp, 2)} (Yoon and Luttrell: ${fx(yl, 2)})`, fx(ea, 2), fx(eb, 2), 'Weber and Paddock (1983)');
}

// ---- particle trajectories against the stream function ----
const G5 = 'Particle trajectories';
for (const surf of ['rigid', 'free']) {
  const out = [];
  for (const q of ['normal', 'fine']) {
    const st = solve(100, surf, q), ev = F.psiEvaluator(st), sample = F.flowSampler(st);
    const pp = { rp: 0.03, ws: 0.02, St: 1e-7, beta: 0 };
    out.push([F.collisionStream(ev, pp.rp, pp.ws).E, F.collisionInertial(sample, ev, pp).E]);
  }
  add(G5, `Without inertia (Stokes number 10${sup('−7')}), ${surf === 'rigid' ? 'immobile' : 'mobile'} surface, Re = 100, ${RATIO} = 0.03, w<sub>s</sub>/U = 0.02: E from integrated paths`,
    `${fx(out[0][0], 5)} (fine grid: ${fx(out[1][0], 5)})`, fx(out[0][1], 5), fx(out[1][1], 5),
    `Exact for the same flow, from the particle stream function; difference ${pct(out[0][1], out[0][0])}`);
}
{
  // 30 um quartz particle and a 1.0 mm bubble with frother, as on the page: both integrators
  const RHO_L = 998.2, MU = 1.002e-3, db = 1e-3;
  const U = F.terminalVelocity(db, RHO_L - 1.2, RHO_L, MU, F.cdRigid), Re = RHO_L * U * db / MU;
  const st = F.solveFlow(Re, 'rigid', Object.assign({ tol: 1e-9, maxIt: 100000 }, F.gridFor(Re, 'rigid', 'normal')));
  const ev = F.psiEvaluator(st), sample = F.flowSampler(st);
  const pp = F.particleParams({ db, U, rhoL: RHO_L, mu: MU }, { dp: 30e-6, rhop: 2650 });
  const a = F.collisionInertial(sample, ev, pp, { method: 'rk4' }), b = F.collisionInertial(sample, ev, pp, { method: 'exp' });
  add(G5, `With inertia: 30 µm quartz, 1.0 mm bubble with frother (Re = ${fx(Re, 1)}, Stokes number ${fx(pp.St, 3)}), exponential integrator against Runge-Kutta`,
    fx(a.E, 5), fx(b.E, 5), '', `Same flow; difference ${pct(b.E, a.E)}`);
}

// ---- solver progress shown in Figure 1 ----
{
  const G = 'Solver progress shown in Figure 1';
  // the page loop before progress was shown: blocks of 25 iterations, the same stops and restarts
  const plain = (Re, surf, g) => {
    let lam = 0.8, st = F.createState(Re, surf, Object.assign({ lam }, g));
    for (;;) {
      const rel = F.iterate(st, 25);
      if (st.diverged) { lam *= 0.5; st = F.createState(Re, surf, Object.assign({ lam }, g)); continue; }
      if (rel < 1e-8) { st.converged = true; return st; }
      if (st.iters > 80000) return st;
    }
  };
  const res = { diff: [], rebuilt: [], last: [], iters: [] };
  for (const q of ['normal', 'fine']) {
    const g = F.gridFor(100, 'rigid', q), a = plain(100, 'rigid', g);
    const steps = F.solveFlowSteps(100, 'rigid', g);
    let s, snap = null, cdAt = NaN, psiAt = NaN, hist = [];
    for (;;) {
      s = steps.next();
      if (s.done) break;
      const h = F.progressSnapshot(s.value.st, s.value.st.iters === 1000);
      hist.push(h);
      if (h.psi) { snap = h; cdAt = F.dragCoefficient(s.value.st).cd; psiAt = F.psiEvaluator(s.value.st)(1.5, 2.0); }
    }
    const b = s.value;
    let d = 0;
    for (let k = 0; k < a.psi.length; k++) d = Math.max(d, Math.abs(a.psi[k] - b.psi[k]), Math.abs(a.zeta[k] - b.zeta[k]));
    const rb = F.stateFromSnapshot(100, 'rigid', g, snap);
    res.diff.push(d);
    res.rebuilt.push(Math.abs(F.dragCoefficient(rb).cd - cdAt) + Math.abs(F.psiEvaluator(rb)(1.5, 2.0) - psiAt));
    res.last.push(hist[hist.length - 1].cd / F.dragCoefficient(b).cd);
    res.iters.push([b.iters, hist[hist.length - 1].iters, hist[hist.length - 1].change]);
  }
  add(G, 'Re = 100, immobile surface: the solve with progress reports against the same iterations without them, largest difference of the stream function and vorticity', '0 (identical)',
    String(res.diff[0]), String(res.diff[1]), 'The progress reports only read the solver state');
  add(G, 'Same: drag coefficient and stream function at r = 1.5 a, θ = 2 of the field sent at iteration 1000 and rebuilt on the page, minus those of the solver at iteration 1000 (sum of the differences)', '0',
    String(res.rebuilt[0]), String(res.rebuilt[1]), 'The page draws the streamlines from the same numbers as the solver holds');
  add(G, 'Same: drag coefficient at the last progress report divided by the converged value', '1',
    `${fx(res.last[0], 6)} (iteration ${res.iters[0][1]} of ${res.iters[0][0]})`, `${fx(res.last[1], 6)} (iteration ${res.iters[1][1]} of ${res.iters[1][0]})`, 'The curve in Figure 1 ends at the converged drag');
  if (res.diff.some((v) => v !== 0) || res.rebuilt.some((v) => v !== 0) || res.last.some((v) => Math.abs(v - 1) > 1e-5)) { console.error('solver progress checks failed'); process.exitCode = 1; }
}

// ---- PIV ----
{
  const w = 256, h = 256, rand = P.mulberry32(7), dx = 2.3, dy = -1.7;
  const nP = Math.round(0.03 * (w + 40) * (h + 40)), A = [], B = [];
  for (let k = 0; k < nP; k++) {
    const x = -20 + rand() * (w + 40), y = -20 + rand() * (h + 40), I0 = 60 + 140 * rand();
    A.push([x - dx / 2, y - dy / 2, I0]); B.push([x + dx / 2, y + dy / 2, I0]);
  }
  const ia = P.finishImage(P.renderImage(w, h, A, 3), w, h, rand), ib = P.finishImage(P.renderImage(w, h, B, 3), w, h, rand);
  const r = P.evaluate(ia, ib, w, h, {});
  let s = 0, n = 0;
  for (let k = 0; k < r.nx * r.ny; k++) { if (!r.valid[k]) continue; s += (r.U[k] - dx) ** 2 + (r.V[k] - dy) ** 2; n++; }
  add('Synthetic PIV', 'Uniform shift of 2.3 and −1.7 pixels, 32 px windows: random error of one displacement component', 'about 0.05 px or less', fx(Math.sqrt(s / n / 2), 3) + ' px', '', 'Typical for 32 px windows: Raffel et al. (2018)');
}

// ---- bubble swarm and turbulence ----
{
  const G = 'Bubble swarm and synthetic turbulence';
  const rand = S.swRandom(11);
  // a spherical bubble of radius 1 mm moving with (0.05, 0.3, -0.02) m/s
  const b = { x: 0, y: 0, z: 0, vx: 0.05, vy: 0.3, vz: -0.02, a: 1, c: 1, alpha: 0 };
  let eBC = 0, eDiv = 0, gMax = 0;
  const h = 1e-5;
  for (let i = 0; i < 400; i++) {
    const zz = 2 * rand() - 1, ph = 2 * Math.PI * rand(), sq = Math.sqrt(1 - zz * zz), n = [sq * Math.cos(ph), sq * Math.sin(ph), zz];
    const r = 1 + 1e-9, u = S.bubbleFlow([b], r * n[0], r * n[1], r * n[2]);
    const un = u[0] * n[0] + u[1] * n[1] + u[2] * n[2], Un = b.vx * n[0] + b.vy * n[1] + b.vz * n[2];
    eBC = Math.max(eBC, Math.abs(un - Un) / Math.hypot(b.vx, b.vy, b.vz));
    const R = 1.2 + 3 * rand(), x = R * n[0], y = R * n[1], z = R * n[2], f = (p, q, w) => S.bubbleFlow([b], p, q, w);
    const dudx = (f(x + h, y, z)[0] - f(x - h, y, z)[0]) / (2 * h);
    const div = dudx + (f(x, y + h, z)[1] - f(x, y - h, z)[1]) / (2 * h) + (f(x, y, z + h)[2] - f(x, y, z - h)[2]) / (2 * h);
    eDiv = Math.max(eDiv, Math.abs(div)); gMax = Math.max(gMax, Math.abs(dudx));
  }
  add(G, 'Flow around one bubble: velocity normal to the surface minus the bubble velocity normal to it, largest of 400 points, relative to the bubble speed', '0', sci(eBC + 1e-16, 1), '', 'Kinematic condition at the surface, exact for the dipole field (Batchelor 1967)');
  add(G, 'Flow around one bubble: divergence, largest of 400 points, relative to the largest velocity gradient', '0 (round-off)', sci(eDiv / gMax, 1), '', 'Incompressible liquid');
  // turbulence at 1 W/kg, L = 20 mm, eddies down to 2 mm
  const T = S.makeTurbulence({ eps: 1, L: 0.02, kmax: 1 / 0.2e-3, modes: 200, seed: 5 });
  let e = 0, dMax = 0, gM = 0;
  const N = 40000, hh = 1e-7;
  for (let i = 0; i < N; i++) { const u = S.turbulentFlow(T, rand() * 0.4, rand() * 0.4, rand() * 0.4); e += 0.5 * (u[0] ** 2 + u[1] ** 2 + u[2] ** 2); }
  for (let i = 0; i < 100; i++) {
    const x = rand() * 0.02, y = rand() * 0.02, z = rand() * 0.02, f = (p, q, w) => S.turbulentFlow(T, p, q, w);
    const dudx = (f(x + hh, y, z)[0] - f(x - hh, y, z)[0]) / (2 * hh);
    const div = dudx + (f(x, y + hh, z)[1] - f(x, y - hh, z)[1]) / (2 * hh) + (f(x, y, z + hh)[2] - f(x, y, z - hh)[2]) / (2 * hh);
    dMax = Math.max(dMax, Math.abs(div)); gM = Math.max(gM, Math.abs(dudx));
  }
  add(G, 'Synthetic turbulence, 1 W/kg, L = 20 mm, 200 modes: mean kinetic energy over 40 000 points divided by the sum of E(k) dk over the modes', '1 (sampling error about 1 %)', fx(e / N / T.energy, 4), '', 'Kinematic simulation, Fung et al. (1992)');
  add(G, 'Same: sum of E(k) dk over the modes divided by the integral of the Kolmogorov spectrum over the same wavenumbers', '1', fx(T.energy / T.exact, 6), '', 'Band sum against the exact integral');
  add(G, 'Same: divergence, largest of 100 points, relative to the largest velocity gradient', '0 (round-off)', sci(dMax / gM, 1), '', 'Each mode is perpendicular to its wave vector');
  // rise speed: small bubble against Schiller-Naumann, large bubble against the shape branch in closed form
  const d1 = 0.1e-3, u1 = S.riseVelocity(d1, 'full'), u2 = F.terminalVelocity(d1, S.SW.rhoL - S.SW.rhoG, S.SW.rhoL, S.SW.mu, F.cdRigid);
  add(G, 'Rise speed of a 0.1 mm bubble, fully contaminated (Tomiyama et al. 1998) divided by Schiller and Naumann (1933)', '1', fx(u1 / u2, 6), '', 'Tomiyama et al. reduce to Schiller and Naumann at low Re and Eo');
  const d2 = 10e-3, Eo = S.eotvos(d2), cd = 8 / 3 * Eo / (Eo + 4), u3 = Math.sqrt(4 * (S.SW.rhoL - S.SW.rhoG) * S.SW.g * d2 / (3 * cd * S.SW.rhoL));
  add(G, 'Rise speed of a 10 mm bubble (m/s), slightly contaminated', `${fx(u3, 4)} (C<sub>D</sub> = 8 Eo / (3 (Eo + 4)), Eo = ${fx(Eo, 2)})`, fx(S.riseVelocity(d2, 'slight'), 4), '', 'Shape branch of Tomiyama et al. (1998), closed form');
  // lower surface tension: a 2.3 mm bubble at 29.7 mN/m, fully contaminated, lies on the shape branch
  const sg = 0.0297, d3 = 2.3e-3, Eo3 = S.eotvos(d3, sg), cd3 = 8 / 3 * Eo3 / (Eo3 + 4), u4 = Math.sqrt(4 * (S.SW.rhoL - S.SW.rhoG) * S.SW.g * d3 / (3 * cd3 * S.SW.rhoL));
  const u5 = S.riseVelocity(d3, 'full', S.SW.mu, sg);
  add(G, 'Rise speed of a 2.3 mm bubble at a surface tension of 29.7 mN/m, fully contaminated (m/s)', `${fx(u4, 4)} (shape branch, Eo = ${fx(Eo3, 2)})`, fx(u5, 4), '', 'Tomiyama et al. (1998), closed form');
  // tracks file reader and the time-step estimate, on a chain made and moved by the program
  const ch = S.makeSwarm({ n: 4, d: 2.5e-3, sys: 'full', chain: true, spacing: 10, box: [30, 40, 10] });
  let csv = 'LfdNr,TimeStep,ID,X,Y,Z,VX,VY,VZ,a,c,alpha\n', row = 0;
  for (let k = 1; k <= 60; k++) for (const q of S.advanceSwarm(ch.bubbles, (k - 1) * 0.5e-3, 1e6)) csv += [++row, k, q.id, q.x, q.y, q.z, q.vx, q.vy, q.vz, q.a, q.c, q.alpha].join(',') + '\n';
  const tr = S.tracksById(S.parseTracks(csv)), dtEst = S.trackTimeStep(tr), st = S.trackStats(tr.get(1));
  add(G, 'Tracks made by the program, 0.5 ms per time step: time step estimated from distance moved and velocity (ms)', '0.5', fx(dtEst * 1e3, 6), '', 'Exact for bubbles moving at constant speed');
  add(G, 'Same tracks: mean rise speed and diameter of one track', `${fx(ch.U, 4)} m/s, 2.500 mm`, `${fx(st.U, 4)} m/s, ${fx(st.d * 1e3, 3)} mm`, '', 'Values used to make the tracks');
  if (Math.abs(u5 / u4 - 1) > 1e-6 || Math.abs(dtEst / 0.5e-3 - 1) > 1e-7 || Math.abs(st.U / ch.U - 1) > 1e-9) { console.error('swarm track checks failed'); process.exitCode = 1; }
  if (eBC > 1e-6 || eDiv / gMax > 1e-4 || Math.abs(e / N / T.energy - 1) > 0.03 || dMax / gM > 1e-4 || Math.abs(u1 / u2 - 1) > 1e-6) { console.error('swarm checks failed'); process.exitCode = 1; }
}

// ---- live flow simulation (lattice Boltzmann) ----
{
  const G = 'Live flow simulation (lattice Boltzmann)';
  // decaying Taylor-Green vortex, periodic 64 x 64: amplitude after 500 steps against exp(-2 nu k^2 t)
  const n = 64, nu = 0.02, U0 = 0.02, k = 2 * Math.PI / n, T = 500;
  const tg = LB.lbCreate(n, n, { nu, periodicX: true, u0: (x, y) => [-U0 * Math.cos(k * x) * Math.sin(k * y), U0 * Math.sin(k * x) * Math.cos(k * y)] });
  for (let i = 0; i < T; i++) LB.lbStep(tg);
  let num = 0, den = 0;
  for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) { const e = -U0 * Math.cos(k * x) * Math.sin(k * y); num += tg.ux[y * n + x] * e; den += e * e; }
  const tgr = num / den / Math.exp(-2 * nu * k * k * T);
  add(G, 'Decaying Taylor-Green vortex, 64 × 64 cells, 500 steps: amplitude divided by exp(−2 ν k² t)', '1', fx(tgr, 4), '', 'Exact solution of the Navier-Stokes equations (Taylor and Green 1937)');
  // DFG benchmark 2D-2 (Schaefer and Turek 1996): cylinder in a channel at Re = 100, D = 20 cells
  const D = 20, ny = 84, Lx = 440, Um = 0.05, nuc = Um * D / 100;
  const cy = LB.lbCreate(Lx, ny, { nu: nuc, walls: true, ramp: 3000, uIn: (y) => { const yy = y - 0.5, h = 82; return yy < 0 || yy > h ? 0 : 1.5 * Um * 4 * yy * (h - yy) / (h * h); } });
  LB.lbAddEllipse(cy, 40.5, 40.5, D / 2, D / 2);
  const sig = [], pk = 41 * Lx + 100;
  for (let i = 0; i < 50000; i++) { LB.lbStep(cy); if (i >= 20000) sig.push(cy.uy[pk]); }
  const sm = sig.map((_, i) => { let a = 0, c = 0; for (let j = Math.max(0, i - 50); j <= Math.min(sig.length - 1, i + 50); j++) { a += sig[j]; c++; } return a / c; });
  const m = sm.reduce((a, b) => a + b) / sm.length, amp = Math.max(...sm.map((q) => Math.abs(q - m)));
  const cr = []; let arm = false;
  for (let i = 1; i < sm.length; i++) { const a = sm[i] - m; if (a < -0.3 * amp) arm = true; if (arm && sm[i - 1] - m < 0 && a >= 0) { cr.push(i - 1 + (m - sm[i - 1]) / (sm[i] - sm[i - 1])); arm = false; } }
  const Tp = (cr[cr.length - 1] - cr[0]) / (cr.length - 1), St = D / (Tp * Um);
  add(G, 'Cylinder in a channel at Re = 100 (benchmark 2D-2), 20 cells per diameter: Strouhal number of the shedding', '0.295 to 0.305', fx(St, 4), '', 'Schäfer and Turek (1996)');
  // particle released at rest in a uniform stream: velocity after 3 response times
  const uni = LB.lbCreate(40, 20, { nu: 0.05, periodicX: true, u0: () => [0.03, 0] });
  const pt = { x: 10, y: 10, vx: 0, vy: 0 }, tp = 20;
  for (let i = 0; i < 60; i++) { LB.lbStep(uni); LB.lbMoveParticle(uni, pt, 0, tp); }
  add(G, 'Particle released at rest in a uniform stream: velocity after 3 response times divided by 1 − e<sup>−3</sup>', '1', fx(pt.vx / (0.03 * (1 - Math.exp(-3))), 6), '', 'Exact for Stokes drag');
  if (Math.abs(tgr - 1) > 0.01 || !(St > 0.285 && St < 0.315) || Math.abs(pt.vx / (0.03 * (1 - Math.exp(-3))) - 1) > 1e-6) { console.error('lattice Boltzmann checks failed'); process.exitCode = 1; }
}

fs.writeFileSync('checks.json', JSON.stringify(rows, null, 1));
console.log('written', rows.length, 'rows');
