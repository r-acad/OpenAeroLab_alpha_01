// Curve mathematics of the NURBS section designer, for live editing in the page. The same model as the server's
// geometry/nurbs_airfoil.jl: one clamped B-spline (a NURBS curve whose weights are all 1) of degree p with knots on [0, 1],
// running from the lower trailing edge round the nose to the upper trailing edge. Algorithms A2.1 and A2.3 of Piegl and Tiller,
// "The NURBS Book". The server remains the reference: it fits sections, applies a design to the solvers and writes the CAD files.
// A definition is {degree, knots, control_points: [[x, y], ...]}.
(function (root, factory) {
  const api = factory();
  if (typeof module === "object" && module.exports) module.exports = api; else root.NurbsMath = api;
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";
  // Knot span k (0-based) with U[k] <= u < U[k+1], p <= k <= n-1 (n control points).
  function findSpan(U, p, n, u) {
    if (u >= U[n]) return n - 1;
    if (u <= U[p]) return p;
    let lo = p, hi = n;
    while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (u < U[mid]) hi = mid; else lo = mid; }
    return lo;
  }
  // Values and derivatives up to order nd of the p + 1 basis functions that do not vanish at u: D[d][r] is the d-th
  // derivative of N_{k-p+r}.
  function basisDers(U, p, n, u, nd) {
    const k = findSpan(U, p, n, u);
    const ndu = []; for (let i = 0; i <= p; i++) ndu.push(new Float64Array(p + 1));
    const left = new Float64Array(p + 1), right = new Float64Array(p + 1);
    ndu[0][0] = 1;
    for (let j = 1; j <= p; j++) {
      left[j] = u - U[k + 1 - j]; right[j] = U[k + j] - u; let saved = 0;
      for (let r = 0; r < j; r++) {
        ndu[j][r] = right[r + 1] + left[j - r];
        const temp = ndu[r][j - 1] / ndu[j][r];
        ndu[r][j] = saved + right[r + 1] * temp; saved = left[j - r] * temp;
      }
      ndu[j][j] = saved;
    }
    const D = []; for (let d = 0; d <= nd; d++) D.push(new Float64Array(p + 1));
    for (let j = 0; j <= p; j++) D[0][j] = ndu[j][p];
    const a = [new Float64Array(p + 1), new Float64Array(p + 1)];
    for (let r = 0; r <= p; r++) {
      let s1 = 0, s2 = 1; a[0][0] = 1;
      for (let kk = 1; kk <= nd; kk++) {
        let d = 0; const rk = r - kk, pk = p - kk;
        if (r >= kk) { a[s2][0] = a[s1][0] / ndu[pk + 1][rk]; d = a[s2][0] * ndu[rk][pk]; }
        const j1 = rk >= -1 ? 1 : -rk, j2 = (r - 1 <= pk) ? kk - 1 : p - r;
        for (let j = j1; j <= j2; j++) { a[s2][j] = (a[s1][j] - a[s1][j - 1]) / ndu[pk + 1][rk + j]; d += a[s2][j] * ndu[rk + j][pk]; }
        if (r <= pk) { a[s2][kk] = -a[s1][kk - 1] / ndu[pk + 1][r]; d += a[s2][kk] * ndu[r][pk]; }
        D[kk][r] = d; const t = s1; s1 = s2; s2 = t;
      }
    }
    let f = p;
    for (let kk = 1; kk <= nd; kk++) { for (let j = 0; j <= p; j++) D[kk][j] *= f; f *= (p - kk); }
    return { k, D };
  }
  // Point and derivatives up to order nd at u: [[x, y], [x', y'], ...].
  function curveDers(def, u, nd) {
    const p = def.degree, P = def.control_points, { k, D } = basisDers(def.knots, p, P.length, u, Math.min(nd, p));
    const out = [];
    for (let d = 0; d <= nd; d++) {
      let x = 0, y = 0;
      if (d <= p) for (let r = 0; r <= p; r++) { const q = P[k - p + r]; x += D[d][r] * q[0]; y += D[d][r] * q[1]; }
      out.push([x, y]);
    }
    return out;
  }
  // Curvature at u, positive where the outline is convex.
  function kappa(def, u) {
    const C = curveDers(def, u, 2), v = Math.pow(C[1][0] * C[1][0] + C[1][1] * C[1][1], 1.5);
    return v > 0 ? -(C[1][0] * C[2][1] - C[1][1] * C[2][0]) / v : 0;
  }
  // m + 1 samples uniform in the parameter: u, x, y, the outward unit normal, curvature and arc length from the lower trailing edge.
  function sample(def, m) {
    const u = new Float64Array(m + 1), x = new Float64Array(m + 1), y = new Float64Array(m + 1), nx = new Float64Array(m + 1),
      ny = new Float64Array(m + 1), kap = new Float64Array(m + 1), s = new Float64Array(m + 1);
    for (let i = 0; i <= m; i++) {
      const t = i / m, C = curveDers(def, t, 2), h = Math.hypot(C[1][0], C[1][1]);
      u[i] = t; x[i] = C[0][0]; y[i] = C[0][1];
      nx[i] = h > 0 ? -C[1][1] / h : 0; ny[i] = h > 0 ? C[1][0] / h : 0;       // left of the direction of travel: outward
      kap[i] = h > 0 ? -(C[1][0] * C[2][1] - C[1][1] * C[2][0]) / (h * h * h) : 0;
      s[i] = i ? s[i - 1] + Math.hypot(x[i] - x[i - 1], y[i] - y[i - 1]) : 0;
    }
    return { u, x, y, nx, ny, kappa: kap, s };
  }
  // The leading edge: the parameter, x and y of the smallest x.
  function leadingEdge(def) {
    const m = 2000; let best = 0, xb = Infinity;
    for (let i = 0; i <= m; i++) { const x = curveDers(def, i / m, 0)[0][0]; if (x < xb) { xb = x; best = i; } }
    let u = best / m; const lo = Math.max(0, (best - 1) / m), hi = Math.min(1, (best + 1) / m);
    if (def.degree >= 2) for (let it = 0; it < 40; it++) {
      const C = curveDers(def, u, 2); if (!(C[2][0] > 0)) break;
      const un = Math.min(hi, Math.max(lo, u - C[1][0] / C[2][0])); if (Math.abs(un - u) < 1e-15) { u = un; break; } u = un;
    }
    const C = curveDers(def, u, 0); return { u, x: C[0][0], y: C[0][1] };
  }
  // Greville abscissae of the control points (where each one acts on the curve).
  function greville(def) {
    const p = def.degree, U = def.knots, n = def.control_points.length, g = new Array(n);
    for (let j = 0; j < n; j++) { let t = 0; for (let i = 1; i <= p; i++) t += U[j + i]; g[j] = t / p; }
    return g;
  }
  const interiorKnots = def => def.knots.slice(def.degree + 1, def.knots.length - def.degree - 1);
  // Clamped knots of degree p with the given interior knots (sorted, inside (0, 1)).
  function clampedKnots(p, interior) {
    const U = []; for (let i = 0; i <= p; i++) U.push(0);
    for (const v of interior) U.push(v);
    for (let i = 0; i <= p; i++) U.push(1);
    return U;
  }
  // Solve the symmetric positive definite system A X = B (A n x n as an array of rows; B with two columns) by Cholesky.
  function solveSpd(A, B) {
    const n = A.length, L = A.map(r => Float64Array.from(r));
    for (let j = 0; j < n; j++) {
      let d = L[j][j]; for (let k = 0; k < j; k++) d -= L[j][k] * L[j][k];
      if (!(d > 1e-14 * Math.abs(A[j][j]) && Number.isFinite(d))) throw new Error("The knots are too close together for this many control points.");
      L[j][j] = Math.sqrt(d);
      for (let i = j + 1; i < n; i++) { let v = L[i][j]; for (let k = 0; k < j; k++) v -= L[i][k] * L[j][k]; L[i][j] = v / L[j][j]; }
    }
    return B.map(col => {
      const z = Float64Array.from(col);
      for (let i = 0; i < n; i++) { for (let k = 0; k < i; k++) z[i] -= L[i][k] * z[k]; z[i] /= L[i][i]; }
      for (let i = n - 1; i >= 0; i--) { for (let k = i + 1; k < n; k++) z[i] -= L[k][i] * z[k]; z[i] /= L[i][i]; }
      return z;
    });
  }
  // The curve of degree p2 with knots U2 nearest to `def` in the least-squares sense at the same parameters, its two ends kept.
  // Samples cover every span of both knot vectors, so a curve that the new knots can represent (a knot inserted, nothing else
  // changed) is reproduced to rounding. Returns {definition, deviation} (deviation: the largest distance at the samples).
  function project(def, p2, U2) {
    const n2 = U2.length - p2 - 1; if (n2 < p2 + 1) throw new Error("Too few control points for this order.");
    const breaks = Array.from(new Set([...def.knots, ...U2])).sort((a, b) => a - b), per = 2 * (Math.max(def.degree, p2) + 1), ts = [];
    for (let i = 0; i + 1 < breaks.length; i++) { const a = breaks[i], b = breaks[i + 1]; if (b > a) for (let q = 0; q < per; q++) ts.push(a + (q + 0.5) / per * (b - a)); }
    const P0 = def.control_points[0].slice(), P1 = def.control_points[def.control_points.length - 1].slice(), ni = n2 - 2;
    const A = []; for (let i = 0; i < ni; i++) A.push(new Float64Array(ni));
    const bx = new Float64Array(ni), by = new Float64Array(ni), rows = [];
    for (const t of ts) {
      const { k, D } = basisDers(U2, p2, n2, t, 0), Q = curveDers(def, t, 0)[0]; let rx = Q[0], ry = Q[1];
      const idx = [], val = [];
      for (let r = 0; r <= p2; r++) {
        const j = k - p2 + r, v = D[0][r];
        if (j === 0) { rx -= v * P0[0]; ry -= v * P0[1]; } else if (j === n2 - 1) { rx -= v * P1[0]; ry -= v * P1[1]; } else { idx.push(j - 1); val.push(v); }
      }
      for (let a = 0; a < idx.length; a++) { bx[idx[a]] += val[a] * rx; by[idx[a]] += val[a] * ry; for (let b = 0; b < idx.length; b++) A[idx[a]][idx[b]] += val[a] * val[b]; }
      rows.push([t, Q]);
    }
    const P = [P0];
    if (ni > 0) { const [sx, sy] = solveSpd(A, [bx, by]); for (let i = 0; i < ni; i++) P.push([sx[i], sy[i]]); }
    P.push(P1);
    const out = { ...def, degree: p2, knots: U2.slice(), control_points: P }; let dev = 0;
    for (const [t, Q] of rows) { const C = curveDers(out, t, 0)[0]; dev = Math.max(dev, Math.hypot(C[0] - Q[0], C[1] - Q[1])); }
    if (!P.every(q => Number.isFinite(q[0]) && Number.isFinite(q[1]))) throw new Error("The refit failed for these knots.");
    return { definition: out, deviation: dev };
  }
  // The parameter in [lo, hi] of the curve point nearest to (x, y).
  function nearestParam(def, x, y, lo = 0, hi = 1) {
    const m = 400; let best = lo, db = Infinity;
    for (let i = 0; i <= m; i++) { const t = lo + (hi - lo) * i / m, C = curveDers(def, t, 0)[0], d = (C[0] - x) ** 2 + (C[1] - y) ** 2; if (d < db) { db = d; best = t; } }
    let u = best;
    for (let it = 0; it < 20; it++) {
      const C = curveDers(def, u, 2), dx = C[0][0] - x, dy = C[0][1] - y, f = dx * C[1][0] + dy * C[1][1];
      const fp = C[1][0] ** 2 + C[1][1] ** 2 + dx * C[2][0] + dy * C[2][1]; if (!(fp > 0)) break;
      const un = Math.min(hi, Math.max(lo, u - f / fp)); if (Math.abs(un - u) < 1e-14) { u = un; break; } u = un;
    }
    return u;
  }
  const teGap = def => { const P = def.control_points, a = P[0], b = P[P.length - 1]; return Math.hypot(b[0] - a[0], b[1] - a[1]); };
  return { findSpan, basisDers, curveDers, kappa, sample, leadingEdge, greville, interiorKnots, clampedKnots, project, nearestParam, teGap };
});
