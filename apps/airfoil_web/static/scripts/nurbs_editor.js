"use strict";
// NURBS section designer of Airfoil Lab: the setup panel (source "NURBS designer") and the Designer tab.
// The section is one clamped B-spline (a NURBS curve with unit weights) from the lower trailing edge round the nose to the upper
// trailing edge: the model of the adjoint optimiser. The page edits the definition live (nurbs_math.js: control points dragged,
// knots dragged, added and removed, the order changed) and draws the shape, its curvature comb and its curvature chart on every
// change. The server stays the reference (src/api/nurbs.jl): it fits a section, places knots by the optimiser's rule, closes or
// opens the trailing edge, turns the design into the outline the solvers use and writes the STEP, IGES and definition files.
// A designed section reaches the solvers as an embedded coordinate source (kind "dat") that carries its definition under "nurbs".
window.AirfoilNurbsDesigner = (() => {
  const M = window.NurbsMath, $ = id => document.getElementById(id);
  const SCHEMA = "org.ludwig.airfoil-nurbs", MAX_POINTS = 80, HIT = 9, SAMPLES = 800, LOG_REFERENCE = 0.1, LOG_SCALE = 0.03;
  const D = { def: null, start: null, reference: null, undo: [], redo: [], point: -1, knot: -1, samples: null, le: null, chord: 1,
    knots: [], view: null, drag: null, probe: -1, timer: 0, generation: 0, pending: false, failure: "", report: null, active: false,
    frame: 0, stale: false, previous: null, chart: null };

  // ---- the definition ------------------------------------------------------------------------------------------------
  const clone = d => ({ name: d.name, degree: d.degree, knots: d.knots.slice(), control_points: d.control_points.map(q => [q[0], q[1]]) });
  const record = d => ({ schema: SCHEMA, version: 1, name: d.name, degree: d.degree, order: d.degree + 1, knots: d.knots,
    control_points: d.control_points, weights: d.control_points.map(() => 1) });
  function fromRecord(r) {
    const d = { name: String(r?.name || "section"), degree: Number(r?.degree), knots: Array.from(r?.knots || [], Number),
      control_points: Array.from(r?.control_points || [], q => [Number(q[0]), Number(q[1])]) };
    if (!Number.isInteger(d.degree) || d.degree < 2 || d.control_points.length < d.degree + 1 ||
        d.knots.length !== d.control_points.length + d.degree + 1 || ![...d.knots, ...d.control_points.flat()].every(Number.isFinite))
      throw new Error("This is not a NURBS section definition.");
    return d;
  }
  const safeName = text => (String(text).trim().replace(/\.(dat|json|stp|step|igs|iges)$/i, "").replace(/[^A-Za-z0-9_.+-]/g, "_") || "section").slice(0, 100);
  async function post(action, value) {
    let response;
    try { response = await fetch("/api/airfoil/nurbs/" + action, { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(value), cache: "no-store" }); }
    catch { throw new Error("Cannot reach the Julia service. Keep the launcher window open."); }
    let data;
    try { data = await response.json(); } catch { throw new Error("The NURBS designer needs the updated Julia service. Restart Airfoil Lab."); }
    if (!response.ok || data.ok === false) throw new Error(data.error || `HTTP ${response.status}`);
    return data;
  }
  function status(message, warn = false) { const node = $("nurbs-status"); node.textContent = message; node.classList.toggle("nurbs-warning", warn); }
  const fmt = (v, n = 5) => Number.isFinite(v) ? Number(v).toFixed(n) : "n/a";

  // ---- derived data, redrawn on every change ---------------------------------------------------------------------------
  function resample() {
    const d = D.def, S = M.sample(d, SAMPLES); D.samples = S; D.le = M.leadingEdge(d);
    let xmax = -Infinity, kmax = 0;
    for (let i = 0; i <= SAMPLES; i++) { if (S.x[i] > xmax) xmax = S.x[i]; kmax = Math.max(kmax, Math.abs(S.kappa[i])); }
    D.chord = Math.max(1e-6, xmax - D.le.x); D.kmax = kmax * D.chord;                 // the largest |curvature x chord|
    D.knots = M.interiorKnots(d).map(u => { const C = M.curveDers(d, u, 1), h = Math.hypot(C[1][0], C[1][1]) || 1;
      return { u, x: C[0][0], y: C[0][1], nx: -C[1][1] / h, ny: C[1][0] / h, s: arcAt(u) }; });
    D.stale = false;
  }
  // Arc length (from the lower trailing edge) at the parameter u, and the parameter at an arc length, by the samples.
  function arcAt(u) { const S = D.samples, t = Math.min(SAMPLES, Math.max(0, u * SAMPLES)), i = Math.min(SAMPLES - 1, Math.floor(t)); return S.s[i] + (t - i) * (S.s[i + 1] - S.s[i]); }
  function paramAtArc(s) {
    const S = D.samples; let lo = 0, hi = SAMPLES;
    if (s <= 0) return 0; if (s >= S.s[SAMPLES]) return 1;
    while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (S.s[mid] <= s) lo = mid; else hi = mid; }
    return (lo + (S.s[hi] > S.s[lo] ? (s - S.s[lo]) / (S.s[hi] - S.s[lo]) : 0)) / SAMPLES;
  }
  function summary() {
    const d = D.def; if (!d) return;
    const n = d.control_points.length, gap = M.teGap(d) / D.chord, r = D.report;
    let text = `Order ${d.degree + 1} (degree ${d.degree}) · ${n} control points · ${n - d.degree - 1} interior knots · trailing edge ${gap > 1e-9 ? "open " + fmt(gap) + " c" : "closed"}`;
    if (D.pending) text += " · applying…";
    else if (r) text += ` · thickness ${(100 * r.max_thickness).toFixed(2)} % at x/c ${fmt(r.max_thickness_x, 3)} · nose radius ${r.nose_radius == null ? "n/a" : (100 * r.nose_radius).toFixed(3) + " %"}` +
      ` · smallest radius ${r.min_radius == null ? "n/a" : (100 * r.min_radius).toFixed(3) + " %"} · area ${fmt(r.area, 5)} c²`;
    $("nurbs-summary").textContent = text;
  }
  function syncInputs(force = false) {
    const d = D.def; if (!d) return;
    const n = d.control_points.length, gap = M.teGap(d) / D.chord, open = gap > 1e-9, set = (id, value) => { const node = $(id); if (force || document.activeElement !== node) node.value = value; };
    $("nurbs-order").value = String(d.degree + 1); set("nurbs-ncp", n); set("nurbs-nknots", n - d.degree - 1);
    $("nurbs-te-open").checked = open; $("nurbs-te-thickness").disabled = !open; if (open) set("nurbs-te-thickness", Number(gap.toPrecision(6)));
    set("nurbs-name", d.name);
    const q = d.control_points[D.point], ends = D.point === 0 || D.point === n - 1;
    for (const [id, c] of [["nurbs-point-x", 0], ["nurbs-point-y", 1]]) { const node = $(id); node.disabled = !q || (ends && c === 0); if (!q) node.value = ""; else set(id, Number(q[c].toFixed(6))); }
    $("nurbs-undo").disabled = !D.undo.length; $("nurbs-redo").disabled = !D.redo.length; $("nurbs-reset").disabled = !D.start;
    summary();
  }
  function invalidate(resampleToo = false) {
    if (resampleToo) D.stale = true;
    if (D.frame) return;
    D.frame = requestAnimationFrame(() => { D.frame = 0; render(); });
  }
  function render() { if (!D.def) return; if (D.stale || !D.samples) { resample(); syncInputs(); } drawShape(); drawChart(); }
  function pushUndo(def = D.def) { if (!def) return; D.undo.push(clone(def)); if (D.undo.length > 200) D.undo.shift(); D.redo.length = 0; }
  // The definition changed: redraw now or on the next frame, and send the design to the solvers after a short pause.
  function changed(message, now = false) {
    D.stale = true; if (now) render(); else invalidate();
    scheduleApply(); if (message) status(message);
  }

  // ---- the design as the section the solvers use ---------------------------------------------------------------------------
  function scheduleApply(delay = 300) {
    D.pending = true; D.failure = ""; clearTimeout(D.timer); const generation = ++D.generation;
    D.timer = setTimeout(() => apply(generation), delay);
  }
  async function apply(generation, quiet = false) {
    if (!D.def) return;
    try {
      const data = await post("apply", { nurbs: record(D.def) });
      if (generation !== D.generation) return;
      D.pending = false; D.report = data.report; summary();
      if (quiet || !D.active) return;
      state.embeddedAirfoil = data.airfoil; status(data.message);
      updateSetup(); invalidatePreviewMesh(); scheduleGeometryPreview(); window.AirfoilStudies?.markDirty();
    } catch (error) {
      if (generation !== D.generation) return;
      D.pending = false; D.failure = error.message; D.report = null; summary(); status(error.message, true);
      if (!quiet && D.active) { state.embeddedAirfoil = null; updateSetup(); }
    }
  }
  // The id of the applied design ("" while a change is on its way to the server or the server refused the shape).
  const appliedId = () => D.active && !D.pending && state.embeddedAirfoil?.nurbs ? state.embeddedAirfoil.id : "";
  const reason = () => !D.def ? "Fit or open a start shape in the NURBS designer first." :
    D.pending ? "The design is still being applied. Try again in a moment." : D.failure || "The NURBS design is not applied yet.";

  // ---- start shapes and whole-curve operations (server) --------------------------------------------------------------------------
  function fitSettings() {
    const degree = Number($("nurbs-order").value) - 1, count = Math.round(Number($("nurbs-ncp").value)), ratio = Number($("nurbs-ratio").value);
    if (!(count >= degree + 1 && count <= MAX_POINTS)) throw new Error(`Control points must be from ${degree + 1} (the order) to ${MAX_POINTS}.`);
    return { degree, control_points: count, ...($("nurbs-ratio").value.trim() !== "" && ratio >= 1 ? { ratio } : {}) };
  }
  function adopt(rec, { start = false, undoable = true } = {}) {
    const def = fromRecord(rec);
    if (undoable && D.def) pushUndo();
    D.def = def; D.point = -1; D.knot = -1;
    if (start) { D.start = clone(def); D.reference = M.sample(def, 400); D.view = null; }
  }
  async function guarded(task) { try { await task(); } catch (error) { syncInputs(true); status(error.message, true); } }
  const fitStart = body => guarded(async () => {
    status("Fitting…"); const data = await post("fit", { ...body, ...fitSettings() });
    adopt(data.nurbs, { start: true }); changed(data.message, true);
  });
  const refit = () => guarded(async () => {
    if (!D.def) return; status("Placing the knots…");
    const data = await post("fit", { nurbs: record(D.def), ...fitSettings() });
    adopt(data.nurbs); changed(data.message, true);
  });
  const setTrailingEdge = () => guarded(async () => {
    if (!D.def) return;
    const open = $("nurbs-te-open").checked, thickness = open ? Number($("nurbs-te-thickness").value) : 0;
    if (open && !(thickness > 0 && thickness <= 0.1)) { syncInputs(); throw new Error("The trailing-edge thickness must be above 0 and at most 0.1 chord."); }
    const data = await post("trailing-edge", { nurbs: record(D.def), thickness });
    const point = D.point; adopt(data.nurbs); D.point = point; changed(data.message, true);
  });
  const openFile = file => guarded(async () => {
    if (!file) return;
    if (file.size > 2 * 1024 * 1024) throw new Error("The definition file exceeds 2 MB.");
    let json; try { json = JSON.parse(await file.text()); } catch { throw new Error("The file is not valid JSON."); }
    const data = await post("apply", { nurbs: json?.nurbs || json });      // the server checks the definition and returns it at unit chord
    adopt(data.nurbs, { start: true }); changed(`Opened ${file.name}: ${data.message}`, true);
  });
  const exportFile = format => guarded(async () => {
    if (!D.def) throw new Error("Fit or open a start shape first.");
    const chord = Number($("nurbs-chord-mm").value), span = Number($("nurbs-span-mm").value);
    if (!(chord > 0) || !(span >= 0)) throw new Error("Give a chord above 0 mm and a span of 0 mm or more.");
    const data = await post("export", { nurbs: record(D.def), format, chord_mm: chord, span_mm: span });
    const url = URL.createObjectURL(new Blob([data.text], { type: format === "json" ? "application/json" : "text/plain" })), a = document.createElement("a");
    a.href = url; a.download = data.filename; a.click(); setTimeout(() => URL.revokeObjectURL(url), 1000);
    status(data.message);
  });

  // ---- live operations (page) ------------------------------------------------------------------------------------------------
  function project(base, degree, interior) { return M.project(base, degree, M.clampedKnots(degree, interior)); }
  function setOrder(order) {
    const d = D.def; if (!d) return;
    const degree = order - 1, interior = M.interiorKnots(d);
    try {
      if (interior.length + degree + 1 > MAX_POINTS) throw new Error(`This order needs more than ${MAX_POINTS} control points.`);
      const r = project(d, degree, interior); pushUndo(); D.def = r.definition; D.point = -1; D.knot = -1;
      changed(`Order ${order} on the same knots: ${r.definition.control_points.length} control points; the shape changed by at most ${r.deviation.toExponential(1)} chord.` +
        (order < 5 ? " The adjoint optimiser needs order 5 or more." : ""));
    } catch (error) { syncInputs(true); status(error.message, true); }
  }
  // The definition `base` with interior knot k moved to u (kept between its neighbours).
  function knotMoved(base, k, u) {
    const interior = M.interiorKnots(base), lo = k ? interior[k - 1] : 0, hi = k + 1 < interior.length ? interior[k + 1] : 1, margin = Math.max(1e-5, 0.03 * (hi - lo));
    interior[k] = Math.min(hi - margin, Math.max(lo + margin, u));
    return project(base, base.degree, interior);
  }
  function insertKnot(u) {
    const d = D.def, interior = M.interiorKnots(d);
    if (d.control_points.length >= MAX_POINTS) return status(`The designer holds at most ${MAX_POINTS} control points.`, true);
    if (!(u > 1e-4 && u < 1 - 1e-4) || interior.some(v => Math.abs(v - u) < 1e-5)) return status("A knot cannot be added on another knot or on an end.", true);
    try {
      const r = project(d, d.degree, [...interior, u].sort((a, b) => a - b)); pushUndo(); D.def = r.definition;
      D.knot = M.interiorKnots(D.def).findIndex(v => v === u); D.point = -1;
      changed(`Knot added at u = ${u.toFixed(4)}: ${D.def.control_points.length} control points, the shape unchanged (${r.deviation.toExponential(1)} chord).`);
    } catch (error) { status(error.message, true); }
  }
  function removeKnot(k) {
    const d = D.def, interior = M.interiorKnots(d); if (!(k >= 0 && k < interior.length)) return;
    try {
      const u = interior.splice(k, 1)[0], r = project(d, d.degree, interior); pushUndo(); D.def = r.definition; D.knot = -1; D.point = -1;
      changed(`Knot at u = ${u.toFixed(4)} removed: ${D.def.control_points.length} control points; the shape changed by at most ${r.deviation.toExponential(1)} chord.`);
    } catch (error) { status(error.message, true); }
  }
  function movePointTo(base, j, dx, dy, alongNormal) {
    const d = clone(base), P = d.control_points, n = P.length;
    if (j === 0 || j === n - 1) { P[0][1] += dy; P[n - 1][1] += dy; }             // the trailing edge moves as a whole, up or down
    else {
      if (alongNormal) { const C = M.curveDers(base, M.greville(base)[j], 1), h = Math.hypot(C[1][0], C[1][1]) || 1, nx = -C[1][1] / h, ny = C[1][0] / h, t = dx * nx + dy * ny; dx = t * nx; dy = t * ny; }
      P[j][0] += dx; P[j][1] += dy;
    }
    return d;
  }
  function step(list, other) { if (!list.length) return; other.push(clone(D.def)); D.def = list.pop(); D.point = Math.min(D.point, D.def.control_points.length - 1); D.knot = -1; changed(list === D.undo ? "Undone." : "Redone."); }
  const undo = () => step(D.undo, D.redo), redo = () => step(D.redo, D.undo);

  // ---- views and drawing -----------------------------------------------------------------------------------------------------
  function surface(canvas) {
    const box = canvas.getBoundingClientRect(), dpr = window.devicePixelRatio || 1, w = Math.round(box.width), h = Math.round(box.height);
    if (w < 20 || h < 20) return null;
    if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) { canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr); }
    const ctx = canvas.getContext("2d"); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, w, h);
    return { ctx, w, h };
  }
  function colours() {
    const css = getComputedStyle(document.documentElement), v = (name, fallback) => css.getPropertyValue(name).trim() || fallback;
    return { ink: v("--ink", "#19334b"), muted: v("--muted", "#607686"), grid: v("--grid", "#e5ecee"), teal: v("--teal", "#087e89"), paper: v("--paper", "#fff"),
      fill: v("--foil-fill", "#ffffff"), comb: v("--curvature-line", "#d316ae"), knot: v("--orange", "#df713e") };
  }
  const FONT = "10px Segoe UI, Arial, sans-serif";
  function niceStep(v) { const e = Math.pow(10, Math.floor(Math.log10(v))), f = v / e; return (f <= 1 ? 1 : f <= 2 ? 2 : f <= 5 ? 5 : 10) * e; }
  function viewFor(mode, w, h) {
    const S = D.samples, c = D.chord, P = D.def.control_points;
    if (mode === "le") return { cx: D.le.x + 0.035 * c, cy: D.le.y, s: w / (0.16 * c) };
    if (mode === "te") { const a = P[0], b = P[P.length - 1]; return { cx: (a[0] + b[0]) / 2 - 0.02 * c, cy: (a[1] + b[1]) / 2, s: w / (0.09 * c) }; }
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    const take = (x, y) => { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); };
    for (let i = 0; i <= SAMPLES; i++) take(S.x[i], S.y[i]);
    for (const q of P) take(q[0], q[1]);
    return { cx: (x0 + x1) / 2 - 0.02 * (x1 - x0), cy: (y0 + y1) / 2, s: Math.min(w / ((x1 - x0) * 1.2 + 1e-9), h / ((y1 - y0) * 1.8 + 1e-9)) };   // room for the comb at the nose
  }
  function setView(mode) {
    if (!D.def) return; const box = $("nurbs-shape-canvas").getBoundingClientRect();
    if (mode === "in" || mode === "out") { if (D.view) D.view.s *= mode === "in" ? 1.4 : 1 / 1.4; }
    else D.view = box.width < 20 ? null : viewFor(mode, box.width, box.height);
    invalidate();
  }
  const X = (x, w) => w / 2 + (x - D.view.cx) * D.view.s, Y = (y, h) => h / 2 - (y - D.view.cy) * D.view.s;
  // The comb and the chart show curvature x chord (kc). A comb tooth is combScale() x mapped(kc) chords long.
  function combScale() { const user = Number($("nurbs-comb-scale").value), log = $("nurbs-comb-mapping").value === "log"; return user > 0 ? user : log ? LOG_SCALE : 0.1 / Math.max(D.kmax, 1e-9); }
  const mapped = k => $("nurbs-comb-mapping").value === "log" ? Math.sign(k) * Math.log10(1 + Math.abs(k) / LOG_REFERENCE) : k;

  function drawShape() {
    const canvas = $("nurbs-shape-canvas"), g = surface(canvas); if (!g || !D.samples) return;
    const { ctx, w, h } = g, S = D.samples, d = D.def, P = d.control_points, n = P.length, col = colours();
    if (!D.view) D.view = viewFor("fit", w, h);
    const V = D.view, sx = x => X(x, w), sy = y => Y(y, h);
    // grid
    const stepW = niceStep(80 / V.s), xa = V.cx - w / 2 / V.s, xb = V.cx + w / 2 / V.s, ya = V.cy - h / 2 / V.s, yb = V.cy + h / 2 / V.s, digits = Math.max(0, -Math.floor(Math.log10(stepW) + 1e-9));
    ctx.lineWidth = 1; ctx.strokeStyle = col.grid; ctx.fillStyle = col.muted; ctx.font = FONT; ctx.textBaseline = "bottom"; ctx.textAlign = "left";
    ctx.beginPath();
    for (let v = Math.ceil(xa / stepW) * stepW; v <= xb; v += stepW) { const p = Math.round(sx(v)) + 0.5; ctx.moveTo(p, 0); ctx.lineTo(p, h); ctx.fillText(v.toFixed(digits).replace("-", "−"), p + 3, h - 2); }
    for (let v = Math.ceil(ya / stepW) * stepW; v <= yb; v += stepW) { const p = Math.round(sy(v)) + 0.5; ctx.moveTo(0, p); ctx.lineTo(w, p); ctx.fillText(v.toFixed(digits).replace("-", "−"), 3, p - 2); }
    ctx.stroke();
    // the start shape
    if ($("nurbs-show-reference").checked && D.reference) {
      const R = D.reference; ctx.save(); ctx.setLineDash([5, 4]); ctx.strokeStyle = col.muted; ctx.lineWidth = 1; ctx.beginPath();
      for (let i = 0; i < R.x.length; i++) i ? ctx.lineTo(sx(R.x[i]), sy(R.y[i])) : ctx.moveTo(sx(R.x[i]), sy(R.y[i]));
      ctx.stroke(); ctx.restore();
    }
    // the section
    ctx.beginPath(); for (let i = 0; i <= SAMPLES; i++) i ? ctx.lineTo(sx(S.x[i]), sy(S.y[i])) : ctx.moveTo(sx(S.x[i]), sy(S.y[i]));
    ctx.closePath(); ctx.fillStyle = col.fill; ctx.fill();
    // the curvature comb: teeth along the outward normal (inward where the outline is concave) and their envelope
    if ($("nurbs-show-comb").checked) {
      const scale = combScale() * D.chord, tip = i => { const t = scale * mapped(S.kappa[i] * D.chord); return [sx(S.x[i] + S.nx[i] * t), sy(S.y[i] + S.ny[i] * t)]; };
      ctx.save(); ctx.strokeStyle = col.comb; ctx.globalAlpha = 0.45; ctx.lineWidth = 0.7; ctx.beginPath();
      for (let i = 0; i <= SAMPLES; i += 2) { const q = tip(i); ctx.moveTo(sx(S.x[i]), sy(S.y[i])); ctx.lineTo(q[0], q[1]); }
      ctx.stroke(); ctx.globalAlpha = 1; ctx.lineWidth = 1.3; ctx.beginPath();
      for (let i = 0; i <= SAMPLES; i++) { const q = tip(i); i ? ctx.lineTo(q[0], q[1]) : ctx.moveTo(q[0], q[1]); }
      ctx.stroke(); ctx.restore();
    }
    ctx.beginPath(); for (let i = 0; i <= SAMPLES; i++) i ? ctx.lineTo(sx(S.x[i]), sy(S.y[i])) : ctx.moveTo(sx(S.x[i]), sy(S.y[i]));
    ctx.closePath(); ctx.strokeStyle = col.ink; ctx.lineWidth = 2; ctx.lineJoin = "round"; ctx.stroke();
    // leading edge
    ctx.strokeStyle = col.muted; ctx.lineWidth = 1; ctx.beginPath(); const lx = sx(D.le.x), ly = sy(D.le.y);
    ctx.moveTo(lx - 5, ly); ctx.lineTo(lx + 5, ly); ctx.moveTo(lx, ly - 5); ctx.lineTo(lx, ly + 5); ctx.stroke();
    // control polygon and control points
    if ($("nurbs-show-polygon").checked) {
      ctx.strokeStyle = col.teal; ctx.globalAlpha = 0.55; ctx.lineWidth = 1; ctx.beginPath();
      P.forEach((q, j) => j ? ctx.lineTo(sx(q[0]), sy(q[1])) : ctx.moveTo(sx(q[0]), sy(q[1]))); ctx.stroke(); ctx.globalAlpha = 1;
      P.forEach((q, j) => {
        const px = sx(q[0]), py = sy(q[1]), on = j === D.point, r = on ? 6 : 4.5;
        ctx.beginPath(); if (j === 0 || j === n - 1) ctx.rect(px - r, py - r, 2 * r, 2 * r); else ctx.arc(px, py, r, 0, 2 * Math.PI);
        ctx.fillStyle = on ? col.teal : col.paper; ctx.fill(); ctx.strokeStyle = col.teal; ctx.lineWidth = 1.6; ctx.stroke();
      });
      if (D.point >= 0 && P[D.point]) { ctx.fillStyle = col.ink; ctx.textAlign = "left"; ctx.textBaseline = "bottom"; ctx.fillText(String(D.point + 1), sx(P[D.point][0]) + 9, sy(P[D.point][1]) - 6); }
    }
    // knots: a tick across the curve and a diamond
    if ($("nurbs-show-knots").checked) D.knots.forEach((k, i) => {
      const px = sx(k.x), py = sy(k.y), on = i === D.knot, r = on ? 5.5 : 4;
      ctx.strokeStyle = col.knot; ctx.lineWidth = on ? 2 : 1.3; ctx.beginPath(); ctx.moveTo(px - k.nx * 9, py + k.ny * 9); ctx.lineTo(px + k.nx * 9, py - k.ny * 9); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(px, py - r); ctx.lineTo(px + r, py); ctx.lineTo(px, py + r); ctx.lineTo(px - r, py); ctx.closePath();
      ctx.fillStyle = on ? col.knot : col.paper; ctx.fill(); ctx.stroke();
    });
    // the point probed in either view
    if (D.probe >= 0) { ctx.strokeStyle = col.ink; ctx.lineWidth = 1.5; ctx.beginPath(); ctx.arc(sx(S.x[D.probe]), sy(S.y[D.probe]), 6, 0, 2 * Math.PI); ctx.stroke(); }
  }

  function drawChart() {
    const canvas = $("nurbs-curvature-canvas"), g = surface(canvas); if (!g || !D.samples) return;
    const { ctx, w, h } = g, S = D.samples, col = colours(), total = S.s[SAMPLES] || 1, log = $("nurbs-comb-mapping").value === "log";
    const left = 44, right = 10, top = 16, bottom = 20, pw = w - left - right, ph = h - top - bottom; if (pw < 40 || ph < 30) return;
    let lo = 0, hi = 0; for (let i = 0; i <= SAMPLES; i++) { const v = mapped(S.kappa[i] * D.chord); if (v < lo) lo = v; if (v > hi) hi = v; }
    if (hi - lo < 1e-9) hi = lo + 1; const pad = 0.06 * (hi - lo); lo -= pad; hi += pad;
    const px = s => left + s / total * pw, py = v => top + (hi - v) / (hi - lo) * ph;
    D.chart = { left, pw, total, top, ph };
    ctx.font = FONT; ctx.lineWidth = 1;
    // value axis: gridlines labelled with the curvature itself
    const ticks = [];
    if (log) for (const k of [0, 0.1, 1, 10, 100, 1000, 1e4, 1e5]) { ticks.push(k); if (k) ticks.push(-k); }
    else { const st = niceStep((hi - lo) / 5); for (let v = Math.ceil(lo / st) * st; v <= hi; v += st) ticks.push(Math.abs(v) < st * 1e-6 ? 0 : v); }
    ctx.textAlign = "right"; ctx.textBaseline = "middle"; let lastY = Infinity;
    for (const k of ticks.sort((a, b) => a - b)) {
      const v = mapped(k); if (v < lo || v > hi) continue; const y = Math.round(py(v)) + 0.5;
      ctx.strokeStyle = k === 0 ? col.muted : col.grid; ctx.beginPath(); ctx.moveTo(left, y); ctx.lineTo(left + pw, y); ctx.stroke();
      if (Math.abs(y - lastY) > 11) { ctx.fillStyle = col.muted; ctx.fillText(Math.abs(k) >= 1000 ? k.toExponential(0) : String(Number(k.toPrecision(3))), left - 5, y); lastY = y; }
    }
    ctx.strokeStyle = col.grid; ctx.strokeRect(left + 0.5, top + 0.5, pw, ph);
    // the leading edge and the two surfaces
    const sLe = arcAt(D.le.u), xLe = Math.round(px(sLe)) + 0.5;
    ctx.save(); ctx.setLineDash([4, 4]); ctx.strokeStyle = col.muted; ctx.beginPath(); ctx.moveTo(xLe, top); ctx.lineTo(xLe, top + ph); ctx.stroke(); ctx.restore();
    ctx.fillStyle = col.muted; ctx.textBaseline = "bottom"; ctx.textAlign = "center"; ctx.fillText("leading edge", xLe, top - 3);
    ctx.textAlign = "left"; ctx.fillText("κ·chord" + (log ? " (log scale)" : ""), 2, top - 3);
    ctx.textBaseline = "top"; ctx.textAlign = "left"; ctx.fillText("lower trailing edge", left, top + ph + 5);
    ctx.textAlign = "right"; ctx.fillText("upper trailing edge", left + pw, top + ph + 5);
    ctx.textAlign = "center"; ctx.fillText("lower surface", (left + xLe) / 2, top + ph + 5); ctx.fillText("upper surface", (xLe + left + pw) / 2, top + ph + 5);
    // knots
    if ($("nurbs-show-knots").checked) D.knots.forEach((k, i) => {
      const x = Math.round(px(k.s)) + 0.5, on = i === D.knot;
      ctx.strokeStyle = col.knot; ctx.lineWidth = on ? 2 : 1; ctx.globalAlpha = on ? 1 : 0.7; ctx.beginPath(); ctx.moveTo(x, top); ctx.lineTo(x, top + ph); ctx.stroke(); ctx.globalAlpha = 1;
      ctx.beginPath(); ctx.moveTo(x, top + ph - 7); ctx.lineTo(x + 4, top + ph); ctx.lineTo(x - 4, top + ph); ctx.closePath(); ctx.fillStyle = on ? col.knot : col.paper; ctx.fill(); ctx.lineWidth = 1.2; ctx.stroke();
    });
    // curvature
    ctx.save(); ctx.beginPath(); ctx.rect(left, top, pw, ph); ctx.clip();
    ctx.strokeStyle = col.comb; ctx.lineWidth = 2; ctx.lineJoin = "round"; ctx.beginPath();
    for (let i = 0; i <= SAMPLES; i++) { const x = px(S.s[i]), y = py(mapped(S.kappa[i] * D.chord)); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }
    ctx.stroke(); ctx.restore();
    if (D.probe >= 0) {
      const x = px(S.s[D.probe]), y = py(mapped(S.kappa[D.probe] * D.chord));
      ctx.strokeStyle = col.muted; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(Math.round(x) + 0.5, top); ctx.lineTo(Math.round(x) + 0.5, top + ph); ctx.stroke();
      ctx.beginPath(); ctx.arc(x, y, 4.5, 0, 2 * Math.PI); ctx.fillStyle = col.comb; ctx.fill(); ctx.strokeStyle = col.paper; ctx.lineWidth = 2; ctx.stroke();
    }
  }

  // ---- pointer and keyboard ----------------------------------------------------------------------------------------------------
  const at = (event, canvas) => { const box = canvas.getBoundingClientRect(); return { x: event.clientX - box.left, y: event.clientY - box.top, w: box.width, h: box.height }; };
  const world = p => ({ x: D.view.cx + (p.x - p.w / 2) / D.view.s, y: D.view.cy - (p.y - p.h / 2) / D.view.s });
  function hitPoint(p) {
    if (!$("nurbs-show-polygon").checked) return -1;
    let best = -1, db = HIT * HIT;
    D.def.control_points.forEach((q, j) => { const d = (X(q[0], p.w) - p.x) ** 2 + (Y(q[1], p.h) - p.y) ** 2; if (d <= db) { db = d; best = j; } });
    return best;
  }
  function hitKnot(p) {
    if (!$("nurbs-show-knots").checked) return -1;
    let best = -1, db = HIT * HIT;
    D.knots.forEach((k, i) => { const d = (X(k.x, p.w) - p.x) ** 2 + (Y(k.y, p.h) - p.y) ** 2; if (d <= db) { db = d; best = i; } });
    return best;
  }
  // The sample nearest to the pointer and its distance in pixels.
  function nearestSample(p) {
    const S = D.samples; let best = 0, db = Infinity;
    for (let i = 0; i <= SAMPLES; i++) { const d = (X(S.x[i], p.w) - p.x) ** 2 + (Y(S.y[i], p.h) - p.y) ** 2; if (d < db) { db = d; best = i; } }
    return { i: best, distance: Math.sqrt(db) };
  }
  function readout(text) { $("nurbs-readout").textContent = text || " "; }
  function probeText(i) {
    const S = D.samples, k = S.kappa[i] * D.chord, side = S.u[i] < D.le.u ? "lower" : "upper";
    return `${side} surface · x/c ${fmt((S.x[i] - D.le.x) / D.chord, 4)} · u ${S.u[i].toFixed(4)} · κ·chord ${Number(k.toPrecision(4))} · radius ${Math.abs(k) > 1e-9 ? Number((1 / Math.abs(k)).toPrecision(4)) + " chord" : "∞"}`;
  }
  const pointText = j => { const P = D.def.control_points, q = P[j], end = j === 0 || j === P.length - 1;
    return `Control point ${j + 1} of ${P.length} · x ${fmt(q[0])} · y ${fmt(q[1])} · ${end ? "trailing-edge end: drag up or down" : "drag to move, Shift = along the curve normal"}`; };
  const knotText = i => { const k = D.knots[i]; return k ? `Knot ${i + 1} of ${D.knots.length} · u ${k.u.toFixed(4)} · x/c ${fmt((k.x - D.le.x) / D.chord, 4)} on the ${k.u < D.le.u ? "lower" : "upper"} surface · drag to slide, right-click to remove` : ""; };

  function shapeDown(event) {
    if (!D.def || !D.view || event.button !== 0) return;
    const canvas = event.currentTarget, p = at(event, canvas); canvas.focus({ preventScroll: true }); canvas.setPointerCapture(event.pointerId);
    const j = hitPoint(p), k = j < 0 ? hitKnot(p) : -1;
    if (j >= 0) { D.point = j; D.knot = -1; D.drag = { type: "point", j, base: clone(D.def), from: world(p), moved: false }; }
    else if (k >= 0) { D.knot = k; D.point = -1; D.drag = { type: "knot", k, base: clone(D.def), moved: false }; }
    else D.drag = { type: "pan", p, view: { ...D.view } };
    canvas.style.cursor = D.drag.type === "pan" ? "grabbing" : "move"; syncInputs(); invalidate();
  }
  function dragKnot(g, u) {
    if (!g.moved) { pushUndo(g.base); g.moved = true; }
    try { const r = knotMoved(g.base, g.k, u); D.def = r.definition; g.deviation = r.deviation; D.stale = true; scheduleApply(); invalidate(); readout(`Knot ${g.k + 1}: u ${M.interiorKnots(D.def)[g.k].toFixed(4)} · the shape changed by at most ${r.deviation.toExponential(1)} chord`); }
    catch (error) { status(error.message, true); }
  }
  function shapeMove(event) {
    if (!D.def || !D.view) return;
    const canvas = event.currentTarget, p = at(event, canvas), g = D.drag;
    if (!g) {
      const j = hitPoint(p), k = j < 0 ? hitKnot(p) : -1, near = j < 0 && k < 0 ? nearestSample(p) : null, probe = near && near.distance <= 12 ? near.i : -1;
      canvas.style.cursor = j >= 0 || k >= 0 ? "pointer" : probe >= 0 ? "crosshair" : "grab";
      readout(j >= 0 ? pointText(j) : k >= 0 ? knotText(k) : probe >= 0 ? probeText(probe) + " · double-click adds a knot" : "");
      if (probe !== D.probe) { D.probe = probe; invalidate(); }
      return;
    }
    if (g.type === "pan") { D.view.cx = g.view.cx - (p.x - g.p.x) / D.view.s; D.view.cy = g.view.cy + (p.y - g.p.y) / D.view.s; invalidate(); return; }
    if (g.type === "knot") return dragKnot(g, M.nearestParam(g.base, world(p).x, world(p).y));
    const q = world(p);
    if (!g.moved) { if (Math.hypot(q.x - g.from.x, q.y - g.from.y) * D.view.s < 2) return; pushUndo(g.base); g.moved = true; }
    D.def = movePointTo(g.base, g.j, q.x - g.from.x, q.y - g.from.y, event.shiftKey); D.stale = true; scheduleApply(); invalidate(); readout(pointText(g.j));
  }
  function dragEnd(event) {
    const g = D.drag; if (!g) return; D.drag = null; event.currentTarget.style.cursor = "";
    if (g.moved && g.type === "knot") status(`Knot ${g.k + 1} moved: the shape changed by at most ${(g.deviation || 0).toExponential(1)} chord.`);
    if (g.moved) syncInputs();
  }
  function shapeDouble(event) {
    if (!D.def || !D.view) return; const p = at(event, event.currentTarget);
    if (hitPoint(p) >= 0 || hitKnot(p) >= 0) return;
    const near = nearestSample(p);
    if (near.distance <= 10) { const q = world(p); insertKnot(M.nearestParam(D.def, q.x, q.y)); } else setView("fit");
  }
  function shapeMenu(event) { if (!D.def || !D.view) return; event.preventDefault(); const k = hitKnot(at(event, event.currentTarget)); if (k >= 0) removeKnot(k); }
  function shapeWheel(event) {
    if (!D.view) return; event.preventDefault();
    const p = at(event, event.currentTarget), q = world(p), f = Math.exp(-event.deltaY * (event.deltaMode === 1 ? 0.05 : 0.0015));
    D.view.s = Math.min(1e7, Math.max(20, D.view.s * f)); D.view.cx = q.x - (p.x - p.w / 2) / D.view.s; D.view.cy = q.y + (p.y - p.h / 2) / D.view.s; invalidate();
  }
  function shapeKey(event) {
    if (!D.def) return; const key = event.key, ctrl = event.ctrlKey || event.metaKey;
    if (ctrl || ["Delete", "Backspace", "f", "F", "Home", "Escape", "ArrowLeft", "ArrowRight", "ArrowUp", "ArrowDown"].includes(key)) event.stopPropagation();
    if (ctrl && key.toLowerCase() === "z") { event.preventDefault(); return event.shiftKey ? redo() : undo(); }
    if (ctrl && key.toLowerCase() === "y") { event.preventDefault(); return redo(); }
    if ((key === "Delete" || key === "Backspace") && D.knot >= 0) { event.preventDefault(); return removeKnot(D.knot); }
    if (key === "f" || key === "F" || key === "Home") { event.preventDefault(); return setView("fit"); }
    if (key === "Escape") { D.point = -1; D.knot = -1; syncInputs(); return invalidate(); }
    const move = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] }[key];
    if (move && D.point >= 0) {
      event.preventDefault(); const h = (event.shiftKey ? 5e-3 : event.altKey ? 5e-5 : 5e-4) * D.chord;
      pushUndo(); D.def = movePointTo(D.def, D.point, move[0] * h, move[1] * h, false); changed(); readout(pointText(D.point));
    }
  }
  // The curvature chart: the knots slide along the arc length; the pointer probes the curve.
  const chartArc = p => { const c = D.chart; return c ? Math.min(c.total, Math.max(0, (p.x - c.left) / c.pw * c.total)) : 0; };
  function chartKnot(p) { const c = D.chart; if (!c || !$("nurbs-show-knots").checked) return -1; let best = -1, db = 7; D.knots.forEach((k, i) => { const d = Math.abs(c.left + k.s / c.total * c.pw - p.x); if (d <= db) { db = d; best = i; } }); return best; }
  function chartDown(event) {
    if (!D.def || !D.chart || event.button !== 0) return; const canvas = event.currentTarget, k = chartKnot(at(event, canvas)); if (k < 0) return;
    canvas.setPointerCapture(event.pointerId); D.knot = k; D.point = -1; D.drag = { type: "chart-knot", k, base: clone(D.def), moved: false }; syncInputs(); invalidate();
  }
  function chartMove(event) {
    if (!D.def || !D.chart) return; const canvas = event.currentTarget, p = at(event, canvas), g = D.drag;
    if (g?.type === "chart-knot") return dragKnot(g, paramAtArc(chartArc(p)));
    if (g) return;
    const k = chartKnot(p), inside = p.x >= D.chart.left && p.x <= D.chart.left + D.chart.pw, probe = inside ? Math.round(paramAtArc(chartArc(p)) * SAMPLES) : -1;
    canvas.style.cursor = k >= 0 ? "ew-resize" : inside ? "crosshair" : "";
    readout(k >= 0 ? knotText(k) : probe >= 0 ? probeText(probe) + " · double-click adds a knot" : "");
    if (probe !== D.probe) { D.probe = probe; invalidate(); }
  }
  function chartDouble(event) { if (!D.def || !D.chart) return; const p = at(event, event.currentTarget); if (chartKnot(p) < 0 && p.x >= D.chart.left && p.x <= D.chart.left + D.chart.pw) insertKnot(paramAtArc(chartArc(p))); }
  function chartMenu(event) { if (!D.def || !D.chart) return; event.preventDefault(); const k = chartKnot(at(event, event.currentTarget)); if (k >= 0) removeKnot(k); }
  function leave() { if (D.drag) return; readout(""); if (D.probe !== -1) { D.probe = -1; invalidate(); } }

  // ---- the page's hooks --------------------------------------------------------------------------------------------------------
  // The setup panel and the tab follow the source selector (called by updateSetup).
  function sync(active) {
    D.active = active; $("nurbs-picker").classList.toggle("hidden", !active); $("tab-button-designer").classList.toggle("hidden", !active);
    if (!active && typeof state !== "undefined" && state.activeTab === "designer") switchTab("geometry");
  }
  // The user chose the designer as the source: show the tab; keep an earlier design, or start from the section shown before.
  async function enter() {
    D.active = true; const g = state.preview?.geometry;
    if (Array.isArray(g?.x) && g.x.length >= 20 && Array.isArray(g.y)) D.previous = { x: Array.from(g.x, Number), y: Array.from(g.y, Number), name: safeName(g.name || "section") };
    $("nurbs-fit-previous").disabled = !D.previous; switchTab("designer");
    if (D.def) { render(); scheduleApply(0); return; }
    try {
      status("Fitting the start shape…");
      let data;
      try { if (!D.previous) throw new Error("no previous section"); data = await post("fit", { coordinates: { x: D.previous.x, y: D.previous.y }, name: D.previous.name, degree: 4, control_points: 15 }); }
      catch (error) { if (D.previous && !/no previous/.test(error.message)) console.warn("NURBS designer: the previous section could not be fitted:", error.message); data = await post("fit", { airfoil: { kind: "naca4", id: "0012" }, degree: 4, control_points: 15 }); }
      if (!D.active || D.def) return;
      adopt(data.nurbs, { start: true, undoable: false }); changed(data.message, true);
    } catch (error) { status(error.message, true); }
  }
  // A design from a saved study or job: shown as it is, already applied.
  function restore(rec) {
    let def; try { def = fromRecord(rec); } catch { return false; }
    clearTimeout(D.timer); D.generation++; D.pending = false; D.failure = ""; D.report = null; D.undo.length = 0; D.redo.length = 0;
    D.def = def; D.point = -1; D.knot = -1; D.start = clone(def); D.reference = M.sample(def, 400); D.view = null; D.active = true; D.stale = true;
    render(); status(`${def.name}: design restored from the saved study.`); apply(D.generation, true);
    return true;
  }

  function bind() {
    const on = (id, type, handler) => $(id).addEventListener(type, handler);
    on("nurbs-fit-naca", "click", () => { const code = $("nurbs-naca").value.trim(); if (!/^\d{4}$/.test(code)) return status("Enter a four digit NACA designation.", true); fitStart({ airfoil: { kind: "naca4", id: code } }); });
    on("nurbs-fit-previous", "click", () => D.previous && fitStart({ coordinates: { x: D.previous.x, y: D.previous.y }, name: D.previous.name }));
    on("nurbs-open", "click", () => $("nurbs-file").click());
    on("nurbs-file", "change", event => { const file = event.target.files[0]; event.target.value = ""; openFile(file); });
    on("nurbs-order", "change", event => setOrder(Number(event.target.value)));
    on("nurbs-ncp", "change", event => { if (!D.def) return; const n = Math.round(Number(event.target.value)); if (n === D.def.control_points.length) return; $("nurbs-nknots").value = n - D.def.degree - 1; refit(); });
    on("nurbs-nknots", "change", event => { if (!D.def) return; const n = Math.round(Number(event.target.value)) + D.def.degree + 1; if (n === D.def.control_points.length) return; $("nurbs-ncp").value = n; refit(); });
    on("nurbs-redistribute", "click", refit);
    on("nurbs-te-open", "change", setTrailingEdge); on("nurbs-te-thickness", "change", setTrailingEdge);
    for (const [id, c] of [["nurbs-point-x", 0], ["nurbs-point-y", 1]]) on(id, "change", event => {
      const v = Number(event.target.value), P = D.def?.control_points; if (!P || !P[D.point] || !Number.isFinite(v) || event.target.value.trim() === "") return syncInputs();
      pushUndo(); D.def = movePointTo(D.def, D.point, c === 0 ? v - P[D.point][0] : 0, c === 1 ? v - P[D.point][1] : 0, false); changed();
    });
    on("nurbs-name", "change", event => { if (!D.def) return; D.def.name = safeName(event.target.value); event.target.value = D.def.name; changed(); });
    document.querySelectorAll("[data-nurbs-export]").forEach(node => node.addEventListener("click", () => exportFile(node.dataset.nurbsExport)));
    document.querySelectorAll("[data-nurbs-view]").forEach(node => node.addEventListener("click", () => setView(node.dataset.nurbsView)));
    on("nurbs-undo", "click", undo); on("nurbs-redo", "click", redo);
    on("nurbs-reset", "click", () => { if (!D.start || !D.def) return; pushUndo(); D.def = clone(D.start); D.def.name = safeName($("nurbs-name").value); D.point = -1; D.knot = -1; changed("Back to the start shape."); });
    for (const id of ["nurbs-show-comb", "nurbs-comb-mapping", "nurbs-comb-scale", "nurbs-show-polygon", "nurbs-show-knots", "nurbs-show-reference"]) { on(id, "change", () => invalidate()); on(id, "input", () => invalidate()); }
    const shape = $("nurbs-shape-canvas"), chart = $("nurbs-curvature-canvas");
    shape.addEventListener("pointerdown", shapeDown); shape.addEventListener("pointermove", shapeMove); shape.addEventListener("pointerup", dragEnd); shape.addEventListener("pointercancel", dragEnd);
    shape.addEventListener("dblclick", shapeDouble); shape.addEventListener("contextmenu", shapeMenu); shape.addEventListener("wheel", shapeWheel, { passive: false });
    shape.addEventListener("keydown", shapeKey); shape.addEventListener("pointerleave", leave);
    chart.addEventListener("pointerdown", chartDown); chart.addEventListener("pointermove", chartMove); chart.addEventListener("pointerup", dragEnd); chart.addEventListener("pointercancel", dragEnd);
    chart.addEventListener("dblclick", chartDouble); chart.addEventListener("contextmenu", chartMenu); chart.addEventListener("pointerleave", leave);
    if (window.ResizeObserver) { const observer = new ResizeObserver(() => invalidate()); observer.observe(shape.parentElement); observer.observe(chart.parentElement); }
    new MutationObserver(() => invalidate()).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
  }
  if (M && $("nurbs-picker")) bind();
  // Where a control point ("point") or an interior knot ("knot") is drawn, in page coordinates: for automated tests of the page.
  function locate(kind, index) {
    if (!D.def || !D.view) return null;
    const box = $("nurbs-shape-canvas").getBoundingClientRect(), k = D.knots[index], q = kind === "knot" ? k && [k.x, k.y] : D.def.control_points[index];
    return q ? { x: box.left + X(q[0], box.width), y: box.top + Y(q[1], box.height) } : null;
  }
  return { sync, enter, restore, appliedId, reason, locate, get definition() { return D.def ? record(D.def) : null; } };
})();
