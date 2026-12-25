"use strict";

/* Start page: the last runs and studies of both labs, each a link that opens it directly. */
(() => {
  const $ = id => document.getElementById(id), LIMIT = 5;
  const solvers = {lbm: "LBM 3D", lowspeed: "Low-speed CFD", xfoil: "XFOIL", jxfoil: "JXfoil", transonic: "Compressible CFD", cavitation: "Species CFD"};
  const names = {naca4: id => `NACA ${id}`, rae2822: () => "RAE 2822", oat15a: () => "OAT15A"};
  const states = {partial: "partial results", not_converged: "not converged", failed: "failed", cancelled: "cancelled", interrupted: "interrupted", running: "running", queued: "waiting"};
  const finite = value => typeof value === "number" && Number.isFinite(value);

  function when(value) {
    const date = value ? new Date(value) : null;
    if (!date || Number.isNaN(date.getTime())) return "";
    const today = new Date().toDateString() === date.toDateString();
    return today ? date.toLocaleTimeString([], {hour: "2-digit", minute: "2-digit"}) : date.toLocaleDateString([], {day: "numeric", month: "short"});
  }
  async function read(path) {
    const response = await fetch(path, {headers: {Accept: "application/json"}}), data = await response.json();
    if (!response.ok || data.ok === false) throw new Error(data.error || `HTTP ${response.status}`);
    return data;
  }
  function sectionRun(item) {
    const foil = item.airfoil || {}, angles = (item.alphas || []).map(Number).filter(finite), re = Number(item.reynolds);
    return {
      href: "/airfoil-lab#run=" + encodeURIComponent(item.id), time: item.updated_at || item.saved_at,
      title: [names[foil.kind]?.(foil.id) || foil.id || foil.kind, (item.backends || []).map(name => solvers[name] || name).join(" + ")].filter(Boolean).join(" · "),
      detail: [angles.length > 1 ? `α ${angles[0]} to ${angles.at(-1)}°` : angles.length ? `α ${angles[0]}°` : "", re > 0 ? `Re ${re >= 1e6 ? (re / 1e6).toPrecision(3) + "M" : re.toLocaleString()}` : "", states[item.status] || ""].filter(Boolean).join(" · ").replaceAll("-", "−")
    };
  }
  // A study is handed over by its place in the lab's own list of studies, so no file path travels in an address.
  const study = (lab, open, title, detail, time) => ({href: `/${lab}#study`, open, title, detail, time});
  function show(list, entries, empty) {
    list.replaceChildren(...entries.sort((a, b) => new Date(b.time || 0) - new Date(a.time || 0)).slice(0, LIMIT).map(entry => {
      const link = document.createElement("a"), title = document.createElement("strong"), detail = document.createElement("span"), time = document.createElement("time");
      link.href = entry.href; title.textContent = entry.title; detail.textContent = entry.detail; time.textContent = when(entry.time);
      if (entry.open) link.addEventListener("click", () => { try { sessionStorage.setItem("open-study", entry.open); } catch {} });
      link.append(title, detail, time); return link;
    }));
    if (list.children.length) return;
    const note = document.createElement("p"); note.className = "hint"; note.textContent = empty; list.append(note);
  }
  async function sections() {
    const [runs, studies] = await Promise.allSettled([read("/api/recent"), read("/api/airfoil/studies/recent")]);
    const entries = [
      ...(runs.value?.items || []).map(sectionRun),
      ...(studies.value?.items || []).filter(item => item.available).map(item => study("airfoil-lab", item.path, item.name, "Study", item.modified_at || item.saved_at))
    ];
    show($("section-list"), entries, runs.status === "rejected" && studies.status === "rejected" ? "The list could not be read. Is the OpenAeroLab service running?" : "Nothing yet. Your runs and studies will be listed here.");
  }
  async function models() {
    let entries = [], failed = false;
    try {
      entries = ((await read("/api/aero/studies/recent")).studies || []).map(item => study("aero-lab", item.id, item.name || "Aero study",
        [item.kind === "run snapshot" ? "Run" : "Study", item.results_hint].filter(Boolean).join(" · "), item.modified_utc));
    } catch { failed = true; }
    show($("model-list"), entries, failed ? "The list could not be read. Is the OpenAeroLab service running?" : "Nothing yet. Your runs and studies will be listed here.");
  }
  sections(); models();
})();
