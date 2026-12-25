/* Aero Lab's page: the set-up sections, the view options, the messages and logs over the 3D view, and the help. */
(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const panels = [...document.querySelectorAll('[data-parameter-panel]')];
  const cards = ['viewer-info-panel', 'mesh-notice', 'viewer-message'];
  const openers = {'viewer-info-panel': 'viewer-info', 'mesh-notice': 'mesh-notice-open', 'viewer-message': 'viewer-message-open'};
  let lastMeshText = null;
  let messageState = {text: '', key: null, urgent: false, recovery: false, diagnosticUrl: null};
  let lastAutoMessageKey = null;
  const dismissedMessages = new Set();
  let buildJob = null;
  let buildLog = [];
  let buildState = 'idle';
  let buildTerminalKey = null;
  const dismissedBuilds = new Set(), openedLogs = new Set();   // a job that ends well closes its log; it opens again from the bar
  let solverJob = null, solverLog = [], solverMetrics = {}, solverTerminalKey = null, solverPace = null;
  const dismissedSolvers = new Set();

  function syncDomainControls() {
    const sizing = $('domain-sizing')?.value || 'minimum';
    const proportions = sizing === 'proportions';
    const symmetry = $('boundary')?.value === 'symmetry';
    if ($('domain-proportions-controls')) $('domain-proportions-controls').hidden = !proportions;
    for (const axis of ['x', 'y', 'z']) {
      const input = $(`domain-ratio-${axis}`);
      if (input) input.disabled = !proportions || (symmetry && axis === 'y');
    }
    if ($('domain-ratio-y-label')) $('domain-ratio-y-label').textContent = symmetry ? 'Y · automatic' : 'Y';
    if ($('domain-ratio-note')) $('domain-ratio-note').textContent = symmetry
      ? 'With a symmetry plane Y is half of the smaller of X and Z. The domain grows where the clearances or the mesh levels need it.'
      : 'The clearances and the mesh levels come first; the mesh report gives the final size.';
    if ($('domain-sizing-note')) $('domain-sizing-note').textContent = sizing === 'fixed'
      ? 'The domain keeps this size. It is only rounded to whole cells.'
      : proportions ? 'The domain follows these proportions and keeps at least the clearances above.'
      : 'The domain grows where the mesh levels need more room. Ground and symmetry planes stay where they are.';
  }

  function syncModelControls() {
    const widget = $('model-widget');
    for (const mode of ['none', 'move', 'rotate']) {
      const radio = $(`model-widget-${mode}`);
      if (radio) { radio.checked = widget?.value === mode; radio.disabled = !!widget?.disabled; }
    }
    const symmetry = $('boundary')?.value === 'symmetry';
    if ($('symmetry-placement-controls')) $('symmetry-placement-controls').hidden = !symmetry;
    const placement = $('symmetry-placement')?.value || 'none';
    for (const mode of ['none', 'wall', 'center']) {
      const radio = $(`symmetry-placement-${mode}`);
      if (radio) { radio.checked = placement === mode; radio.disabled = !symmetry; }
    }
    syncDomainControls();
  }

  // Open one set-up section, or the place where result files are read. A control named by focusId is revealed
  // (the groups around it open) and focused.
  function selectParameters(name, focusId) {
    const section = panels.find(panel => panel.dataset.parameterPanel === name);
    if (section) section.open = true;
    else if (name === 'results') showPane('case');
    else return false;
    if (focusId) {
      const control = $(focusId);
      for (let group = control?.closest('details'); group; group = group.parentElement?.closest('details')) group.open = true;
      control?.focus({preventScroll: true});
      control?.scrollIntoView({block: 'nearest'});
    } else section?.scrollIntoView({block: 'nearest'});
    return true;
  }

  function showPane(name) {
    const picker = $('result-pane');
    if (picker) { picker.value = name; picker.dispatchEvent(new Event('change', {bubbles: true})); }
  }

  // The options of the 3D view: open or closed, as they were left.
  function setViewOptions(open, remember = true) {
    const pane = $('view-options'); if (!pane) return;
    pane.hidden = !open;
    $('view-options-open')?.setAttribute('aria-expanded', String(open));
    if (remember) try { window.localStorage.setItem('aero-view-options', open ? 'open' : 'closed'); } catch {}
  }

  function setCard(id, visible, focusClose = false) {
    if (visible && $('result-pane') && $('result-pane').value !== 'scene') showPane('scene');
    for (const other of cards) {
      const card = $(other);
      if (!card) continue;
      if (other === id || visible) {
        card.hidden = other !== id || !visible;
        $(openers[other])?.setAttribute('aria-expanded', String(!card.hidden));
      }
    }
    const modalVisible = !$('viewer-message')?.hidden;
    if ($('viewer-message-backdrop')) $('viewer-message-backdrop').hidden = !modalVisible;
    if (visible && focusClose) $(id)?.querySelector('.canvas-close')?.focus({preventScroll: true});
  }

  function closeMessage() {
    if (messageState.key) dismissedMessages.add(messageState.key);
    setCard('viewer-message', false);
  }

  function clearMessage(key) {
    if (messageState.key !== String(key)) return false;
    dismissedMessages.delete(messageState.key);
    if (lastAutoMessageKey === messageState.key) lastAutoMessageKey = null;
    showMessage('', {urgent: false});
    return true;
  }

  function toggleCard(id) {
    const card = $(id);
    if (!card) return;
    if (id === 'viewer-message' && !card.hidden) closeMessage();
    else {
      setCard(id, card.hidden);
      if (id === 'viewer-message' && !card.hidden) $('job-message')?.focus({preventScroll: true});
    }
  }

  function showMessage(value, options = {}) {
    const text = String(value || '').trim();
    const budget = /above\s+(?:gpu|vram)\s+budget|(?:gpu|vram)\s+budget\s+(?:exceeded|exceeds)/i.test(text);
    const urgent = options.urgent ?? (budget || /failed|cannot|could not|unable|blocked|error|too few|must be rebuilt/i.test(text));
    const scopedBudgetKey = `gpu-budget:${buildJob || 'draft'}`;
    const currentBudgetKey = messageState.key?.startsWith('gpu-budget:') && (!buildJob || messageState.key === scopedBudgetKey) ? messageState.key : scopedBudgetKey;
    const key = String(options.key || (budget ? currentBudgetKey : text));
    const recovery = options.recovery === undefined ? budget && !!messageState.recovery : !!options.recovery;
    const diagnosticCandidate = options.diagnosticUrl === undefined && key === messageState.key ? messageState.diagnosticUrl : options.diagnosticUrl;
    const diagnosticUrl = typeof diagnosticCandidate === 'string' && /^\/api\/aero\/diagnostics\/[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$/i.test(diagnosticCandidate) ? diagnosticCandidate : null;
    if ($('viewer-message-diagnostic')) {
      $('viewer-message-diagnostic').hidden = !diagnosticUrl;
      if (diagnosticUrl) $('viewer-message-diagnostic').setAttribute('href', diagnosticUrl);
      else $('viewer-message-diagnostic').removeAttribute('href');
    }
    if (!recovery) {
      if ($('mesh-proposal-note')) $('mesh-proposal-note').hidden = true;
      if ($('mesh-proposal-apply')) $('mesh-proposal-apply').hidden = true;
    }
    if ($('job-message') && $('job-message').textContent !== text) $('job-message').textContent = text;
    if ($('viewer-message-title')) $('viewer-message-title').textContent = options.title || (budget ? 'Above the GPU memory limit' : urgent ? 'This needs your attention' : 'Message');
    if ($('viewer-message-open')) {
      $('viewer-message-open').hidden = !text || !urgent;   // routine progress is in the result bar and the logs
      $('viewer-message-open').classList.toggle('notice-urgent', !!urgent);
    }
    messageState = {text, key, urgent, recovery, diagnosticUrl};
    if (!text) { setCard('viewer-message', false); return; }
    // Semantic keys let callers update measurements without reopening a warning
    // that the user has already dismissed during this job.
    if (options.force || (urgent && key !== lastAutoMessageKey && !dismissedMessages.has(key))) {
      setCard('viewer-message', true);
      $('job-message')?.focus({preventScroll: true});
    }
    if (urgent) lastAutoMessageKey = key;
  }

  function refreshNotices() {
    const messageText = $('job-message')?.textContent?.trim() || '';
    if (messageText !== messageState.text) {
      const newUrgent = /above\s+(?:gpu|vram)\s+budget|(?:gpu|vram)\s+budget\s+(?:exceeded|exceeds)|failed|cannot|could not|unable|blocked|error|too few|must be rebuilt/i.test(messageText);
      if (messageState.urgent && !$('viewer-message')?.hidden && !newUrgent) {
        // Routine cancellation/polling updates must not erase a warning before
        // it has been read. Explicit showMessage calls can replace it.
        $('job-message').textContent = messageState.text;
      } else showMessage(messageText);
    }
    const mesh = $('mesh-details');
    const meshText = !mesh?.hidden ? mesh?.textContent?.trim() || '' : '';
    if ($('mesh-notice-open')) $('mesh-notice-open').hidden = !meshText;
    if (!meshText) setCard('mesh-notice', false);
    else if (meshText !== lastMeshText) {
      lastMeshText = meshText;
      // Completed-build summaries are inspectable without covering the model.
      $('mesh-notice-open')?.classList.toggle('has-update', true);
    }
  }

  function closeMeshBuild() {
    if (buildTerminalKey) dismissedBuilds.add(buildTerminalKey);
    if ($('mesh-build-overlay')) $('mesh-build-overlay').hidden = true;
    if ($('mesh-build-open')) {
      $('mesh-build-open').hidden = !buildTerminalKey;
      $('mesh-build-open').setAttribute('aria-expanded', 'false');
    }
  }

  function setMeshBuildProgress(update = {}) {
    const overlay = $('mesh-build-overlay');
    if (!overlay) return;
    const active = !!update.active;
    const job = update.jobId ?? buildJob;
    if (job !== buildJob) { buildJob = job; buildLog = []; $('mesh-build-log')?.replaceChildren(); }
    const status = String(update.status || update.state || update.phase || (active ? 'creating' : '')).toLowerCase();
    const terminal = /^(ready|mesh_ready|completed)$/.test(status) ? 'ready' : /^(error|failed|mesh_failed)$/.test(status) ? 'error' : null;
    buildState = terminal || (active ? 'creating' : 'idle');
    buildTerminalKey = terminal ? String(update.key || `${buildJob || 'draft'}:${terminal}`) : null;
    overlay.dataset.state = buildState;
    overlay.hidden = buildState === 'idle' || terminal === 'ready' && !openedLogs.has(buildTerminalKey) || !!(buildTerminalKey && dismissedBuilds.has(buildTerminalKey));
    overlay.setAttribute('aria-busy', String(buildState === 'creating'));
    if ($('mesh-build-close')) $('mesh-build-close').hidden = !terminal;
    if ($('mesh-build-open')) { $('mesh-build-open').hidden = !buildTerminalKey || !overlay.hidden; $('mesh-build-open').setAttribute('aria-expanded', String(!overlay.hidden)); }
    if (buildState === 'idle') return;
    const percent = terminal === 'ready' ? 100 : typeof update.percent === 'number' && Number.isFinite(update.percent) ? Math.min(100, Math.max(0, update.percent)) : null;
    if (percent === null) $('mesh-build-progress')?.removeAttribute('value');
    else if ($('mesh-build-progress')) $('mesh-build-progress').value = percent;
    if ($('mesh-build-percent')) $('mesh-build-percent').textContent = percent === null ? terminal === 'error' ? 'Error' : 'Working…' : `${Math.round(percent)}%`;
    if ($('mesh-build-title')) $('mesh-build-title').textContent = update.title || (terminal === 'ready' ? 'Mesh ready' : terminal === 'error' ? 'Mesh build failed' : 'Creating mesh');
    const stage = [update.stage, update.message].filter(Boolean).map(String);
    if ($('mesh-build-stage')) $('mesh-build-stage').textContent = [...new Set(stage)].join(' · ') || 'Building the lattice…';
    const normalize = entry => typeof entry === 'string' ? entry : String(entry?.message ?? entry?.text ?? entry?.line ?? '');
    let next;
    if (Array.isArray(update.log) && update.log.length) next = update.log.map(normalize).filter(Boolean).slice(-80);
    else {
      const line = String(update.message || update.stage || '');
      next = line && line !== buildLog.at(-1) ? [...buildLog, line].slice(-80) : buildLog;
    }
    if (next.length === buildLog.length && next.every((line, index) => line === buildLog[index])) return;
    const log = $('mesh-build-log');
    if (log) {
      const pinned = !log.scrollHeight || log.scrollHeight - log.scrollTop - log.clientHeight < 30;
      const prefix = next.length >= buildLog.length && buildLog.every((line, index) => line === next[index]);
      if (!prefix) log.replaceChildren();
      for (const line of next.slice(prefix ? buildLog.length : 0)) {
        const item = document.createElement('li'); item.textContent = line; log.appendChild(item);
      }
      if (pinned) log.scrollTop = log.scrollHeight;
    }
    buildLog = next;
  }

  function closeSolverProgress() {
    if (solverTerminalKey) dismissedSolvers.add(solverTerminalKey);
    if ($('solver-progress-overlay')) $('solver-progress-overlay').hidden = true;
    if ($('solver-progress-open')) { $('solver-progress-open').hidden = !solverTerminalKey; $('solver-progress-open').setAttribute('aria-expanded', 'false'); }
  }

  function setSolverProgress(update = {}) {
    const card = $('solver-progress-overlay'); if (!card) return;
    const job = update.jobId ?? solverJob;
    if (job !== solverJob) { solverJob = job; solverLog = []; solverMetrics = {}; solverPace = null; $('solver-progress-log')?.replaceChildren(); }
    const status = String(update.status || (update.active ? 'running' : 'idle')).toLowerCase();
    const terminal = /^(completed|complete|ready)$/.test(status) ? 'completed' : /^(failed|error)$/.test(status) ? 'error' : /^(cancelled|canceled)$/.test(status) ? 'cancelled' : null;
    const active = !!update.active, visible = active || !!terminal;
    if (terminal && update.restored) dismissedSolvers.add(String(update.key || `${solverJob || 'draft'}:${terminal}`));
    solverTerminalKey = terminal ? String(update.key || `${solverJob || 'draft'}:${terminal}`) : null;
    card.dataset.state = terminal || (status === 'waiting_for_gpu' || status === 'queued' ? 'waiting' : 'running');
    card.hidden = !visible || terminal === 'completed' && !openedLogs.has(solverTerminalKey) || !!(solverTerminalKey && dismissedSolvers.has(solverTerminalKey));
    card.setAttribute('aria-busy', String(active));
    if ($('solver-progress-close')) $('solver-progress-close').hidden = !terminal;
    if ($('solver-progress-open')) { $('solver-progress-open').hidden = !solverTerminalKey || !card.hidden; $('solver-progress-open').setAttribute('aria-expanded', String(!card.hidden)); }
    if (!visible) return;
    const finite = value => typeof value === 'number' && Number.isFinite(value);
    const percent = terminal === 'completed' ? 100 : finite(update.percent) ? Math.max(0, Math.min(100, update.percent)) : null;
    if (percent === null) $('solver-progress-bar')?.removeAttribute('value'); else if ($('solver-progress-bar')) $('solver-progress-bar').value = percent;
    if ($('solver-progress-title')) $('solver-progress-title').textContent = terminal === 'completed' ? 'Solver completed' : terminal === 'error' ? 'Solver failed' : terminal === 'cancelled' ? 'Solver cancelled' : 'Solver running';
    if ($('solver-progress-percent')) $('solver-progress-percent').textContent = percent === null ? '—' : `${percent.toFixed(percent < 10 ? 1 : 0)}%`;
    if ($('solver-progress-phase')) $('solver-progress-phase').textContent = [...new Set([update.phase, update.message].filter(Boolean).map(String))].join(' · ') || status.replaceAll('_', ' ');
    if (update.metrics) solverMetrics = update.metrics;
    const metrics = solverMetrics, holder = $('solver-progress-metrics');
    const number = value => finite(value) ? value.toLocaleString(undefined, {maximumFractionDigits: 2}) : null;
    const memory = value => finite(value) && value >= 0 ? `${value.toFixed(2)} GiB` : 'Not reported';
    const duration = value => !finite(value) || value < 0 ? null : value >= 3600 ? `${Math.floor(value / 3600)}h ${Math.floor(value % 3600 / 60)}m` : value >= 60 ? `${Math.floor(value / 60)}m ${Math.round(value % 60)}s` : `${Math.round(value)}s`;
    const residual = metrics.residual == null ? null : finite(metrics.residual) ? metrics.residual.toExponential(2) : typeof metrics.residual === 'object' ? Object.entries(metrics.residual).map(([key, value]) => `${key}: ${finite(value) ? value.toExponential(2) : value}`).join(' · ') : String(metrics.residual);
    if (holder) {
      holder.replaceChildren();
      const add = (label, value, used, total, hint) => {
        const row = document.createElement('div'), name = document.createElement('dt'), text = document.createElement('dd');
        name.textContent = label; text.textContent = value; if (hint) row.title = hint;
        row.append(name, text);
        if (finite(used) && finite(total) && total > 0) { const gauge = document.createElement('progress'); gauge.max = total; gauge.value = Math.max(0, Math.min(total, used)); gauge.setAttribute('aria-label', label); row.appendChild(gauge); }
        holder.appendChild(row);
      };
      // Only what this run reports. The graphics memory is of no use for a solver that runs on the processor.
      const cpu = $('solver')?.value === 'q19_octree', step = metrics.iteration, now = Date.now();
      // The time left comes from the steps seen since this page began to watch, so the start-up time does not count.
      if (!terminal && finite(step) && step > 0) { if (!solverPace || step < solverPace.step) solverPace = {step, at: now}; else if (step > solverPace.step) { solverPace.last = step; solverPace.each = (now - solverPace.at) / 1000 / (step - solverPace.step); } }
      const timeLeft = finite(metrics.total_iterations) && solverPace?.each > 0 ? 'About ' + duration((metrics.total_iterations - step) * solverPace.each) : null;
      if (number(metrics.iteration)) add('Step', `${number(metrics.iteration)}${number(metrics.total_iterations) ? ' of ' + number(metrics.total_iterations) : ''}`);
      if (duration(metrics.elapsed_s)) add('Elapsed', duration(metrics.elapsed_s));
      if (!terminal) add('Time left', timeLeft || 'Not known yet');
      if (residual) add('Residual', residual);
      if (finite(metrics.process_ram_gb)) add('Solver memory', memory(metrics.process_ram_gb), undefined, undefined, metrics.pid ? `Process ${metrics.pid}` : undefined);
      if (finite(metrics.system_ram_used_gb) && finite(metrics.system_ram_total_gb)) add('Computer memory', `${metrics.system_ram_used_gb.toFixed(0)} of ${metrics.system_ram_total_gb.toFixed(0)} GiB`, metrics.system_ram_used_gb, metrics.system_ram_total_gb);
      if (!cpu && finite(metrics.gpu_used_gb) && finite(metrics.gpu_total_gb)) add('Graphics memory', `${metrics.gpu_used_gb.toFixed(1)} of ${metrics.gpu_total_gb.toFixed(0)} GiB`, metrics.gpu_used_gb, metrics.gpu_total_gb, finite(metrics.gpu_process_gb) ? `${metrics.gpu_process_gb.toFixed(2)} GB of it by this solver` : undefined);
    }
    const normalize = entry => typeof entry === 'string' ? entry : String(entry?.message ?? entry?.text ?? entry?.line ?? '');
    const fallback = String(update.message || update.phase || '');
    const next = Array.isArray(update.log) && update.log.length ? update.log.map(normalize).filter(Boolean).slice(-80) : fallback && fallback !== solverLog.at(-1) ? [...solverLog, fallback].slice(-80) : solverLog;
    if (next.length !== solverLog.length || next.some((line, index) => line !== solverLog[index])) {
      const log = $('solver-progress-log'); if (log) {
        const pinned = !log.scrollHeight || log.scrollHeight - log.scrollTop - log.clientHeight < 30;
        const prefix = next.length >= solverLog.length && solverLog.every((line, index) => line === next[index]); if (!prefix) log.replaceChildren();
        for (const line of next.slice(prefix ? solverLog.length : 0)) { const item = document.createElement('li'); item.textContent = line; log.appendChild(item); }
        if (pinned) log.scrollTop = log.scrollHeight;
      }
      solverLog = next;
    }
  }

  // Hints for the controls whose label does not say all there is to know. The other hints are in the page itself.
  function applyTooltips() {
    const tips = {
      'model-file':'STL, OBJ or GLB. The materials of a GLB file are kept.',
      'model-projections':'The outline of the model on the domain walls shows its place and the clearances.',
      'model-widget-move':'Drag the coloured axes in the 3D view. The offsets follow.',
      'model-widget-rotate':'Drag the rings in the 3D view. The angles follow.',
      'surface-dx':'Finest cell size, at the model surface, in metres.',
      'mesh-sizing':'Use the surface cell size as given, or let mesh probes find the finest size that fits the GPU memory limit.',
      'target-vram':'Share of the GPU memory free now that this run may use, checked again before the run.',
      'build-mesh':'Create the mesh of the selected solver, to look at before running.',
      'run-solver':'Run the selected solver on this mesh. An output folder is needed.',
      'cancel-job':'Stop the mesh or the run. Files already written stay available.',
      'section-field':'A field at any position needs saved volume data; the recorded planes work without it.',
      'section-mesh':'Draws the real cell edges, without the coarse cells that finer levels cover.',
      'section-show':'Opens this plane in a flat view with zoom. It records nothing.',
      'velocity-vectors':'The inlet arrows show the set flow; the others show computed velocity on the recorded plane.',
      'output-folder':'Needed before a run. Each run makes its own dated folder in it.',
      'results-import':'Reads the files into the viewer. It starts no solver.'
    };
    for (const [id, title] of Object.entries(tips)) if ($(id)) $(id).setAttribute('title', title);
  }

  for (const choice of document.querySelectorAll('[data-result-target]')) {
    choice.addEventListener('click', () => showPane(choice.dataset.resultTarget));
    choice.addEventListener('keydown', event => {
      if (!['ArrowLeft', 'ArrowRight', 'Home', 'End'].includes(event.key)) return;
      event.preventDefault();
      const tabs = [...document.querySelectorAll('[data-result-target]')].filter(tab => !tab.hidden), at = tabs.indexOf(choice);
      const next = event.key === 'Home' ? 0 : event.key === 'End' ? tabs.length - 1 : (at + (event.key === 'ArrowRight' ? 1 : -1) + tabs.length) % tabs.length;
      tabs[next].click(); tabs[next].focus();
    });
  }
  $('view-options-open')?.addEventListener('click', () => setViewOptions($('view-options').hidden));
  $('view-options')?.addEventListener('workbench-reveal', () => { showPane('scene'); setViewOptions(true); });
  $('section-enabled')?.addEventListener('change', () => {
    if ($('section-enabled').checked && $('view-section')) { setViewOptions(true, false); $('view-section').open = true; }
  });
  $('start-model')?.addEventListener('click', () => $('model-file')?.click());
  window.addEventListener('workbench-help', () => $('aero-help')?.showModal?.());
  for (const button of document.querySelectorAll('[data-close-dialog]')) button.addEventListener('click', () => button.closest('dialog')?.close?.());
  for (const mode of ['none', 'move', 'rotate']) $(`model-widget-${mode}`)?.addEventListener('change', event => {
    if (!event.target.checked || !$('model-widget')) return;
    $('model-widget').value = mode; $('model-widget').dispatchEvent(new Event('change', {bubbles: true})); syncModelControls();
  });
  for (const mode of ['none', 'wall', 'center']) $(`symmetry-placement-${mode}`)?.addEventListener('change', event => {
    if (!event.target.checked || !$('symmetry-placement')) return;
    $('symmetry-placement').value = mode;
    $('symmetry-placement').dispatchEvent(new Event('change', {bubbles: true})); syncModelControls();
  });
  for (const id of ['boundary', 'model-widget', 'symmetry-placement']) $(id)?.addEventListener('change', syncModelControls);
  $('domain-sizing')?.addEventListener('change', syncDomainControls);
  $('solver-progress-close')?.addEventListener('click', closeSolverProgress);
  $('solver-progress-open')?.addEventListener('click', () => { showPane('scene'); openedLogs.add(solverTerminalKey); dismissedSolvers.delete(solverTerminalKey); if ($('solver-progress-overlay')) $('solver-progress-overlay').hidden = false; $('solver-progress-open').hidden = true; $('solver-progress-open').setAttribute('aria-expanded','true'); });
  $('mesh-build-close')?.addEventListener('click', closeMeshBuild);
  $('mesh-build-open')?.addEventListener('click', () => {
    if (!$('mesh-build-overlay')) return;
    openedLogs.add(buildTerminalKey); dismissedBuilds.delete(buildTerminalKey);
    $('mesh-build-overlay').hidden = false; $('mesh-build-open').hidden = true; $('mesh-build-open').setAttribute('aria-expanded', 'true');
  });
  $('model-file')?.addEventListener('change', () => selectParameters('model'));
  $('study-file')?.addEventListener('change', () => selectParameters('model'));
  for (const [id, opener] of Object.entries(openers)) $(opener)?.addEventListener('click', () => toggleCard(id));
  for (const [id, closer] of Object.entries({'viewer-info-panel': 'viewer-info-close', 'mesh-notice': 'mesh-notice-close', 'viewer-message': 'viewer-message-close'})) {
    $(closer)?.addEventListener('click', () => { if (id === 'viewer-message') closeMessage(); else setCard(id, false); $(openers[id])?.focus({preventScroll: true}); });
  }
  document.addEventListener('keydown', event => {
    const modalVisible = $('viewer-message') && !$('viewer-message').hidden;
    if (modalVisible && event.key === 'Tab') {
      const controls = [$('job-message'), $('mesh-proposal-apply'), $('viewer-message-diagnostic'), $('viewer-message-close')].filter(control => control && !control.hidden && !control.disabled);
      const index = controls.indexOf(document.activeElement);
      const next = index < 0 ? 0 : (index + (event.shiftKey ? -1 : 1) + controls.length) % controls.length;
      controls[next]?.focus({preventScroll: true}); event.preventDefault(); return;
    }
    if (event.key !== 'Escape') return;
    if (modalVisible) { closeMessage(); $('viewer-message-open')?.focus(); event.preventDefault(); return; }
    const visible = cards.find(id => $(id) && !$(id).hidden);
    if (visible) { setCard(visible, false); $(openers[visible])?.focus(); event.preventDefault(); }
  });
  if (typeof MutationObserver !== 'undefined') {
    const observer = new MutationObserver(refreshNotices);
    for (const id of ['mesh-details', 'job-message']) if ($(id)) observer.observe($(id), {childList: true, characterData: true, subtree: true, attributes: true, attributeFilter: ['hidden']});
  }
  let optionsWere = null; try { optionsWere = window.localStorage.getItem('aero-view-options'); } catch {}
  setViewOptions(optionsWere === 'open', false);
  syncModelControls();
  applyTooltips();
  refreshNotices();
  window.LudwigAeroLayout = {selectParameters, setViewOptions, refreshNotices, showMessage, closeMessage, clearMessage, setMeshBuildProgress, setSolverProgress, syncModelControls};
})();
