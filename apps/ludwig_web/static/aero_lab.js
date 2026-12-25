"use strict";

/* Aero Lab's browser workbench. Source geometry stays local until it is
   converted to STL and uploaded; build-only solver artifacts are authoritative
   for the actual domain and lattice. */
(() => {
  const $ = id => document.getElementById(id);
  const finite = value => value!==null&&value!==undefined&&value!==''&&Number.isFinite(Number(value));
  const fmt = value => finite(value) ? Number(value).toLocaleString(undefined, {maximumFractionDigits: 2}) : "—";
  const colorStops = [[34,83,151],[41,148,190],[95,204,193],[238,215,119],[233,132,79],[166,57,68]];
  const activeStatuses = new Set(['meshing','sizing','mesh_sizing','waiting_for_gpu','running','queued','starting']);
  const jobStorageKey = 'ludwig:aero-lab:last-job';
  const jobIdPattern = /^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$/i;
  const state = {engine:null,scene:null,camera:null,source:null,sourceBounds:null,modelId:null,
    jobId:null,job:null,amr:null,amrUrl:null,surface:null,lastSurfaceAt:0,lastSurfaceKey:null,
    mode:"geometry",sceneObjects:[],pollTimer:null,cuts:[],capabilities:null,uploading:false,
    importing:false,renderQueued:false,selectedCut:"",cutRenderKey:null,draftDirty:false,activeConfig:null,
    resumePending:false,resumeDraftEdited:false,sourceModelId:null,labels:[],frame:null,
    vectorKey:null,vectorData:null,vectorLoading:false,vectorError:''};
  let inspector=null,modelTools=null,resultBrowser=null,referenceTools=null;
  state.meshVisible=true;state.liveResults=true;

  function message(text, error=false) {
    const node=$('model-state');node.textContent=text;node.classList.toggle('error',error);
    node.classList.toggle('success',!error&&Boolean(state.modelId));
  }
  function progress(text,status) {
    $('job-message').textContent=text||'';
    const chip=$('job-state'),name=status||'No case yet';
    chip.textContent=name.charAt(0).toUpperCase()+name.slice(1);chip.hidden=!status;
    chip.className='chip'+(/fail|refused|error|unavailable|offline|above/i.test(name)?' failed':/^(mesh ready|completed|study ready|saved)/i.test(name)?' ok':
      /chang|needs|check|cancel|historical/i.test(name)?' warning':/mesh|run|queue|wait|start|siz|resum|load/i.test(name)?' live':'');
    window.LudwigAeroLayout?.refreshNotices();
  }
  function jobLink(id) {
    const url=new URL(window.location.href);url.searchParams.set('job',id);return url;
  }
  function persistJob(id) {
    if(!jobIdPattern.test(id))return;
    const url=jobLink(id),link=$('case-link');link.href=url.href;link.hidden=false;
    try{window.localStorage.setItem(jobStorageKey,id);}catch{}
    try{window.history.replaceState(null,'',url.pathname+url.search+url.hash);}catch{}
  }
  function clearPersistedJob() {
    $('case-link').hidden=true;$('case-link').removeAttribute('href');resultBrowser?.render(null);window.LudwigAeroLayout?.setSolverProgress?.({active:false,status:'idle'});
    try{window.localStorage.removeItem(jobStorageKey);}catch{}
    try{const url=new URL(window.location.href);url.searchParams.delete('job');window.history.replaceState(null,'',url.pathname+url.search+url.hash);}catch{}
  }
  function storedJobId() {
    let query=null,saved=null;
    try{query=new URL(window.location.href).searchParams.get('job');}catch{}
    try{saved=window.localStorage.getItem(jobStorageKey);}catch{}
    return [query,saved].find(id=>id&&jobIdPattern.test(id))||null;
  }
  function apiUrl(value) { return typeof value==='string'&&value.startsWith('/api/aero/')?value:null; }
  async function api(path,options={}) {
    const response=await fetch(path,{cache:'no-store',...options});
    let body;
    try { body=await response.json(); } catch { throw new Error(`Service returned HTTP ${response.status} without JSON.`); }
    if(!response.ok||body?.ok===false){const error=new Error(body?.error||body?.message||`HTTP ${response.status}`);error.status=response.status;error.details=body;throw error;}
    return body;
  }
  function inputNumber(id,label,{min=-Infinity,max=Infinity,integer=false}={}) {
    const raw=$(id).value.trim(),n=Number(raw);
    if(!raw||!Number.isFinite(n)||n<min||n>max||(integer&&!Number.isInteger(n)))
      throw new Error(`Enter a valid ${label}${Number.isFinite(min)?` (at least ${min})`:''}.`);
    return n;
  }
  function transformSettings() {
    return {scale:['x','y','z'].map(a=>inputNumber('scale-'+a,'scale '+a,{min:0.00001,max:100000})),
      rotation_deg:['x','y','z'].map(a=>inputNumber('rotate-'+a,'rotation '+a,{min:-360,max:360})),
      flow_angles:[Number($('flow-alpha')?.value)||0,$('boundary').value==='symmetry'?0:Number($('flow-beta')?.value)||0],translation:['x','y','z'].map(a=>inputNumber('move-'+a,'offset '+a,{min:-10000,max:10000}))};
  }
  function symmetryPlacement(domain=null) {
    return domain ? (domain.symmetry_placement || 'wall') : ($('symmetry-placement')?.value || 'none');
  }
  // The page's controls as the request builder reads them (aero_request.js).
  const controls={value:id=>$(id)?.value??'',checked:id=>Boolean($(id)?.checked)};
  const solverChoice=()=>window.LudwigAeroRequest.SOLVERS[$('solver').value]||null;
  function requestContext() {
    return {modelId:state.modelId,reference:referenceTools?.read(),cuts:state.cuts,
      outputs:window.LudwigOutputControls?.read()||{},displayEvery:window.LudwigOutputControls?.displayEvery()||100};
  }
  function fixedSymmetryOffset(domain=null) {
    return Number(domain ? domain.symmetry_offset_y_m || 0 : $('symmetry-placement-offset-y')?.value || 0);
  }
  // The mesh request: built by aero_request.js from the controls, so each solver gets only its own settings.
  function caseSettings() {
    return window.LudwigAeroRequest.buildRequest(controls,requestContext());
  }
  function validSettings() { try {caseSettings();return true;}catch{return false;} }
  function selectedGpuBudget(job=state.job) {
    const gpu=job?.estimate?.gpu||state.capabilities?.gpu;if(gpu?.available===false)return null;
    const free=Number(job?.case?.target_vram_available_gb??gpu?.free_gb),percent=Number($('target-vram').value),safe=Number(gpu?.budget_gb);
    if(free>0&&percent>=1&&percent<=100)return Math.min(free*percent/100,safe>0?safe:Infinity);
    return finite(job?.estimate?.budget_gb)?Number(job.estimate.budget_gb):null;
  }
  function gpuFit(job) {
    if(job?.case?.solver?job.case.solver==='q19_octree':Boolean(solverChoice()?.octree))return null;
    if(job?.estimate?.measured===false&&!finite(job?.actual?.memory_gb))return null;
    const actual=job?.actual?.memory_gb,budget=selectedGpuBudget(job);
    if(finite(actual)&&finite(budget))return Number(actual)<=Number(budget);
    if(job?.estimate?.fits===null)return null;
    const memory=job?.estimate?.memory_gb;
    return finite(memory)&&finite(budget)?Number(memory)<=Number(budget):job?.estimate?.fits;
  }
  function updateBudgetGuard(job=state.job,cancel=true) {
    const over=gpuFit(job)===false,input=$('surface-dx'),budget=selectedGpuBudget(job);
    input.classList.toggle('over-budget',over);if(over)input.setAttribute('aria-invalid','true');else input.removeAttribute('aria-invalid');
    if(over){
      const key=`gpu-budget:${state.jobId||'draft'}`;
      if(state.budgetNoticeKey!==key){state.budgetNoticeKey=key;selectResultPane('scene');window.LudwigAeroLayout?.showMessage(`Above GPU budget${finite(budget)?` (${Number(budget).toFixed(2)} GB)`:''}. Use a larger surface cell size or fewer levels, or raise the GPU memory limit under Mesh. Active work is cancelled.`,{key,urgent:true,title:'Above the GPU memory limit',recovery:Boolean(state.meshProposal)});}
    }else state.budgetNoticeKey=null;
    if(!over||!cancel||!state.jobId||!activeStatuses.has(job?.status))return;
    state.budgetCancelIds||=new Set();const id=state.jobId;if(state.budgetCancelIds.has(id))return;state.budgetCancelIds.add(id);
    progress('Cancelling active work because the mesh exceeds the selected GPU budget.','Above GPU budget');
    api(`/api/aero/jobs/${encodeURIComponent(id)}/cancel`,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({reason:'gpu_budget_exceeded'})})
      .then(result=>{if(state.jobId===id){renderJob(result);pollJob(id);}})
      .catch(error=>{state.budgetCancelIds.delete(id);if(state.jobId===id)progress(`Could not cancel oversized work: ${error.message}`,'Cancellation failed');});
  }
  function canRun() {
    const s=state.job?.status;
    const actual=state.job?.actual,openMode=$('geometry-handling')?.value==='two_sided_open';
    const qualityAllows=actual?.quality?.runnable!==false||(openMode&&actual?.run_blocked_by_geometry===true&&actual?.run_blocked_by_mesh_quality!==true);
    return Boolean(state.jobId&&!state.draftDirty&&!state.surfaceRefinementPending&&!modelTools?.isInteracting()&&validSettings()&&s==='mesh_ready'&&gpuFit(state.job)!==false&&
      actual?.run_blocked_by_mesh_quality!==true&&qualityAllows&&!state.outputStorageBlocked);
  }
  let outputEstimateTimer=null,outputEstimateKey='',outputEstimateSerial=0;
  function scheduleOutputEstimate(){
    const host=$('output-controls');if(!host)return;
    let node=$('output-storage-estimate');if(!node){node=document.createElement('p');node.id='output-storage-estimate';node.className='hint';node.setAttribute('role','status');host.appendChild(node);}
    if(state.job?.case?.solver!=='q19_octree'||!state.job?.actual||!state.jobId){node.textContent='';state.outputStorageBlocked=false;outputEstimateKey='';return;}
    let outputs,every,steps;try{outputs=window.LudwigOutputControls.read();every=window.LudwigOutputControls.displayEvery();steps=inputNumber('steps','solver steps',{min:8,max:1000000,integer:true});}catch{node.textContent='Complete output options to estimate storage.';state.outputStorageBlocked=false;outputEstimateKey='';return;}
    const id=state.jobId,key=JSON.stringify([id,outputs,every,steps,state.job.actual?.octree?.reports?.wall_sample_count]);if(key===outputEstimateKey)return;
    outputEstimateKey=key;state.outputStorageBlocked=false;const serial=++outputEstimateSerial;clearTimeout(outputEstimateTimer);
    node.textContent='Checking estimated output storage…';
    outputEstimateTimer=setTimeout(async()=>{try{
      const data=await api(`/api/aero/jobs/${encodeURIComponent(id)}/output-estimate`,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({outputs,display_every:every,steps})});
      if(serial!==outputEstimateSerial||id!==state.jobId)return;
      if(!data.available){node.textContent='Output storage cannot be estimated until the mesh is ready.';return;}
      const gb=value=>`${(Number(value)/1e9).toFixed(2)} GB`;
      state.outputStorageBlocked=Boolean(data.blocked);
      node.textContent=`D3Q19 output: every ${data.every} iterations, approximately ${data.frames} frames; ${gb(data.vtk_bytes_per_frame)} ParaView and ${gb(data.native_bytes_per_frame)} native data per frame. ${data.sample_count_exact?'Measured wall-sample count.':'Wall-sample count estimated; disk sufficiency is not verified.'} Forecast ${gb(data.forecast_bytes)} including up to ${gb(data.checkpoint_peak_bytes)} checkpoints and a ${gb(data.reserve_bytes)} reserve; excludes cut planes, facet VTK, images and other files. ${data.checkpoint_size_exact?'':'Checkpoint size not verified. '}${data.volume_vtk?'Volume VTK is extra and can be very large. ':''}${data.available_bytes==null?'Free disk space not verified.':`${gb(data.available_bytes)} free now.`} ${data.blocked?'Not enough space for surface frames, the final checkpoint and reserve. Increase output interval or select another disk.':data.available_bytes!=null&&data.forecast_bytes>data.available_bytes?'Forecast exceeds free space; select another disk or reduce outputs.':''}`;
      node.classList.toggle('warning',state.outputStorageBlocked||data.available_bytes!=null&&data.forecast_bytes>data.available_bytes);updateActions();
    }catch(error){if(serial===outputEstimateSerial){node.textContent=`Output storage not verified: ${error.message}`;state.outputStorageBlocked=false;updateActions();}}},350);
  }
  // The result bar: which case is shown and what it holds. The tabs offer only what exists.
  function updateResultViewStatus(){
    const node=$('results-view-status');if(!node)return;
    const surface=state.importedResults?state.importedSurface:state.surface,cuts=state.job?.artifacts?.cuts||[];
    const parts=[],details=[],pane=$('result-pane')?.value||'scene';
    if(state.importedResults)parts.push(`Read from ${state.importedResults.name||'saved files'}`);
    if(surface){parts.push(`Surface field${finite(surface.step)?` of step ${fmt(surface.step)}`:''}`);details.push(surface.representation==='wall_samples'?`${surface.count.toLocaleString()} wall samples, ${surface.missing.toLocaleString()} without a value`:'Averages over the model triangles');}
    else if(state.job?.artifacts?.surface_latest)parts.push('Surface field available');
    if(cuts.length)parts.push(`${cuts.length} recorded plane${cuts.length===1?'':'s'}`);
    if(state.surfaceError){parts.push('The newest surface could not be read');details.push(state.surfaceError);}
    if(state.jobId&&(state.draftDirty||state.surfaceRefinementPending))parts.push(surface||cuts.length?'Results of the saved run; the set-up has changed since':'The set-up has changed since this mesh');
    node.textContent=parts.length?parts.join(' · '):state.amr?'Mesh created, no results yet':state.modelId?'No mesh yet':'';
    node.title=[node.textContent,...details].filter(Boolean).join('. ');
    const name=state.originalFile?.name?.replace(/\.[^.]+$/,'')||(state.modelId?$('study-name').value:'');
    $('case-name').textContent=state.importedResults?'Saved results':name||'No model loaded';
    $('tab-cuts').hidden=!cuts.length&&!$('section-enabled').checked&&pane!=='cuts';
    $('surface-field-pick').hidden=!(state.mode==='surface'&&!state.importedResults);
    $('viewer-start').hidden=Boolean(state.source||state.modelId||state.importing||state.importedResults||state.resumePending);
  }
  // Explain the existing run guard. A review never submits or changes a case.
  let pinnedSetup=null,reviewFrame=null;
  function runReview() {
    const job=state.job, status=job?.status, stale=state.draftDirty||state.surfaceRefinementPending;
    let config=null,reason="";
    try {config=caseSettings();} catch(err){reason=err.message;}
    const missingFolder=!config?.outputs?.folder?.trim();
    const blocked=$('run-solver').disabled||missingFolder;
    let advice;
    if(state.uploading||state.importing)advice=["Loading the model…"];
    else if(activeStatuses.has(status))advice=[status==='waiting_for_gpu'?"Waiting for the GPU.":""];
    else if(!$('run-solver').disabled&&missingFolder)advice=["Choose an output folder first.","outputs","Choose folder"];
    else if(!blocked)advice=["The mesh is ready to run."];
    else if(modelTools?.isInteracting())advice=["Finish moving the model."];
    else if(!state.modelId)advice=["Load a model or open a study."];
    else if(reason)advice=[reason];
    else if(stale)advice=["The set-up has changed. It needs a new mesh."];
    else if(gpuFit(job)===false)advice=["This mesh is above the GPU memory limit.","mesh","Change mesh"];
    else if(state.jobId&&state.refusedJobId===state.jobId&&status==='mesh_ready')advice=["The run was refused; the message is above the view. Create the mesh again or change the set-up."];
    else if(job?.actual?.run_blocked_by_geometry&&!job.actual.run_blocked_by_mesh_quality&&status==='mesh_ready')advice=["The surface of the model is open or its faces disagree. Repair the model, or allow it under Surface handling.","model","Surface handling"];
    else if(job?.actual?.run_blocked_by_mesh_quality||job?.actual?.quality?.runnable===false&&status==='mesh_ready'&&!state.outputStorageBlocked)advice=["The mesh check found a problem. See Mesh details above the view.","mesh","Change mesh"];
    else if(state.outputStorageBlocked)advice=["The saved files do not fit on the disk.","outputs","Change files"];
    else if(!state.jobId||status!=='mesh_ready')advice=[status==='completed'?"The run is complete. A new run starts from a new mesh.":status==='failed'||status==='mesh_failed'?"The last job failed. See the log above the view.":""];
    else advice=["Check the solver and the mesh details."];
    const value=(id,unit="")=>$(id).value?$(id).value+unit:"—";
    const current=!stale&&state.jobId&&job;
    const memory=current?(job.actual?.memory_gb??(job.estimate?.measured===false?null:job.estimate?.memory_gb)):null;
    const budget=solverChoice()?.octree?null:selectedGpuBudget(current||null);
    const fields={
      Model:state.originalFile?.name||state.modelId||"None",
      Solver:$('solver').selectedOptions[0]?.textContent.trim()||"—",
      Boundary:$('boundary').selectedOptions[0]?.textContent.trim()||"—",
      ...(solverChoice()?.thermal?{Mach:value("flow-mach"),Temperature:value("flow-temperature"," K")}:{Speed:value("velocity"," m/s")}),"Density":value("density"," kg/m³"),
      "Angle / sideslip":value("flow-alpha","°")+" / "+($("boundary").value==="symmetry"?"0°":value("flow-beta","°")),
      "Surface cell":value("surface-dx"," m"),Levels:value("levels"),
      Steps:value("steps"),"Cut planes":state.cuts.length?String(state.cuts.length):"Default midplanes",
      Cells:current?fmt(job.actual?.cells??job.estimate?.cells):"—",
      [current&&finite(job.actual?.memory_gb)?"Memory":"Estimated memory"]:finite(memory)?fmt(memory)+" GB":"—",
      ...(!solverChoice()?.octree?{"GPU memory limit":finite(budget)?fmt(budget)+" GB":"Unknown"}:{})
    };
    return {checked:new Date().toISOString(),ready:!blocked,notes:advice[0],step:advice[1],action:advice[2],
      fields,settings:config,jobStatus:status||null,meshOutdated:Boolean(stale)};
  }
  // One line per closed section, so the whole set-up can be read without opening anything.
  function summaries(){
    const value=id=>$(id).value,picked=id=>$(id).selectedOptions[0]?.textContent.trim()||'',choice=solverChoice(),beta=Number(value('flow-beta'));
    const thermal=choice?.thermal,folder=$('output-folder')?.value.trim(),planes=state.cuts.length;
    const text={
      model:state.originalFile?.name||(state.modelId?value('study-name'):'No model'),
      flow:`${thermal?'Mach '+value('flow-mach'):value('velocity')+' m/s'} · α ${value('flow-alpha')||0}°${beta?` · β ${beta}°`:''}`,
      domain:`${picked('boundary')} · ${['upstream','downstream','lateral','height'].map(value).join(' / ')} m`,
      mesh:`${choice?.gpu&&value('mesh-sizing')==='vram'?`Fit in ${value('target-vram')} % of the GPU memory`:value('surface-dx')+' m'} · ${value('levels')} level${value('levels')==='1'?'':'s'}`,
      run:`${fmt(value('steps'))} steps · ${planes?planes+' plane'+(planes===1?'':'s'):'midplanes'}`,
      outputs:folder?`${picked('output-profile')} · ${folder.split(/[\\/]/).filter(Boolean).at(-1)}`:'No folder chosen'};
    for(const [name,line] of Object.entries(text)){const node=$('summary-'+name);if(node&&node.textContent!==line){node.textContent=line;node.title=line;}}
    // The mesh figures appear with the first figure; the fit colours the memory.
    for(const id of ['metric-triangles','metric-cells','metric-memory','metric-budget'])$(id).parentElement.hidden=$(id).textContent==='—'||(id==='metric-budget'&&$('metric-cells').textContent==='—');
    $('metric-memory-item').title=$('metric-fit').textContent;$('metric-memory-item').classList.toggle('over',$('metric-fit').dataset.fit==='bad');
  }
  function showReview(){
    reviewFrame=null;summaries();
    const r=runReview(),status=$('case-status'),next=$('case-action');
    status.dataset.ready=String(r.ready);
    if(status.textContent!==r.notes)status.textContent=r.notes;
    status.parentElement.hidden=!r.notes&&!r.step;
    next.hidden=!r.step;
    if(r.step){next.textContent=r.action;next.onclick=()=>window.LudwigAeroLayout?.selectParameters(r.step,{outputs:"output-folder",model:"geometry-handling"}[r.step]||"surface-dx");}
    const box=$('case-summary');box.textContent='';
    let count=0;
    for(const key of new Set([...Object.keys(r.fields),...Object.keys(pinnedSetup?.fields||{})])){
      const cell=document.createElement('div'),label=document.createElement('span'),value=document.createElement('strong');
      label.textContent=key;value.textContent=r.fields[key]??"—";cell.append(label,value);
      if(pinnedSetup&&pinnedSetup.fields[key]!==r.fields[key]){
        count++;cell.dataset.changed='true';const before=document.createElement('small');
        before.textContent='Was '+(pinnedSetup.fields[key]??"—");cell.append(before);
      }
      box.append(cell);
    }
    $('case-pin').textContent=pinnedSetup?'Pin this one instead':'Pin set-up';
    $('case-clear').hidden=!pinnedSetup;
    $('case-diff').textContent=pinnedSetup?count+(count===1?' value has':' values have')+' changed since '+new Date(pinnedSetup.checked).toLocaleTimeString()+
      (!count&&JSON.stringify(r.settings)!==JSON.stringify(pinnedSetup.settings)?', but settings not listed here differ.':'.'):'Pin a set-up to see what you change after it.';
  }
  $('case-pin').onclick=()=>{pinnedSetup=JSON.parse(JSON.stringify(runReview()));showReview();};
  $('case-clear').onclick=()=>{pinnedSetup=null;showReview();};
  $('case-report').onclick=()=>{
    const report={format:"OpenAeroLab run review",version:1,current:runReview(),reference:pinnedSetup};
    const link=document.createElement("a");
    link.href=URL.createObjectURL(new Blob([JSON.stringify(report,null,2)],{type:"application/json"}));
    link.download="aero-run-review.json";link.click();setTimeout(()=>URL.revokeObjectURL(link.href),1000);
  };
  function scheduleReview(){
    if(reviewFrame===null)reviewFrame=requestAnimationFrame(showReview);
  }
  document.addEventListener("change",scheduleReview);
  document.addEventListener("input",scheduleReview);
  // The start page links here with #study. The study it names comes before the case of the last visit.
  let studyLinked=window.location?.hash==="#study";
  function openStudyLink(){
    if(window.location?.hash!=="#study")return;
    window.history?.replaceState?.(null,"",window.location.pathname+window.location.search);
    window.LudwigAeroStudies?.openLinked();
  }
  window.addEventListener('hashchange',openStudyLink);
  window.addEventListener('load',openStudyLink);
  function updateActions() {
    scheduleReview();
    const requestedEdge=Number($('surface-triangle-max-edge-mm')?.value)/1000,builtEdge=Number(state.activeConfig?.surface_triangle_max_edge_m)||0;
    state.surfaceRefinementPending=Boolean(state.jobId&&state.activeConfig?.solver!=='q19_octree'&&requestedEdge>0&&Math.abs(requestedEdge-builtEdge)>1e-10*Math.max(1,requestedEdge,builtEdge));
    $('model-file').disabled=state.importing||state.uploading;
    $('build-mesh').disabled=state.importing||state.uploading||!validSettings()||activeStatuses.has(state.job?.status)||Boolean($('solver').selectedOptions[0]?.disabled);
    $('run-solver').disabled=!canRun()||state.uploading;
    $('cancel-job').disabled=!state.jobId||!activeStatuses.has(state.job?.status);
    const meshing=['meshing','sizing','mesh_sizing'].includes(state.job?.status);
    $('build-mesh').textContent=meshing?'Creating mesh…':'Create mesh';
    // One button at a time: cancel what is active, run a mesh that is current, else create the mesh.
    // A mesh that cannot be run, or was refused, leaves Create mesh in place.
    const jobActive=activeStatuses.has(state.job?.status),mayRun=canRun()||state.outputStorageBlocked||Boolean(modelTools?.isInteracting())||!validSettings();
    const runNext=!jobActive&&state.job?.status==='mesh_ready'&&!state.draftDirty&&!state.surfaceRefinementPending&&mayRun&&state.refusedJobId!==state.jobId;
    $('cancel-job').hidden=!jobActive||!state.jobId;$('run-solver').hidden=!runNext;$('build-mesh').hidden=runNext||!$('cancel-job').hidden;
    $('run-progress').hidden=!jobActive;
    if($('model-widget'))$('model-widget').disabled=state.importing||state.uploading||activeStatuses.has(state.job?.status)||!state.modelId||Boolean(state.importedResults);
    updateModelAppearance();
    window.LudwigAeroLayout?.syncModelControls?.();updateResultViewStatus();
    if(modelTools&&state.modelToolJobActive!==jobActive){state.modelToolJobActive=jobActive;queueRender();}
  }
  function clearMeshProposal(){state.meshProposal=null;if($('mesh-proposal-apply'))$('mesh-proposal-apply').hidden=true;if($('mesh-proposal-note'))$('mesh-proposal-note').hidden=true;}
  function invalidateMesh() {
    clearMeshProposal();
    if(state.resumePending){
      state.resumeDraftEdited=true;state.draftDirty=true;
      progress('The set-up changed while the saved case is loading. Its results stay available.','Set-up changed');
      updateActions();queueRender();return;
    }
    if(activeStatuses.has(state.job?.status)){
      state.draftDirty=true;progress('The current job continues. The changed settings need a new mesh.','Set-up changed');
      updateActions();queueRender();return;
    }
    const hasFields=Boolean(state.surface||state.importedResults||state.job?.artifacts?.surface_latest||state.job?.artifacts?.cuts?.length);
    if(state.jobId&&state.modelId&&state.modelId===state.activeConfig?.model_id&&hasFields){
      // Editing a draft must not destroy the only route back to its saved run.
      // Keep field data, authoritative placement and the case link until the
      // user explicitly creates another mesh or opens another study.
      state.draftDirty=true;state.mode='geometry';syncViewButtons();
      progress('The set-up has changed. The results of the saved run stay in view; create a new mesh to apply the changes.','Set-up changed');
      updateBudgetGuard(null,false);updateActions();queueRender();return;
    }
    if(state.jobId){state.jobId=null;state.job=null;state.amr=null;state.amrUrl=null;state.surface=null;state.lastSurfaceKey=null;state.cutRenderKey=null;state.activeConfig=null;state.draftDirty=false;
      if(state.inspector){state.inspector.data=null;state.inspector.key=null;state.inspector.loading=false;state.inspector.error='';}
      clearPersistedJob();clearTimeout(state.pollTimer);
      $('metric-cells').textContent='—';$('metric-memory').textContent='—';$('metric-fit').textContent='Create a mesh';
      $('mesh-details').hidden=true;progress('Settings changed. Create the mesh again before running.','Needs a new mesh');
      $('job-progress').value=0;$('cut-image').hidden=true;}
    updateBudgetGuard(state.job,false);updateActions();queueRender();
  }

  function boundsOf(triangles) {
    const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
    for(let i=0;i<triangles.length;i+=3)for(let a=0;a<3;a++){
      const v=triangles[i+a];if(!Number.isFinite(v))continue;
      lo[a]=Math.min(lo[a],v);hi[a]=Math.max(hi[a],v);
    }
    if(lo.some(v=>!Number.isFinite(v)))throw new Error('Model has no finite triangle vertices.');
    return {min:lo,max:hi,center:lo.map((v,a)=>(v+hi[a])/2)};
  }
  function transformedPoint(x,y,z,t,center) {
    x=(x-center[0])*t.s[0];y=(y-center[1])*t.s[1];z=(z-center[2])*t.s[2];
    let next=y*t.cx-z*t.sx;z=y*t.sx+z*t.cx;y=next;
    next=x*t.cy+z*t.sy;z=-x*t.sy+z*t.cy;x=next;
    next=x*t.cz-y*t.sz;y=x*t.sz+y*t.cz;x=next;
    if(t.flow){const p=window.LudwigAeroReference?.multiply(window.LudwigAeroReference.rotation(t.flow),[x,y,z]);if(p)[x,y,z]=p;}
    return [x+t.d[0],y+t.d[1],z+t.d[2]];
  }
  function transformMath() {
    return rotationMath(transformSettings());
  }
  function rotationMath(p,flow=null) {
    const r=(p.rotation_deg||[0,0,0]).map(v=>v*Math.PI/180);
    return {flow:flow||(p.flow_angles?{alpha:p.flow_angles[0],beta:p.flow_angles[1]}:null),s:p.scale,d:p.translation,cx:Math.cos(r[0]),sx:Math.sin(r[0]),cy:Math.cos(r[1]),sy:Math.sin(r[1]),cz:Math.cos(r[2]),sz:Math.sin(r[2])};
  }
  function previewFrame() {
    if(!state.source)return null;
    const raw=state.source,p=transformSettings(),t=rotationMath(p),center=state.sourceBounds.center;
    // Keep the domain fixed when the user places the body. The native mesher
    // centers/scales/rotates the shape first, then applies placement separately.
    t.d=[0,0,0];
    const n=raw.length/9,out=new Float32Array(raw.length);
    let cursor=0;
    for(let tri=0;tri<n;tri++)for(let v=0;v<3;v++){
      const k=tri*9+v*3,p=transformedPoint(raw[k],raw[k+1],raw[k+2],t,center);
      out.set(p,cursor);cursor+=3;
    }
    const shape=out.subarray(0,cursor),boundary=$('boundary').value,ground=boundary==='ground';
    if(ground)for(let i=0;i<shape.length;i+=3){const y=shape[i+1];shape[i+1]=shape[i+2];shape[i+2]=-y;}
    const body=boundsOf(shape),ext=body.max.map((v,i)=>v-body.min[i]);
    const clearance=id=>Math.max(.02,Number($(id).value)||.02);
    let up=clearance('upstream'),down=clearance('downstream'),lat=clearance('lateral'),height=clearance('height');
    const placement=symmetryPlacement(),centeredSymmetry=boundary==='symmetry'&&placement==='center',fixedSymmetry=boundary==='symmetry'&&placement==='none';
    const occupiedY=fixedSymmetry?Math.max(0,body.max[1]+fixedSymmetryOffset()+p.translation[1]):centeredSymmetry?ext[1]/2:ext[1];
    const dims=[ext[0]+up+down,occupiedY+(boundary==='free_air'?2*lat:ground?height:lat),ext[2]+2*(ground?lat:height)];
    const sizing=$('domain-sizing')?.value||'minimum';
    const domainX=Number($('domain-x-offset')?.value)||0,relativeX=p.translation[0]-domainX,required=dims.slice();
    if(sizing!=='fixed')required[0]+=2*Math.abs(relativeX);
    const coarse=Math.max(.00001,Number($('surface-dx').value)||.01)*2**(Math.max(1,Number($('levels').value)||1)-1);
    const octree=$('solver').value==='q19_octree',minimumCells=octree?2:32;
    let target=required.slice();
    if(sizing==='proportions'){
      const ratio=['x','y','z'].map(axis=>Math.max(.000001,Number($('domain-ratio-'+axis)?.value)||1));
      if(boundary==='symmetry')ratio[1]=.5*Math.min(ratio[0],ratio[2]);
      const factor=Math.max(...required.map((size,axis)=>Math.max(size,minimumCells*coarse)/ratio[axis]));target=ratio.map(value=>value*factor);
    }else if(sizing==='minimum'&&boundary==='symmetry'){
      const floor=minimumCells*coarse,minimumY=Math.max(required[1],floor);
      target=[Math.max(required[0],floor,2*minimumY),0,Math.max(required[2],floor,2*minimumY)];target[1]=.5*Math.min(target[0],target[2]);
    }else if(sizing==='minimum')target=required.map(size=>size<minimumCells*coarse*(octree?1:1+1e-10)?(octree?2:40)*coarse:size);
    if(sizing==='proportions'||sizing==='minimum'&&boundary==='symmetry'){
      const block=(octree?2:8)*coarse;
      const blockCeil=value=>{const nearest=Math.round(value),tolerance=2**(Math.floor(Math.log2(Math.max(1,Math.abs(nearest))))-22);return Math.ceil(Math.abs(value-nearest)<=tolerance?nearest:value);};
      if(boundary==='symmetry'){const nx=Math.max(octree?2:8,2*blockCeil(target[0]/(2*block))),nz=Math.max(octree?2:8,2*blockCeil(target[2]/(2*block)));target=[nx*block,.5*Math.min(nx,nz)*block,nz*block];}
      else target=target.map(size=>Math.max(octree?1:4,blockCeil(size/block))*block);
    }
    const extra=target.map((size,axis)=>Math.max(0,size-dims[axis]));
    up+=extra[0]/2;down+=extra[0]/2;if(ground)height+=extra[1];else lat+=extra[1]/(boundary==='free_air'?2:1);
    if(ground)lat+=extra[2]/2;else height+=extra[2]/2;
    for(let axis=0;axis<3;axis++)dims[axis]+=extra[axis];
    const offset=[up-body.min[0]-domainX,boundary==='free_air'?dims[1]/2-body.center[1]:fixedSymmetry?fixedSymmetryOffset():centeredSymmetry?-body.center[1]:-body.min[1],dims[2]/2-body.center[2]];
    const move=ground?[p.translation[0],p.translation[2],-p.translation[1]]:p.translation;
    for(let i=0;i<3;i++)offset[i]+=move[i];
    for(let i=0;i<shape.length;i++)shape[i]+=offset[i%3];
    return {triangles:shape,body:boundsOf(shape),domain:{min:[0,0,0],max:dims},bodyOrigin:offset,boundary,ground,config:{transform:p,flow:{alpha:p.flow_angles[0],beta:p.flow_angles[1]},domain:{boundary,symmetry_placement:placement,symmetry_offset_y_m:fixedSymmetryOffset(),x_offset_m:domainX,sizing:$('domain-sizing')?.value||'minimum'}}};
  }
  function previewTriangles() {return previewFrame()?.triangles||null;}
  function binaryStl(triangles) {
    const count=triangles.length/9,buffer=new ArrayBuffer(84+count*50),view=new DataView(buffer);
    const title=new TextEncoder().encode('Aero Lab source geometry');new Uint8Array(buffer,0,title.length).set(title);
    view.setUint32(80,count,true);
    for(let i=0;i<count;i++){
      const j=i*9,base=84+i*50,ax=triangles[j+3]-triangles[j],ay=triangles[j+4]-triangles[j+1],az=triangles[j+5]-triangles[j+2],
        bx=triangles[j+6]-triangles[j],by=triangles[j+7]-triangles[j+1],bz=triangles[j+8]-triangles[j+2],
        nx=ay*bz-az*by,ny=az*bx-ax*bz,nz=ax*by-ay*bx,l=Math.hypot(nx,ny,nz)||1;
      for(let a=0;a<3;a++)view.setFloat32(base+4*a,[nx/l,ny/l,nz/l][a],true);
      for(let k=0;k<9;k++)view.setFloat32(base+12+4*k,triangles[j+k],true);
    }
    return buffer;
  }
  function readBinaryStl(buffer) {
    const view=new DataView(buffer);if(view.byteLength<84)throw new Error('Stored model STL is incomplete.');
    const count=view.getUint32(80,true);
    if(!count||count>1_000_000||84+count*50>view.byteLength)throw new Error('Stored model STL has invalid triangle data.');
    const triangles=new Float32Array(count*9);
    for(let i=0;i<count;i++)for(let k=0;k<9;k++)triangles[i*9+k]=view.getFloat32(84+i*50+12+k*4,true);
    return triangles;
  }
  async function loadStoredModel(modelId) {
    if(state.source&&state.sourceModelId===modelId){await restoreOriginalSource(modelId);return;}
    state.sourceModelId=modelId;
    try{
      const response=await fetch(`/api/aero/models/${encodeURIComponent(modelId)}/file`,{cache:'no-store'});
      if(!response.ok)throw new Error(`HTTP ${response.status}`);
      const source=readBinaryStl(await response.arrayBuffer());
      if(state.modelId!==modelId)return;
      state.source=source;state.sourceBounds=boundsOf(source);
      await restoreOriginalSource(modelId);
      refitCamera();queueRender();
    }catch(error){console.warn('Stored model preview unavailable:',error);}
  }
  async function restoreOriginalSource(modelId) {
    if(state.modelId!==modelId)return;
    const original=state.originalFile;
    // Reopening the same study resets originalFile. A remembered model ID alone
    // must never suppress retrieval of its retained GLB asset.
    if(state.sourceAssetModelId===modelId&&original&&state.sourceAssetFile===original){
      await modelTools?.refreshSource(original,{retry:true});updateModelAppearance();return;
    }
    const pending=state.sourceAssetRequest;
    if(pending?.modelId===modelId&&pending.original===original)return pending.promise;
    const request={modelId,original,promise:null};state.sourceAssetRequest=request;
    request.promise=(async()=>{
      try{
        let file=original;
        if(!/\.glb$/i.test(file?.name||'')){
          const response=await fetch(`/api/aero/models/${encodeURIComponent(modelId)}/source`,{cache:'no-store'});
          if(response.status!==404){
            if(!response.ok)throw new Error(`HTTP ${response.status}`);
            const asset=await response.json();
            const binary=atob(asset.data),bytes=new Uint8Array(binary.length);for(let i=0;i<binary.length;i++)bytes[i]=binary.charCodeAt(i);
            file=new File([bytes],asset.name,{type:asset.media_type});
          }
        }
        if(state.modelId!==modelId||state.sourceAssetRequest!==request)return;
        state.originalFile=file||null;state.sourceAssetModelId=modelId;state.sourceAssetFile=file||null;
        await modelTools?.refreshSource(file||null,{retry:true});
        if(state.modelId===modelId){updateModelAppearance();queueRender();}
      }catch(error){
        if(state.modelId===modelId){state.modelToolStatus=`Original model appearance could not be restored: ${error.message}. Reopen the study to retry.`;updateModelAppearance();updateLabels();}
        console.warn('Original model appearance unavailable:',error);
      }finally{if(state.sourceAssetRequest===request)state.sourceAssetRequest=null;}
    })();
    return request.promise;
  }
  function updateModelAppearance(info) {
    const option=Array.from($('model-appearance')?.options||[]).find(o=>o.value==='glb');
    if(option)option.disabled=!/\.glb$/i.test(state.originalFile?.name||'');
    if(info)state.modelToolStatus=info.loading?'Loading original GLB materials and textures…':info.ready?'Original GLB materials and textures are available. Selecting GLB appearance switches to geometry; Surface displays computed fields.':info.error||'Original GLB appearance requires the original GLB file. Load the GLB file again under Model if it was not retained.';
  }
  // Put a saved case (a study or a job) into the controls. A setting the case does not carry keeps its current
  // value; a solver Aero Lab no longer offers leaves the current solver selected and says so.
  function hydrateCase(caseInfo) {
    const set=(id,value)=>{if(value!==undefined&&value!==null&&$(id))$(id).value=String(value);};
    state.flowBeforeThermal=null;   // the case's own speed and sound speed are the inputs from here on
    const transform=caseInfo.transform||{},resolved=caseInfo.domain||{},domain=(resolved.sizing||'minimum')!=='fixed'?(caseInfo.requested_domain||caseInfo.domain_adjustment?.requested_domain||resolved):resolved,flow=caseInfo.flow||{};
    const choice=window.LudwigAeroRequest.choiceOf(caseInfo.solver,caseInfo.lattice);
    if(choice&&!Array.from($('solver').options).find(option=>option.value===choice)?.disabled)$('solver').value=choice;
    else window.LudwigAeroLayout?.showMessage(`This case was saved with the solver "${caseInfo.solver}", which Aero Lab does not offer on this machine. The solver selected now is used instead; its saved results stay available, and a new mesh is needed to run.`,{urgent:true,title:'Solver not available'});
    for(let i=0;i<3;i++){
      const axis=['x','y','z'][i];set('scale-'+axis,transform.scale?.[i]);
      set('rotate-'+axis,transform.rotation_deg?.[i]);set('move-'+axis,transform.translation?.[i]);
    }
    for(const key of ['upstream','downstream','lateral','height'])set(key,domain[key]);
    set('domain-x-offset',domain.x_offset_m??resolved.x_offset_m??0);
    set('domain-sizing',domain.sizing||'minimum');for(let axis=0;axis<3;axis++)set('domain-ratio-'+['x','y','z'][axis],domain.proportions?.[axis]??1);
    set('boundary',domain.boundary);
    if(domain.boundary==='symmetry'){set('symmetry-placement',symmetryPlacement(domain));set('symmetry-placement-offset-y',fixedSymmetryOffset(domain));}
    set('surface-dx',caseInfo.surface_dx);set('levels',caseInfo.levels);
    set('geometry-handling',caseInfo.geometry_handling||'closed_solid');
    // GPU solvers: surface subdivision and the memory target.
    if(Number(caseInfo.surface_triangle_max_edge_m)>0)set('surface-triangle-max-edge-mm',Number(caseInfo.surface_triangle_max_edge_m)*1000);
    set('mesh-sizing',caseInfo.mesh_sizing==='vram'?'vram':'manual');set('target-vram',caseInfo.target_vram_percent);
    // CPU octree solver.
    const octree=caseInfo.octree||{};
    set('octree-band-fine',octree.band_fine);set('octree-band',octree.band);set('octree-wake',octree.wake_length);set('octree-wake-offset',octree.wake_level_offset);
    set('octree-threads',octree.threads);set('octree-u-lattice',octree.u_lattice);set('octree-hrr-sigma',octree.hrr_sigma);
    set('octree-checkpoint-keep',octree.checkpoint_keep);set('octree-plane-samples',octree.max_plane_samples);
    if(typeof octree.seal_cavities==='boolean')$('octree-seal-cavities').checked=octree.seal_cavities;
    if(typeof octree.wall_function==='boolean')$('octree-wall-function').checked=octree.wall_function;
    set('flow-alpha',flow.alpha||0);set('flow-beta',flow.beta||0);referenceTools?.restore(caseInfo.reference||{});syncFlowAngles();
    set('velocity',flow.velocity);set('density',flow.density);
    set('viscosity',flow.kinematic_viscosity);set('sound-speed',flow.speed_of_sound);
    // Thermal solver.
    set('flow-mach',flow.mach);set('flow-temperature',flow.temperature_k);set('flow-cfl',flow.cfl);set('flow-wall-model',flow.wall_model);
    set('steps',caseInfo.steps);
    state.cuts=Array.isArray(caseInfo.cuts)?caseInfo.cuts.map(c=>({axis:c.axis,position:c.position})):[];
    syncSolver();
    window.LudwigOutputControls?.restore(caseInfo);updateVramTarget();showGeometryAudit(caseInfo.geometry_audit);
    boundaryNote();renderCutRows();window.LudwigAeroLayout?.syncModelControls?.();
  }
  async function importModel(file) {
    if(!file)return;
    clearImportedResults(false);
    const ext=file.name.split('.').pop().toLowerCase();
    if(!['stl','obj','glb'].includes(ext)){message('Choose an STL, OBJ, or GLB model.',true);return;}
    state.importing=true;state.modelId=null;state.source=null;state.originalFile=file;state.sourceAssetModelId=null;state.studyResults=null;
    if($('study-results')){$('study-results').replaceChildren();$('study-results').hidden=true;}
    state.keepCamera=false;invalidateMesh();updateActions();
    message(`Loading ${file.name}…`);
    let imported=null;
    try {
      if(!state.scene)throw new Error('WebGL is unavailable; the model cannot be prepared.');
      imported=await BABYLON.SceneLoader.ImportMeshAsync(null,'file:',file,state.scene);
      const triangles=window.LudwigAeroModelTools.extractTriangles(imported.meshes),nTri=triangles.length/9;
      state.source=triangles;state.sourceBounds=boundsOf(triangles);if(state.camera)state.camera._aeroFit=false;
      $('metric-triangles').textContent=fmt(nTri);queueRender();
      state.importing=false;state.uploading=true;message(`Uploading ${fmt(nTri)} triangles…`);updateActions();
      const response=await api('/api/aero/models',{method:'POST',headers:{'Content-Type':'application/octet-stream','X-Model-Name':encodeURIComponent(file.name)},body:binaryStl(triangles)});
      state.modelId=response.model_id;
      if($('study-name').value.trim()==='Aero study')$('study-name').value=file.name.replace(/\.[^.]+$/,'');   // a study without a name takes the model's
      state.sourceModelId=state.modelId;state.sourceAssetModelId=state.modelId;state.sourceAssetFile=file;
      if(file.size<=50_000_084)try{await api(`/api/aero/models/${state.modelId}/source?name=${encodeURIComponent(file.name)}`,{method:'POST',headers:{'Content-Type':'application/octet-stream'},body:await file.arrayBuffer()});}catch(error){console.warn('Original asset could not be retained:',error);}
      showGeometryAudit(response.geometry_audit);
      message(`${file.name} · ${fmt(response.triangles||nTri)} triangles · ready for a mesh.`);
    }catch(error){state.modelId=null;state.originalFile=null;message(`Could not load model: ${error.message}`,true);}
    finally{
      for(const mesh of imported?.meshes?.slice().reverse()||[])mesh.dispose(false,true);
      for(const node of imported?.transformNodes?.slice().reverse()||[])node.dispose();
      for(const group of imported?.animationGroups||[])group.dispose();
      for(const skeleton of imported?.skeletons||[])skeleton.dispose();
      for(const system of imported?.particleSystems||[])system.dispose();
      state.importing=false;state.uploading=false;updateActions();queueRender();
    }
  }

  function clearSceneObjects(retained=null) {
    for(const item of state.sceneObjects)if(!retained?.has(item))item.dispose?.();state.sceneObjects=[];state.labels=[];
    $('viewer-labels')?.replaceChildren();
  }
  function keep(item) {state.sceneObjects.push(item);return item;}
  function resultBoundary() {return state.amr?(state.activeConfig?.domain?.boundary||$('boundary').value):$('boundary').value;}
  function groundSolverFrame() {return resultBoundary()==='ground';}
  function v3(x,y,z) {return groundSolverFrame()?new BABYLON.Vector3(x,y,z):new BABYLON.Vector3(x,z,y);}
  function addTriangleSurface(triangles,values=null,range=null,offset=[0,0,0]) {
    const count=Math.floor(triangles.length/9),positions=new Float32Array(count*9),indices=new Uint32Array(count*3),
      normals=values?null:new Float32Array(count*9),colors=values?new Float32Array(count*12):null,ground=groundSolverFrame();
    let index=0;
    for(let tri=0;tri<count;tri++){
      const rgb=values?scalarColor(values[tri],range):null;
      for(let v=0;v<3;v++){
        const k=tri*9+v*3,x=triangles[k]+offset[0],y=triangles[k+1]+offset[1],z=triangles[k+2]+offset[2];
        positions[index*3]=x;positions[index*3+1]=ground?y:z;positions[index*3+2]=ground?z:y;indices[index]=index;
        if(rgb){const c=index*4;colors[c]=rgb[0];colors[c+1]=rgb[1];colors[c+2]=rgb[2];colors[c+3]=1;}
        index++;
      }
    }
    if(!indices.length)return null;
    if(normals)BABYLON.VertexData.ComputeNormals(positions,indices,normals);
    const mesh=keep(new BABYLON.Mesh('model',state.scene)),vertex=new BABYLON.VertexData();
    vertex.positions=positions;vertex.indices=indices;if(normals)vertex.normals=normals;
    if(values){vertex.colors=colors;mesh.useVertexColors=true;}
    vertex.applyToMesh(mesh);
    const material=keep(new BABYLON.StandardMaterial('model-material',state.scene));
    material.backFaceCulling=false;material.twoSidedLighting=true;
    material.diffuseColor=values?BABYLON.Color3.White():new BABYLON.Color3(.78,.84,.82);
    material.specularColor=new BABYLON.Color3(.06,.07,.08);
    // Scalar colours must stay readable on both sides, independent of the
    // model normals and scene lighting. A dark emissive multiplier previously
    // reduced the colour map to about one fifth of its intended brightness.
    if(values){material.emissiveColor=BABYLON.Color3.White();material.specularColor=BABYLON.Color3.Black();material.disableLighting=true;}
    mesh.material=material;return mesh;
  }
  function scalarColor(value,range) {
    if(!Number.isFinite(value))return [.45,.48,.52];
    if(window.LudwigPalettes)return window.LudwigPalettes.valueColor(Number(value),range.lo,range.hi,$('results-palette')?.value||window.LudwigPalettes.get());
    const t=Math.max(0,Math.min(1,(Number(value)-range.lo)/(range.hi-range.lo||1)))*(colorStops.length-1),
      i=Math.min(colorStops.length-2,Math.floor(t)),f=t-i;
    return colorStops[i].map((n,k)=>(n*(1-f)+colorStops[i+1][k]*f)/255);
  }
  // plane: most of a plane is undisturbed flow, which would squeeze the colours to a hair around it. The contrast limits
  // are those of the disturbed part: what differs from the middle value by more than 2 % of the spread without its
  // outer 0.1 % (single spikes must not decide). The undisturbed value always stays inside the limits.
  function scalarRange(values,mode='contrast',{plane=false}={}) {
    const sorted=[],stride=Math.max(1,Math.ceil(values.length/50000));let actualLo=Infinity,actualHi=-Infinity;
    for(let i=0;i<values.length;i++)if(Number.isFinite(values[i])){actualLo=Math.min(actualLo,values[i]);actualHi=Math.max(actualHi,values[i]);if(i%stride===0)sorted.push(values[i]);}
    if(!sorted.length&&Number.isFinite(actualLo))sorted.push(actualLo,actualHi);
    sorted.sort((a,b)=>a-b);
    if(!sorted.length)return null;
    const at=(list,share)=>list[Math.round(share*(list.length-1))],middle=at(sorted,.5),spread=at(sorted,.999)-at(sorted,.001);
    const part=plane&&mode!=='full'?sorted.filter(value=>Math.abs(value-middle)>.02*spread):[],used=part.length>=100?part:sorted;
    let lo=used[Math.floor(.02*(used.length-1))],hi=used[Math.ceil(.98*(used.length-1))];
    if(used===part){lo=Math.min(lo,middle);hi=Math.max(hi,middle);}
    return {lo:mode==='full'||lo===hi?actualLo:lo,hi:mode==='full'||lo===hi?actualHi:hi,actualLo,actualHi,mode};
  }
  function domainBounds(body) {
    const preview=previewFrame();if(preview)return preview.domain;
    const up=Number($('upstream').value)||2,down=Number($('downstream').value)||3,
      lat=Number($('lateral').value)||2,height=Number($('height').value)||2;
    return {min:[0,0,0],max:[up+down+1,resultBoundary()==='free_air'?2*lat+1:resultBoundary()==='ground'?height+1:lat+1,
      2*(resultBoundary()==='ground'?lat:height)+1]};
  }
  function addLabel(text,point,kind='boundary',color=null) {
    const label={text:String(text),point,kind,color};state.labels.push(label);
    if(kind.includes('aero-axis')){const holder=$('viewer-labels');if(holder){holder.hidden=false;const node=document.createElement('span');node.className='scene-label '+kind;node.textContent=label.text;if(color)node.style.color=color;holder.appendChild(node);label.node=node;}}
  }
  function projectAxisLabels(){
    if(!state.camera||!state.engine)return;const canvas=$('viewer'),width=canvas.clientWidth,height=canvas.clientHeight;if(!width||!height)return;
    const viewport=state.camera.viewport.toGlobal(width,height),transform=state.scene.getTransformMatrix();
    const placed=[];   // a label that would cover another one is left out until there is room
    for(const label of state.labels)if(label.node){const p=BABYLON.Vector3.Project(v3(...label.point),BABYLON.Matrix.IdentityReadOnly,transform,viewport),half=6+3.2*label.text.length;
      const covered=placed.some(([x,y,w])=>Math.abs(p.x-x)<half+w&&Math.abs(p.y-y)<19);if(!covered)placed.push([p.x,p.y,half]);
      label.node.hidden=covered||p.z<0||p.z>1||p.x<0||p.x>width||p.y<0||p.y>height;label.node.style.left=p.x+'px';label.node.style.top=p.y+'px';}
  }
  function updateFilePaths(){
    const parent=$('scene-info')?.parentElement;if(!parent)return;
    let node=$('viewer-file-paths');
    if(!node){node=document.createElement('pre');node.id='viewer-file-paths';node.style.cssText='white-space:pre-wrap;overflow-wrap:anywhere;max-height:18rem;overflow:auto;user-select:text;font:inherit';parent.appendChild(node);}
    const job=state.job||{},artifacts=job.artifacts||{},lines=['Study and result file paths'];
    lines.push(`Study: ${state.studySource?.path||'not saved to a local file'}`);
    if(job.study_snapshot_path)lines.push(`Run study copy: ${job.study_snapshot_path}`);
    if(job.export_directory)lines.push(`Run output folder: ${job.export_directory}`);
    else if(job.case?.outputs?.folder)lines.push(`Selected output folder: ${job.case.outputs.folder} (no run started)`);
    const meshDir=job.mesh_case_dir||job.inspection_mesh_directory,runDir=job.run_case_dir||job.inspection_run_directory;
    if(meshDir)lines.push(`Mesh folder: ${meshDir}`);
    if(runDir)lines.push(`Solver folder: ${runDir}`);
    const seen=new Set();
    function add(root,item,label){
      const name=typeof item==='string'?item:item?.name;
      if(!root||typeof name!=='string'||!name||name.startsWith('/')||name.startsWith('\\')||name.split(/[\\/]/).includes('..')||/^[A-Za-z]:/.test(name))return;
      const sep=root.includes('\\')?'\\':'/',path=root.replace(/[\\/]+$/,'')+sep+name.replace(/[\\/]/g,sep);
      if(!seen.has(path)){seen.add(path);lines.push(`${label}: ${path}`);}
    }
    for(const item of artifacts.files||[])add(item.phase==='run'?runDir:meshDir,item,'File');
    for(const item of artifacts.in_progress_files||[])add(item.phase==='run'?runDir:meshDir,item,'Incomplete or being written');
    for(const item of job.exports?.files||[])add(job.export_directory,item,'Export');
    if(!seen.size)lines.push('No recorded result files are available yet.');
    const text=lines.join('\n');if(node.textContent!==text)node.textContent=text;
  }
  window.LudwigAeroPathUI={refresh:updateFilePaths};
  function updateLabels() {
    updateFilePaths();
    const node=$('scene-info');if(!node)return;
    const frame=state.frame||{},lines=['Boundary colours: inlet = translucent yellow; outlet = blue; lower face = green.'];
    if(state.viewNotice)lines.unshift(state.viewNotice);
    if(resultBoundary()==='free_air')lines.push((state.amr?state.activeConfig?.solver:$('solver').value)==='pond_thermal'?'Green lower face is a visual floor reference; its kinetic far-field boundary remains open.':'Green lower face is a visual floor reference; the free-air slip boundary is unchanged.');
    lines.push(`Solver geometry: ${$('geometry-handling')?.value==='two_sided_open'?'Two-sided / intentional open surface':'Closed solid · verify topology'}. Wall intersections use both triangle sides; coincident backfaces are not duplicated.`);
    if(state.modelToolStatus)lines.push(state.modelToolStatus);
    if(frame.domain)lines.push(`Domain minimum [m]: ${frame.domain.min.map(fmt).join(', ')}\nDomain maximum [m]: ${frame.domain.max.map(fmt).join(', ')}`);
    try{const t=transformSettings();lines.push(`Model scale: ${t.scale.map(fmt).join(', ')}\nRotation X/Y/Z [degrees]: ${t.rotation_deg.map(fmt).join(', ')}\nOffset X/Y/Z [m]: ${t.translation.map(fmt).join(', ')}`);}catch{}
    for(const label of state.labels)lines.push(label.text);
    for(const warning of state.geometryAudit?.warnings||[])lines.push(warning);
    const text=Array.from(new Set(lines)).join('\n\n');if(node.textContent!==text)node.textContent=text;
  }
  function aidsMode() {return $('display-aids')?.value||'all';}
  function vectorAdd(a,b,k=1) {return a.map((v,i)=>v+k*b[i]);}
  function arrowSegments(start,end) {
    const direction=end.map((v,i)=>v-start[i]),length=Math.hypot(...direction);if(!(length>0))return;
    const unit=direction.map(v=>v/length),side=Math.abs(unit[2])<.8?[-unit[1],unit[0],0]:[0,-unit[2],unit[1]],norm=Math.hypot(...side);
    const wing=side.map(v=>v/norm*length*.075),back=vectorAdd(end,unit,-length*.18);
    return [[start,end],[end,vectorAdd(back,wing)],[end,vectorAdd(back,wing,-1)]];
  }
  function addArrow(name,start,end,rgb,kind=null,label=null) {
    const pairs=arrowSegments(start,end);if(!pairs)return;
    const direction=end.map((v,i)=>v-start[i]),length=Math.hypot(...direction),unit=direction.map(v=>v/length);
    addLines(name,pairs,new BABYLON.Color3(...rgb));
    if(label)addLabel(label,vectorAdd(end,unit,length*.14),kind||'axis',`rgb(${rgb.map(v=>Math.round(v*255)).join(',')})`);
  }
  function addLines(name,pairs,color) {
    const lines=keep(BABYLON.MeshBuilder.CreateLineSystem(name,{lines:pairs.map(([a,b])=>[v3(...a),v3(...b)])},state.scene));
    lines.color=color;lines.isPickable=false;return lines;
  }
  function drawDomain(b) {
    const a=b.min,c=b.max,points=[[a[0],a[1],a[2]],[c[0],a[1],a[2]],[c[0],c[1],a[2]],[a[0],c[1],a[2]],
      [a[0],a[1],c[2]],[c[0],a[1],c[2]],[c[0],c[1],c[2]],[a[0],c[1],c[2]]],
      edges=[[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4],[0,4],[1,5],[2,6],[3,7]];
    addLines('domain',edges.map(([x,y])=>[points[x],points[y]]),new BABYLON.Color3(.45,.69,.77));
    const boundary=resultBoundary(),mode=aidsMode(),showBoundaries=mode==='all'||mode==='boundaries',mid=a.map((v,i)=>(v+c[i])/2),size=c.map((v,i)=>v-a[i]);
    if(showBoundaries){
      addQuad('inlet boundary',[points[0],points[3],points[7],points[4]],new BABYLON.Color3(1,.94,.59),.16);
      addQuad('outlet boundary',[points[1],points[2],points[6],points[5]],new BABYLON.Color3(.54,.73,1),.16);
      const floor=boundary==='ground'&&groundSolverFrame()?[points[0],points[1],points[5],points[4]]:[points[0],points[1],points[2],points[3]];
      addQuad('ground boundary',floor,new BABYLON.Color3(.24,.75,.39),boundary==='ground'?.21:.15);
      if(boundary==='symmetry')addQuad('symmetry boundary',[points[0],points[1],points[5],points[4]],new BABYLON.Color3(.20,.49,.95),.17);
    }
    {
      const velocity=Number((state.amr?state.activeConfig?.flow?.velocity:null)??$('velocity').value);
      const thermal=(state.amr?state.activeConfig?.solver:$('solver').value)==='pond_thermal';
      const wall=(state.amr?state.activeConfig?.flow?.wall_model:$('flow-wall-model')?.value)||'slip';
      if(thermal){
        const farfield=`Characteristic far field · freestream at ${fmt(velocity)} m/s\nIncoming characteristics use freestream; outgoing use interior state`;
        addLabel(`X− · inlet at x = ${fmt(a[0])} m\n${farfield}`,[a[0],mid[1],mid[2]],'boundary inlet');
        addLabel(`X+ · outlet at x = ${fmt(c[0])} m\n${farfield}`,[c[0],mid[1],mid[2]],'boundary outlet');
        addLabel(boundary==='ground'?`Y− · ground at y = ${fmt(a[1])} m\n${wall==='slip'?'Inviscid slip · zero normal velocity':'Stationary laminar wall · no slip'}`:boundary==='symmetry'?`Y− · symmetry at y = ${fmt(a[1])} m\nSlip / mirror · zero normal velocity`:`Y− · lateral boundary\n${farfield}`,[mid[0],a[1],mid[2]],'boundary '+(boundary==='ground'?'ground':boundary==='symmetry'?'symmetry':''));
        addLabel(`Y+ · outer boundary\n${farfield}`,[mid[0],c[1],mid[2]],'boundary');
        addLabel(`Z− · bottom boundary\n${farfield}`,[mid[0],mid[1],a[2]],'boundary');
        addLabel(`Z+ · top boundary\n${farfield}`,[mid[0],mid[1],c[2]],'boundary');
      }else{
      addLabel(`X− · inlet at x = ${fmt(a[0])} m\nPrescribed +X velocity ${fmt(velocity)} m/s · local density`,[a[0],mid[1],mid[2]],'boundary inlet');
      addLabel(`X+ · outlet at x = ${fmt(c[0])} m\nExtrapolated outflow · pressure is not fixed`,[c[0],mid[1],mid[2]],'boundary outlet');
      addLabel(boundary==='ground'?'Y− · ground at y = 0\nStationary wall · no slip (u = v = w = 0)':boundary==='symmetry'?'Y− · symmetry at y = 0\nSlip / mirror · zero normal velocity':'Y− · lateral far field\nFreestream velocity condition',
        [mid[0],a[1],mid[2]],'boundary '+(boundary==='ground'?'ground':boundary==='symmetry'?'symmetry':''));
      addLabel(boundary==='free_air'?'Y+ · lateral far field\nFreestream velocity condition':boundary==='ground'?'Y+ · upper boundary\nSlip / mirror · zero normal velocity':'Y+ · outer boundary\nSlip / mirror · zero normal velocity',
        [mid[0],c[1],mid[2]],'boundary');
      addLabel(boundary==='ground'?'Z− · lateral boundary\nSlip / mirror · zero normal velocity':'Z− · bottom boundary\nSlip / mirror · zero normal velocity',[mid[0],mid[1],a[2]],'boundary');
      addLabel(boundary==='ground'?'Z+ · lateral boundary\nSlip / mirror · zero normal velocity':'Z+ · top boundary\nSlip / mirror · zero normal velocity',[mid[0],mid[1],c[2]],'boundary');
      }
    }
    if(mode==='all'){
      const up=groundSolverFrame()?1:2,lateral=groundSolverFrame()?2:1,grid=[];
      for(let i=1;i<10;i++){
        const p=a.slice(),q=a.slice();p[0]=q[0]=a[0]+size[0]*i/10;q[lateral]=c[lateral];grid.push([p,q]);
        const r=a.slice(),s=a.slice();r[lateral]=s[lateral]=a[lateral]+size[lateral]*i/10;s[0]=c[0];grid.push([r,s]);
      }
      addLines('domain floor grid',grid,new BABYLON.Color3(.21,.37,.43));
      const names=['X','Y','Z'];
      for(let axis=0;axis<3;axis++){
        const end=a.slice();end[axis]=c[axis];
        addLabel(`L${names[axis].toLowerCase()} = ${Number(size[axis]).toLocaleString(undefined,{maximumSignificantDigits:4})} m`,
          a.map((v,i)=>i===axis?(v+c[i])/2:v),'dimension');
      }
    }
    for(const cut of state.amr?(state.activeConfig?.cuts||[]):state.cuts){const p=Number(cut.position);if(!Number.isFinite(p))continue;
      const pts=cut.axis==='x'?[[p,a[1],a[2]],[p,c[1],a[2]],[p,c[1],c[2]],[p,a[1],c[2]]]:
        cut.axis==='y'?[[a[0],p,a[2]],[c[0],p,a[2]],[c[0],p,c[2]],[a[0],p,c[2]]]:
        [[a[0],a[1],p],[c[0],a[1],p],[c[0],c[1],p],[a[0],c[1],p]];
      addQuad('cut '+cut.axis,pts,new BABYLON.Color3(.28,.82,.64),.13);
      if(showBoundaries)addLabel(`Cut ${cut.axis.toUpperCase()} = ${fmt(p)} m`,pts[2],'cut');
    }
    const sizePick=b.max.map((value,axis)=>value-b.min[axis]),midPick=b.min.map((value,axis)=>(value+b.max[axis])/2);
    const domainPick=keep(BABYLON.MeshBuilder.CreateBox('domain-pick-surface',{width:sizePick[0],height:sizePick[groundSolverFrame()?1:2],depth:sizePick[groundSolverFrame()?2:1]},state.scene));
    domainPick.position.copyFrom(v3(...midPick));domainPick.visibility=0;domainPick.isVisible=true;domainPick.isPickable=true;domainPick.metadata={domainSurface:true};
    return b;
  }
  function drawAxes(frame) {
    const mode=aidsMode();if(mode!=='all'&&mode!=='axes')return;
    const b=frame.domain,size=b.max.map((v,i)=>v-b.min[i]),short=Math.min(...size),length=short*.17;
    const origin=b.min.map(v=>v+short*.045),colors=[[.98,.39,.36],[.40,.86,.55],[.40,.67,1]],names=['X','Y','Z'];
    for(let i=0;i<3;i++){const end=origin.slice();end[i]+=length;addArrow('domain '+names[i],origin,end,colors[i],'axis domain-axis','Domain '+names[i]);}
    if(referenceTools||!frame.body)return;
    const t=rotationMath(frame.config?.transform||{scale:[1,1,1],rotation_deg:[0,0,0],translation:[0,0,0]});
    t.s=[1,1,1];t.d=[0,0,0];
    const bodyLength=Math.max(short*.065,Math.max(...frame.body.max.map((v,i)=>v-frame.body.min[i]))*.48),bodyOrigin=frame.bodyOrigin||frame.body.center;
    for(let i=0;i<3;i++){
      const unit=[0,0,0];unit[i]=1;let direction=transformedPoint(...unit,t,[0,0,0]);
      if(frame.ground)direction=[direction[0],direction[2],-direction[1]];
      addArrow('body '+names[i],bodyOrigin,vectorAdd(bodyOrigin,direction,bodyLength),colors[i],'axis body-axis','Body '+names[i].toLowerCase());
    }
  }
  function drawFlow(frame) {
    const mode=$('velocity-vectors')?.value||'inlet';if(mode!=='inlet'&&mode!=='both')return;
    const b=frame.domain,size=b.max.map((v,i)=>v-b.min[i]),flow=state.amr?state.activeConfig?.flow:null,
      velocity=Number(flow?.velocity??$('velocity').value),length=Math.min(size[0]*.20,Math.min(size[1],size[2])*.40),mid=b.min.map((v,i)=>(v+b.max[i])/2);
    for(const fraction of [.24,.50,.76]){
      const q=[b.min[0],b.min[1]+size[1]*fraction,mid[2]],p=vectorAdd(q,[1,0,0],-length);
      addArrow('prescribed inlet velocity',p,q,[.36,.90,.82]);
      if(fraction===.5)addLabel(`U∞ = ${fmt(velocity)} m/s · prescribed`,vectorAdd(p,[1,0,0],length*.25),'velocity');
    }
  }
  async function refreshRecordedVectors(job=state.job,retry=false) {
    const mode=$('velocity-vectors')?.value||'inlet';if(mode!=='recorded'&&mode!=='both')return;
    const cuts=Array.isArray(job?.artifacts?.cuts)?job.artifacts.cuts:[],cut=cuts[Number($('cut-result-select').value)],url=apiUrl(cut?.json_url);
    if(!url){state.vectorKey=null;state.vectorData=null;state.vectorLoading=false;state.vectorError='No recorded cut velocity is available yet. Choose a recorded plane after the solver exports data.';return;}
    const key=`${url}:${cut.step}`;if(state.vectorKey===key&&(!retry||state.vectorLoading||!state.vectorError))return;
    state.vectorKey=key;state.vectorData=null;state.vectorLoading=true;state.vectorError='';
    try{
      const separator=url.includes('?')?'&':'?',parts=await Promise.all(['u','v','w'].map(field=>api(`${url}${separator}field=${field}`)));
      const first=parts[0],n1=Number(first.n1),n2=Number(first.n2);
      if(!Number.isInteger(n1)||!Number.isInteger(n2)||n1<2||n2<2||n1*n2>500_000||
          parts.some(p=>p.n1!==first.n1||p.n2!==first.n2||p.normal_axis!==first.normal_axis||
            !Array.isArray(p.values)||p.values.length!==n1*n2||p.units!=='m/s'))throw new Error('The selected cut has no compatible physical velocity components.');
      const spacing=Number(first.spacing_m),origin=first.origin_m,normal=Number(first.normal_coord_m),axes=['x','y','z'];
      const axis1=axes.indexOf(first.axis1),axis2=axes.indexOf(first.axis2),normalAxis=axes.indexOf(first.normal_axis);
      if(!(spacing>0)||!Array.isArray(origin)||origin.length!==2||!origin.every(finite)||!Number.isFinite(normal)||
          new Set([axis1,axis2,normalAxis]).size!==3||Math.min(axis1,axis2,normalAxis)<0)throw new Error('The selected cut has invalid coordinates.');
      const stride1=Math.max(1,Math.ceil(n1/12)),stride2=Math.max(1,Math.ceil(n2/12)),vectors=[];
      for(let j=Math.floor(stride2/2);j<n2;j+=stride2)for(let i=Math.floor(stride1/2);i<n1;i+=stride1){
        const index=i+j*n1,velocity=parts.map(p=>p.values[index]);if(!velocity.every(Number.isFinite))continue;
        const speed=Math.hypot(...velocity);if(!(speed>1e-8))continue;
        const point=[0,0,0];point[normalAxis]=normal;point[axis1]=Number(origin[0])+(i+.5)*spacing;point[axis2]=Number(origin[1])+(j+.5)*spacing;
        vectors.push({point,velocity,speed});
      }
      if(!vectors.length)throw new Error('The selected cut has no finite nonzero velocity vectors.');
      if(state.vectorKey===key)state.vectorData={vectors,step:first.step,maxSpeed:Math.max(...vectors.map(v=>v.speed)),axis:first.normal_axis,position:normal};
    }catch(error){if(state.vectorKey===key)state.vectorError=error.message;}
    finally{if(state.vectorKey===key){state.vectorLoading=false;queueRender();}}
  }
  function drawRecordedVectors(frame) {
    const mode=$('velocity-vectors')?.value||'inlet',note=$('vector-note');
    if(mode==='none'){if(note)note.textContent='Velocity vectors hidden.';return;}
    if(mode==='inlet'){if(note)note.textContent='Teal arrows show the prescribed inlet velocity; they are not computed flow vectors.';return;}
    const data=state.vectorData;
    if(!data){if(note)note.textContent=state.vectorLoading?'Loading computed velocity on the selected cut…':state.vectorError||'Choose a recorded cut plane to display computed velocity vectors.';return;}
    const a=frame.domain.min,c=frame.domain.max,p=data.position;
    const plane=data.axis==='x'?[[p,a[1],a[2]],[p,c[1],a[2]],[p,c[1],c[2]],[p,a[1],c[2]]]:
      data.axis==='y'?[[a[0],p,a[2]],[c[0],p,a[2]],[c[0],p,c[2]],[a[0],p,c[2]]]:
      [[a[0],a[1],p],[c[0],a[1],p],[c[0],c[1],p],[a[0],c[1],p]];
    addQuad('recorded velocity plane',plane,new BABYLON.Color3(1,.75,.30),.045);
    addLines('recorded velocity plane border',plane.map((point,i)=>[point,plane[(i+1)%4]]),new BABYLON.Color3(.83,.63,.29));
    addLabel(`Velocity cut ${data.axis.toUpperCase()} = ${fmt(data.position)} m · step ${fmt(data.step)}`,plane[2],'cut');
    const size=frame.domain.max.map((v,i)=>v-frame.domain.min[i]),scale=Math.min(...size)*.095/data.maxSpeed,pairs=[];
    for(const vector of data.vectors){
      if(vector.point.some((v,i)=>v<frame.domain.min[i]||v>frame.domain.max[i]))continue;
      const segments=arrowSegments(vector.point,vectorAdd(vector.point,vector.velocity,scale));if(segments)pairs.push(...segments);
    }
    if(pairs.length)addLines('recorded cut velocity',pairs,new BABYLON.Color3(1,.75,.30));
    if(note)note.textContent=`Gold arrows: computed velocity on ${data.axis.toUpperCase()} = ${fmt(data.position)} m, step ${fmt(data.step)} · ${pairs.length/3} samples · sample max ${fmt(data.maxSpeed)} m/s. Glyph lengths are scaled for display.${mode==='both'?' Teal arrows: prescribed inlet.':''}`;
  }
  function addQuad(name,points,color,alpha) {
    const mesh=keep(new BABYLON.Mesh(name,state.scene)),vertex=new BABYLON.VertexData(),pos=points.flatMap(p=>{const v=v3(...p);return [v.x,v.y,v.z]});
    vertex.positions=pos;vertex.indices=[0,1,2,0,2,3];vertex.applyToMesh(mesh);
    const material=keep(new BABYLON.StandardMaterial(name+'-material',state.scene));
    material.diffuseColor=color;material.emissiveColor=color.scale(.4);material.alpha=alpha;material.backFaceCulling=false;
    material.disableDepthWrite=alpha<1;
    mesh.material=material;mesh.isPickable=false;return mesh;
  }
  function drawAmr() {
    if(inspector)return inspector.drawAmr();
    const levels=(state.importedResults?state.importedResults.amr:state.amr)?.levels;if(!Array.isArray(levels))return;
    const palette=[[.35,.71,.89],[.51,.79,.59],[.92,.72,.37],[.92,.43,.39]];
    for(let level=0;level<levels.length;level++){
      const lv=levels[level],blocks=lv.blocks||[],n=Math.min(Number(lv.n_blocks)||Math.floor(blocks.length/3),Math.floor(blocks.length/3));
      if(!n)continue;const size=Number(lv.block_phys_size);if(!(size>0))continue;
      const stride=Math.max(1,Math.ceil(n/4500)),count=Math.ceil(n/stride);
      const box=keep(BABYLON.MeshBuilder.CreateBox('AMR level '+(lv.level_id||level+1),{size:size*.985},state.scene));
      const m=keep(new BABYLON.StandardMaterial('AMR-'+level,state.scene)),rgb=palette[level%palette.length];
      m.diffuseColor=new BABYLON.Color3(...rgb);m.emissiveColor=m.diffuseColor.scale(.35);m.alpha=.24;m.wireframe=true;
      box.material=m;box.isPickable=false;
      const matrices=new Float32Array(count*16),matrix=BABYLON.Matrix.Identity();let j=0;
      for(let i=0;i<n;i+=stride){const p=v3((blocks[i*3]-.5)*size,(blocks[i*3+1]-.5)*size,(blocks[i*3+2]-.5)*size);
        BABYLON.Matrix.TranslationToRef(p.x,p.y,p.z,matrix);matrix.copyToArray(matrices,j++*16);}
      box.thinInstanceSetBuffer('matrix',matrices,16,true);
    }
  }
  function fit(bounds) {
    if(!bounds||!state.camera)return;
    const c=bounds.min.map((v,i)=>(v+bounds.max[i])/2),size=bounds.max.map((v,i)=>v-bounds.min[i]);
    state.camera.setTarget(v3(...c));state.camera.radius=Math.max(.02,Math.hypot(...size)*1.05);
    state.camera.minZ=Math.max(.00001,state.camera.radius/1000);state.camera.maxZ=state.camera.radius*1000;
  }
  function cameraPreset(name) {
    if(!state.camera)return;
    const presets={perspective:[-Math.PI/2-.55,1.10],top:[-Math.PI/2,.005],front:[Math.PI,Math.PI/2],side:[-Math.PI/2,Math.PI/2]};
    const angles=presets[name]||presets.perspective;state.camera.alpha=angles[0];state.camera.beta=angles[1];
  }
  function clearCameraMotion(camera=state.camera) {
    if(!camera)return;
    for(const name of ['inertialAlphaOffset','inertialBetaOffset','inertialRadiusOffset','inertialPanningX','inertialPanningY'])camera[name]=0;
    const movement=camera.movement;
    if(movement){
      for(const name of ['zoomAccumulatedPixels','zoomDeltaCurrentFrame','_zoomVelocity'])movement[name]=0;
      for(const name of ['panAccumulatedPixels','rotationAccumulatedPixels','panDeltaCurrentFrame','rotationDeltaCurrentFrame','_panVelocity','_rotationVelocity'])movement[name]?.setAll?.(0);
      movement.activeInput=false;
    }
  }
  function focusPickedPoint(point,camera=state.camera) {
    if(!point||!camera)return;
    clearCameraMotion(camera);const eye=camera.position.clone();
    camera.setTarget(point.clone(),false,true);camera.setPosition(eye);camera.getViewMatrix(true);
  }
  function rayOnViewPlane(x,y,plane,scene=state.scene,camera=state.camera) {
    if(!scene||!camera)return null;
    const ray=scene.createPickingRay(x,y,BABYLON.Matrix.Identity(),camera),distance=ray.intersectsPlane(plane);
    return distance===null||!Number.isFinite(distance)||distance<0?null:ray.origin.add(ray.direction.scale(distance));
  }
  function panPinnedPoint(x,y,plane,anchor,scene=state.scene,camera=state.camera) {
    const underCursor=rayOnViewPlane(x,y,plane,scene,camera);if(!underCursor)return false;
    const delta=anchor.subtract(underCursor),eye=camera.position.add(delta),target=camera.target.add(delta);
    clearCameraMotion(camera);camera.setTarget(target,false,true);camera.setPosition(eye);camera.getViewMatrix(true);
    return true;
  }
  function displayedDomainBounds(frame=currentFrame()) {
    const min=frame.domain.min.slice(),max=frame.domain.max.slice(),size=max.map((v,i)=>v-min[i]);
    if(frame.body)for(let i=0;i<3;i++){min[i]=Math.min(min[i],frame.body.min[i]);max[i]=Math.max(max[i],frame.body.max[i]);}
    const vectors=$('velocity-vectors')?.value||'inlet';
    if(vectors==='inlet'||vectors==='both')min[0]-=Math.min(size[0]*.20,Math.min(size[1],size[2])*.40)*1.15;
    for(let i=0;i<3;i++){min[i]-=size[i]*.04;max[i]+=size[i]*.04;}
    return {min,max};
  }
  function fitDisplayedDomain() {
    if(!state.camera)return;
    const camera=state.camera,alpha=camera.alpha,beta=camera.beta;clearCameraMotion(camera);
    fit(displayedDomainBounds());camera.alpha=alpha;camera.beta=beta;camera._aeroFit=true;camera.getViewMatrix(true);
  }
  function fitNativeReport(surface){
    const bounds=surface?.geometry?.bounds||surface?.bounds,camera=state.camera;if(!bounds||!camera)return;
    const size=bounds.max.map((value,axis)=>value-bounds.min[axis]),centre=bounds.min.map((value,axis)=>(value+bounds.max[axis])/2),span=Math.max(.01,...size),diagonal=Math.max(.01,Math.hypot(...size));
    clearCameraMotion(camera);state.pendingStudyCamera=null;state.domainCameraAnchor=undefined;
    camera.setTarget(v3(...centre));camera.alpha=.95;camera.beta=1.1;camera.radius=1.6*span;
    // This dedicated view contains the body only. A tight depth interval avoids
    // the six-order near/far ratio used while inspecting the full fluid domain.
    camera.minZ=Math.max(.001,camera.radius-.65*diagonal);camera.maxZ=camera.radius+.8*diagonal;
    camera._aeroFit=true;camera.getViewMatrix(true);
  }
  function installViewerGestures(canvas,scene,camera) {
    canvas.addEventListener('wheel',()=>{state.keepCamera=true;},{passive:true});
    canvas.addEventListener('pointermove',event=>{if(event.buttons&&!inspector?.isDragging()&&!modelTools?.isInteracting())state.keepCamera=true;},true);
    let left=null,pan=null;
    const coordinates=event=>{const rect=canvas.getBoundingClientRect();return {x:(event.clientX-rect.left)*canvas.clientWidth/rect.width,y:(event.clientY-rect.top)*canvas.clientHeight/rect.height};};
    const isModel=mesh=>(mesh.name==='model'||modelTools?.isModelMesh(mesh))&&mesh.isPickable&&mesh.isEnabled()&&mesh.isVisible;
    const pickDomain=point=>scene.pick(point.x,point.y,mesh=>mesh.isPickable&&mesh.metadata?.domainSurface,false,camera);
    const pickModel=point=>{
      const canonical=state.sceneObjects.find(mesh=>mesh.name==='model'&&mesh.isPickable&&!mesh.isDisposed?.());
      if(!canonical){
        const hit=scene.pick(point.x,point.y,isModel,false,camera);if(hit?.hit)return hit;
        const cached=state.scalarMeshCache,surface=state.importedResults?state.importedSurface:state.surface;
        if(!cached?.samples||!surface||cached.samples.material.alpha<=0)return hit;
        const ray=scene.createPickingRay(point.x,point.y,BABYLON.Matrix.Identity(),camera),material=cached.samples.material;
        const planes=[material.clipPlane,material.clipPlane2,scene.clipPlane,scene.clipPlane2].filter(Boolean);
        const sample=window.LudwigAeroWallSurface.pick(surface,cached.values,ray,{ground:groundSolverFrame(),visible:(x,y,z)=>planes.every(p=>p.dotCoordinate(new BABYLON.Vector3(x,y,z))<=1e-7)});
        return sample?{hit:true,distance:sample.distance,pickedPoint:new BABYLON.Vector3(...sample.point)}:hit;
      }
      canonical.computeWorldMatrix(true);const world=canonical.getWorldMatrix(),material=canonical.material;
      return scene.pick(point.x,point.y,mesh=>mesh===canonical,false,camera,(a,b,c,ray)=>{
        const hit=ray.intersectsTriangle(a,b,c);if(!hit)return false;
        const local=ray.origin.add(ray.direction.scale(hit.distance)),point=BABYLON.Vector3.TransformCoordinates(local,world);
        return [material?.clipPlane,material?.clipPlane2].every(plane=>!plane||plane.dotCoordinate(point)<=1e-7);
      });
    };
    const stop=event=>{event.preventDefault();event.stopImmediatePropagation();};
    const finishPan=event=>{
      if(!pan||event.pointerId!==pan.id)return;
      pan=null;clearCameraMotion(camera);try{canvas.releasePointerCapture(event.pointerId);}catch{}stop(event);
    };
    canvas.addEventListener('contextmenu',event=>event.preventDefault());
    canvas.addEventListener('pointerdown',event=>{
      const p=coordinates(event);
      if(modelTools?.ownsPointer(p.x,p.y)){left=null;return;}
      if(event.button===0){const hit=pickModel(p),tool=scene.pick(p.x,p.y,mesh=>mesh.isPickable&&mesh.metadata?.sectionTool,false,camera);
        if(tool?.hit&&(!hit?.hit||tool.distance<=hit.distance+1e-7)){left=null;return;}
        const chosen=hit?.hit?hit:pickDomain(p);left={id:event.pointerId,x:event.clientX,y:event.clientY,point:chosen?.hit?chosen.pickedPoint?.clone():null};return;}
      if(event.button!==2)return;
      stop(event);clearCameraMotion(camera);camera.getViewMatrix(true);
      const hit=pickModel(p),depthPoint=hit?.hit&&hit.pickedPoint?hit.pickedPoint:camera.target;
      const plane=BABYLON.Plane.FromPositionAndNormal(depthPoint,camera.getForwardRay().direction),anchor=rayOnViewPlane(p.x,p.y,plane,scene,camera);
      if(anchor){pan={id:event.pointerId,plane,anchor};try{canvas.setPointerCapture(event.pointerId);}catch{}}
    },true);
    canvas.addEventListener('pointermove',event=>{
      if(!pan||pan.id!==event.pointerId)return;
      stop(event);const p=coordinates(event);panPinnedPoint(p.x,p.y,pan.plane,pan.anchor,scene,camera);
    },true);
    canvas.addEventListener('pointerup',event=>{
      if(pan&&pan.id===event.pointerId){finishPan(event);return;}
      if(event.button===0&&left?.id===event.pointerId){
        if(left.point&&Math.hypot(event.clientX-left.x,event.clientY-left.y)<=4)focusPickedPoint(left.point,camera);
        left=null;
      }
    },true);
    canvas.addEventListener('pointercancel',event=>{left=null;finishPan(event);},true);
    canvas.addEventListener('lostpointercapture',event=>{if(pan?.id===event.pointerId){pan=null;clearCameraMotion(camera);}},true);
    canvas.addEventListener('dblclick',event=>{
      if(event.button!==0)return;
      const hit=pickModel(coordinates(event));if(!hit?.hit){stop(event);fitDisplayedDomain();}
    },true);
  }
  function symmetrySourceOffset(config){
    if(config?.domain?.boundary!=='symmetry'||!state.source||!state.sourceBounds)return 0;
    if(symmetryPlacement(config.domain)==='none')return fixedSymmetryOffset(config.domain)+Number(config.transform?.translation?.[1]||0);
    const key=JSON.stringify([config.transform?.scale,config.transform?.rotation_deg,config.flow?.alpha,config.flow?.beta,symmetryPlacement(config.domain)]);
    if(state.symmetrySourceCache?.source===state.source&&state.symmetrySourceCache.key===key)return state.symmetrySourceCache.offset;
    const t=rotationMath(config.transform||transformSettings(),config.flow);t.d=[0,0,0];let lo=Infinity,hi=-Infinity;
    for(let i=0;i<state.source.length;i+=3){const y=transformedPoint(state.source[i],state.source[i+1],state.source[i+2],t,state.sourceBounds.center)[1];lo=Math.min(lo,y);hi=Math.max(hi,y);}
    const offset=symmetryPlacement(config.domain)==='center'?-(lo+hi)/2:-lo;
    state.symmetrySourceCache={source:state.source,key,offset};return offset;
  }
  function currentFrame() {
    if(state.importedResults){
      const dataset=state.importedResults,surface=state.importedSurface,offset=surface?.surface_offset||surface?.offset||dataset.surface_offset||[0,0,0];
      let triangles=null;if(surface?.vertices?.length>=9){
        if(!surface.domainVertices)surface.domainVertices=Float32Array.from(surface.vertices,(v,i)=>Number(v)+Number(offset[i%3]||0));
        triangles=surface.domainVertices;
      }else triangles=dataset.amr?.geometry?.vertices||state.amr?.geometry?.vertices||previewFrame()?.triangles||null;
      const bounds=dataset.domain_bounds,pointBounds=surface?.representation==='wall_samples'?surface.bounds:null,body=triangles?boundsOf(triangles):pointBounds?{...pointBounds,center:pointBounds.min.map((v,i)=>(v+pointBounds.max[i])/2)}:null;
      const domain=bounds&&Array.isArray(bounds.min)&&Array.isArray(bounds.max)?bounds:body||{min:[0,0,0],max:[1,1,1]};
      return {triangles,body,domain,bodyOrigin:[0,0,0],boundary:resultBoundary(),ground:groundSolverFrame(),config:dataset.case||state.activeConfig,imported:true};
    }
    if(state.draftDirty&&state.mode==='geometry'&&state.source)return previewFrame();
    if(Array.isArray(state.amr?.geometry?.vertices)&&state.amr.geometry.vertices.length>=9){
      const triangles=state.amr.geometry.vertices;
      return {triangles,body:boundsOf(triangles),domain:{min:[0,0,0],max:state.amr.domain_size.map(Number)},
        bodyOrigin:state.amr.mesh_offset.map((value,axis)=>value+(axis===1?symmetrySourceOffset(state.activeConfig):0)),boundary:resultBoundary(),ground:groundSolverFrame(),config:state.activeConfig,solverFrame:true};
    }
    return previewFrame()||{triangles:null,body:null,domain:domainBounds(null),boundary:resultBoundary(),ground:groundSolverFrame(),config:null};
  }
  function renderScene() {
    state.renderQueued=false;if(!state.scene||inspector?.isDragging()||modelTools?.isInteracting())return;
    let frame;
    try{frame=currentFrame();state.frame=frame;}catch(error){state.viewNotice=error.message;progress(`View error: ${error.message}`,'View error');$('viewer-overlay').hidden=true;updateLabels();return;}
    if(state.domainCameraAnchor!==undefined&&state.camera&&frame.body){
      // Keep the aircraft stationary on screen while the domain moves relative
      // to it. Mesh/field coordinates remain the native solver coordinates.
      const dx=frame.body.center[0]-state.domainCameraAnchor,eye=state.camera.position.clone(),target=state.camera.target.clone();
      state.domainCameraAnchor=undefined;eye.x+=dx;target.x+=dx;clearCameraMotion();state.camera.setTarget(target,false,true);state.camera.setPosition(eye);state.camera._aeroFit=true;
    }
    const source=frame.triangles,bodyBounds=frame.body;
    const imported=state.importedResults,field=imported?$('results-field').value:$('surface-field').value,surface=imported?state.importedSurface:state.surface;
    const values=surface?.fields?.[field]??surface?.[field],offset=imported?(surface?.surface_offset||surface?.offset||imported.surface_offset||[0,0,0]):surface?.surface_offset||state.amr?.mesh_offset;
    const hasPlacement=Array.isArray(offset)&&offset.length===3&&offset.every(Number.isFinite),rangeMode=$('surface-range-mode')?.value||'contrast',palette=$('results-palette')?.value||'spectrum';let range=null;
    let drawnSurface=null;
    const wallSamples=surface?.representation==='wall_samples',geometryIdentity=wallSamples?surface.geometry:surface?.vertices;
    const cached=state.scalarMeshCache,wantsScalar=state.mode==='surface'&&values&&hasPlacement&&(wallSamples?surface.geometry?.count>0:surface?.vertices?.length>=9);
    if(wantsScalar)range=referenceTools?.range(scalarRange(values,rangeMode))||scalarRange(values,rangeMode);
    const reuse=Boolean(wantsScalar&&range&&cached&&cached.scene===state.scene&&(!cached.mesh||!cached.mesh.isDisposed())&&cached.vertices===geometryIdentity&&cached.values===values&&cached.rangeMode===rangeMode&&cached.field===field&&cached.palette===palette&&cached.range.lo===range.lo&&cached.range.hi===range.hi&&cached.ground===groundSolverFrame()&&cached.offset.every((value,axis)=>value===offset[axis]));
    // Domain helpers and section fields refresh independently of the surface.
    // Keep immutable scalar buffers on the GPU while only those overlays change.
    clearSceneObjects(reuse?new Set(cached.objects||[cached.mesh,cached.material]):null);
    if(reuse){for(const object of cached.objects||[cached.mesh,cached.material])if(object)keep(object);drawnSurface=cached.mesh;}
    else if(wantsScalar&&range&&wallSamples){
      const start=state.sceneObjects.length;
      // Gray is geometry without a sampled pressure, never an interpolated
      // result. The pickable underlay also keeps click-to-focus available.
      if(source?.length>=9){
        drawnSurface=addTriangleSurface(source);
        if(drawnSurface?.material){
          drawnSurface.material.diffuseColor=new BABYLON.Color3(.42,.45,.48);
          drawnSurface.material.emissiveColor=new BABYLON.Color3(.42,.45,.48);
          drawnSurface.material.specularColor=BABYLON.Color3.Black();
          drawnSurface.material.disableLighting=true;
        }
      }
      const samples=window.LudwigAeroWallSurface.render(surface,values,range,{B:BABYLON,scene:state.scene,keep,color:scalarColor,ground:groundSolverFrame(),opacity:Number($('model-opacity')?.value??100)/100});
      state.scalarMeshCache={scene:state.scene,mesh:drawnSurface,material:drawnSurface?.material,objects:state.sceneObjects.slice(start),samples,vertices:geometryIdentity,values,field,range,rangeMode,palette,offset:offset.slice(),ground:groundSolverFrame()};
    }
    else if(wantsScalar&&range){
      drawnSurface=addTriangleSurface(surface.vertices,values,range,offset);
      state.scalarMeshCache={scene:state.scene,mesh:drawnSurface,material:drawnSurface.material,vertices:surface.vertices,values,field,range,rangeMode,palette,offset:offset.slice(),ground:groundSolverFrame()};
    }
    else if(wantsScalar&&source)drawnSurface=addTriangleSurface(source);
    else if(source)drawnSurface=addTriangleSurface(source);
    if(!wantsScalar||!range)state.scalarMeshCache=null;
    if(state.scalarMeshCache?.samples){const samples=state.scalarMeshCache.samples,opacity=Number($('model-opacity')?.value??100)/100;samples.material.alpha=opacity;for(const mesh of samples.meshes)mesh.setEnabled(opacity>0);}
    modelTools?.sync(frame,{surface:drawnSurface,fieldMode:state.mode==='surface',appearance:$('model-appearance')?.value||'neutral',opacity:Number($('model-opacity')?.value??100)/100,widget:$('model-widget')?.value||'none',projections:$('model-projections')?.value||'none',enabled:!activeStatuses.has(state.job?.status)&&!state.importing&&!state.uploading&&!state.importedResults});
    if(!state.reportPresentation){drawDomain(frame.domain);drawAxes(frame);referenceTools?.draw(frame);drawFlow(frame);if(!imported){refreshRecordedVectors();drawRecordedVectors(frame);}}
    if(state.mode==='mesh'&&state.meshVisible!==false)drawAmr();
    if(!state.reportPresentation)inspector?.draw();
    const units=surface?.field_units?.[field]||surface?.units?.[field]||'';
    $('surface-range').textContent=range?`${imported?field+(units?` [${units}]`:'')+' · ':''}${shortNumber(range.lo,range)} to ${shortNumber(range.hi,range)}`:'';
    if(window.LudwigPalettes)document.documentElement.style.setProperty('--result-ramp',window.LudwigPalettes.gradient(palette,range?.lo,range?.hi));
    referenceTools?.syncRange(range);
    const legend=$('surface-colour-legend');if(legend){legend.hidden=!range;if(range){
      const quantity=field==='cp'?'Pressure coefficient Cp':field==='shear'?'Shear stress':field.charAt(0).toUpperCase()+field.slice(1),unit=units||(field==='pressure'||field==='shear'?'Pa':'');
      $('surface-legend-title').textContent=`${quantity}${unit&&unit!=='1'?`, ${unit}`:''}`;
      $('surface-legend-title').title=range.mode==='manual'?'Limits set by hand':range.mode==='full'?'Full range of the data':'High contrast: the lowest and highest 2 % are cut off';
      $('surface-legend-low').textContent=shortNumber(range.lo,range);$('surface-legend-high').textContent=shortNumber(range.hi,range);rampOf(legend,range);
      legend.title=`Actual data minimum ${Number(range.actualLo).toPrecision(6)}, maximum ${Number(range.actualHi).toPrecision(6)}. ${range.mode==='manual'?'These limits were set by hand; View options, Colours, Automatic brings the automatic ones back.':range.mode==='full'?'All values use the full colour scale.':'Values outside the displayed limits use the end colours. Choose Full data range to include every value in the scale.'}`;
    }}
    const noSurface=state.mode==='surface'&&!range;
    state.viewNotice=wallSamples&&range?`${surface.count.toLocaleString()} native wall-cell/facet samples displayed as ${state.scalarMeshCache?.samples?.patchTriangles?.toLocaleString()||'fine'} LBM link patch triangles. Neutral gray shows geometry without a native pressure sample; gray is not a field value. Patches overlap at the local cell scale and are not physical integration areas. ${surface.geometry.ambiguous?surface.geometry.ambiguous.toLocaleString()+' grazing/ambiguous sides are shown two-sided.':''}`:imported?(noSurface?'Choose an available imported surface field or enable Section for volume fields.':''):!source?'Load a geometry file to place a model in this domain.':noSurface?(values&&!hasPlacement?'Surface field is waiting for the solver mesh placement.':'Surface pressure appears when the solver exports its first field.'):'';
    $('viewer-overlay').textContent='';$('viewer-overlay').hidden=true;
    $('viewer-note').textContent=state.amr?'Solver placement and snapped domain · drag to orbit · right drag to pan · wheel to zoom':
      'Domain preview · +X prescribed flow · build for the snapped lattice · drag to orbit';
    updateLabels();updateResultViewStatus();window.LudwigAeroLayout?.refreshNotices();
    if(state.pendingStudyCamera&&state.camera&&source){const saved=state.pendingStudyCamera;state.pendingStudyCamera=null;state.keepCamera=true;state.camera.setTarget(new BABYLON.Vector3(...saved.target));state.camera.alpha=saved.alpha;state.camera.beta=saved.beta;state.camera.radius=saved.radius;state.camera._aeroFit=true;}
    else if(!state.camera?.target||!state.camera._aeroFit){
      // A new mesh is shown around the model; everything else starts with the whole domain.
      if((state.amr||state.mode==='surface')&&frame.body)fit(frame.body);else fitDisplayedDomain();
      state.camera._aeroFit=true;}
    const serial=state.viewRenderSerial||0;
    state.scene.onAfterRenderObservable.addOnce(()=>{
      if(serial!==(state.viewRenderSerial||0))return;
      state.renderIdentity={jobId:state.jobId||null,step:surface?.step??null,mode:state.mode,representation:wallSamples?'wall_samples':'facet_averages',sampleCount:wallSamples?surface.count:null,field,sourceUrl:surface?.sourceUrl||null,geometrySha256:surface?.geometrySha256||null,frameSha256:surface?.frameSha256||null,colourLimits:range?[range.lo,range.hi]:null,palette};
      window.dispatchEvent(new CustomEvent('ludwig-aero-view-ready',{detail:state.renderIdentity}));
    });
  }
  function queueRender() {state.renderIdentity=null;state.viewRenderSerial=(state.viewRenderSerial||0)+1;if(!state.renderQueued){state.renderQueued=true;requestAnimationFrame(renderScene);}}
  async function applyImportedResults(dataset,surface=null) {
    const initialJob=state.jobId,initialModel=state.modelId,active={...dataset,id:dataset.id||dataset.dataset_id};
    if(dataset.amr_url){try{active.amr=await api(dataset.amr_url);}catch(error){console.warn('Imported AMR metadata could not be displayed:',error);}}
    if(activeStatuses.has(state.job?.status)||state.resumePending||state.importing||state.uploading||initialJob!==state.jobId||initialModel!==state.modelId)throw new Error('The current case changed or became active. Read the results again after it finishes.');
    state.importedResults=active;state.importedSurface=surface;state.importedResultsReference=null;
    if(state.inspector){state.inspector.data=null;state.inspector.key=null;state.inspector.error='';if(!surface){state.inspector.enabled=true;state.inspector.field=['velocity','pressure','density','u','v','w','vorticity','mach','temperature'].includes(state.importedField)?state.importedField:'mesh';if(!dataset.volume&&dataset.cuts?.length){state.inspector.axis=dataset.cuts[0].axis;state.inspector.position=dataset.cuts[0].position;}}}
    state.mode=surface?(Object.keys(surface.fields||{}).length?'surface':'geometry'):'mesh';syncViewButtons();if(state.camera)state.camera._aeroFit=false;
    inspector?.levelControls();updateResultViewStatus();queueRender();
  }
  function clearImportedResults(render=true) {
    state.importedResults=null;state.importedSurface=null;state.importedResultsReference=null;
    if(state.inspector){state.inspector.data=null;state.inspector.key=null;state.inspector.error='';}
    if($('results-source'))$('results-source').value='simulation';inspector?.levelControls();updateResultViewStatus();if(render)queueRender();
  }
  function setImportedField(field) {
    state.importedField=field;if(!state.importedResults)return;
    if(state.importedSurface?.fields?.[field])state.mode='surface';
    else if((state.importedResults.volume||state.importedResults.cuts?.length)&&['velocity','pressure','density','u','v','w','vorticity','mach','temperature'].includes(field)){
      if(state.importedSurface)state.mode='geometry';
      if(state.inspector){Object.assign(state.inspector,{enabled:true,field,data:null,key:null,error:''});$('section-field').value=field;}
    }
    syncViewButtons();queueRender();
  }
  function initScene() {
    if(typeof BABYLON==='undefined'){$('viewer-overlay').textContent='Babylon.js did not load. Reload the page to use the 3D workbench.';return;}
    try{
      const canvas=$('viewer'),engine=new BABYLON.Engine(canvas,true,{preserveDrawingBuffer:false,stencil:true});
      const scene=new BABYLON.Scene(engine);scene.clearColor=new BABYLON.Color4(.055,.15,.2,1);
      const camera=new BABYLON.ArcRotateCamera('aero-camera',-Math.PI/2-.38,1.08,9,v3(0,0,0),scene);
      camera.lowerRadiusLimit=.005;camera.upperRadiusLimit=1e8;camera.wheelDeltaPercentage=.06;
      camera.inertia=0;camera.panningInertia=0;camera.panningSensibility=0;camera.useInputToRestoreState=false;
      camera.attachControl(canvas,true,false,-1);
      if(camera.inputs.attached.pointers)camera.inputs.attached.pointers.buttons=[0];
      if(camera.movement){camera.movement.panInertia=0;camera.movement.rotationInertia=0;camera.movement.zoomInertia=0;}
      installViewerGestures(canvas,scene,camera);
      const light=new BABYLON.HemisphericLight('ambient',new BABYLON.Vector3(.2,1,.3),scene);light.intensity=.8;light.groundColor=new BABYLON.Color3(.32,.36,.4);
      const key=new BABYLON.DirectionalLight('key',new BABYLON.Vector3(-.5,-.8,.4),scene);key.intensity=.55;
      state.engine=engine;state.scene=scene;state.camera=camera;
      initModelTools();
      engine.runRenderLoop(()=>{if(canvas.clientWidth&&canvas.clientHeight){scene.render();projectAxisLabels();}});window.addEventListener('resize',()=>engine.resize());
      new ResizeObserver(()=>engine.resize()).observe(canvas.parentElement);
    }catch(error){$('viewer-overlay').textContent=`WebGL could not start: ${error.message}`;}
  }
  function initModelTools() {
    if(!state.scene||!window.LudwigAeroModelTools)return;
    try{modelTools=window.LudwigAeroModelTools.create({BABYLON,scene:state.scene,
      getSourceFile:()=>state.originalFile||null,getSourceBounds:()=>state.sourceBounds,getTransformSettings:transformSettings,
      setTransformSettings(settings){for(const [key,prefix] of [['scale','scale'],['rotation_deg','rotate'],['translation','move']])for(let i=0;i<3;i++)$(prefix+'-'+['x','y','z'][i]).value=String(Number(settings[key][i].toPrecision(10)));},
      onTransformCommit:invalidateMesh,onRender:queueRender,
      onAvailability(info){updateModelAppearance(info);updateLabels();},
      onStatus(text,error){state.modelToolStatus=text;if(error)progress(`Appearance error: ${text}`,'Appearance unavailable');updateLabels();}});
    }catch(error){state.modelToolStatus=`Model tools are unavailable: ${error.message}`;console.warn(state.modelToolStatus);}
  }

  function readLBMP(buffer) {
    const v=new DataView(buffer);if(v.byteLength<16||String.fromCharCode(...new Uint8Array(buffer,0,4))!=='LBMP')throw new Error('Invalid surface field file.');
    const version=v.getUint32(4,true),n=v.getUint32(8,true),objects=v.getUint32(12,true);
    if(version!==1||!n||n>5_000_000||objects>10000||n*64+16+objects*4>v.byteLength)throw new Error('Unsupported or incomplete surface field version or size.');
    let pos=16;const names=[],decoder=new TextDecoder();
    for(let i=0;i<objects;i++){
      if(pos+4>v.byteLength)throw new Error('Truncated surface field.');
      const len=v.getUint32(pos,true);pos+=4;if(len>4096||pos+len>v.byteLength)throw new Error('Invalid surface object name.');
      names.push(decoder.decode(new Uint8Array(buffer,pos,len)));pos+=len;
    }
    const total=(n*9+n*3+n*4)*4;
    if(pos+total>v.byteLength)throw new Error('Truncated surface field values.');
    const readFloat=count=>{const out=new Float32Array(count);for(let i=0;i<count;i++)out[i]=v.getFloat32(pos+i*4,true);pos+=count*4;return out;};
    const readInt=count=>{const out=new Int32Array(count);for(let i=0;i<count;i++)out[i]=v.getInt32(pos+i*4,true);pos+=count*4;return out;};
    return {version,names,vertices:readFloat(n*9),normals:readFloat(n*3),pressure:readFloat(n),shear:readFloat(n),cp:readFloat(n),objectIds:readInt(n)};
  }
  async function maybeLoadAmr(job) {
    const url=apiUrl(job?.artifacts?.amr);
    if(!url||url===state.amrUrl)return;
    try{
      const response=await fetch(url,{cache:'no-store'});if(!response.ok)throw new Error(`HTTP ${response.status}`);
      const data=await response.json();
      if(state.jobId!==job.job_id)return;
      if(!Array.isArray(data?.domain_size)||!Array.isArray(data?.levels))throw new Error('Invalid AMR artifact.');
      state.amr=data;state.amrUrl=url;refitCamera();
      inspector?.levelControls();if(state.mode==='mesh')inspector?.showSlice();
      queueRender();
    }catch(error){progress(`Lattice built, but its 3D artifact could not be displayed: ${error.message}`,job.status);}
  }
  function bindNativeSurface(data,record={}){
    if(record.geometry_frame==='domain'){data.surface_offset=[0,0,0];data.geometry_frame='domain';return data;}
    if(record.geometry_frame==='solver_local'&&Array.isArray(record.mesh_offset_m)){data.surface_offset=record.mesh_offset_m.slice();data.geometry_frame='solver_local';return data;}
    const vertices=state.amr?.geometry?.vertices;
    if(!vertices||vertices.length!==data.vertices.length)throw new Error('The surface snapshot does not match the solver mesh face count. Load its matching mesh or VTK surface.');
    data.vertices=Float32Array.from(vertices);data.surface_offset=[0,0,0];data.geometry_frame='domain';
    return data;
  }
  function selectedSurfaceRecord(job){
    const artifacts=job?.artifacts||{},choice=$('surface-representation')?.value||'auto';
    const key=choice==='facet'?'surface_facet_latest':choice==='native'?'surface_native_latest':'surface_latest';
    const url=apiUrl(artifacts[key]||(choice==='facet'&&!artifacts.surface_native_latest?artifacts.surface_latest:null));
    if(!url)return null;
    return {...(artifacts[key+'_info']||artifacts.surface_latest_info||{}),...(artifacts.surfaces||[]).find(item=>item.url===url),url};
  }
  async function readSurfaceRecord(record){
    if(/\.lbmw(?:\?|$)/i.test(record.url))return window.LudwigAeroWallSurface.load(record);
    const response=await fetch(record.url,{cache:'no-store'});if(!response.ok)throw new Error(`HTTP ${response.status}`);
    const data=bindNativeSurface(readLBMP(await response.arrayBuffer()),record);data.step=record.step??Number(/_(\d+)\.lbmp(?:\?|$)/i.exec(record.url)?.[1]);data.sourceUrl=record.url;return data;
  }
  function syncSurfaceQuantities(surface){
    const select=$('surface-field');for(const option of select.options)option.disabled=!(surface?.fields?.[option.value]??surface?.[option.value]);
    if(select.selectedOptions[0]?.disabled)select.value=surface?.cp?'cp':'pressure';
    const description=$('surface-sampling-note');if(description)description.textContent=surface?.representation==='wall_samples'?`${surface.count.toLocaleString()} samples, each with the value of the cell at the wall. Grey marks geometry without a sample. Wall shear is shown as triangle averages only.`:'Averages over the triangles of the model. Wall samples show more detail when the solver saved them.';
  }
  async function maybeLoadSurface(job,force=false) {
    if(!force&&(state.liveResults===false||state.surfaceFollowLive===false))return;
    const record=selectedSurfaceRecord(job),url=record?.url,filenameStep=/_(\d+)\.lbmw?(?:p)?(?:\?|$)/i.exec(url||'')?.[1];
    const step=finite(filenameStep)?Number(filenameStep):finite(record?.step)?Number(record.step):null,key=`${url}:${step??'unknown'}`;
    if(!url||(!force&&state.lastSurfaceKey===key)||(!force&&job.status!=='completed'&&Date.now()-state.lastSurfaceAt<8000))return;
    state.lastSurfaceAt=Date.now();
    try{
      state.renderIdentity=null;const data=await readSurfaceRecord({...record,step});if(state.jobId!==job.job_id)return;data.step=step;state.surface=data;syncSurfaceQuantities(data);state.surfaceError=null;state.lastSurfaceKey=key;if(state.autoSurfaceDisplay){showSurfaceFirst();state.autoSurfaceDisplay=false;}
      updateResultViewStatus();if(state.mode==='surface')queueRender();
    }catch(error){state.surfaceError=error.message;updateResultViewStatus();console.warn('Surface field unavailable:',error);}
  }
  function cutOptions(job) {
    const cuts=Array.isArray(job?.artifacts?.cuts)?job.artifacts.cuts:[],select=$('cut-result-select'),prior=state.selectedCut;
    select.replaceChildren();
    for(let i=0;i<cuts.length;i++){
      const cut=cuts[i],option=document.createElement('option');option.value=String(i);
      option.textContent=`${String(cut.axis||'?').toUpperCase()} = ${fmt(cut.position)} m · step ${fmt(cut.step)}`;
      select.appendChild(option);
    }
    if(cuts.length&&!state.selectedCutPlane){   // begin with the plane along the flow, across the span
      const side=cuts.find(cut=>cut.axis===(groundSolverFrame()?'z':'y'))||cuts[0];state.selectedCutPlane={axis:side.axis,position:Number(side.position)};}
    if(!cuts.length){const o=document.createElement('option');o.textContent='No recorded planes';o.value='';select.appendChild(o);}
    select.disabled=!cuts.length;$('cut-field').disabled=!cuts.length;
    const retained=state.selectedCutRecord&&cuts.findIndex(cut=>(cut.url||cut.json_url||`${cut.axis}:${cut.position}:${cut.step}`)===state.selectedCutRecord);
    let chosen=Number.isInteger(retained)&&retained>=0?retained:cuts.length&&prior&&Number(prior)<cuts.length?Number(prior):Math.max(0,cuts.length-1);
    if(state.liveResults!==false&&state.cutFollowLive!==false&&cuts.length){
      const plane=state.selectedCutPlane;let candidates=cuts.map((cut,index)=>({cut,index}));
      if(plane){const matching=candidates.filter(({cut})=>cut.axis===plane.axis&&Math.abs(Number(cut.position)-plane.position)<1e-6);if(matching.length)candidates=matching;}
      chosen=candidates.sort((a,b)=>Number(a.cut.step||0)-Number(b.cut.step||0)).at(-1).index;
    }
    select.value=String(chosen);if(cuts[chosen])state.selectedCutPlane={axis:cuts[chosen].axis,position:Number(cuts[chosen].position)};
    state.selectedCut=select.value;if(cuts[chosen])state.selectedCutRecord=cuts[chosen].url||cuts[chosen].json_url||`${cuts[chosen].axis}:${cuts[chosen].position}:${cuts[chosen].step}`;
    renderCut(job);if(state.liveResults!==false)refreshRecordedVectors(job,true);
  }
  function paintNumericCut(data) {
    state.lastNumericCut=data;
    data=window.LudwigMeshInspector.visibleField(data,state.levelVisibility,state.importedResults?.amr||state.amr);
    const n1=Number(data.n1),n2=Number(data.n2),values=data.values;
    if(!Number.isInteger(n1)||!Number.isInteger(n2)||n1<2||n2<2||n1*n2>2_000_000||!Array.isArray(values)||values.length!==n1*n2)
      throw new Error('Invalid numeric cut dimensions.');
    const raw=scalarRange(values,$('surface-range-mode')?.value||'contrast',{plane:true}),range=referenceTools?.range(raw,'recorded',data.field)||raw,canvas=$('cut-canvas');$('cut-scale').hidden=!range;if(!range){canvas.width=n1;canvas.height=n2;canvas.getContext('2d').clearRect(0,0,n1,n2);canvas.hidden=false;$('cut-result-note').textContent='No values to show: the mesh levels of this plane are hidden. Show them in the 3D view under View options, Mesh levels.';return;}
    referenceTools?.syncRange(range,'recorded',data.field);
    canvas.width=n1;canvas.height=n2;const ctx=canvas.getContext('2d'),pixels=ctx.createImageData(n1,n2);
    for(let j=0;j<n2;j++)for(let i=0;i<n1;i++){
      const value=values[i+j*n1],dst=((n2-j-1)*n1+i)*4,rgb=typeof value==='number'&&Number.isFinite(value)?scalarColor(value,range).map(v=>Math.round(v*255)):[33,43,51];
      pixels.data[dst]=rgb[0];pixels.data[dst+1]=rgb[1];pixels.data[dst+2]=rgb[2];pixels.data[dst+3]=255;
    }
    ctx.putImageData(pixels,0,0);canvas.hidden=false;applyRecordedCutZoom();
    $('cut-result-note').textContent=`${String(data.normal_axis||'?').toUpperCase()} = ${fmt(data.normal_coord_m)} m · step ${fmt(data.step)} · ${String(data.axis1||'?').toUpperCase()} to the right, ${String(data.axis2||'?').toUpperCase()} up`;
    $('cut-scale-low').textContent=shortNumber(range.lo,range);$('cut-scale-high').textContent=shortNumber(range.hi,range);
    rampOf($('cut-scale'),range);
    $('cut-scale-unit').textContent=`${$('cut-field').selectedOptions?.[0]?.textContent||data.field}${data.units&&data.units!=='1'?`, ${data.units}`:''}`;
  }
  async function renderCut(job=state.job,force=false) {
    if(!force&&state.liveResults===false)return;
    const cuts=Array.isArray(job?.artifacts?.cuts)?job.artifacts.cuts:[],cut=cuts[Number($('cut-result-select').value)],img=$('cut-image'),canvas=$('cut-canvas');
    const hasDisplay=Boolean(state.cutDisplayJobId&&state.cutDisplayJobId===job?.job_id);
    if(!cut){if(!hasDisplay){img.hidden=true;canvas.hidden=true;$('cut-scale').hidden=true;}$('cut-result-note').textContent=hasDisplay?'The last plane stays in view while the list of files is read again.':'Planes are recorded during a run; their positions are set under Run.';return;}
    const field=$('cut-field').value,json=apiUrl(cut.json_url),key=`${json}:${field}:${cut.step}`;
    if(json){
      if(state.cutRenderKey===key)return;
      state.cutRenderKey=key;
      try{
        const separator=json.includes('?')?'&':'?',data=await api(`${json}${separator}field=${encodeURIComponent(field)}`);
        if(state.cutRenderKey!==key)return;
        paintNumericCut(data);state.cutDisplayJobId=job.job_id;img.hidden=true;img.removeAttribute('src');return;
      }catch(error){console.warn('Numeric cut unavailable:',error);state.cutRenderKey=null;}
    }
    const png=cut.png_urls||{},url=apiUrl(png[field]||png.velocity||png.pressure);
    if(url){canvas.hidden=true;$('cut-scale').hidden=true;img.src=url;img.hidden=false;state.cutDisplayJobId=job.job_id;applyRecordedCutZoom();$('cut-result-note').textContent=`${String(cut.axis).toUpperCase()} = ${fmt(cut.position)} m · step ${fmt(cut.step)} · solver image.`;}
    else{if(!hasDisplay){img.hidden=true;canvas.hidden=true;$('cut-scale').hidden=true;}$('cut-result-note').textContent=`${String(cut.axis).toUpperCase()} = ${fmt(cut.position)} m · step ${fmt(cut.step)}. ${hasDisplay?'This quantity is not available; the last one stays in view.':'Its data file is under Loads and files.'}`;}
  }
  function renderMeshDetails(job) {
    const actual=job?.actual,node=$('mesh-details'),dims=actual?.domain_size_m;
    if(!actual||!Array.isArray(dims)||dims.length!==3){node.hidden=true;return;}
    const dimension=value=>Number(value).toLocaleString(undefined,{maximumSignificantDigits:4});
    const lines=[`Domain ${dims.map(dimension).join(' × ')} m.`],requested=job?.estimate?.domain_size_m;
    const adjustment=job?.case?.domain_adjustment||job?.estimate?.domain_adjustment;
    if(adjustment?.expanded){lines.push(adjustment.message||'Free-air domain expanded automatically.');if(Array.isArray(adjustment.requested_size_m))lines.push(`Original envelope ${adjustment.requested_size_m.map(dimension).join(' × ')} m.`);}
    if(finite(job?.case?.target_vram_gb))lines.push(`VRAM target ${Number(job.case.target_vram_gb).toFixed(2)} GB; selected finest cell size ${dimension(job.case.surface_dx)} m; estimated run allocation ${Number(actual.memory_gb).toFixed(2)} GB.`);
    let warning=false;
    if(Array.isArray(requested)&&requested.length===3&&dims.some((v,i)=>Number(v)>Number(requested[i])*1.02)){
      lines.push(`Requested envelope ${requested.map(dimension).join(' × ')} m; the solver expanded the lattice domain.`);
    }
    let qualityWarning=actual.quality_warning||actual.quality?.warning||'';
    const openOverride=$('geometry-handling')?.value==='two_sided_open'&&actual.run_blocked_by_geometry===true;
    if(openOverride){qualityWarning=actual.geometry_warning?qualityWarning.replace(actual.geometry_warning,'').trim():actual.run_blocked_by_mesh_quality?qualityWarning:'';lines.push('Two-sided / intentional open surface selected. Run will apply this policy to the existing mesh; topology audit notes remain available under information.');}
    const levels=Array.isArray(actual.levels)?actual.levels:[];
    const finest=levels.filter(l=>finite(l.dx_m)&&Number(l.dx_m)>0).sort((a,b)=>Number(a.dx_m)-Number(b.dx_m))[0];
    if(finest){
      const count=Number(actual.finest_wall_cells??finest.bouzidi_boundary_cells),numLevels=actual.num_levels??levels.length;
      lines.push(`${numLevels} level${Number(numLevels)===1?'':'s'}; finest Δx = ${dimension(finest.dx_m)} m; ${fmt(count)} finest-level Bouzidi boundary cells.`);
      if(finite(actual.wall_cells_per_surface_cell))lines.push(`${dimension(actual.wall_cells_per_surface_cell)} wall cells per target surface cell.`);
      if(!qualityWarning&&Number.isFinite(count)&&count<16){warning=true;
        lines.push(count===0?'No body boundary cells lie on the finest level. Reduce cell size or inspect refinement before running.':
          `Only ${fmt(count)} body boundary cells lie on the finest level. Inspect surface coverage before running.`);}
    }
    if(qualityWarning){warning=true;lines.push(String(qualityWarning));}
    else if(actual.run_blocked_by_mesh_quality===true||actual.quality?.runnable===false){warning=true;lines.push('Run disabled by the mesh quality check.');}
    if(actual.mesh==='octree'&&actual.octree){
      const o=actual.octree,r=o.reports||{};
      lines.push(`Octree: ${fmt(o.fluid_cells_total)} fluid cells in ${fmt(o.stored_slots)} stored slots; weighted work ${Number(o.work_W).toExponential(2)}; bands ${o.band_fine}/${o.band}${Number(o.wake_length)>0?`; wake ${o.wake_length} body lengths at level ${o.wake_level}`:''}. ${fmt(r.wall_cells)} wall cells, ${fmt(r.cut_links)} cut links; unreached surface ${(100*Number(r.unreached_triangle_area_fraction||0)).toFixed(1)} %. RAM ${Number(actual.memory_gb).toFixed(2)} GB; no GPU is used.`);
      if(Number(r.leak_cells)>0){warning=true;lines.push(`${fmt(r.leak_cells)} fluid cells lie inside the surface by the parity check: the STL is open or self-intersecting there. Inspect the model before trusting the mesh.`);}
    }
    node.textContent=lines.join('\n');node.classList.toggle('warning',warning);node.hidden=false;window.LudwigAeroLayout?.refreshNotices();
  }
  function renderJob(job) {
    state.job=job;const status=String(job.status||'unknown'),estimate=job.estimate||{},actual=job.actual||{},progressInfo=job.progress||{};
    updateFilePaths();
    if(job.case)state.activeConfig=job.case;
    if(status==='mesh_ready'&&!state.draftDirty&&state.resolvedJob!==job.job_id){
      const resolved=job.case?.domain||{},editable=(resolved.sizing||'minimum')!=='fixed'?(job.case?.requested_domain||job.case?.domain_adjustment?.requested_domain||resolved):resolved;
      for(const key of ['upstream','downstream','lateral','height'])if(finite(editable[key]))$(key).value=String(editable[key]);
      state.resolvedJob=job.job_id;
    }
    if(status==='mesh_ready'&&!state.draftDirty&&finite(job?.case?.target_vram_gb))$('surface-dx').value=String(job.case.surface_dx);
    $('metric-cells').textContent=fmt(actual.cells??estimate.cells);
    const memory=actual.memory_gb??estimate.memory_gb,measuring=estimate.measured===false&&!finite(actual.memory_gb);$('metric-memory').textContent=measuring?'Measuring':finite(memory)?`${Number(memory).toFixed(2)} GB`:'—';
    const octreeJob=job?.case?.solver==='q19_octree';
    const fits=gpuFit(job),fit=octreeJob?'This solver uses the computer\'s memory, not the GPU':fits===false?'Above the GPU memory limit':fits===true?'Within the GPU memory limit':measuring?'Being measured':'Not known yet';
    $('metric-fit').textContent=fit;$('metric-fit').dataset.fit=octreeJob||fits===true?'good':fits===false?'bad':'';
    if($('metric-memory-label'))$('metric-memory-label').textContent=octreeJob?'RAM':'VRAM';
    const selectedBudget=selectedGpuBudget(job);$('metric-budget').textContent=octreeJob?'—':finite(selectedBudget)?`${Number(selectedBudget).toFixed(1)} GB`:'Unknown';
    const draftNote=state.draftDirty?' The set-up has changed; create a new mesh to apply it.':'';
    progress((job.mesh_proposal&&job.run_started_utc?status==='completed'?'Saved solver results available':status.replaceAll('_',' '):job.message||status.replaceAll('_',' '))+draftNote,status.replaceAll('_',' '));
    const meshActive=['meshing','sizing','mesh_sizing'].includes(status),meshProgress=job.mesh_progress||{};
    window.LudwigAeroLayout?.setMeshBuildProgress({active:meshActive,status:meshActive?'creating':status==='mesh_ready'?'ready':(status==='mesh_failed'||status==='cancelled'&&job.cancel_reason==='gpu_budget_exceeded')?'error':'idle',percent:status==='mesh_ready'?100:finite(meshProgress.percent)?Number(meshProgress.percent):null,stage:meshProgress.phase||'Creating mesh',message:meshProgress.detail||job.message||'',log:job.activity_log||[],jobId:job.job_id});
    if(job.mesh_proposal && ['mesh_failed','cancelled'].includes(status) && !job.run_started_utc){if(state.meshProposal!==job.mesh_proposal)showMeshProposal(job.mesh_proposal,job.message||'A different mesh size is required.');}
    const percent=Number(progressInfo.percent);
    if(meshActive){if(finite(meshProgress.percent))$('job-progress').value=Number(meshProgress.percent);else $('job-progress').removeAttribute('value');if($('job-progress-label'))$('job-progress-label').textContent='Creating mesh…';}
    else{$('job-progress').value=status==='completed'?100:Number.isFinite(percent)?Math.max(0,Math.min(100,percent)):0;if($('job-progress-label'))$('job-progress-label').textContent=`Solving${Number.isFinite(percent)&&percent>0?` · ${percent.toFixed(0)} %`:'…'}`;}
    window.LudwigOutputControls?.render(job);renderSolverProgress(job);resultBrowser?.render(job);updateVramTarget(job.estimate?.gpu);
    renderMeshDetails(job);cutOptions(job);scheduleOutputEstimate();updateActions();updateBudgetGuard(job);
  }
  async function attachStudyResults(id,{compatible=true}={}){
    if(!jobIdPattern.test(id))return;const modelId=state.modelId;
    const job=await api(`/api/aero/jobs/${encodeURIComponent(id)}`);if(state.modelId!==modelId)return;
    state.jobId=id;state.job=job;state.activeConfig=job.case;state.draftDirty=compatible===false;persistJob(id);
    state.restoredJobId=id;clearMeshProposal();renderJob(job);await maybeLoadAmr(job);if(job.artifacts?.surface_latest){showSurfaceFirst();await maybeLoadSurface(job,true);}
    if(compatible===false)progress('These results come from an earlier set-up of this study. Create a new mesh to run the present one.','Historical results');
    updateActions();queueRender();if(activeStatuses.has(job.status))pollLater(id,2000);
  }
  async function loadLatestResults(force=false){
    if(!state.jobId)return;state.surfaceFollowLive=true;state.cutFollowLive=true;
    const id=state.jobId,job=await api(`/api/aero/jobs/${encodeURIComponent(id)}`);if(state.jobId!==id)return;
    renderJob(job);await maybeLoadAmr(job);if(state.jobId!==id)return;await maybeLoadSurface(job,true);if(state.jobId!==id)return;state.cutRenderKey=null;await renderCut(job,true);queueRender();
  }
  function readLatest(force=false){
    return loadLatestResults(force).catch(error=>window.LudwigAeroLayout?.showMessage(`The latest results could not be read: ${error.message}`,{urgent:true,title:'Results'}));
  }
  async function showSurfaceResults({refresh=false}={}){
    if(state.importedResults&&!state.importedSurface&&state.surface)clearImportedResults(false);
    if(!state.importedResults&&state.jobId&&(refresh||!state.surface))await loadLatestResults(true);
    const surface=state.importedResults?state.importedSurface:state.surface;
    if(!surface){
      updateResultViewStatus();
      window.LudwigAeroLayout?.showMessage(state.surfaceError?`The surface could not be loaded: ${state.surfaceError}`:'This case has no surface field yet. Run it, open a study with results, or read result files under Loads and files.',{title:'No surface field',urgent:true});
      return false;
    }
    const fieldSelect=$(state.importedResults?'results-field':'surface-field');
    if(!state.importedResults)syncSurfaceQuantities(surface);
    if(!(surface.fields?.[fieldSelect.value]??surface[fieldSelect.value])){
      const field=Array.from(fieldSelect.options||[]).find(option=>surface.fields?.[option.value]??surface[option.value]);if(field)fieldSelect.value=field.value;
    }
    // "Show surface" always restores the full coloured surface. A section may
    // have clipped it completely during an earlier inspection; data were still
    // loaded, but the view looked empty with no obvious recovery action.
    if(state.inspector){state.inspector.clip=false;if($('section-clip'))$('section-clip').checked=false;}
    state.mode='surface';syncViewButtons();selectResultPane('scene');queueRender();return true;
  }
  // Three digits, and more where the limits of a scale lie close together (291.2 to 292.6 K).
  function shortNumber(value,range=null){
    const v=Number(value),spread=range?Math.abs(range.hi-range.lo):0;
    const digits=v&&spread>0?Math.min(9,Math.max(3,Math.ceil(Math.log10(Math.abs(v)/spread))+2)):3;
    return String(Number(v.toPrecision(digits))).replace('-','−');
  }
  // A colour key shows the colours of its own limits: with the signed palette zero is not always in the middle.
  function rampOf(key,range){key?.style.setProperty('--result-ramp',window.LudwigPalettes?.gradient($('results-palette')?.value||window.LudwigPalettes.get(),range.lo,range.hi)||'');}
  const recordedCutView={zoom:1,pan:[0,0]};
  function applyRecordedCutZoom(){
    for(const id of ['cut-canvas','cut-image']){const node=$(id);if(node?.style)node.style.transform=`translate(${recordedCutView.pan[0]}px, ${recordedCutView.pan[1]}px) scale(${recordedCutView.zoom})`;}
    const status=$('cut-zoom-status');if(status)status.textContent=`${Math.round(recordedCutView.zoom*100)}%`;
  }
  function zoomRecordedCut(factor,point=null){
    const viewport=$('recorded-cut-viewport'),rect=viewport?.getBoundingClientRect?.(),old=recordedCutView.zoom,next=Math.max(1,Math.min(128,old*factor));
    const anchor=point||(rect?[rect.width/2,rect.height/2]:[0,0]),center=rect?[rect.width/2,rect.height/2]:anchor,ratio=next/old;
    recordedCutView.pan=anchor.map((v,i)=>v-center[i]-(v-center[i]-recordedCutView.pan[i])*ratio);recordedCutView.zoom=next;
    if(next===1)recordedCutView.pan=[0,0];applyRecordedCutZoom();
  }
  function wireRecordedCutZoom(){
    const viewport=$('recorded-cut-viewport');if(!viewport)return;let pan=null;
    const point=event=>{const rect=viewport.getBoundingClientRect();return [event.clientX-rect.left,event.clientY-rect.top];};
    viewport.addEventListener('wheel',event=>{event.preventDefault();zoomRecordedCut(Math.exp(-event.deltaY*.0015),point(event));},{passive:false});
    viewport.addEventListener('pointerdown',event=>{if(![0,2].includes(event.button))return;event.preventDefault();pan={id:event.pointerId,start:point(event),offset:recordedCutView.pan.slice()};try{viewport.setPointerCapture(event.pointerId);}catch{}});
    viewport.addEventListener('pointermove',event=>{if(pan?.id!==event.pointerId)return;event.preventDefault();const p=point(event);recordedCutView.pan=p.map((v,i)=>pan.offset[i]+v-pan.start[i]);applyRecordedCutZoom();});
    const finish=event=>{if(pan?.id!==event.pointerId)return;pan=null;try{viewport.releasePointerCapture(event.pointerId);}catch{}};
    viewport.addEventListener('pointerup',finish);viewport.addEventListener('pointercancel',finish);viewport.addEventListener('lostpointercapture',()=>{pan=null;});
    viewport.addEventListener('contextmenu',event=>event.preventDefault());
    const reset=()=>{recordedCutView.zoom=1;recordedCutView.pan=[0,0];applyRecordedCutZoom();};viewport.addEventListener('dblclick',reset);
    $('cut-zoom-in')?.addEventListener('click',()=>zoomRecordedCut(1.5));$('cut-zoom-out')?.addEventListener('click',()=>zoomRecordedCut(1/1.5));$('cut-reset-zoom')?.addEventListener('click',reset);
    applyRecordedCutZoom();
  }
  // The first surface field of a run: shown at once, with the camera on the model instead of the whole domain.
  function showSurfaceFirst(){state.mode='surface';refitCamera();syncViewButtons();}
  // New results are shown around the model, unless the camera came with a study or was moved by hand.
  function refitCamera(){if(state.camera&&!state.keepCamera)state.camera._aeroFit=false;}
  function renderSolverProgress(job){
    const monitor=job.monitoring||{},gpu=monitor.gpu||{},ram=monitor.ram||{},process=ram.solver||{},residual=monitor.residuals||{};
    const metrics={iteration:Number(monitor.iteration??job.progress?.step??0),total_iterations:Number(monitor.total_iterations??job.case?.steps??0),
      residual:residual.available?residual.values:null,elapsed_s:monitor.wall_s??monitor.elapsed_s,
      gpu_used_gb:gpu.used_gb,gpu_total_gb:gpu.total_gb,gpu_process_gb:gpu.process_used_gb??gpu.recorded_solver_used_gb,gpu_process_source:gpu.process_used_gb==null?'recorded':'live',
      process_ram_gb:process.working_set_gb,process_ram_source:process.source,pid:process.pid,system_ram_used_gb:ram.system_used_gb,system_ram_total_gb:ram.system_total_gb};
    const log=[...(job.activity_log||[])],diagnostics=monitor.diagnostics||{},coefficients=monitor.coefficients||{};
    const details=[...Object.entries(diagnostics).filter(([key,value])=>/rho|min|max|MLUPS/i.test(key)&&Number.isFinite(value)).slice(0,6),...Object.entries(coefficients).slice(0,5)].map(([key,value])=>`${key}=${Number(value).toPrecision(5)}`);
    if(details.length)log.push({message:details.join(' | ')});
    const active=['running','waiting_for_gpu','queued','starting'].includes(job.status),status=active?job.status:['completed','failed'].includes(job.status)?job.status:job.status==='cancelled'&&job.run_started_utc?'cancelled':'idle';
    window.LudwigAeroLayout?.setSolverProgress?.({active,status,percent:Number(monitor.progress_percent??job.progress?.percent??0),phase:!active&&state.restoredJobId===job.job_id?'Saved run':monitor.phase?.label,message:job.run_started_utc&&job.mesh_proposal?.message===job.message?'Saved solver run':monitor.phase?.detail||job.message,metrics,log,jobId:job.job_id,restored:state.restoredJobId===job.job_id});
  }
  async function viewSurfaceRecord(file){
    const jobId=state.jobId;
    const native=['lbmp','lbmw'].includes(file.format)||/\.lbmw(?:p)?(?:\?|$)/i.test(file.url)?file:(state.job?.artifacts?.surfaces||[]).find(item=>item.format==='lbmp'&&Number(item.step)===Number(file.step));
    if(!native){if(window.LudwigAeroResults?.readUrl)return window.LudwigAeroResults.readUrl(file);throw new Error('Use the matching native surface or load this VTK file after the run.');}
    state.renderIdentity=null;const data=await readSurfaceRecord(native);if(state.jobId!==jobId)return;
    state.surface=data;state.surfaceFollowLive=false;if($('surface-representation'))$('surface-representation').value=data.representation==='wall_samples'?'native':'facet';syncSurfaceQuantities(data);await showSurfaceResults();
  }
  async function prepareReportView({jobId=state.jobId,step=null,sourceUrl=null,geometrySha256=null,frameSha256=null,field='cp',fit=false}={}){
    if(!['cp','pressure'].includes(field))throw new Error('Native wall reports support Cp or pressure only.');
    if(jobId!==state.jobId)throw new Error('The reporting view is attached to another study.');
    if(sourceUrl){
      const findRecord=()=>(state.job?.artifacts?.surfaces||[]).find(item=>item.url===sourceUrl);
      let record=findRecord();
      // The reporting tab may have been opened while a mesh was ready and
      // stopped polling before another client started the run. Refresh once
      // before rejecting a newly written frame; retain all identity checks.
      if(!record){
        const current=await api(`/api/aero/jobs/${encodeURIComponent(jobId)}`);
        if(state.jobId!==jobId)throw new Error('The reporting view changed to another study.');
        renderJob(current);record=findRecord();
      }
      if(!record||record.format!=='lbmw'||step!=null&&Number(record.step)!==Number(step)||geometrySha256&&record.geometry_sha256!==geometrySha256)throw new Error('The requested native wall snapshot is not in this study.');
      await viewSurfaceRecord(record);
    }
    else{$('surface-representation').value='native';await loadLatestResults(true);}
    if(state.surface?.representation!=='wall_samples')throw new Error('No native wall samples are available for this report.');
    if(step!=null&&state.surface.step!==Number(step))throw new Error('The requested iteration is not loaded.');
    if(frameSha256&&state.surface.frameSha256!==frameSha256)throw new Error('The pressure frame SHA-256 does not match the requested report.');
    $('surface-field').value=field;state.meshVisible=false;await showSurfaceResults();updateActions();
    if(fit){
      state.reportPresentation=true;
      for(const id of ['model-projections','velocity-vectors','display-aids','model-widget'])if($(id))$(id).value='none';
      $('model-opacity').value='100';$('model-opacity-value').value='100';
      fitNativeReport(state.surface);
    }
    return new Promise((resolve,reject)=>{const timer=setTimeout(()=>{window.removeEventListener('ludwig-aero-view-ready',ready);reject(new Error('Timed out waiting for the native surface renderer.'));},120000);function ready(event){const identity=event.detail;if(identity.jobId!==jobId||identity.representation!=='wall_samples'||identity.field!==field||step!=null&&identity.step!==Number(step))return;clearTimeout(timer);window.removeEventListener('ludwig-aero-view-ready',ready);resolve(identity);}window.addEventListener('ludwig-aero-view-ready',ready);queueRender();});
  }
  function alignInspectorToRecorded(cut){
    if(!cut||!inspector?.getView||!inspector?.restoreView)return;
    const view=inspector.getView();view.inspector={...(view.inspector||{}),enabled:true,axis:cut.axis,position:Number(cut.position),field:$('cut-field').value};inspector.restoreView(view);
  }
  async function viewCutRecord(file){
    const cuts=state.job?.artifacts?.cuts||[],index=cuts.findIndex(cut=>cut.url===file.url);
    if(index<0)throw new Error('This plane is not in the list of the shown run. Read the file under Show other result files.');
    $('cut-result-select').value=String(index);state.selectedCut=String(index);state.selectedCutRecord=cuts[index].url||cuts[index].json_url;state.cutFollowLive=false;state.cutRenderKey=null;alignInspectorToRecorded(cuts[index]);await renderCut(state.job,true);selectResultPane('cuts');queueRender();
  }
  async function viewVolumeRecord(file){
    if(activeStatuses.has(state.job?.status)){
      $('section-enabled').checked=true;$('section-enabled').dispatchEvent(new Event('change',{bubbles:true}));$('section-field').value='velocity';$('section-field').dispatchEvent(new Event('change',{bubbles:true}));selectResultPane('cuts');return;
    }
    if(window.LudwigAeroResults?.readUrl)return window.LudwigAeroResults.readUrl(file);
    throw new Error('Read this volume file under Show other result files.');
  }
  function finishResume(job) {
    clearImportedResults(false);
    const caseInfo=job?.case;
    if(!caseInfo?.model_id)throw new Error('Saved case has no model reference.');
    if(state.modelId!==caseInfo.model_id){state.originalFile=null;state.source=null;state.sourceBounds=null;state.sourceModelId=null;state.sourceAssetModelId=null;modelTools?.clear();}
    if(job.study_name&&$('study-name'))$('study-name').value=job.study_name;
    state.resumePending=false;state.activeConfig=caseInfo;state.modelId=caseInfo.model_id;
    if(!state.resumeDraftEdited){hydrateCase(caseInfo);state.draftDirty=false;}
    else state.draftDirty=true;
    $('metric-triangles').textContent=fmt(caseInfo.triangles);
    message(`Resumed case · ${fmt(caseInfo.triangles)} triangles · model ready.`);
    state.mode=job?.artifacts?.surface_latest?'surface':job?.artifacts?.amr?'mesh':'geometry';
    syncViewButtons();loadStoredModel(caseInfo.model_id);queueRender();
  }
  function resumeStoredJob() {
    if(studyLinked){studyLinked=false;return;}
    const id=storedJobId();if(!id)return;
    if(/[?&]job=/.test(window.location.search))window.dispatchEvent?.(new Event('workbench-show-results'));   // opened by a link to this run
    state.keepCamera=false;state.jobId=id;state.job={status:'resuming'};state.resumePending=true;state.restoredJobId=id;state.resumeDraftEdited=false;
    persistJob(id);progress('Loading the saved case and its solver artifacts…','Resuming');updateActions();pollJob(id);
  }
  function pollLater(id,ms=2000) {clearTimeout(state.pollTimer);state.pollTimer=setTimeout(()=>pollJob(id),ms);}
  async function pollJob(id) {
    if(state.jobId!==id)return;
    try{
      const job=await api(`/api/aero/jobs/${encodeURIComponent(id)}`);
      if(state.jobId!==id)return;
      if(state.refreshFailures){window.LudwigAeroLayout?.clearMessage?.(`case-refresh:${id}`);state.refreshFailures=0;}
      if(state.resumePending)finishResume(job);
      renderJob(job);
      await maybeLoadAmr(job);await maybeLoadSurface(job);
      if(state.jobId===id)inspector?.followRun();
      if(activeStatuses.has(job.status)||job.exports?.status==='generating')pollLater(id,2000);
    }catch(error){
      if(state.resumePending&&(error.status===404||(error.status===400&&/Unknown Aero Lab job/i.test(error.message)))){
        state.resumePending=false;state.jobId=null;state.job=null;clearPersistedJob();
        progress('The saved case is no longer available. Create a new mesh.','Case unavailable');updateActions();return;}
      const failures=(state.refreshFailures||0)+1;state.refreshFailures=failures;
      $('job-state').textContent=`Refreshing case - retry ${failures}`;
      if(failures>=3)window.LudwigAeroLayout?.showMessage(`The case could not be refreshed after ${failures} attempts. ${error.message}`,{key:`case-refresh:${id}`,urgent:true,title:'Case refresh needs attention',diagnosticUrl:error.details?.diagnostic_url});
      pollLater(id,Math.min(15000,2000*2**Math.min(failures-1,3)));
    }
  }
  async function buildMesh() {
    let request;
    try{request=caseSettings();}catch(error){progress(error.message,'Check setup');return;}
    window.dispatchEvent?.(new Event('workbench-show-results'));
    clearImportedResults(false);state.refreshFailures=0;state.meshProposal=null;state.meshProposalRequest=JSON.stringify(request);
    if($('mesh-proposal-apply'))$('mesh-proposal-apply').hidden=true;if($('mesh-proposal-note'))$('mesh-proposal-note').hidden=true;
    selectResultPane('scene');window.LudwigAeroLayout?.closeMessage();
    window.LudwigAeroLayout?.setMeshBuildProgress({active:true,status:'creating',percent:0,stage:'Preparing mesh',message:'Submitting geometry and mesh settings',log:['Submitting geometry and mesh settings'],jobId:'submitting'});
    clearTimeout(state.pollTimer);clearPersistedJob();state.jobId=null;state.job={status:'meshing'};state.amr=null;state.amrUrl=null;state.surface=null;state.lastSurfaceKey=null;state.cutRenderKey=null;state.draftDirty=false;state.activeConfig=request;
    state.mode='mesh';syncViewButtons();queueRender();updateActions();progress('Submitting the model and mesh settings…','Meshing');
    $('job-progress').removeAttribute('value');if($('job-progress-label'))$('job-progress-label').textContent='Creating mesh…';
    try{
      const result=await api('/api/aero/mesh',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(request)});
      if(!result.job_id)throw new Error('Service did not return a job ID.');
      state.jobId=String(result.job_id);persistJob(state.jobId);renderJob(result);pollJob(state.jobId);
    }catch(error){state.job={status:'failed'};$('job-progress').value=0;window.LudwigAeroLayout?.setMeshBuildProgress({active:false,status:'error',message:error.message,log:[error.message],jobId:state.jobId||'submitting'});progress(`The mesh could not be created: ${error.message}`,'Mesh failed');if(error.details?.mesh_proposal)showMeshProposal(error.details.mesh_proposal,error.message);updateActions();}
  }
  function showMeshProposal(proposal,reason){
    state.meshProposal=proposal;
    const button=$('mesh-proposal-apply'),note=$('mesh-proposal-note');
    const dx=Number(proposal.suggested_surface_dx),levels=Number(proposal.suggested_levels);
    if(note){note.hidden=false;note.textContent=proposal.message||(dx>0?`Proposed finest cell size ${dx.toPrecision(4)} m, ${levels} AMR levels.`:'No feasible mesh found within the selected limits.');}
    if(button){button.hidden=proposal.available===false||!(dx>0&&Number.isInteger(levels));button.disabled=false;button.textContent=`Use ${dx.toPrecision(4)} m${Number.isInteger(levels)?`, ${levels} levels`:''} and create mesh`;}
    window.LudwigAeroLayout?.showMessage(reason||proposal.message,{key:`mesh-proposal:${state.jobId||'draft'}:${dx}:${levels}`,urgent:true,title:'Proposed mesh size',recovery:true});
  }
  function applyMeshProposal(){
    const proposal=state.meshProposal;if(!proposal)return;
    if(state.meshProposalRequest&&JSON.stringify(caseSettings())!==state.meshProposalRequest){
      state.meshProposal=null;if($('mesh-proposal-apply'))$('mesh-proposal-apply').hidden=true;
      window.LudwigAeroLayout?.showMessage('The setup changed since this proposal. Create the mesh again to calculate a current proposal.',{urgent:true,title:'Mesh proposal needs updating'});return;
    }
    $('surface-dx').value=String(proposal.suggested_surface_dx);if(Number.isInteger(Number(proposal.suggested_levels)))$('levels').value=String(proposal.suggested_levels);
    state.meshProposal=null;window.LudwigAeroLayout?.closeMessage();invalidateMesh();buildMesh();
  }
  async function runSolver() {
    if(!canRun())return;state.refusedJobId=null;const folder=window.LudwigOutputControls?.read()?.folder?.trim();if(!folder){window.LudwigAeroLayout?.selectParameters('outputs','output-folder');return;}const id=state.jobId;state.restoredJobId=null;$('run-solver').disabled=true;
    try{window.localStorage.setItem('aero-output-folder',folder);}catch{}   // offered again next time
    clearImportedResults(false);state.autoSurfaceDisplay=state.liveResults!==false;progress('Starting the selected solver…','Starting');
    try{const options=window.LudwigAeroRequest.runOptions(controls,{...requestContext(),studyName:$('study-name')?.value||'Aero study',studySnapshot:{name:$('study-name')?.value||'Aero study',view:window.LudwigAeroStudiesContext?.getStudyView?.()||{},source_path:state.studySource?.path||null}});
      const job=await api(`/api/aero/jobs/${encodeURIComponent(id)}/run`,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(options)});renderJob(job);pollJob(id);}
    catch(error){state.refusedJobId=id;progress(`Solver could not start: ${error.message}`,'Run refused');updateActions();}
  }
  async function cancelJob() {
    if(!state.jobId||$('cancel-job').disabled)return;
    const id=state.jobId;$('cancel-job').disabled=true;
    try{const job=await api(`/api/aero/jobs/${encodeURIComponent(id)}/cancel`,{method:'POST'});renderJob(job);pollJob(id);}
    catch(error){progress(`Cancellation failed: ${error.message}`,'Cancel failed');updateActions();}
  }
  function syncViewButtons() {
    if($('view-mode'))$('view-mode').value=state.mode;
    const option=Array.from($('view-mode')?.options||[]).find(item=>item.value==='surface');
    if(option){const available=Boolean(state.surface||state.importedSurface||state.job?.artifacts?.surface_latest);option.hidden=!available;option.disabled=!available;}
  }
  async function selectViewMode(mode){
    if(mode==='surface'){
      try{await showSurfaceResults();}catch(error){window.LudwigAeroLayout?.showMessage(error.message,{title:'Surface results',urgent:true});}
      syncViewButtons();return;
    }
    state.mode=['geometry','mesh'].includes(mode)?mode:'geometry';syncViewButtons();
    if(mode==='mesh'){state.meshVisible=true;inspector?.setMeshVisible?.(true);   // a saved view or a report may have hidden it
      if(state.importedResults?.amr||state.amr)inspector?.showSlice();}updateResultViewStatus();queueRender();
  }
  function selectResultPane(value) {
    const pane=['scene','cuts','case'].includes(value)?value:'scene';
    for(const key of ['scene','cuts','case']){$('panel-'+key).hidden=key!==pane;$('tab-'+key).setAttribute('aria-selected',String(key===pane));$('tab-'+key).tabIndex=key===pane?0:-1;}
    $('result-pane').value=pane;$('scene-tools').hidden=pane!=='scene';
    updateResultViewStatus();if(pane==='scene')requestAnimationFrame(()=>state.engine?.resize());
  }
  // The background of the 3D view follows the page's theme (workbench.js).
  function applySceneTheme() {
    if(!state.scene)return;
    state.scene.clearColor=document.documentElement.dataset.theme==='light'?new BABYLON.Color4(234/255,240/255,245/255,1):new BABYLON.Color4(12/255,17/255,22/255,1);
    if(state.inspector?.enabled)queueRender();
  }
  function recordingChanged(){
    const seen=new Set();state.cuts=state.cuts.filter(cut=>{const key=`${cut.axis}:${Number(cut.position).toFixed(8)}`;if(seen.has(key))return false;seen.add(key);return true;});
    renderCutRows();updateActions();queueRender();
    if($('section-note')){$('section-note').hidden=false;$('section-note').textContent='The next run records this plane.';}
  }
  function renderCutRows() {
    const list=$('cut-list');list.replaceChildren();
    if(!state.cuts.length){const p=document.createElement('span');p.className='empty-note';p.textContent='Default X, Y and Z midplanes will be recorded.';list.appendChild(p);return;}
    state.cuts.forEach((cut,index)=>{
      const row=document.createElement('div');row.className='cut-row';
      const axis=document.createElement('select');axis.setAttribute('aria-label','Cut plane axis');
      for(const a of ['x','y','z']){const o=document.createElement('option');o.value=a;
        const ground=$('boundary').value==='ground';o.textContent=a.toUpperCase()+' plane · '+({x:'flow',y:ground?'vertical':'lateral',z:ground?'lateral':'vertical'}[a]);axis.appendChild(o);}axis.value=cut.axis;
      const position=document.createElement('input');position.type='number';position.step='any';position.value=String(cut.position);position.setAttribute('aria-label','Cut plane location in metres');position.title='Plane position in solver-domain metres. This recording plan applies to the next run.';
      const remove=document.createElement('button');remove.type='button';remove.setAttribute('aria-label','Remove cut plane');remove.textContent='×';
      axis.addEventListener('change',()=>{cut.axis=axis.value;recordingChanged();});
      position.addEventListener('input',()=>{cut.position=position.value;recordingChanged();});
      remove.addEventListener('click',()=>{state.cuts.splice(index,1);recordingChanged();});
      row.append(axis,position,remove);list.appendChild(row);
    });
  }
  function boundaryNote() {
    const b=$('boundary').value,placement=symmetryPlacement(),automatic=b==='symmetry'&&placement!=='none';
    $('move-y').disabled=automatic;$('move-y').title=automatic?'The Y position follows the placement chosen under Domain. Choose Leave the model where it is to move it by hand.':'Lateral offset of the model';
    $('boundary-note').textContent=b==='free_air'?($('solver').value==='pond_thermal'?'Free air: X flow, Y lateral, Z up. All outer faces use characteristic freestream/outflow boundaries. Increase clearances to assess far-field sensitivity.':'Free air: X flow, Y lateral, Z up. The distant top and bottom faces use slip boundaries; increase vertical clearance if they affect the flow.'):
      b==='ground'?'Ground: Aero Lab maps source Z-up to solver Y-up. The lowest model point touches ground at zero vertical offset; positive Z offset lifts it. Cut positions use solver coordinates.':
      placement==='none'?'Symmetry: the current model position is retained, with no automatic Y alignment. Only Y ≥ 0 is solved. Use the Y offset to place the model manually.':placement==='center'?'Symmetry: the model Y centre is placed on Y = 0. The solver uses the positive half and mirrors the symmetry boundary.':'Symmetry: the minimum Y edge of the prepared half model is placed at Y = 0.';
  }
  function syncFlowAngles(){const symmetry=$('boundary').value==='symmetry';for(const id of ['flow-beta','reference-y'])if($(id)){$(id).disabled=symmetry;if(symmetry)$(id).value='0';}}
  function retainCurrentSymmetryPosition() {
    if(state.frame?.bodyOrigin&&$('symmetry-placement-offset-y')){
      // A ground frame maps source (X,Y,Z) to solver (X,Z,-Y).
      const lateral=state.frame.ground?-state.frame.bodyOrigin[2]:state.frame.bodyOrigin[1];
      $('symmetry-placement-offset-y').value=String(lateral-Number($('move-y').value||0));
    }
  }
  function applySymmetryPlacement() {
    if($('boundary').value!=='symmetry')return;
    if(symmetryPlacement()==='none')retainCurrentSymmetryPosition();else $('move-y').value='0';
    window.LudwigAeroLayout?.syncModelControls?.();boundaryNote();invalidateMesh();
  }
  // Show only what the selected solver uses, with its limits.
  function syncSolver() {
    const choice=solverChoice(),octree=Boolean(choice?.octree),gpu=Boolean(choice?.gpu),option=$('solver').selectedOptions[0];
    if(option?.dataset.note)$('solver-note').textContent=option.dataset.note;
    const levels=$('levels'),maxLevels=choice?.maxLevels||7;
    for(const item of levels.options)item.disabled=Number(item.value)>maxLevels;
    if(Number(levels.value)>maxLevels)levels.value=String(maxLevels);
    levels.title=octree?'1 to 10 octree levels. Inspect the built mesh and the RAM estimate before running.':'1 to 7 AMR levels. Inspect the built mesh and the GPU memory estimate before running.';
    $('octree-controls').hidden=!octree;$('advanced-mesh').hidden=!octree;     // bands, wake, wall function, threads; lattice speed and limits
    $('gpu-mesh-controls').hidden=!gpu;$('surface-subdivision').hidden=!gpu;   // GPU memory target; surface subdivision
    $('metric-memory-label').textContent=octree?'RAM':'VRAM';
    window.LudwigOutputControls?.setCapabilities({aero:{slice_png:!octree,notices:octree?['The CPU octree solver saves field planes and VTK, not PNG images of the fields. Use the recorded-plane viewer.']:[]}},['aero']);
    syncThermalFlow();boundaryNote();
  }
  // The thermal free stream is set by Mach number and temperature; speed and sound speed are shown as derived values.
  function syncThermalFlow() {
    const thermal=Boolean(solverChoice()?.thermal);
    $('thermal-flow-controls').hidden=!thermal;$('advanced-flow').hidden=!thermal;
    $('velocity').disabled=thermal;$('sound-speed').disabled=thermal;
    // The derived values must not stay behind as inputs of another solver: the speed and sound speed entered before return.
    if(thermal&&!state.flowBeforeThermal)state.flowBeforeThermal={velocity:$('velocity').value,sound:$('sound-speed').value};
    if(!thermal&&state.flowBeforeThermal){$('velocity').value=state.flowBeforeThermal.velocity;$('sound-speed').value=state.flowBeforeThermal.sound;state.flowBeforeThermal=null;}
    $('viscosity').disabled=thermal&&$('flow-wall-model').value==='slip';
    if(!thermal)return;
    try{const flow=window.LudwigAeroRequest.thermalFlow(controls);
      $('sound-speed').value=flow.speed_of_sound.toFixed(3);$('velocity').value=flow.velocity.toFixed(3);
      $('thermal-flow-summary').textContent=`Speed ${flow.velocity.toFixed(2)} m/s and sound speed ${flow.speed_of_sound.toFixed(2)} m/s follow from Mach and temperature. ${flow.wall_model==='slip'?'Inviscid: viscosity is not applied.':'Molecular viscosity only; no turbulence model.'}`;
    }catch(error){$('thermal-flow-summary').textContent=error.message;}
  }
  function updateVramTarget(gpu=state.capabilities?.gpu) {
    const node=$('target-vram-resolved');if(!node)return;
    const percent=Number($('target-vram').value),free=Number(gpu?.free_gb),budget=Number(gpu?.budget_gb);
    node.textContent=free>0&&percent>0?`${percent}% of ${free.toFixed(2)} GB available = ${(free*percent/100).toFixed(2)} GB.${budget>0&&free*percent/100>budget?` Safe run allowance currently caps this at ${budget.toFixed(2)} GB.`:''} Rechecked before running.`:
      'Percentage of free VRAM measured at mesh sizing and checked again before running.';
  }
  function showGeometryAudit(audit) {state.geometryAudit=audit;updateLabels();}
  // The backend says which of the page's solvers this machine can run, and how much GPU memory is free.
  async function loadCapabilities() {
    try{
      const data=await api('/api/aero/capabilities');state.capabilities=data;
      const sel=$('solver');
      for(const solver of data.solvers||[]){
        const option=Array.from(sel.options).find(item=>item.value===solver.id);if(!option)continue;
        option.textContent=solver.label+(solver.available?'':' · unavailable');option.disabled=!solver.available;
        option.dataset.note=solver.available?solver.note:`${solver.unavailable_reason} ${solver.note}`;
      }
      if(sel.selectedOptions[0]?.disabled){const first=Array.from(sel.options).find(item=>!item.disabled);if(first)sel.value=first.value;}
      syncSolver();
      const budget=data.gpu?.budget_gb??data.gpu?.free_gb;
      $('metric-budget').textContent=finite(budget)?`${Number(budget).toFixed(1)} GB`:'Unknown';
      $('connection').textContent='Solver service online';$('connection').className='status-pill online';
      updateVramTarget();updateActions();
    }catch(error){$('connection').textContent='Solver service unavailable';$('connection').className='status-pill offline';
      progress(`Aero Lab service is unavailable: ${error.message}`,'Offline');}
  }
  function wireEvents() {
    $('model-file').addEventListener('change',event=>importModel(event.target.files?.[0]));
    for(const id of ['scale-x','scale-y','scale-z','rotate-x','rotate-y','rotate-z','move-x','move-y','move-z',
      'upstream','downstream','lateral','height','domain-ratio-x','domain-ratio-y','domain-ratio-z','surface-dx','levels','velocity','density','viscosity','sound-speed'])
      $(id).addEventListener('input',invalidateMesh);
    $('surface-triangle-max-edge-mm')?.addEventListener('input',invalidateMesh);
    $('domain-x-offset')?.addEventListener('input',()=>{if(state.frame?.body&&state.domainCameraAnchor===undefined)state.domainCameraAnchor=state.frame.body.center[0];invalidateMesh();});
    $('symmetry-placement')?.addEventListener('change',applySymmetryPlacement);
    for(const id of ['octree-band-fine','octree-band','octree-wake','octree-wake-offset','octree-threads','octree-u-lattice','octree-hrr-sigma','octree-checkpoint-keep','octree-plane-samples'])$(id).addEventListener('input',invalidateMesh);
    for(const id of ['octree-seal-cavities','octree-wall-function'])$(id).addEventListener('change',invalidateMesh);
    $('steps').addEventListener('input',()=>{scheduleOutputEstimate();updateActions();});
    $('solver').addEventListener('change',()=>{syncSolver();invalidateMesh();});
    for(const id of ['flow-mach','flow-temperature','flow-cfl','flow-wall-model'])$(id).addEventListener('input',()=>{syncThermalFlow();invalidateMesh();});
    $('domain-sizing')?.addEventListener('change',()=>{boundaryNote();invalidateMesh();});
    $('mesh-sizing').addEventListener('change',()=>{updateVramTarget();invalidateMesh();});
    $('target-vram').addEventListener('input',()=>{updateVramTarget(state.job?.estimate?.gpu);
      if($('mesh-sizing').value==='manual'){if(state.job)renderJob(state.job);else{updateBudgetGuard();updateActions();}}
      else{updateBudgetGuard();invalidateMesh();}});
    $('output-controls')?.addEventListener('input',()=>{scheduleOutputEstimate();updateActions();});
    $('output-controls')?.addEventListener('change',()=>{scheduleOutputEstimate();updateActions();});
    $('boundary').addEventListener('change',()=>{if($('boundary').value==='symmetry'){if(symmetryPlacement()==='none')retainCurrentSymmetryPosition();else $('move-y').value='0';}boundaryNote();renderCutRows();invalidateMesh();});
    $('model-projections')?.addEventListener('change',queueRender);
    syncFlowAngles();$('boundary').addEventListener('change',syncFlowAngles);for(const id of ['flow-alpha','flow-beta'])$(id)?.addEventListener('change',invalidateMesh);
    $('live-results')?.addEventListener('change',()=>{state.liveResults=$('live-results').checked;state.surfaceFollowLive=true;state.cutFollowLive=true;if(state.liveResults)readLatest();});
    $('results-refresh')?.addEventListener('click',()=>readLatest(true));
    $('mesh-proposal-apply')?.addEventListener('click',()=>{try{applyMeshProposal();}catch(error){progress(error.message,'Check setup');}});
    $('results-browse')?.addEventListener('click',async()=>{const button=$('results-browse');button.disabled=true;try{const path=await window.LudwigOutputControls.chooseFolder({path:$('results-path').value,title:'Choose results folder'});if(path)$('results-path').value=path;}catch(error){window.LudwigAeroLayout?.showMessage(error.message,{urgent:true,title:'Folder selection'});}finally{button.disabled=false;}});
    $('reset-transform').addEventListener('click',()=>{for(const a of ['x','y','z']){$('scale-'+a).value='1';$('rotate-'+a).value='0';$('move-'+a).value='0';}invalidateMesh();});
    $('geometry-handling')?.addEventListener('change',()=>{updateActions();renderMeshDetails(state.job);updateLabels();});
    $('model-appearance')?.addEventListener('change',()=>{if($('model-appearance').value==='glb'){state.mode='geometry';syncViewButtons();selectResultPane('scene');}queueRender();});
    $('model-opacity')?.addEventListener('input',()=>{$('model-opacity-value').value=$('model-opacity').value;queueRender();});$('model-widget')?.addEventListener('change',queueRender);
    $('add-cut').addEventListener('click',()=>{if(state.cuts.length>=6)return;state.cuts.push({axis:'y',position:0.5});recordingChanged();});
    $('build-mesh').addEventListener('click',buildMesh);$('run-solver').addEventListener('click',runSolver);$('cancel-job').addEventListener('click',cancelJob);
    $('view-mode')?.addEventListener('change',()=>selectViewMode($('view-mode').value));
    $('display-aids')?.addEventListener('change',queueRender);
    $('velocity-vectors')?.addEventListener('change',()=>{if(state.vectorError)state.vectorKey=null;queueRender();});
    $('camera-view')?.addEventListener('change',()=>cameraPreset($('camera-view').value));
    $('result-pane')?.addEventListener('change',()=>selectResultPane($('result-pane').value));
    window.addEventListener('workbench-theme',applySceneTheme);
    $('section-enabled').addEventListener('change',updateResultViewStatus);
    $('study-name').addEventListener('input',updateResultViewStatus);
    // A model file dropped on the 3D view is loaded like a chosen one.
    const drop=$('viewer').parentElement;
    drop.addEventListener('dragover',event=>{if([...event.dataTransfer?.items||[]].some(item=>item.kind==='file')){event.preventDefault();drop.classList.add('is-drop');}});
    drop.addEventListener('dragleave',()=>drop.classList.remove('is-drop'));
    drop.addEventListener('drop',event=>{event.preventDefault();drop.classList.remove('is-drop');if(!$('model-file').disabled)importModel(event.dataTransfer?.files?.[0]);});
    $('viewer-fullscreen')?.addEventListener('click',async()=>{
      const panel=$('viewer').parentElement;
      try{if(document.fullscreenElement)await document.exitFullscreen();else await panel.requestFullscreen();state.engine?.resize();}
      catch(error){console.warn('Fullscreen is unavailable:',error);}
    });
    document.addEventListener('fullscreenchange',()=>{
      state.engine?.resize();const button=$('viewer-fullscreen');if(button){const label=document.fullscreenElement?'Exit full screen':'Full screen';button.textContent=document.fullscreenElement?'↙':'⛶';button.setAttribute('aria-label',label);button.title=label;}
    });
    $('surface-field').addEventListener('change',()=>{showSurfaceResults().catch(error=>progress(error.message,'Surface results'));});
    $('surface-representation')?.addEventListener('change',async()=>{state.surfaceFollowLive=true;try{const selected=selectedSurfaceRecord(state.job);if(!selected)throw new Error('This study has no saved fields of that type. The last loaded surface is retained.');await maybeLoadSurface(state.job,true);await showSurfaceResults();}catch(error){window.LudwigAeroLayout?.showMessage(error.message,{title:'Surface sampling',urgent:true});}});
    $('surface-range-mode')?.addEventListener('change',()=>{queueRender();if(state.lastNumericCut&&!$('cut-canvas').hidden)paintNumericCut(state.lastNumericCut);});
    $('cut-result-select').addEventListener('change',()=>{state.selectedCut=$('cut-result-select').value;state.cutFollowLive=false;state.cutRenderKey=null;const cut=state.job?.artifacts?.cuts?.[Number(state.selectedCut)];state.selectedCutRecord=cut?.url||cut?.json_url;alignInspectorToRecorded(cut);renderCut(state.job,true);queueRender();});
    $('cut-field').addEventListener('change',()=>{state.cutRenderKey=null;renderCut(state.job,true);});
    $('fit-model').addEventListener('click',()=>{const frame=currentFrame();fit(frame.body||frame.domain);});
    $('fit-domain').addEventListener('click',fitDisplayedDomain);
    wireRecordedCutZoom();
  }
  if(window.LudwigAeroReference)referenceTools=window.LudwigAeroReference.create({state,$,queueRender,currentFrame,addArrow,addLabel,addLines,keep,v3});
  for(const id of ['scale-apply','scale-auto','scale-target','scale-min-slider','scale-max-slider'])$(id)?.addEventListener(id.endsWith('slider')?'input':id==='scale-target'?'change':'click',()=>{if(state.lastNumericCut&&!$('cut-canvas').hidden)paintNumericCut(state.lastNumericCut);});
  if(window.LudwigAeroInspector)inspector=window.LudwigAeroInspector.create({state,$,v3,keep,addQuad,addLines,addLabel,queueRender,currentFrame,scalarColor,scalarRange,shortNumber,rampOf,api,apiUrl,renderCutRows,invalidateMesh:recordingChanged,selectResultPane,clearCameraMotion,referenceTools});
  window.LudwigAeroResultsContext={state,api,queueRender,applyImportedResults,clearImportedResults,setImportedField,showSurfaceResults,prepareReportView,getRenderIdentity:()=>state.renderIdentity?{...state.renderIdentity}:null,
    getPlacement:()=>({mesh_offset:state.amr?.mesh_offset||[0,0,0],case:state.activeConfig,job_id:state.jobId})};
  window.LudwigAeroStudiesContext={state,caseSettings,attachStudyResults,hydrateCase,loadStoredModel,clearPersistedJob,queueRender,updateActions,showGeometryAudit,progress,clearImportedResults,
    getStudyView(){const view={model_opacity:Number($('model-opacity')?.value??100),reference_display:referenceTools?.capture(),live_results:state.liveResults,mesh_visible:state.meshVisible,...(inspector?.getView()||{}),mode:state.mode,selections:{},imported_results:window.LudwigAeroResults?.getReference?.()||null};for(const id of ['display-aids','velocity-vectors','camera-view','surface-field','surface-representation','surface-range-mode','results-palette','model-appearance','model-widget','model-projections'])if($(id))view.selections[id]=$(id).value;if(state.camera)view.camera={alpha:state.camera.alpha,beta:state.camera.beta,radius:state.camera.radius,target:state.camera.target.asArray()};return view;},
    restoreStudyView(view){if($('surface-representation'))$('surface-representation').value='auto';const opacity=Number(view?.model_opacity??100);$('model-opacity').value=String(Number.isFinite(opacity)?Math.max(0,Math.min(100,opacity)):100);$('model-opacity-value').value=$('model-opacity').value;referenceTools?.restoreView(view?.reference_display);clearImportedResults(false);state.liveResults=view?.live_results!==false;if($('live-results'))$('live-results').checked=state.liveResults;window.LudwigAeroResults?.restoreReference?.(view?.imported_results);inspector?.restoreView(view);state.mode=['geometry','mesh','surface'].includes(view?.mode)?view.mode:'geometry';syncViewButtons();for(const [id,value] of Object.entries(view?.selections||{})){const select=$(id);if(select&&(id==='model-widget'?['none','move','rotate'].includes(value):Array.from(select.options||[]).some(o=>o.value===value)))select.value=value;}const c=view?.camera;state.pendingStudyCamera=null;if(c&&Array.isArray(c.target)&&c.target.length===3&&[c.alpha,c.beta,c.radius,...c.target].every(Number.isFinite)&&c.radius>0)state.pendingStudyCamera=c;window.LudwigAeroLayout?.syncModelControls?.();updateActions();updateResultViewStatus();queueRender();}};
  if(window.LudwigAeroResultBrowser)resultBrowser=window.LudwigAeroResultBrowser.create({$,isLive:()=>state.liveResults!==false,onOpenSurface:viewSurfaceRecord,onOpenCut:viewCutRecord,onOpenVolume:viewVolumeRecord,onStatus:(text,error)=>{if(error)window.LudwigAeroLayout?.showMessage(text,{urgent:true,title:'Result display'});else progress(text,'Results');}});
  window.addEventListener('ludwig-amr-visibility-change',()=>{if(state.lastNumericCut&&!$('cut-canvas').hidden)paintNumericCut(state.lastNumericCut);});
  window.addEventListener('ludwig-palette-change',()=>{state.cutRenderKey=null;if(state.lastNumericCut&&!$('cut-canvas').hidden)paintNumericCut(state.lastNumericCut);queueRender();});
  initScene();wireEvents();boundaryNote();syncSolver();renderCutRows();
  try{if($('output-folder')&&!$('output-folder').value)$('output-folder').value=window.localStorage.getItem('aero-output-folder')||'';}catch{}
  applySceneTheme();selectResultPane('scene');loadCapabilities().then(resumeStoredJob);updateActions();queueRender();
})();
