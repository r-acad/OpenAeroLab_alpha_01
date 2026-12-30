"use strict";

window.AirfoilStudies = (() => {
  const $ = id => document.getElementById(id);
  let path=null, etag=null, resultLink=null, dirty=false, busy=false, restoring=false, edits=0;
  const controls=()=>[...document.querySelectorAll('.setup-column input[id],.setup-column select[id],#show-reference')]
    .filter(node=>!['file','button','submit'].includes(node.type)&&!['airfoil-search','benchmark-select'].includes(node.id));
  function captureControls() { return Object.fromEntries(controls().map(node=>[node.id,node.type==='checkbox'?node.checked:node.value])); }
  const defaults=captureControls();
  function restoreControls(saved) {
    for(const node of controls()) {
      const value=saved[node.id];
      if(node.type==='checkbox'&&typeof value==='boolean')node.checked=value;
      else if(typeof value==='string'&&(node.tagName!=='SELECT'||[...node.options].some(option=>option.value===value)))node.value=value;
    }
  }
  async function api(action,value) {
    const response=await fetch('/api/airfoil/studies/'+action,value===undefined?{}:{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(value)});
    let data;try{data=await response.json();}catch{throw new Error('Study service unavailable. Restart the updated Julia service.');}
    if(!response.ok||data.ok===false)throw new Error(data.error||'Study action failed');
    return data;
  }
  function status(message='') {
    $('study-name').textContent=(path?path.split(/[\\/]/).pop().replace(/\.ludwig-study$/,''):'Untitled study')+(dirty?' *':'');
    $('study-name').title=(path||'Not saved yet')+(dirty?' · unsaved changes':'');
    if(message)$('study-status').textContent=$('study-status').title=message;
    for(const id of ['study-new','study-open','study-save','study-save-as'])$(id).disabled=busy;
  }
  // A default that depends on the machine: applied to the open form unless a study was loaded or the user has edited it.
  function setDefault(id,value) { defaults[id]=value;if(!dirty&&!path)restoreControls({[id]:value}); }
  function markDirty() { if(restoring)return;dirty=true;edits++;status(path?'Unsaved changes':'Not saved'); }
  function detach() {
    el['cfd-viscosity-model'].dataset.chosen='';   // the next setup's own viscosity law, or its default
    state.datImportGeneration=(state.datImportGeneration||0)+1;
    clearTimeout(state.pollTimer);clearTimeout(state.historyTimer);state.pollGeneration++;
    state.previewAbort?.abort();clearTimeout(state.previewTimer);state.previewGeneration++;
    state.cavitationReferenceSelection++;
    state.finishAnalysis?.();state.finishAnalysis=null;
    Object.assign(state,{job:null,result:null,analysisCase:null,analysisGeometryKey:null,analysisMeshKey:null,analysisSetup:null,preview:null,
      previewReference:null,requestedAlpha:null,liveField:null,liveFieldLoading:null,liveAutoShown:false,meshKeys:'',embeddedAirfoil:null,presetFlow:{},lowspeedLayerHeld:false});
    state.fullMeshes.clear();state.meshLoading.clear();state.fullFields.clear();state.fieldLoading.clear();state.fieldErrors?.clear();
    chartMemory.clear();spatialMemory.geometry=null;spatialMemory.field=null;
    resetLog();window.AirfoilBabylon?.hide();clearError();
    el['job-title'].textContent='Ready';el['job-message'].textContent='';
    el['job-id'].textContent='';el['job-percent'].textContent='0%';el['progress-bar'].style.width='0%';
    el['download-result'].disabled=true;el['cancel-button'].disabled=true;
    el['cancel-button'].hidden=true;el['run-button'].hidden=false;el['run-status'].hidden=true;state.displayJobStatus=null;
    renderSelection();renderPolars();renderTable();
  }
  async function allowReplace() {
    if(!dirty&&!['queued','running','cancelling'].includes(state.job?.status))return true;
    const dialog=$('study-confirm');
    $('study-confirm-text').textContent=(dirty?'The current study has unsaved changes. ':'')+
      (['queued','running','cancelling'].includes(state.job?.status)?'The running job will continue and can be reopened from saved results. ':'')+
      'Save first, discard changes, or cancel.';
    dialog.returnValue='cancel';dialog.showModal();
    const choice=await new Promise(resolve=>dialog.addEventListener('close',()=>resolve(dialog.returnValue),{once:true}));
    if(choice==='save')return save(false);
    return choice==='discard';
  }
  async function newStudy() {
    if(busy||!await allowReplace())return;
    restoring=true;
    try {
        detach();restoreControls(defaults);path=null;etag=null;resultLink=null;
        window.SectionEngineering?.restore(null);
        window.WingLegends?.restore(null);
      state.machEdited=false;state.reynoldsEdited=false;
      updateSetup();window.AirfoilWorkflow?.revealAdvanced({collapse:true});scheduleGeometryPreview();await window.AirfoilBenchmarks.restore(null);
      switchTab('geometry');window.AirfoilWorkflow?.select('model');dirty=false;status('New study');
    } finally {restoring=false;}
  }
  async function openPath(file) {
    if(busy||!await allowReplace())return false;
    busy=true;status();
    try {
      const data=await api('open',{path:file}), study=data.study;
      if(study.request.airfoil.kind==='cavitation_reference')await loadCavitationReferences();
      restoring=true;detach();restoreControls(defaults);
      // Source selectors must contain the embedded UIUC/cavitation option before
      // applying the snapshot. No network fetch is needed for UIUC geometry.
      applySavedRequestToForm(study.request);
      restoreControls(study.controls);restoreLowspeedMethod(study.request);restoreControlSurface(study.request.airfoil.control);      // the opened request decides, not the controls of an earlier version
      const turned=study.request.airfoil,foil=turned.control&&turned.base||turned;      // a section with a control: its base is the source
      window.SectionEngineering?.restore(study.view?.engineering);
      state.embeddedAirfoil=['uiuc','dat'].includes(foil.kind)?{kind:foil.kind,id:foil.id,coordinates:foil===turned?{x:study.geometry.x,y:study.geometry.y}:foil.coordinates}:null;
      // A section made in the NURBS designer: its definition stays with the coordinates and the designer shows it.
      if(foil.kind==='dat'&&foil.nurbs&&window.AirfoilNurbsDesigner?.restore(foil.nurbs)){state.embeddedAirfoil.nurbs=foil.nurbs;el['source-kind'].value='nurbs';}
      else if(el['source-kind'].value==='nurbs')el['source-kind'].value='dat';
      updateSetup();
      window.AirfoilWorkflow?.revealAdvanced({collapse:true});
      path=data.path;etag=data.etag;resultLink=study.results;
      window.WingLegends?.restore(study.view?.color_scales);
        if(study.view?.color_scales?.palettes?.flow)window.LudwigPalettes?.set(study.view.color_scales.palettes.flow);
      await window.AirfoilBenchmarks.restore(study.view?.benchmark_id);
      scheduleGeometryPreview();
      let resultsOpened=false;
      if(data.results_available&&resultLink) {
        try {await openSavedJob(resultLink.job_id,{restoreForm:false,rethrow:true});resultsOpened=true;}
        catch(error) {data.message+=' · Setup loaded, but linked results could not be read: '+error.message;}
      }
      switchTab(['geometry','results','field','polar','diagnostics','log'].includes(study.view?.tab)?study.view.tab:resultLink?'results':'geometry');
      window.AirfoilWorkflow?.refresh();
      // Studies of the earlier page can name a panel that is no longer a section: then the lab with its first section.
      requestAnimationFrame(()=>{const workflow=window.AirfoilWorkflow,panel=study.view?.workflow_panel;if(!workflow)return;
        workflow.select(panel||'model');if(workflow.selected!==panel&&panel!=='engineering')workflow.select('model');});
      dirty=false;status(data.message+(resultsOpened?' · Linked results opened.':''));
      $('open-dialog').close();return true;
    } catch(error) {displayError(error);status(error.message);return false;}
    finally {restoring=false;busy=false;status();}
  }
  async function browseOpen() {
    if(busy)return;
    try {
      const selected=await api('choose-open',{path:path||'',title:'Open Airfoil Lab study'});
      if(!selected.cancelled)await openPath(selected.path);
    } catch(error){displayError(error);}
  }
  // The one Open window: saved runs, studies and published cases.
  function showOpen(name='runs') {
    const dialog=$('open-dialog');if(!dialog.open)dialog.showModal();
    for(const button of dialog.querySelectorAll('[data-open-list]'))button.setAttribute('aria-selected',String(button.dataset.openList===name));
    for(const panel of dialog.querySelectorAll('[data-open-panel]'))panel.hidden=panel.dataset.openPanel!==name;
    if(name==='runs')loadRecentResults();
    if(name==='studies')listStudies();
  }
  async function listStudies() {
    const list=$('study-recent-list');list.textContent='Reading the saved studies…';
    try {
      const data=await api('recent');list.replaceChildren();
      for(const item of data.items||[]) {
        const button=document.createElement('button'),name=document.createElement('strong'),location=document.createElement('span');
        button.type='button';name.textContent=item.name;location.textContent=item.path+(item.available?'':' (unavailable)');
        button.append(name,location);button.disabled=!item.available;button.title='Open this study and its available linked results';
        button.addEventListener('click',()=>openPath(item.path));list.append(button);
      }
      if(!list.children.length)list.textContent='No studies saved yet. Browse to open an existing .ludwig-study file.';
    } catch(error){list.textContent=error.message;}
  }
  async function save(asNew=false) {
    if(busy)return false;
    busy=true;status();
    try {
      const request=collectCase(),controls=captureControls(),revision=edits;
      let destination=path,expected=etag;
      if(asNew||!destination) {
        const selected=await api('choose-save',{path:path||'',title:'Save Airfoil Lab study as'});
        if(selected.cancelled)return false;
        destination=selected.path;expected=selected.etag;
      }
      const link=state.job?.id?{job_id:state.job.id}:resultLink;
      const data=await api('save',{path:destination,etag:expected,request,controls,results:link,
        view:{tab:state.activeTab,workflow_panel:window.AirfoilWorkflow?.selected,engineering:window.SectionEngineering?.capture(),
          benchmark_id:window.AirfoilBenchmarks.selectedId,color_scales:window.WingLegends?.capture()}});
      path=data.path;etag=data.etag;resultLink=data.study.results;dirty=edits!==revision;
      status(data.message+(dirty?' Newer edits still need saving.':''));return true;
    } catch(error){displayError(error);status(error.message);return false;}
    finally {busy=false;status();}
  }
  for(const [id,fn] of [['study-new',newStudy],['study-open',()=>showOpen()],['study-save',()=>save()],['study-save-as',()=>save(true)],['study-browse-open',browseOpen]])
    $(id).addEventListener('click',fn);
  for(const button of document.querySelectorAll('[data-open-list]'))button.addEventListener('click',()=>showOpen(button.dataset.openList));
  for(const button of document.querySelectorAll('[data-close-dialog]'))button.addEventListener('click',()=>button.closest('dialog').close());
  $('open-dialog').addEventListener('click',event=>{if(event.target===event.currentTarget)event.currentTarget.close();});
  document.addEventListener('input',event=>{if(controls().includes(event.target))markDirty();});
  document.addEventListener('change',event=>{if(controls().includes(event.target))markDirty();});
  window.addEventListener('airfoil-job-updated',event=>{
    if(restoring||!event.detail?.id||event.detail.id===resultLink?.job_id)return;
    resultLink={job_id:event.detail.id};
    if(state.openedJob!==event.detail.id)markDirty();     // looking at a saved run is not an edit
  });
  window.addEventListener('beforeunload',event=>{if(dirty){event.preventDefault();event.returnValue='';}});
  document.addEventListener('keydown',event=>{
    if(!(event.ctrlKey||event.metaKey)||event.altKey)return;
    if(event.key.toLowerCase()==='s'){event.preventDefault();save(event.shiftKey);}
    if(event.key.toLowerCase()==='o'){event.preventDefault();showOpen();}
  });
  status('New study');
  return {save,openPath,newStudy,showOpen,markDirty,captureControls,setDefault,get path(){return path;},get dirty(){return dirty;}};
})();
