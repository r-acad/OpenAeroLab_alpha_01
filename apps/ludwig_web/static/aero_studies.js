/* Portable simulation studies. Geometry travels with the setup; large results stay linked. */
(() => {
  'use strict';
  const $=id=>document.getElementById(id);
  const ctx=window.LudwigAeroStudiesContext;
  if(!ctx||!$('study-save'))return;
  const MAX_GEOMETRY_BYTES=50_000_084,MAX_STUDY_BYTES=136_000_000;
  const activeStatuses=new Set(['meshing','sizing','mesh_sizing','waiting_for_gpu','running','queued','starting']);
  let busy=false,sourceTarget=null,recentDialog=null,recentList=null,recentHelp=null;
  // A short word in the header, the whole sentence on hover; a problem also opens as a message over the 3D view.
  function status(text,error=false,short=''){
    const node=$('study-status');node.textContent=short||(error?'Needs attention':text);node.title=text;node.classList.toggle('study-warning',error);
    if(error)window.LudwigAeroLayout?.showMessage(text,{urgent:true,title:'Study'});
  }
  function setBusy(value){busy=value;for(const id of ['study-new','study-save','study-save-as','study-open'])if($(id))$(id).disabled=value;}
  function associate(target){sourceTarget=target;ctx.state.studySource=target;window.LudwigAeroPathUI?.refresh();}
  function activeCase(){return ctx.state.importing||ctx.state.uploading||ctx.state.resumePending||activeStatuses.has(ctx.state.job?.status);}
  function openAllowed(){
    if(!activeCase())return true;
    status('Wait for the active mesh, run or model upload to finish, or cancel it before opening another study.',true);return false;
  }
  async function request(path,body){
    const response=await fetch(path,{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(body)});
    const result=await response.json();if(!response.ok||result.ok===false){const error=new Error(result.error||`HTTP ${response.status}`);error.status=response.status;error.details=result;throw error;}
    return result;
  }
  function bytesBase64(bytes){
    const chunks=[];for(let start=0;start<bytes.length;start+=24_576)chunks.push(btoa(String.fromCharCode(...bytes.subarray(start,start+24_576))));
    return chunks.join('');
  }
  async function originalGeometry(file){
    if(!file)return null;
    if(file.size>MAX_GEOMETRY_BYTES)throw new Error('The original geometry exceeds the 50 MB study limit.');
    return {name:file.name,media_type:file.type||'application/octet-stream',encoding:'base64',data:bytesBase64(new Uint8Array(await file.arrayBuffer()))};
  }
  function sourceFile(document){
    const source=document.source_geometry;if(!source||source.encoding!=='base64'||typeof source.data!=='string')return null;
    const decoded=atob(source.data),bytes=new Uint8Array(decoded.length);
    for(let i=0;i<decoded.length;i++)bytes[i]=decoded.charCodeAt(i);
    return new File([bytes],source.name||'source_geometry',{type:source.media_type||'application/octet-stream'});
  }
  function renderReferences(results,resumeJob,historical=false){
    const host=$('study-results');host.replaceChildren();host.hidden=!results;if(!results)return;
    const label=document.createElement('p');label.textContent=historical?'Historical fields are loaded from a different saved setup. They do not represent the editable study.':results.compatible?'Saved surface and recorded fields are available for this model and flow.':'Saved results use a different model or flow setup, or are unavailable here.';host.appendChild(label);if(results.note&&!historical){const note=document.createElement('p');note.textContent=results.note;host.appendChild(note);}
    for(const item of Array.isArray(results.locations)?results.locations:[]){
      if(typeof item?.path!=='string')continue;
      const p=document.createElement('p');p.textContent=`${item.kind||'Results'}: ${item.path}${item.available?'':' (not verified here)'}`;host.appendChild(p);
    }
    if(resumeJob&&/^[0-9a-f-]{36}$/.test(resumeJob)){
      const link=document.createElement('a');link.href=`/aero-lab?job=${encodeURIComponent(resumeJob)}`;link.target='_blank';link.rel='noopener';link.textContent=historical?'Open historical result case':'Open matching result case';host.appendChild(link);
    }
  }
  async function save(saveAs=false){
    if(busy)return;setBusy(true);status('Preparing the study with its geometry…',false,'Saving…');
    try{
      const setup=ctx.caseSettings(),view=ctx.getStudyView?.()||{};
      const body={name:$('study-name').value.trim()||'Aero study',case:setup,view,job_id:ctx.state.jobId||null,results:ctx.state.studyResults||null};
      let target=saveAs?null:sourceTarget;
      let folder=$('study-folder')?.value?.trim(),fileName=$('study-filename')?.value?.trim();
      if(saveAs||(!target&&!folder)){
        const own=fileName||body.name.replace(/[<>:"/\\|?*\x00-\x1f]/g,'_')+'.ludwig-study';
        const initial=sourceTarget?.path||(folder?folder.replace(/[\\/]$/,'')+'/'+own:own);
        const chosen=await request('/api/aero/studies/choose-save',{path:initial,title:'Save study as'});
        if(chosen.cancelled){status(sourceTarget?'Not saved again.':'Not saved.',false,'Not saved');return;}
        if(body.name==='Aero study'){body.name=chosen.file_name.replace(/\.ludwig-study$/i,'');$('study-name').value=body.name;}   // an unnamed study takes the name of its file
        target={path:chosen.path,sha256:chosen.existing_sha256};folder=chosen.folder;fileName=chosen.file_name;
      }
      if(target){const normalized=target.path.replace(/\\/g,'/'),split=normalized.lastIndexOf('/');folder=normalized.slice(0,split);fileName=normalized.slice(split+1);if(target.sha256){body.overwrite=true;body.overwrite_sha256=target.sha256;}}
      if(folder)body.folder=folder;if(fileName)body.file_name=fileName;
      if(ctx.state.originalFile)body.source_geometry=await originalGeometry(ctx.state.originalFile);
      let saved;
      try{saved=await request('/api/aero/studies',body);}catch(error){
        if(error.status!==409||!window.confirm(`Replace the existing study file?\n${error.details.path}`))throw error;
        body.overwrite=true;body.overwrite_sha256=error.details.existing_sha256;saved=await request('/api/aero/studies',body);
      }
      if(!saved.saved_path){const link=document.createElement('a');link.href=saved.url;link.download=saved.file_name;document.body.appendChild(link);link.click();link.remove();}
      if(saved.saved_path){associate({path:saved.saved_path,sha256:saved.saved_sha256});if($('study-folder'))$('study-folder').value=saved.folder||folder;if($('study-filename'))$('study-filename').value=saved.file_name;}
      status(saved.saved_path?`Saved to ${saved.saved_path}.`:`Downloaded ${saved.file_name}. A copy is stored at ${saved.storage_path}.`,false,'Saved '+new Date().toLocaleTimeString([],{hour:'2-digit',minute:'2-digit'}));
    }catch(error){status(`Study could not be saved: ${error.message}`,true);}finally{setBusy(false);}
  }
  async function open(file=null,recentId=null){
    if(busy)return;
    if(!openAllowed()){$('study-file').value='';return;}
    const initialModelId=ctx.state.modelId,initialJobId=ctx.state.jobId;
    setBusy(true);status(file?`Opening ${file.name}…`:'Opening a study…',false,'Opening…');
    try{
      let document=null,loaded;
      if(file){
        if(file.size>MAX_STUDY_BYTES)throw new Error('Study exceeds the 136 MB file limit.');
        try{document=JSON.parse(await file.text());}catch{throw new Error('Choose a valid .ludwig-study file.');}
        if(activeCase())throw new Error('Wait for the active case before opening a study.');
        loaded=await request('/api/aero/studies/import',document);
      }else if(recentId){
        loaded=await request('/api/aero/studies/open-recent',{id:recentId});
      }else{
        loaded=await request('/api/aero/studies/open-native',{path:sourceTarget?.path||$('study-folder')?.value||'',title:'Open Ludwig study'});
        if(loaded.cancelled){status('No study was opened.',false,sourceTarget?'Saved':'Not saved');return;}
      }
      const state=ctx.state;
      if(activeCase()||state.modelId!==initialModelId||state.jobId!==initialJobId)
        throw new Error('The current case changed while opening the study. Its controls have been preserved; open the study again when ready.');
      clearTimeout(state.pollTimer);ctx.clearPersistedJob();state.jobId=null;state.job=null;state.resumePending=false;
      ctx.clearImportedResults?.(false);
      state.source=null;state.sourceBounds=null;state.sourceModelId=null;state.amr=null;state.amrUrl=null;state.surface=null;
      state.lastSurfaceKey=null;state.cutRenderKey=null;state.vectorKey=null;state.vectorData=null;state.selectedCut=null;
      state.pendingStudyCamera=null;state.keepCamera=false;
      state.modelId=loaded.case.model_id;state.activeConfig=loaded.case;state.draftDirty=false;
      state.studyResults=loaded.results||null;
      state.originalFile=document?sourceFile(document):null;state.mode='geometry';
      ctx.hydrateCase(loaded.case);ctx.showGeometryAudit(loaded.model.geometry_audit);
      $('study-name').value=loaded.name;$('model-state').textContent=`${loaded.name} · ${loaded.model.triangles.toLocaleString()} triangles · study ready.`;
      associate(loaded.source_path?{path:loaded.source_path,sha256:loaded.source_sha256}:null);
      if(sourceTarget){const normalized=sourceTarget.path.replace(/\\/g,'/'),split=normalized.lastIndexOf('/');if($('study-folder'))$('study-folder').value=normalized.slice(0,split);if($('study-filename'))$('study-filename').value=normalized.slice(split+1);}else{if($('study-folder'))$('study-folder').value='';if($('study-filename'))$('study-filename').value=file?.name||loaded.file_name;}
      $('metric-triangles').textContent=loaded.model.triangles.toLocaleString();
      $('metric-cells').textContent='—';$('metric-memory').textContent='—';$('metric-fit').textContent='Create a mesh';
      $('case-link').hidden=true;$('output-results').replaceChildren();
      $('job-progress').value=0;ctx.progress('Study loaded. Inspect the setup, then create a mesh to run it.','Study ready');
      ctx.updateActions();await ctx.loadStoredModel(state.modelId);
      ctx.restoreStudyView?.(loaded.view||{});ctx.queueRender();
      const resultId=loaded.job_id||loaded.results?.source_job_id;
      const matching=Boolean(loaded.job_id&&loaded.results?.compatible);let attached=false,resultError=null;
      if(typeof resultId==='string'&&/^[0-9a-f-]{36}$/.test(resultId)&&ctx.attachStudyResults){
        try{
          // attachStudyResults first GETs an existing local job. A reference in
          // an imported document cannot invent a result or start a solver.
          await ctx.attachStudyResults(resultId,{compatible:matching});attached=true;
        }catch(error){resultError=error.message||'The referenced result case is unavailable.';}
      }
      renderReferences(loaded.results,attached?resultId:loaded.job_id,attached&&!matching);
      if(attached&&matching)status(`Opened ${loaded.name} with its results.`,false,'Opened');
      else if(attached)status(`Opened ${loaded.name}. The results in view belong to an earlier set-up of this study. Create a new mesh to run the present one.`,true,'Opened');
      else if(resultError)status(`Opened ${loaded.name} without its results: ${resultError} The result files can be read under Loads and files.`,true,'Opened');
      else status(`Opened ${loaded.name}.`,false,'Opened');
    }catch(error){status(`Study could not be opened: ${error.message}`,true);}finally{setBusy(false);$('study-file').value='';}
  }
  function pickerButton(text,handler,className=''){
    const button=document.createElement('button');button.type='button';button.textContent=text;button.className=className;button.addEventListener('click',handler);return button;
  }
  function ensureRecentDialog(){
    if(recentDialog)return recentDialog;
    const dialog=document.createElement('dialog');
    // Native browsing remains available in browsers without HTML dialogs.
    if(typeof dialog.showModal!=='function')return null;
    dialog.className='open-dialog';dialog.setAttribute('aria-labelledby','study-picker-title');
    const header=document.createElement('div');header.className='dialog-head';
    const title=document.createElement('h2');title.id='study-picker-title';title.textContent='Open a study';
    const browse=pickerButton('Choose a file…',()=>{dialog.close();open();});browse.title='Open a .ludwig-study file from any folder';
    const close=pickerButton('×',()=>dialog.close(),'icon-button');close.setAttribute('aria-label','Close');
    header.append(title,browse,close);dialog.appendChild(header);
    const content=document.createElement('div');content.className='dialog-body';dialog.appendChild(content);
    recentHelp=document.createElement('p');recentHelp.className='hint';content.appendChild(recentHelp);
    recentList=document.createElement('div');recentList.className='open-list';recentList.setAttribute('aria-label','Saved studies');content.appendChild(recentList);
    document.body.appendChild(dialog);recentDialog=dialog;return dialog;
  }
  async function loadRecentList(){
    if(busy)return;
    setBusy(true);recentHelp.textContent='Finding saved studies…';
    try{
      const response=await fetch('/api/aero/studies/recent',{headers:{'Accept':'application/json'}}),result=await response.json();
      if(!response.ok||result.ok===false)throw new Error(result.error||`HTTP ${response.status}`);
      const entries=Array.isArray(result.studies)?result.studies:[];recentList.replaceChildren();
      recentHelp.textContent=entries.length?'A study opens with its model, its set-up and its results.':'No saved studies yet. Choose a file opens a study from any folder.';
      for(const entry of entries){
        if(typeof entry.id!=='string'||typeof entry.path!=='string')continue;
        const row=pickerButton('',()=>{if(busy)return;recentDialog.close();if(openAllowed())open(null,entry.id);});
        const name=document.createElement('strong');name.textContent=entry.name||'Aero study';
        const meta=document.createElement('span');
        const modified=entry.modified_utc?new Date(entry.modified_utc):null;
        meta.textContent=[entry.kind==='run snapshot'?'Run snapshot':'Study',modified&&!Number.isNaN(modified.getTime())?modified.toLocaleString([],{dateStyle:'medium',timeStyle:'short'}):null,entry.results_hint||'Set-up and model'].filter(Boolean).join(' · ');
        const folder=document.createElement('small');folder.textContent=entry.path;
        row.title=entry.path;row.append(name,meta,folder);recentList.appendChild(row);
      }
    }catch(error){recentHelp.textContent=`The list of studies could not be read: ${error.message}. Choose a file still works.`;}
    finally{setBusy(false);}
  }
  async function chooseOpen(){
    if(busy||!openAllowed())return;
    const dialog=ensureRecentDialog();if(!dialog){await open();return;}
    if(!dialog.open)dialog.showModal();await loadRecentList();
  }
  $('study-save').addEventListener('click',()=>save(false));
  $('study-save-as')?.addEventListener('click',()=>save(true));
  $('study-open').addEventListener('click',chooseOpen);
  $('study-file').addEventListener('change',event=>open(event.target.files?.[0]));
  $('start-study')?.addEventListener('click',chooseOpen);
  $('study-new')?.addEventListener('click',()=>{
    if(busy||!openAllowed()||(ctx.state.modelId&&!window.confirm('Start again with an empty set-up? Changes that are not saved are lost.')))return;
    ctx.clearPersistedJob();window.location.assign('/aero-lab');
  });
  // The start page hands over the study chosen there; without one the list opens.
  function openLinked(){
    let id=null;try{id=sessionStorage.getItem('open-study');sessionStorage.removeItem('open-study');}catch{}
    return /^[0-9a-f]{64}$/.test(id||'')?open(null,id):chooseOpen();
  }
  window.LudwigAeroStudies={save,saveAs:()=>save(true),open:chooseOpen,openLinked,getSource:()=>sourceTarget};
})();
