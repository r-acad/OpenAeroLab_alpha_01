/* Airfoil Lab set-up column: the sections and fields the selected solver uses, a one-line summary in each section's
 * heading, the Advanced groups, and the switch between the lab and the design search. */
(() => {
  "use strict";
  const $=id=>document.getElementById(id);
  const sections=Object.fromEntries([...document.querySelectorAll("details[data-airfoil-panel]")].map(node=>[node.dataset.airfoilPanel,node]));
  const designPage=$("engineering-workspace");
  const renamed={flap:"model",sweep:"flow"};   // sections named in studies saved by earlier pages
  let section="model",design=false,scheduled=false;
  const field=id=>$(id)?.closest("label");

  // The output controls are generated at load by output_controls.js (shared with Aero Lab). Their rarely needed part
  // joins the Advanced group of this section; the nodes are moved, so their listeners and saved values stay.
  const outputsAdvanced=$("advanced-outputs")?.querySelector(".advanced-body"),reports=$("output-controls")?.querySelector(".output-makie-options");
  if(outputsAdvanced){
    for(const node of [field("display-every"),$("snapshot-interval-field")])if(node)outputsAdvanced.append(node);
    if(reports){
      const summary=reports.querySelector("summary"),heading=document.createElement("h3");
      if(summary){heading.append(...summary.childNodes);summary.remove();}
      outputsAdvanced.append(heading,...reports.childNodes);reports.remove();
    }
  }

  // Advanced groups: one per section, closed by default. A control applies when nothing between it and its group hides it.
  const advanced=[...document.querySelectorAll(".setup-column details.advanced-group")];
  const valueOf=node=>node.type==="checkbox"?node.checked:node.value;
  const controlsOf=group=>[...group.querySelectorAll("input,select")];
  // The page default is what the markup says (not what a reloaded browser tab restored into the form).
  const pageDefault=node=>node.type==="checkbox"?node.hasAttribute("checked"):node.tagName==="SELECT"?
    (([...node.options].find(option=>option.hasAttribute("selected"))||node.options[0])?.value??""):node.getAttribute("value")??"";
  // A number field holds its default whatever its spelling (1e-6 and 0.000001).
  function atDefault(node){
    const value=valueOf(node),initial=pageDefault(node);
    return value===initial||node.type==="number"&&value!==""&&initial!==""&&Number(value)===Number(initial);
  }
  function applies(node,group){
    for(let parent=node;parent&&parent!==group;parent=parent.parentElement)if(parent.hidden||parent.classList.contains("hidden"))return false;
    return true;
  }
  // Open every group in which a control that applies holds a value other than the page default: a reopened study, a
  // saved job or a preset uses it. A disabled control holds a value the selected method fixes, not one the setup chose.
  // Called when a setup is loaded, not on every edit, so a group the user closed stays closed. collapse also closes the
  // groups that hold only defaults (a new or freshly opened setup).
  function revealAdvanced({collapse=false}={}){
    refresh();
    for(const group of advanced){
      const used=controlsOf(group).some(node=>applies(node,group)&&!node.disabled&&!atDefault(node));
      if(used)group.open=true;else if(collapse)group.open=false;
    }
  }

  function hasFields(value){
    return Boolean(value&&(value.full_artifact||value.artifact||
      Object.values(value.samples||{}).some(samples=>Array.isArray(samples)&&samples.length)||
      value.blocks?.some(hasFields)));
  }
  function availability(){
    const rows=Array.isArray(state.result?.results)?state.result.results:[];
    const point=currentResult(),geometry=state.preview?.geometry||state.result?.geometry||state.embeddedAirfoil?.coordinates;
    const reference=window.AirfoilBenchmarks?.current?.()||state.previewReference||state.result?.reference;
    const result=rows.length>0||Boolean(reference?.points?.length)||!$("literature-panel").classList.contains("hidden");
    const history=Object.values(state.liveHistory||{}).some(values=>Array.isArray(values)&&values.length);
    return {geometry:Boolean(geometry),results:result,exports:Boolean(state.job?.exports||state.job?.output_exports),
      field:hasFields(point?.fields)||hasFields(state.liveField?.field)||hasFields(state.liveField?.point?.fields)||[point?.boundary_layer?.upper,point?.boundary_layer?.lower].some(side=>Boolean(Array.isArray(side)?side.length:side?.x?.length)),
      polar:new Set([...rows,...(reference?.points||[])].filter(row=>Number.isFinite(Number(row.cl))).map(row=>Number(row.alpha_deg))).size>1,
      diagnostics:history||Boolean(isCfdBackend(point?.backend)&&Object.keys(point?.diagnostics||{}).length),
      log:state.logLineCount>0};
  }

  // Show one part of the lab: "engineering" is the design search; every other name is a section of the set-up column.
  function select(name,{focus=false}={}){
    name=renamed[name]||name;
    const target=sections[name];
    if(name!=="engineering"&&(!target||target.hidden))return;
    design=name==="engineering";
    document.body.classList.toggle("show-engineering",design);
    designPage.hidden=!design;
    for(const link of document.querySelectorAll("[data-workspace]")){
      if((link.dataset.workspace==="engineering")===design)link.setAttribute("aria-current","page");else link.removeAttribute("aria-current");
    }
    if(design){window.SectionEngineering?.open();return;}
    section=name;target.open=true;
    if(window.SectionEngineering)window.dispatchEvent(new Event("resize"));
    if(focus){target.scrollIntoView({block:"nearest"});target.querySelector("input:not([hidden]),select,button,a[href]")?.focus({preventScroll:true});}
  }

  // The values that matter, so that a closed section still says what it holds.
  const chosen=id=>$(id)?.selectedOptions?.[0]?.textContent.replace(/\s*\(.*\)$/,"")||"";
  const compact=value=>{const n=Number(value);return !Number.isFinite(n)||String(value).trim()===""?"—":Math.abs(n)>=1e6?`${Number((n/1e6).toPrecision(4))} M`:Math.abs(n)>=1e4?`${Number((n/1e3).toPrecision(4))} k`:String(Number(n.toPrecision(4)));};
  function summaries(active,meshed){
    const kind=el["source-kind"].value,turned=$("control-enabled").checked?` + control ${$("control-angle").value.replace("-","−")||"…"}°`:"";
    const flap=turned+($("gurney-enabled").checked?` + ${compact(Number($("gurney-height").value)*100)} % flap`:"");
    const name=kind==="naca4"?`NACA ${el["naca-code"].value||"…"}`:kind==="dat"?(state.embeddedAirfoil?.id||"No file chosen"):
      kind==="uiuc"?(el["airfoil-select"].value||"UIUC database"):kind==="nurbs"?($("nurbs-name").value||"NURBS section"):
      kind==="cavitation_reference"?(chosen("cav-reference-select")||"Cavitation reference"):chosen("source-kind");
    const sweep=$("sweep-enabled").checked,degrees=id=>String($(id).value).replace("-","−");
    const angle=sweep?`α ${degrees("alpha-start")} to ${degrees("alpha-stop")}°`:`α ${degrees("alpha")}°`;
    const mach=!el.mach.disabled&&!el.mach.closest(".field").classList.contains("hidden")&&Number(el.mach.value)>0?` · M ${el.mach.value}`:"";
    const gpu=active.includes("lowspeed")?$("lowspeed-gpu").checked:active.includes("lbm")?true:active.some(isCfdBackend)&&!newtonMethodSelected(active)?$("cfd-gpu").checked:null;
    const lowTime=active.includes("lowspeed")&&$("lowspeed-march").value==="time";
    const physical=active.includes("transonic")&&$("cfd-time-mode").value==="physical";
    const method=active.includes("lbm")?"Time-accurate":lowTime?"Time march":physical?"Physical time":newtonMethodSelected(active)?"Implicit Newton":active.some(isCfdBackend)?"Steady":"";
    const text={model:name+flap,flow:`Re ${compact(el.reynolds.value)}${mach} · ${angle}`,
      mesh:active.includes("lbm")?`${$("lbm-cells").value} cells per chord`:chosen(active.includes("lowspeed")?"lowspeed-resolution":"preview-resolution"),
      solver:[method,gpu==null?(newtonMethodSelected(active)?"CPU":""):gpu?"GPU":"CPU"].filter(Boolean).join(" · "),
      outputs:$("output-folder")?.value?"Chosen folder":chosen("output-profile")};
    for(const [key,value] of Object.entries(text)){const node=$("summary-"+key);if(node&&node.textContent!==value){node.textContent=value;node.title=value;}}
    sections.solver.hidden=!meshed&&![...sections.solver.querySelectorAll("input,select")].some(node=>applies(node,sections.solver));
  }

  function refresh(){
    scheduled=false;
    const active=selectedBackends(el.backend.value),low=active.includes("lowspeed"),gas=active.includes("transonic"),cav=active.includes("cavitation"),lbm=active.includes("lbm");
    const underwater=cav&&el["cav-domain"].value==="underwater",lowCh=low&&lowspeedUsesCh(),meshed=active.some(isCfdBackend);
    const data=availability(),flapAllowed=(low||lbm)&&!gas&&!cav;
    sections.mesh.hidden=!meshed;   // a panel method has no mesh
    // Views: only the ones that have something to show.
    for(const [name,available] of Object.entries({results:data.results,field:data.field,polar:data.polar,diagnostics:data.diagnostics,log:data.log||data.exports||Boolean(state.job)}))$("tab-button-"+name).hidden=!available;
    $("tab-button-field").textContent=["jxfoil","xfoil"].includes(currentResult()?.backend)?"Boundary layer":"Flow field";
    if($("tab-button-"+state.activeTab)?.hidden)switchTab("geometry");
    // Airfoil: the control surface belongs to the low-speed CFD and the panel methods, the Gurney flap to the low-speed CFD and to LBM 3D.
    const turned=$("control-enabled").checked;
    $("control-group").hidden=!(turned||(!(gas||cav||lbm)&&el["source-kind"].value!=="cavitation_reference"));
    $("gurney-group").hidden=!(flapAllowed||$("gurney-enabled").checked);
    for(const option of el.backend.options){
      const names=selectedBackends(option.value);
      const unsupported=$("gurney-enabled").checked&&names.some(name=>["transonic","cavitation"].includes(name))||turned&&!names.every(name=>controlRules.backends.includes(name));
      option.hidden=unsupported&&option.value!==el.backend.value;
    }
    // Flow, Mesh and Solver settings: the fields of another solver are not shown.
    for(const node of document.querySelectorAll("[data-workflow-physics]"))node.hidden=!active.includes(node.dataset.workflowPhysics);
    $("create-mesh").hidden=!meshed;
    // A panel method has no mesh to show; the mesh of another solver would mislead.
    const view=el["geometry-display"],meshView=[...view.options].find(option=>option.value==="mesh");
    if(meshView.hidden!==!meshed){
      meshView.hidden=meshView.disabled=!meshed;
      if(!meshed&&view.value==="mesh"){view.value="outline";view.dispatchEvent(new Event("change"));}
    }
    field("preview-resolution").hidden=!(gas||cav)||underwater;
    field("lowspeed-resolution").hidden=!low;
    for(const option of el["lowspeed-resolution"].options)if(option.value==="fine"){
      option.textContent=lowCh?"Fine (four times the cells, slower)":"Fine (1.7 times the cells, thinner wall cells)";
    }
    field("trailing-edge-thickness").hidden=!(gas||cav);
    const streamline=field("streamline-align");
    streamline.hidden=!(low||gas)||cav||newtonMethodSelected(active);   // the marched mesh of the Newton method is not aligned
    $("streamline-controls").hidden=streamline.hidden||!$("streamline-align").checked;
    $("streamline-note").hidden=streamline.hidden||!$("streamline-align").checked;
    // An Advanced group with nothing for the selected solver is not shown.
    for(const group of advanced)group.hidden=!controlsOf(group).some(node=>applies(node,group));
    summaries(active,meshed);
    // Views: a control appears only where it does something.
    const mesh=state.preview?.mesh||currentMesh(),kind=el["field-kind"].value,shown=currentResult(),fieldTab=state.activeTab==="field";
    const flat=!fieldTab||el["field-renderer"].value!=="3d",surface=kind.startsWith("surface:"),numeric=kind.startsWith("sample:")||kind.startsWith("live:");
    const tools=$("view-tools");
    tools.hidden=!["geometry","field"].includes(state.activeTab);tools.dataset.view=fieldTab?"field":"geometry";
    for(const button of tools.querySelectorAll('[data-action="le"],[data-action="te"]'))button.hidden=!flat||fieldTab&&surface;
    $("show-section-name").closest("label").hidden=fieldTab&&(surface||!flat);
    $("field-grid").closest("label").hidden=!flat;
    $("show-streamlines").closest("label").hidden=!mesh?.streamlines||fieldTab&&surface;
    for(const node of document.querySelectorAll(".field-only"))node.hidden=!numeric;
    field("field-mesh-overlay").hidden=!numeric||!flat;
    field("field-sonic").hidden=!numeric||!flat||shown?.backend!=="transonic"||Boolean(shown?.fields?.speed_column);
    $("field-renderer").nextElementSibling?.toggleAttribute("hidden",surface||kind.startsWith("image:"));
    field("alpha").hidden=$("sweep-enabled").checked;   // a sweep has its own first angle
    $("field-snapshot").closest("label").hidden=!(state.result?.saved_snapshots?.length);
    $("result-backend-field").hidden=$("result-backend").options.length<2;
    $("result-alpha-field").hidden=$("result-alpha").options.length<2;
    $("alpha-previous").disabled=$("result-alpha").selectedIndex<=0;
    $("alpha-next").disabled=$("result-alpha").selectedIndex>=$("result-alpha").options.length-1;
    $("show-reference").closest("label").hidden=!(state.previewReference||state.result?.reference||window.AirfoilBenchmarks?.current?.());
    $("exported-files").hidden=false;
    const path=window.AirfoilStudies?.path||"",parent=path.replace(/[\\/][^\\/]*$/,"");
    const currentDirectory=state.job?.results_directory||"",currentLocation=$("current-run-location");
    currentLocation.hidden=!currentDirectory;currentLocation.textContent=currentDirectory?`Folder: ${currentDirectory}`:"";
    $("study-result-location").textContent=path?`New runs: ${parent} / date_time_UTC_airfoil_…`:'Save the study to use its folder for new results. Unsaved studies use private results.';
    const folder=$("output-folder");if(folder){folder.placeholder=path?parent:"Private results folder (unsaved study)";folder.title="Leave empty to save beside the study. A chosen parent overrides this default for future runs; every run gets a unique date-and-time folder.";}
  }
  function schedule(){if(!scheduled){scheduled=true;requestAnimationFrame(refresh);}}

  for(const link of document.querySelectorAll("[data-workspace]"))link.addEventListener("click",event=>{
    if(event.ctrlKey||event.metaKey||event.shiftKey||event.button)return;
    event.preventDefault();
    const engineering=link.dataset.workspace==="engineering";
    if(engineering!==design){history.pushState(null,"",engineering?"#design":location.pathname);select(engineering?"engineering":section);}
  });
  window.addEventListener("popstate",()=>{if(!location.hash&&design)select(section);});
  document.querySelector(".setup-column").addEventListener("input",schedule);
  document.addEventListener("change",schedule);
  window.addEventListener("airfoil-job-updated",schedule);
  window.addEventListener("airfoil-reference-updated",schedule);
  window.addEventListener("airfoil-view-changed",schedule);
  if(typeof MutationObserver!=="undefined")for(const id of ["log-count","result-backend","result-alpha","field-kind","output-results","study-name"])
    new MutationObserver(schedule).observe($(id),{childList:true,subtree:id==="output-results"});
  window.AirfoilWorkflow={select,refresh:schedule,availability,revealAdvanced,get selected(){return design?"engineering":section;}};
  refresh();
})();
