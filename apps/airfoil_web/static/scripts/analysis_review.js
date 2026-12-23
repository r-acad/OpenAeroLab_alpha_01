/* Read-only interpretation of the existing run and its own solver statuses.
   Do not infer completion from a finite coefficient or compare current draft values to a saved run. */
(() => {
  "use strict";
  const $=id=>document.getElementById(id);
  const review=document.createElement("section"),summary=document.createElement("section");
  review.className=summary.className="lab-review";
  $("advanced-outputs").before(review);
  $("download-result").closest(".toolbar-selects").after(summary);
  const indicator=document.createElement("button");
  indicator.type="button";indicator.className="text-button";
  indicator.style.marginLeft="auto";
  document.querySelector(".study-strip").append(indicator);
  const finiteNumber=n=>typeof n==="number"&&Number.isFinite(n);
  const show=(v,n=4)=>finiteNumber(v)?v.toFixed(n):"—";
  const pairs=o=>Object.entries(o).map(([k,v])=>'<div><span>'+escapeHtml(k)+'</span><strong>'+escapeHtml(String(v))+'</strong></div>').join("");
  const go=(key,title)=>'<button type="button" data-jump="'+key+'">'+title+'</button>';
  function jump(key){window.AirfoilWorkflow.select(key,{focus:true});}
  review.onclick=e=>{if(e.target.dataset.jump)jump(e.target.dataset.jump);};
  function showSetup(){
    if(review.closest("[data-airfoil-panel]").hidden)return;
    try{
      const c=collectCase(),s=c.sweep;
      const angles=s.enabled?Math.round((s.stop-s.start)/s.step)+1:1;
      const mesh=c.backends.some(isCfdBackend);
      const preview=state.preview?.mesh && state.preview.settingsKey===meshSettingsKey();
      const meshText=!mesh?"No mesh needed":preview?"Preview matches setup":"Built on run";
      review.innerHTML='<h3>Run summary</h3><div class="review-grid">'+pairs({
        "Source":c.airfoil.id,"Solver points":angles*c.backends.length,
        "Angles":s.enabled?s.start+"° to "+s.stop+"°":show(c.flow.alpha_deg,3)+"°","Mesh":meshText
      })+'</div><p>'+escapeHtml(c.backends.map(labelBackend).join(" + "))+'</p><p>'+
        escapeHtml(c.outputs?.folder|| (c.study_path?"Beside current study":"Private results directory"))+'</p>'+
        go("model","Airfoil")+go("flow","Flow")+(mesh?go("mesh","Mesh"):"")+go("solver","Solver");
    }catch(error){
      review.innerHTML='<h3>Setup needs attention</h3><p class="review-warn">'+escapeHtml(error.message)+'</p>'+
        go("model","Airfoil")+go("flow","Flow")+go("solver","Solver");
    }
  }
  const evidence=pointEvidence;
  const needsReview=p=>!evidence(p).ok||p?.operating_check?.decision==="review"||["review","incomplete"].includes(p?.pressure_check?.status)||
      ["review","unavailable"].includes(p?.transition_check)||p?.station_coverage==="incomplete";
  function checks(p){
    if(!p)return "";
    const c=p.pressure_check,proof=p.provenance;
    let html="";
    const q=p.operating_check;
    if(q){
      const grade=!evidence(p).ok?"Review required":({review:"Review required",screen:"Screening only",compared:"Compared at this condition"}[q.decision]||"Review required");
      const m=q.pressure,t=p.diagnostics?.time_statistics,w=t?.cavity;
      const metrics={"Use for design":grade,"Measured reference":q.reference||"No comparison for this point"};
      if(finiteNumber(q.lift_delta)){
        metrics["Lift difference"]=show(q.lift_delta);
        metrics["Drag difference"]=show(q.drag_pct,1)+"%";
      }
      if(m){
        metrics["Pressure taps"]=m.all.count+" / "+m.all.total;
        metrics["Mean absolute Cp error"]=show(m.all.mae);
        metrics["Upper peak difference"]=show(m.peak?.error);
        if(m.shock)metrics["Shock offset (chord)"]=show(m.shock.error);
      }
      if(q.sonic_crossing){
        const s=q.sonic_crossing;
        metrics["Upper sonic crossing"]=s.status==="resolved"?show(s.x)+" c":s.status;
      }
      if(q.physical_mean){
        metrics["Average duration (chord times)"]=show(t?.average_duration_ctu,2);
        metrics["Sampling status"]=String(t?.status||"unavailable").replaceAll("_"," ");
        if(w){
          metrics["Cavity volume"]=String(w.status).replaceAll("_"," ");
          if(finiteNumber(w.max_closure))metrics["Phase closure error"]=w.max_closure.toExponential(2);
          metrics["Four-quarter spread"]=finiteNumber(w.relative_spread)?show(w.relative_spread*100,1)+"%":"—";
        }
      }
      html+='<h3>Operating limits</h3><div class="review-grid">'+pairs(metrics)+'</div>';
      if(q.flags.length)html+='<p class="review-warn">'+escapeHtml(q.flags.join(" · "))+'</p>';
      html+='<p>'+escapeHtml(q.guide)+'</p>';
      if(q.reference)html+='<p>Differences are calculated minus measured. A comparison covers only this condition.</p>';
      if(w)html+='<p>Vapor spread uses four equal parts of the averaging window. Review changes over 15%. A steady trace alone cannot verify cavity length.</p>';
      html+='<a href="#evidence">Open solver evidence →</a>';
    }
    if(c){
      const label={incomplete:"Insufficient pressure data",review:"Check pressure against load",consistent:"Pressure and load agree within the check",snapshot:"Instantaneous pressure only"}[c.status]||"Pressure check";
      html+='<h3>'+escapeHtml(label)+'</h3>';
      const metrics={};
      if(finiteNumber(c.minimum)){
        metrics["Surface minimum Cp"]=show(c.minimum);
        metrics["Location"]=c.side+" · "+show(c.x,3)+" c";
        if(finiteNumber(p.viscous_station_cp_min))metrics["Viscous station minimum"]=show(p.viscous_station_cp_min);
        metrics["Overlap x/c"]=show(c.lo,3)+" – "+show(c.hi,3);
      }
      if(finiteNumber(c.difference)){
        metrics["Pressure integral"]=show(c.normal_pressure);
        metrics["Normal load"]=show(c.normal_load);
        metrics["Difference"]=show(c.difference);
        metrics["Review above"]="±"+show(c.limit);
      }
      html+='<div class="review-grid">'+pairs(metrics)+'</div><p>'+escapeHtml(c.source)+'</p><p>'+escapeHtml(c.reason)+'</p>';
      if(finiteNumber(c.difference))html+='<p>The integral excludes shear and uncovered edges. This check alone cannot establish convergence, accuracy or cavitation onset.</p>';
    }
    if(p.station_coverage==="incomplete")html+='<p class="review-warn">Limited viscous sampling. Inspect both faces before using a pressure minimum. The reconstructed curve may fill missing stations.</p>';
    const d=p.diagnostics,ledger=d?.pair_conservation;
    const tunnel=d?.tunnel_window;
    if(tunnel){
      html+='<h3>Tunnel · last four chord times</h3>';
      if(tunnel.reason)html+='<p class="review-warn">'+escapeHtml(tunnel.reason)+'</p>';
      else {
        const metrics={"Interval":show(tunnel.start,2)+" – "+show(tunnel.finish,2),"Frames":tunnel.frames,
          "Cavity check":String(tunnel.status).replaceAll("_"," "),"Vapor spread":show(100*tunnel.relative_spread,1)+"%",
          "Mean CL":show(tunnel.cl_mean),"Mean CD":show(tunnel.cd_mean,5),"Later minus earlier CL":show(tunnel.cl_shift),
          "Later minus earlier CD":show(tunnel.cd_shift,5),"Relative mass error":tunnel.mass_error.toExponential(2),
          "Phase closure error":tunnel.closure.toExponential(2)};
        html+='<div class="review-grid">'+pairs(metrics)+'</div><p>Four complete chord times. Check changes above 15% of mean vapor volume. The original force summary averages the latter frames of the full record.</p>';
        if(tunnel.upper_mean?.length)html+='<details><summary>Mean upper pressure over this interval</summary><table><thead><tr><th>Nominal x/c</th><th>Mean Cp</th></tr></thead><tbody>'+tunnel.upper_mean.map(t=>'<tr><td>'+show(t[0],3)+'</td><td>'+show(t[1])+'</td></tr>').join("")+'</tbody></table><p>Nearest wall cells at the saved stations. The main plot shows the final frame.</p></details>';
      }
    }
    if(p.backend==="cavitation"&&ledger){
      const sci=v=>finiteNumber(v)?v.toExponential(2):"—";
      html+='<h3>Two-block conservation</h3><div class="review-grid">'+pairs({
        "Accepted steps":d.steps??"—","Retried attempts":d.retried_attempts??"—",
        "Step proposal factor":show(d.stage_clock_margin,3),"Relative mass error":sci(ledger.mass_residual_relative),
        "Vapour mass residual":sci(ledger.species_residual),"Interface flux":d.interface_flux_single_valued===true?"Matched":"Check"
      })+'</div><p>Retries shorten the proposed time step. Check physical time covered and sampling before relying on mean forces.</p>';
    }
    if(p.transition_check){
      html+='<h3>Transition x/c</h3><div class="review-grid">'+pairs({
        "Requested upper":show(proof?.trip_upper,4),"Returned upper":show(p.top_xtr,4),
        "Requested lower":show(proof?.trip_lower,4),"Returned lower":show(p.bot_xtr,4)
      })+'</div><p>'+(p.transition_check==="review"?"A reported transition lies past a requested trip. Check the station coordinates and strip activity.":p.transition_check==="within"?"Earlier natural transition is possible.":"Transition evidence unavailable.")+'</p>';
    }
    if(p.continuation)html+='<p>Next angle · '+escapeHtml(p.continuation)+'</p>';
    return html;
  }
  summary.addEventListener("click",ev=>{
    if(ev.target.closest('a[href="#evidence"]') && location.hash==="#evidence"){
      ev.preventDefault();jump("engineering");window.SectionEngineering.open().then(app=>app?.showEvidence());
    }
  });
  function selectPoint(p){
    el["result-backend"].value=p.backend;renderAlphaChoices();
    el["result-alpha"].value=String(p.alpha_deg);renderPoint();refresh();
  }
  function download(rows){
    const quote=s=>'"'+String(s??"").replaceAll('"','""')+'"';
    const csv=[["solver","alpha_deg","cl","cd","cm","status","interpretation","review","cp_check","surface_cp_min","station_cp_min","normal_pressure","normal_load","delta_normal","trip_upper","trip_lower","xtr_upper","xtr_lower","transition_check","station_coverage","steps","retried_attempts","relative_mass_error","species_mass_residual","decision","comparison","review_reasons","cl_delta","drag_delta_pct","cp_mae","cp_peak_delta","sonic_x","shock_delta_x","cavity_status","volume_spread","mean_duration_ctu","tunnel_status","tunnel_volume_spread","tunnel_cl_mean","tunnel_cd_mean"],...rows.map(r=>{
      const v=evidence(r),q=r.operating_check,t=r.diagnostics?.time_statistics;return [labelBackend(r.backend),r.alpha_deg,v.cl,v.cd,v.cm,r.status,v.label,needsReview(r),r.pressure_check?.status,r.pressure_check?.minimum,r.viscous_station_cp_min,r.pressure_check?.normal_pressure,r.pressure_check?.normal_load,r.pressure_check?.difference,r.provenance?.trip_upper,r.provenance?.trip_lower,r.top_xtr,r.bot_xtr,r.transition_check,r.station_coverage,r.diagnostics?.steps,r.diagnostics?.retried_attempts,r.diagnostics?.pair_conservation?.mass_residual_relative,r.diagnostics?.pair_conservation?.species_residual,q?(v.ok?q.decision:"review"):"",q?.reference,q?.flags?.join(" | "),q?.lift_delta,q?.drag_pct,q?.pressure?.all?.mae,q?.pressure?.peak?.error,q?.sonic_crossing?.status==="resolved"?q.sonic_crossing.x:"",q?.pressure?.shock?.error,t?.cavity?.status,t?.cavity?.relative_spread,t?.average_duration_ctu,r.diagnostics?.tunnel_window?.status,r.diagnostics?.tunnel_window?.relative_spread,r.diagnostics?.tunnel_window?.cl_mean,r.diagnostics?.tunnel_window?.cd_mean];
    })].map(row=>row.map(quote).join(",")).join("\r\n");
    const a=document.createElement("a");a.href=URL.createObjectURL(new Blob([csv],{type:"text/csv"}));a.download="airfoil-points.csv";a.click();
    setTimeout(()=>URL.revokeObjectURL(a.href),1000);
  }
  let filter="all",last=null;
  function showResults(){
    const rows=state.result?.results||[];
    summary.hidden=!rows.length;
    if(!rows.length||summary.closest("[data-airfoil-panel]").hidden)return;
    if(last!==state.result){filter="all";last=state.result;}
    const p=currentResult(),v=evidence(p),failed=rows.filter(needsReview);
    const visible=filter==="check"?failed:filter==="solver"?rows.filter(q=>q.backend===p?.backend):rows;
    const others=rows.filter(q=>q!==p&&q.alpha_deg===p?.alpha_deg);
    summary.innerHTML='<h3>Check computed points</h3><div class="review-grid">'+pairs({
      "Recorded":rows.length,"Review required":failed.length,"Selected":v.label,"Lift / drag":v.ok?show(v.cl/v.cd,2):"—"
    })+'</div><p>'+escapeHtml(!v.ok?"Inspect the native status and diagnostics before use.":"Numerical checks do not establish physical accuracy.")+'</p>'+
      checks(p)+'<select aria-label="Filter point list"><option value="all">All recorded points</option><option value="check">Review required</option><option value="solver">Selected solver</option></select>'+
      '<select aria-label="Open computed point"><option value="">Select a point…</option></select>'+
      '<button type="button" data-next>Next issue</button><button type="button" data-csv>Export listed CSV</button>'+
      (others.length?'<p>Same incidence · geometry and models may differ</p><table><thead><tr><th>Solver</th><th>CL</th><th>CD</th></tr></thead><tbody>'+
        [p,...others].map(r=>{const s=evidence(r);return '<tr><td>'+escapeHtml(r.backend)+'</td><td>'+(s.ok?show(s.cl,3):"—")+'</td><td>'+(s.ok?show(s.cd,5):"—")+'</td></tr>';}).join("")+'</tbody></table>':"");
    const [mode,picker]=summary.querySelectorAll("select");mode.value=filter;
    mode.onchange=()=>{filter=mode.value;showResults();};
    for(const q of visible)picker.add(new Option(q.backend+" · "+show(q.alpha_deg,2)+"° · "+(needsReview(q)?"Review":evidence(q).label),String(rows.indexOf(q))));
    picker.disabled=!visible.length;picker.value=String(rows.indexOf(p));
    if(picker.selectedIndex<0)picker.selectedIndex=0;
    picker.onchange=()=>{if(picker.value!=="")selectPoint(rows[+picker.value]);};
    const next=summary.querySelector("[data-next]"),csv=summary.querySelector("[data-csv]");
    next.disabled=!failed.length;next.onclick=()=>{filter="check";selectPoint(failed[(failed.indexOf(p)+1)%failed.length]);};
    csv.disabled=!visible.length;csv.onclick=()=>download(visible);
  }
  function refresh(){
    const active=["queued","running","cancelling"].includes(state.job?.status);
    let stale=Boolean(state.result);
    if(state.result&&state.analysisCase){
      try{
        const setup=({airfoil,flow,sweep,backends})=>JSON.stringify([airfoil,flow,sweep,backends]);
        stale=setup(collectCase())!==setup(state.analysisCase);
      }catch{stale=true;}
    }
    const rows=state.result?.results||[];
    indicator.hidden=!(active||rows.length||window.SectionEngineering?.running);
    indicator.textContent=active?"Monitor run →":window.SectionEngineering?.running?"Design search →":stale?"Earlier setup · review results →":rows.length+(rows.length===1?" point · ":" points · ")+rows.filter(needsReview).length+" to review →";
    indicator.onclick=()=>jump(active?"outputs":window.SectionEngineering?.running?"engineering":"result-controls");
    showSetup();showResults();
  }
  let pending=false;
  function schedule(){if(!pending){pending=true;requestAnimationFrame(()=>{pending=false;refresh();});}}
  window.addEventListener("airfoil-job-updated",schedule);
  window.addEventListener("design-run-updated",schedule);
  document.addEventListener("change",schedule);
  const observer=new MutationObserver(schedule);
  for(const node of [review.closest("[data-airfoil-panel]"),summary.closest("[data-airfoil-panel]")])
    observer.observe(node,{attributes:true,attributeFilter:["hidden"]});
  for(const node of [el["points-body"],el["job-title"],$("geometry-status")])if(node)observer.observe(node,{childList:true});
  refresh();
})();
