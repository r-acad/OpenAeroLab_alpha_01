/* Read-only interpretation of the shown run: the checks card, the mark that the set-up has been edited since, and the
   point list as a CSV file. Do not infer completion from a finite coefficient. */
(() => {
  "use strict";
  const $=id=>document.getElementById(id);
  const summary=$("result-checks"),designLink=document.querySelector('[data-workspace="engineering"]');
  const finiteNumber=n=>typeof n==="number"&&Number.isFinite(n);
  const show=(v,n=4)=>finiteNumber(v)?v.toFixed(n).replace("-","−"):"—";
  const pairs=o=>Object.entries(o).map(([k,v])=>'<div><span>'+escapeHtml(k)+'</span><strong>'+escapeHtml(String(v))+'</strong></div>').join("");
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
      ev.preventDefault();window.AirfoilWorkflow.select("engineering");window.SectionEngineering.open().then(app=>app?.showEvidence());
    }
  });
  function download(rows){
    const quote=s=>'"'+String(s??"").replaceAll('"','""')+'"';
    const csv=[["solver","alpha_deg","cl","cd","cm","status","interpretation","review","cp_check","surface_cp_min","station_cp_min","normal_pressure","normal_load","delta_normal","trip_upper","trip_lower","xtr_upper","xtr_lower","transition_check","station_coverage","steps","retried_attempts","relative_mass_error","species_mass_residual","decision","comparison","review_reasons","cl_delta","drag_delta_pct","cp_mae","cp_peak_delta","sonic_x","shock_delta_x","cavity_status","volume_spread","mean_duration_ctu","tunnel_status","tunnel_volume_spread","tunnel_cl_mean","tunnel_cd_mean"],...rows.map(r=>{
      const v=evidence(r),q=r.operating_check,t=r.diagnostics?.time_statistics;return [labelBackend(r.backend),r.alpha_deg,v.cl,v.cd,v.cm,r.status,v.label,needsReview(r),r.pressure_check?.status,r.pressure_check?.minimum,r.viscous_station_cp_min,r.pressure_check?.normal_pressure,r.pressure_check?.normal_load,r.pressure_check?.difference,r.provenance?.trip_upper,r.provenance?.trip_lower,r.top_xtr,r.bot_xtr,r.transition_check,r.station_coverage,r.diagnostics?.steps,r.diagnostics?.retried_attempts,r.diagnostics?.pair_conservation?.mass_residual_relative,r.diagnostics?.pair_conservation?.species_residual,q?(v.ok?q.decision:"review"):"",q?.reference,q?.flags?.join(" | "),q?.lift_delta,q?.drag_pct,q?.pressure?.all?.mae,q?.pressure?.peak?.error,q?.sonic_crossing?.status==="resolved"?q.sonic_crossing.x:"",q?.pressure?.shock?.error,t?.cavity?.status,t?.cavity?.relative_spread,t?.average_duration_ctu,r.diagnostics?.tunnel_window?.status,r.diagnostics?.tunnel_window?.relative_spread,r.diagnostics?.tunnel_window?.cl_mean,r.diagnostics?.tunnel_window?.cd_mean];
    })].map(row=>row.map(quote).join(",")).join("\r\n");
    const a=document.createElement("a");a.href=URL.createObjectURL(new Blob([csv],{type:"text/csv"}));a.download="airfoil-points.csv";a.click();
    setTimeout(()=>URL.revokeObjectURL(a.href),1000);
  }
  // In a long list the points that need a look can be shown alone; the file holds what the list shows.
  let onlyCheck=false,checkedResult=null;
  $("points-check").addEventListener("click",()=>{onlyCheck=!onlyCheck;refresh();});
  $("export-csv").addEventListener("click",()=>{const rows=(state.result?.results||[]).filter(p=>!onlyCheck||needsReview(p));if(rows.length)download(rows);});
  function filterPoints(rows){
    if(checkedResult!==state.result){checkedResult=state.result;onlyCheck=false;}
    const count=rows.filter(needsReview).length,button=$("points-check");
    if(!count||count===rows.length)onlyCheck=false;
    button.hidden=!count||count===rows.length;button.setAttribute("aria-pressed",String(onlyCheck));
    button.textContent=onlyCheck?`Show all ${rows.length}`:`Show the ${count} to check`;
    for(const row of el["points-body"].querySelectorAll("[data-point]")){
      const check=needsReview(rows[Number(row.dataset.point)]);row.hidden=onlyCheck&&!check;
      const tag=check&&row.querySelector(".status-tag.ok");
      if(tag){tag.className="status-tag warning";tag.textContent="Check";tag.title="Converged, with something to look at: select the point and read Operating limits";}
    }
  }
  function refresh(){
    const rows=state.result?.results||[],point=currentResult();
    // The set-up on the left is compared with the one that gave the shown result.
    let stale=false;
    if(rows.length&&state.analysisCase)try{stale=setupKey(collectCase())!==(state.analysisSetup||setupKey(state.analysisCase));}catch{stale=true;}
    // The separation correction is an option of the API only: a run from this page uses the standard model.
    const corrected=rows.length>0&&state.analysisCase?.flow?.lowspeed_separation==="corrected",chip=$("result-stale");
    chip.hidden=!stale&&!corrected;chip.textContent=corrected?"With separation correction":"Set-up edited since";
    chip.title=corrected?"This result was computed with the separation correction. A new run from this page uses the standard model.":"The set-up on the left has been edited since this result was computed. Run again to update it.";
    $("export-csv").disabled=!rows.length;filterPoints(rows);
    const html=point?checks(point):"";
    summary.hidden=!html;if(summary.innerHTML!==html)summary.innerHTML=html;
    const searching=Boolean(window.SectionEngineering?.running);
    designLink.classList.toggle("is-running",searching);designLink.title=searching?"A design search is running":"";
  }
  let pending=false;
  function schedule(){if(!pending){pending=true;requestAnimationFrame(()=>{pending=false;refresh();});}}
  window.addEventListener("airfoil-job-updated",schedule);
  window.addEventListener("design-run-updated",schedule);
  document.addEventListener("change",schedule);
  document.querySelector(".setup-column").addEventListener("input",schedule);
  window.addEventListener("airfoil-view-changed",schedule);
  const observer=new MutationObserver(schedule);
  for(const node of [el["points-body"],el["job-title"],$("geometry-status")])if(node)observer.observe(node,{childList:true});
  refresh();
})();
