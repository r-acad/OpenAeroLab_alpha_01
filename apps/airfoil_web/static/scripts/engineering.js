/* Airfoil Lab design workspace. Calculations and rankings are performed in Julia.
   Shadow DOM keeps local control names separate from the solver form and study registry. */
(() => {
"use strict";
const host=document.getElementById("engineering-workspace");
const root=host.attachShadow({mode:"open"});
let pending=null,ui=null,loading=null;
const active=()=>Boolean(state.checkingSolver||state.finishAnalysis)||["queued","running","cancelling"].includes(state.job?.status);
const dirty=()=>window.AirfoilStudies?.markDirty();
const asDat=p=>"Section\n"+p.x.map((x,i)=>x+" "+p.y[i]).join("\n");
function currentSection(){
  const source=previewCase(false);
  if(!source)throw Error("Choose a valid source on the Airfoil step first.");
  if(controlEnabled())throw Error("Remove the control surface on the Airfoil step first: this page turns its own flap.");
  if(gurneyEnabled())throw Error("The separate Gurney plate cannot be screened as a single outline.");
  if(source.flow.cfd_te_thickness>0)throw Error("Clear the trailing-edge override or import its modified contour explicitly.");
  const a=source.airfoil;
  const clear={flap:0,flaprange:0,dat:""};
  if(a.kind==="naca4")return {...clear,section:"naca",naca:a.id};
  if(a.nurbs)return {...clear,section:"dat",dat:JSON.stringify(a.nurbs)};
  const g=state.preview;
  if(!g||g.sourceKey!==geometrySourceKey(a,source.flow))throw Error("Wait for the current Lab geometry preview.");
  return {...clear,section:"dat",dat:asDat(g.geometry)};
}
async function sendToLab(shape,r,match=false){
  if(active())throw Error("Wait for the current solver run to finish.");
  if(controlEnabled()||gurneyEnabled()||Number(el["trailing-edge-thickness"].value)>0)
    throw Error("Clear the control surface, the Gurney plate and trailing-edge overrides before transferring a section.");
  if(!shape?.profile)throw Error("No nominal geometry to transfer.");
  const identity=state.previewGeneration;
  const data=await request("/api/airfoil/import-dat?filename=design.dat",{method:"POST",raw:asDat(shape.profile)});
  if(identity!==state.previewGeneration||active()||host.hidden)throw Error("The Lab setup changed. Check it before transferring.");
  el["source-kind"].value="dat";
  sourceChanged();
  state.embeddedAirfoil=data.airfoil;
  if(r){
    el.reynolds.value=String(r.re);el.alpha.value=String(r.alpha);
    el["sweep-enabled"].checked=false;
    state.reynoldsEdited=true;
  }
  if(match){
    el.backend.value="jxfoil";
    el.mach.value="0";el.ncrit.value="9";state.machEdited=true;
    el["transition-mode"].value="forced";
    el["trip-upper"].value=el["trip-lower"].value=String(r.trip);
  }
  el["dat-status"].textContent="Design outline "+shape.id.slice(0,10)+" · normalized to unit chord."+
      (match?" JXfoil at Mach zero, Ncrit 9, both trips "+r.trip+", Reynolds number and angle copied.":r?" Reynolds and angle copied. Review all other flow settings.":" Flow settings retained.");
  clearError();updateSetup();invalidatePreviewMesh();switchTab("geometry");dirty();
  window.AirfoilWorkflow.select(r?"flow":"model");
}
async function requestDesign(path,data={}){
 const res=await fetch("/api/airfoil/design/"+path,{method:"POST",headers:{"X-Airfoil-Design":"1","Content-Type":"application/json"},body:JSON.stringify(data)});
 const r=await res.json(); if(!res.ok)throw Error(r.error);return r;
}
async function open(){
 if(ui)return ui;
 if(!loading)loading=(async()=>{
   root.textContent="Loading engineering tools…";
   const [html,DATA]=await Promise.all([fetch("/static/engineering.html").then(r=>{if(!r.ok)throw Error("Design controls unavailable.");return r.text();}),requestDesign("catalog")]);
   root.innerHTML='<link rel="stylesheet" href="/common-static/workbench.css"><link rel="stylesheet" href="/static/styles/engineering.css">'+html;
   ui=mount(DATA);
   if(pending)ui.restore(pending);
   window.dispatchEvent(new Event("design-mounted"));
   return ui;
 })().catch(e=>{loading=null;root.textContent="Design unavailable. "+e.message;return null;});
 return loading;
}
window.SectionEngineering={open,capture:()=>ui?ui.capture():pending,
 restore(config){pending=config||null;if(ui)ui.restore(pending);},
 showBrief(){ui?.showBrief();},
 get running(){return Boolean(ui?.running());}};
function followLink(){
 if(location.hash==="#design")window.AirfoilWorkflow.select("engineering");
 const list=new Map([["#open","runs"],["#study","studies"],["#validation","cases"]]).get(location.hash);
 let study=null;try{study=sessionStorage.getItem("open-study");sessionStorage.removeItem("open-study");}catch{}   // chosen on the start page
 if(list==="studies"&&study)window.AirfoilStudies.openPath(study);
 else if(list)window.AirfoilStudies.showOpen(list);
 const run=location.hash.match(/^#run=([0-9a-f-]{36})$/);
 if(run){history.replaceState(null,"",location.pathname);openSavedJob(run[1]);}
 if(location.hash==="#evidence"){
   window.AirfoilWorkflow.select("engineering");
   open().then(app=>{if(location.hash==="#evidence")app?.showEvidence();});
 }
}
window.addEventListener("hashchange",followLink);
followLink();
function mount(DATA){
const $=id=>root.getElementById(id), $$=sel=>[...root.querySelectorAll(sel)];
const fmt=(x,n=3)=>Number.isFinite(x)?x.toFixed(n).replace("-","−"):"—", at=x=>x.toFixed(2), pct=x=>fmt(100*x,1)+"%";
const esc=s=>String(s??"").replace(/[&<>"']/g,ch=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[ch]));
const tag=(t,c="")=>`<span class="tag ${c}">${esc(t)}</span>`;
const tile=(name,val)=>`<div class="tile"><span>${esc(name)}</span><b>${esc(val)}</b></div>`;
const table=(heads,rows)=>`<div class="scroll"><table><thead><tr>${heads.map(h=>"<th>"+h+"</th>").join("")}</tr></thead><tbody>${rows.join("")}</tbody></table></div>`;
const tr=(a,focus=false)=>`<tr class="${focus?"focus":""}">${a.map(v=>"<td>"+v+"</td>").join("")}</tr>`;
const button=(attr,i,text)=>`<button data-${attr}="${i}">${esc(text)}</button>`;
function save(name,text,type="application/json"){
 const a=document.createElement("a");a.href=URL.createObjectURL(new Blob([text],{type}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
}
const request=requestDesign;
// Round axis values that cover lo..hi: steps of 1, 2 or 5 times a power of ten.
function ticks(lo,hi,n=8){
 const raw=(hi-lo)/n,p=10**Math.floor(Math.log10(raw)),step=p*[1,2,5,10].find(k=>k*p>=raw),out=[];
 for(let k=Math.ceil(lo/step-1e-9);k*step<=hi+1e-9*step;k++)out.push(k*step);
 return {values:out,digits:Math.max(0,-Math.floor(Math.log10(step)+1e-9))};
}
function foil(p){
 if(!p)return "";
 return `<svg class="plot" role="img" aria-label="Nominal section, equal scale" viewBox="0 0 760 194"><defs><pattern id="grid" width="35" height="35" x="30" y="27" patternUnits="userSpaceOnUse"><path d="M35 0H0V35" fill="none" stroke="var(--line)"/></pattern></defs><rect width="760" height="194" fill="url(#grid)"/><path d="M30 97H730" stroke="var(--line-strong)" stroke-dasharray="4 4"/><polygon points="${p.x.map((x,i)=>at(30+700*x)+","+at(97-700*p.y[i])).join(" ")}" fill="var(--accent)" fill-opacity=".16" stroke="var(--accent)" stroke-width="2" stroke-linejoin="round"/><text x="30" y="182">Leading edge</text><text x="730" y="182" text-anchor="end">Trailing edge</text></svg>`;
}
function pressure(r,limit=null,taps=[]){
 if(!r?.upper||!r.lower)return "";
 const vals=[...r.upper.cp,...r.lower.cp,...taps.map(t=>t.cp),...(limit===null?[]:[limit])];
 const mn=Math.min(...vals)-.04,mx=Math.max(...vals)+.04,X=x=>60+655*x,Y=y=>15+218*(y-mn)/(mx-mn);
 let lines="",labels="";
 const axis=ticks(mn,mx);
 for(const y of axis.values)lines+=`<path d="M60 ${at(Y(y))}H715" stroke="var(--line)" fill="none"/><text x="51" y="${at(Y(y)+4)}" text-anchor="end">${fmt(y,axis.digits)}</text>`;
 for(let i=0;i<6;i++)lines+=`<path d="M${X(i/5)} 15V233" stroke="var(--line)" fill="none"/><text x="${X(i/5)}" y="251" text-anchor="middle">${fmt(i/5,1)}</text>`;
 lines+='<text x="14" y="124" text-anchor="middle">Cp</text>';
 if(limit!==null)lines+=`<path d="M60 ${Y(limit)}H715" stroke="var(--bad)" stroke-dasharray="6 4" stroke-width="1.8"/>`;
 for(const [s,color] of [[r.upper,"var(--series-1)"],[r.lower,"var(--series-2)"]])
 lines+=`<polyline fill="none" stroke="${color}" stroke-width="2.1" points="${s.x.map((x,i)=>[X(x),Y(s.cp[i])].join(",")).join(" ")}"/>`;
 for(const t of taps) lines+=`<circle cx="${X(t.x)}" cy="${Y(t.cp)}" r="2.6" stroke="var(--text)" fill="var(--surface)"><title>${esc(t.side)} surface · x/c ${fmt(t.x,3)} · Cp ${fmt(t.cp,3)}</title></circle>`;
 return `<svg class="plot" viewBox="0 0 760 274" role="img" aria-label="Pressure coefficient across the chord">${lines}<text x="386" y="272">x/c</text></svg><div class="legend"><span><i class="key upper"></i>Upper surface</span><span><i class="key lower"></i>Lower surface</span>${limit===null?"":'<span><i class="key limit"></i>Pressure limit at the shallow depth, with the allowance</span>'}${taps.length?"<span>○ Measured</span>":""}</div>`;
}
let dat="",study=null,idx=0,row=0,running=false,job="",timer,version=0;
const nums=["chord"];
// The sailing conditions, one row each: speed, load on the whole foil, depth and flap angle.
const CASE=[["speed","speed in knots"],["load","load in kN"],["depth","depth in metres"],["flap","flap angle in degrees"]],MOST_CASES=12;
function cases(){return [...$("sailing-rows").rows].map(r=>Object.fromEntries([...r.querySelectorAll("input")].map(i=>[i.dataset.key,+i.value])));}
function showCases(list){
 $("sailing-rows").innerHTML=list.map((c,i)=>`<tr><th scope="row">${i+1}</th>${CASE.map(([k,name])=>`<td class="${k}"><input type="number" step="any" required data-key="${k}" value="${esc(c[k]??"")}" aria-label="Condition ${i+1}, ${name}"></td>`).join("")}<td><button type="button" class="icon-button" data-drop="${i}" aria-label="Remove condition ${i+1}" title="Remove this condition"${list.length>1?"":" disabled"}>×</button></td></tr>`).join("");
 $("add-case").disabled=list.length>=MOST_CASES;
}
const goodCases=list=>Array.isArray(list)&&list.length>0&&list.length<=MOST_CASES&&list.every(c=>c&&CASE.every(([k])=>Number.isFinite(c[k])));
// Slowest to fastest, or lowest to highest: one number when they are the same.
const span=(v,n)=>{const lo=fmt(Math.min(...v),n),hi=fmt(Math.max(...v),n);return lo===hi?lo:lo+" to "+hi;};
for(const s of DATA.library)$("section").add(new Option("Library · P"+s.id,"p"+s.id));
function fields(target,list){
 for(const [id,title,scope] of list){
  $(target).insertAdjacentHTML("beforeend",`<label class="field ${scope||""}" id="field_${id}"><span>${title}</span><input type="number" step="any" id="${id}" required></label>`);nums.push(id);
 }
}
fields("conditions",[["span","Span, m","water"],["loading","Local / mean load","water"],["variation","Speed ±, kn","water"],["heave","Depth ±, m","water"],["speed","Speed, m/s","air"],["anglechange","Angle ±, °","water"],["band","Cp allowance","water"],["cl","Target CL","air"],["dc","CL ±","air"],["minx","Earliest transition, x/c","air"]]);
fields("fluid",[["rho","Density, kg/m³"],["nu","Viscosity, mm²/s"],["air","Ambient pressure, kPa","water"],["vapour","Vapour pressure, kPa","water"],["trip","Transition trip, x/c"]]);
fields("shape",[["sizechange","Thickness ±, %"],["camber","Camber ±, %"],["flap","Flap angle, °","air flaps"],["flaprange","Flap angle ±, °","flaps"],["manufacture","Build error ±, %"],["minth","Least thickness, % chord"],["minrad","Least nose radius, % c"]]);
$("field_loading").title="Lift per metre at this section over the mean along the span. 1.27 in the middle of an elliptic distribution.";
$("field_span").title="The part of the foil that carries the load";
function options(){
 const w=$("kind").value==="Water",s=$("section").value,free=$("kind").value==="Laminar";
 for(const el of $$(".water,.air,.flaps")){
  el.hidden=el.classList.contains("water")&&!w||el.classList.contains("air")&&w||el.classList.contains("flaps")&&s.startsWith("p");
  el.querySelector("input").disabled=el.hidden;
 }
 $("sailing").hidden=$("sailing").disabled=!w;
 $("sailing").classList.toggle("no-flap",s.startsWith("p"));
 $("field_flaprange").firstChild.textContent=w?"All flaps ±, °":"Flap angle ±, °";
 $("code").hidden=s!=="naca";$("upload").hidden=s!=="dat";
 if(s.startsWith("p"))for(const e of [$("flap"),$("flaprange"),...$$('#sailing [data-key="flap"]')])e.value=0;
 $("trip").readOnly=free;if(free)$("trip").value=1;
 $("browse").textContent=dat?"Loaded · change…":"Load file…";
 const v=k=>$(k).value,spread=k=>+v(k)?` ± ${v(k)}`:"";
 $("sum-section").textContent=s==="naca"?"NACA "+v("naca"):s==="dat"?(dat?"Loaded outline":"No outline yet"):$("section").selectedOptions[0]?.textContent||"";
 const list=cases();
 $("sum-range").textContent=w?(list.length>1?list.length+" conditions · ":"")+`${span(list.map(c=>c.speed),1).replace(/\.0(?=\D|$)/g,"")}${spread("variation")} kn`:`${v("speed")} m/s · CL ${v("cl")}${spread("dc")}`;
 $("sum-fluid").textContent=free?"Free transition":"Trip at "+v("trip")+" c";
 const n=["sizechange","camber","flaprange"].reduce((v,k)=>v*(+$(k).value?3:1),1);
 const points=n*(+$("manufacture").value?3:1)*(+$(w?"variation":"dc").value?3:1)*(w?list.length:1);
 const solves=points*($("mode").selectedIndex+2+(w&&+$("anglechange").value>0?2+2*Math.ceil(+$("anglechange").value/.5-1e-9):0)); $("estimate").textContent=`${n} ${n===1?"shape":"shapes"} · ${points} ${points===1?"point":"points"} · ${solves} ${solves===1?"solve":"solves"}. The first run takes longer to start.`;
 $("sum-shapes").textContent=n===1?"This shape only":n+" shapes";
 $("submit").textContent=n>1?"Search designs":"Evaluate section";
}
function load(x){
 for(const k of [...nums,"kind","section","mode","naca"])$(k).value=x[k]??"";
 showCases(x.cases);
 dat=x.dat||"";options();reset();
}
function airReference(){
 if(!DATA.airCheck||$("kind").value==="Water")return "";
 const ref=DATA.airCheck;
 return `<article><h2>Measured reference · NACA 0012</h2>
 <p>Ladson air tests at Mach 0.15 compared with this incompressible solver at matched lift. Re 6 million, assumed trip at 5% chord. Differences include roughness and test conditions.</p>
 ${table(["Group","Used","Mean |Δ angle|","Mean |Δ drag|","Max |Δ drag|"],ref.stats.map(g=>tr([g.label,g.n+"/"+g.total,fmt(g.meanangle,2)+"°",fmt(g.meandrag,1)+"%",fmt(g.maxdrag,1)+"%"])))}
 <details><summary>Individual wind-tunnel measurements</summary>
 ${table(["Grit","CL","Angle °","Predicted °","Test CD","Predicted CD","Δ drag"],ref.rows.map(v=>tr([v.grit,fmt(v.cl,4),fmt(v.angle,2),fmt(v.alpha,2),fmt(v.cd,5),fmt(v.predicted,5),v.ok?fmt(v.error,1)+"%":esc(v.reason)])))}</details>
 <p>Source · NASA TM 4074 via the NASA Turbulence Modeling Resource. This benchmark does not establish accuracy for other sections or natural transition.</p></article>`;
}
let previewTimer;
function updateOutline(){
 clearTimeout(previewTimer);
 const region=$("outline-preview"),demand=$("demand");
 if(!region)return;
 const x=inputs();
 if(x.section==="dat"&&!x.dat)return;
 region.textContent="Checking the section…";
 previewTimer=setTimeout(async()=>{
  if(!region.isConnected||running)return;
  try{
   const preview=await request("preview",x);
   if(!region.isConnected)return;
   region.innerHTML=foil(preview.profile)+'<p>Thickness '+fmt(preview.tc,2)+'% · Nose radius '+fmt(preview.rad,3)+'% of chord'+(preview.flap?' · Flap '+fmt(preview.flap,1)+'°':'')+'</p>';
   demand.innerHTML=demandTable(x,preview.demand);
  }catch(e){if(region.isConnected){region.textContent=e.message;demand.textContent="";}}
 },300);
}
// What the load, span, speed and depth ask of the section, before any flow is solved.
function demandTable(x,points){
 if(!points.length)return "";
 return `<h2>What each condition asks for</h2><p>${x.loading===1?"The lift per metre is the load over the span, as if spread evenly. In the middle of an elliptic distribution it is 1.27 times as much: enter that as Local / mean load.":`The lift per metre is ${esc(x.loading)} times the load over the span.`} The pressure on the section must not fall below the lowest Cp, taken at the shallow depth${x.band?" with the allowance":""}.</p>
 ${table(["Condition","Speed, kn","Lift, kN/m","CL","Re, million","Lowest Cp"],x.cases.map((c,i)=>{const p=points.filter(q=>q.case===i+1);return tr([i+1,fmt(c.speed,1)+(x.variation?" ± "+esc(x.variation):""),fmt(p[0].lift,2),span(p.map(q=>q.target),3),span(p.map(q=>q.re/1e6),2),span(p.map(q=>q.limit),3)]);}))}`;
}
function reset(){
 study=null;$("downloads").hidden=true;$("progress").textContent="";$("heading").textContent="Section comparison";
 const p=DATA.library.find(s=>"p"+s.id===$("section").value);
 $("result").innerHTML=`<article><h2>${p?esc(DATA.title)+" · point "+p.id:$("section").value==="naca"?"NACA "+esc($("naca").value):dat?"Loaded outline":"Load a file or use the Airfoil Lab section"}</h2>
 <p>${p?"Reference outline with its flap already built in. JXfoil's lift for these outlines depends on its panels, so this search will rarely shortlist one. Check them with the low-speed CFD solver. ":""}Set the load and the operating range on the left. Open Shapes to try to vary the design.</p>
 <div id="outline-preview" role="status">${p?foil(p.profile):""}</div><div id="demand"></div></article>
 <div class="side"><article><h2>Which section works?</h2><p>Each candidate must meet every sampled condition. The shortlist holds the designs within 2% of the lowest worst-case drag per metre.</p></article><article><h2>How sure is it?</h2><p>JXfoil at zero Mach number solves every case. Two or three starts repeat the calculation from different angles. A repeatable result can still miss a pressure limit, and it says nothing about physical accuracy.</p></article></div>${airReference()}`;
 updateOutline();
}
function inputs(){
 const x={...DATA.preset,cases:cases(),librarySHA:$("section").value.startsWith("p")?DATA.librarySHA:"",dat:$("section").value==="dat"?dat:""};
 for(const k of nums) x[k]=+$(k).value;
 for(const k of ["kind","section","mode","naca"])x[k]=$(k).value;
 return x;
}
function busy(on){$("fields").disabled=$("mode").disabled=on;$("submit").hidden=on;$("stop").hidden=!on;}
function toTop(){for(const node of $$(".work,.page"))node.scrollTop=0;}
const edited=()=>{if(!running){options();reset();dirty();}};
$("settings").oninput=edited;
$("add-case").onclick=()=>{if(running)return;const list=cases();showCases([...list,list.at(-1)]);edited();$("sailing-rows").lastElementChild.querySelector("input").focus();};
$("sailing-rows").onclick=e=>{const i=e.target.dataset.drop;if(i===undefined||running)return;showCases(cases().filter((_,k)=>k!==+i));edited();$("add-case").focus();};
$("kind").onchange=()=>{
 const kind=$("kind").value;
 const {rho,nu,trip,minx,cl}=DATA.preset;
 const flow=kind==="Water"?{rho,nu,trip,minx,cl}:{rho:1.225,nu:15,speed:30,trip:kind==="Air"?.05:1,minx:kind==="Air"?0:.1,cl:.45};
 load({...inputs(),kind,...flow});dirty();
 $("progress").textContent="Profile and design ranges kept. Check the new fluid properties, operating range and transition settings.";
};
$("browse").onclick=()=>$("dat").click();$("open").onclick=()=>$("json").click();
$("dat").onchange=async e=>{const f=e.target.files[0];if(!f)return;if(f.size>240000){$("progress").textContent="Geometry limit is 240 kB";return;}dat=await f.text();options();reset();dirty();e.target.value="";};
$("json").onchange=async e=>{
 try{
  const f=e.target.files[0]; if(!f)return;
  if(f.size>80000000)throw Error("Design files must be smaller than 80 MB.");
  const d=JSON.parse(await f.text());
  if(d.schema!==1||!d.settings||typeof d.settings.dat!=="string")throw Error("Select a design JSON file.");
  if(running)throw Error("Finish the current calculation before opening a file.");
  const x=completed(d.settings);
  if(String(x.section).startsWith("p")){
    if(d.library!==undefined&&d.library!==DATA.librarySHA)throw Error("This study used a different section library.");
    x.librarySHA=x.librarySHA??d.library;
  }
  if(!compatible(x))throw Error("Settings or section library unavailable. Current brief kept.");
  load(x);dirty();$("progress").textContent="Settings restored. Run to regenerate the results."+earlier(d.settings);
 }catch(err){$("progress").textContent=err.message;}e.target.value="";
};
$("settings").onsubmit=async e=>{
 e.preventDefault();if(running)return;
 if(active()){$("progress").textContent="Wait for the active solver run to finish.";return;}
 reset();clearTimeout(previewTimer);if($("outline-preview"))$("outline-preview").textContent="Solving the operating points…";
 const x=inputs();running=true;window.dispatchEvent(new Event("design-run-updated"));job=crypto.randomUUID();const launched=job;busy(true);
 $("progress").textContent="Solving… The first use may take a few minutes.";toTop();
 let polling=false;const started=Date.now();timer=setInterval(async()=>{const id=job;if(polling){$("progress").textContent="Solving · "+Math.floor((Date.now()-started)/1000)+" s";return;} polling=true;try{const p=await request("progress",{id});if(id===job&&p.running)$("progress").textContent="Working · "+p.done+" geometry and operating checks started";}catch{}finally{polling=false;}},3500);
 try{
  const data=await request("solve",{...x,id:job});if(launched!==job)return;study=data;idx=0;row=0;render();if(!$("design").hidden)toTop();
  $("progress").textContent="Complete · review excluded results before choosing.";
 }catch(err){if(launched===job)$("progress").textContent=err.message;}finally{
  running=false;if(!study)updateOutline();window.dispatchEvent(new Event("design-run-updated"));job="";clearInterval(timer);busy(false);
 }
};
$("stop").onclick=async()=>{try{await request("cancel",{id:job});$("progress").textContent="Stopping after the current solve…";}catch(e){$("progress").textContent=e.message;}};
// How far the angle can move each way before the pressure margin falls to the allowance.
const signed=(v,n=2)=>(v>0?"+":"")+fmt(v,n)+"°";
// The nominal outline as it is set in the selected condition.
const outline=(c,r)=>c.shapes.find(s=>s.err===0&&s.flap===r?.flap)||c.shapes.find(s=>s.err===0);
function room(r){
 return r.room?.length?r.room.map(e=>(e.least?"≥ ":"")+fmt(e.angle,2)+"°").join(" / "):"—";
}
function angleTable(r){
 if(!r.angles?.length)return "";
 return `<h3>When the angle changes</h3><p>Same speed and depth. The lift changes with the angle.</p>${table(["Change","Angle","CL","Minimum Cp","Location","Margin","Check"],r.angles.map(e=>tr(
  e.solved?[signed(e.change),fmt(e.alpha,2)+"°",fmt(e.cl,4),fmt(e.cp,4),esc(e.side)+" "+pct(e.x),fmt(e.margin,4),tag(e.reason,e.reason==="Clear"?"ok":"hold")+(e.tries.length>1?" second start":"")]
      :[signed(e.change),"—","—","—","—","—",tag(e.reason,"hold")])))}`;
}
function render(){
 const d=study,c=d.candidates[idx],x=d.settings,w=x.kind==="Water",r=c.rows[row],g=outline(c,r);
 const many=w&&x.cases.length>1,flapped=w&&c.rows.some(v=>v.flap!==0);
 $("heading").textContent=d.name;$("downloads").hidden=false;
 const pick=d.candidates.filter(s=>s.group==="Shortlist").length;
 const summary=w?`${many?x.cases.length+" conditions":x.cases[0].speed+" kn · "+x.cases[0].load+" kN · depth "+x.cases[0].depth+" m"} · speed ± ${x.variation} kn · depth ± ${x.heave} m · angle ± ${x.anglechange}° · allowance ${x.band} · span ${x.span} m · local / mean load ${x.loading}`:`${x.speed} m/s · CL ${x.cl} ± ${x.dc} · transition ≥ ${x.minx}`;
 $("result").innerHTML=`<p>${esc(summary)} · ${x.chord} mm · trip ${x.trip} · ${esc(x.mode)}</p><p>Density ${x.rho} kg/m³ · Viscosity ${x.nu} mm²/s ${w?`· Ambient ${x.air} kPa · Vapour ${x.vapour} kPa`:""} · Minimum thickness ${x.minth}% and nose radius ${x.minrad}% of chord</p>
 <div class="banner ${pick?"":"warn"}"><b>${pick?pick+" shortlisted of "+d.candidates.length:"No candidate clears this study"}</b> · Worst case per metre across all samples. Treat differences up to 2% from the best eligible result as a tie.</div>
 <article><h2>Design choices</h2><p>Thickness and camber are factors relative to the source. The first row uses the requested baseline.</p>
 ${table(["Design","Thickness","Camber",w?"All flaps":"Flap","Worst drag, N/m",...(many?["Average drag, N/m"]:[]),w?"Min. margin":"Starts","Decision"],d.candidates.map((q,i)=>tr([button("choice",i,i?"#"+(i+1):"Baseline"),fmt(q.thick,1)+"%",fmt(q.camber,1)+"%",w?signed(q.flap,1):fmt(q.flap,1)+"°",fmt(q.worst,2),...(many?[fmt(q.average,2)]:[]),w?fmt(q.clearance,4):q.rows.reduce((a,b)=>a+b.attempts.length,0),tag(q.group,q.eligible?"ok":"hold")],i===idx)))}
 <p>${tag(c.quality,c.quality==="Indicative"?"":"hold")} &nbsp; ${esc(c.reason)}</p>
 <div class="bar"><h3>${idx?"Design "+(idx+1):"Baseline"} · nominal${many?" · condition "+(r?.case??1):""}${g?.flap?" · flap "+fmt(g.flap,1)+"°":""}</h3><div class="actions">${g?button("export","dat","Save DAT")+button("export","step","Save STEP")+(g.smooth?button("export","nurbs.json",x.section.startsWith("p")?"Save fitted curve":"Save curve"):""):""}</div></div>
 ${foil(g?.profile)}
 ${g?`<div class="actions">${button("apply","shape","Use in Airfoil Lab")}${r?.ok&&r.err===0?button("apply","flow","Copy shape + Reynolds + angle")+button("apply","match","Recheck in JXfoil"):""}</div><p>Transfers the nominal outline as unit-chord coordinates. Copying a point replaces the angle sweep. Recheck selects JXfoil with Mach zero, Ncrit 9 and both trips. Other transfers keep the existing solver. Check flow settings before running.</p>`:""}
 <p>Thickness ${fmt(g?.tc,2)}% · Nose radius ${fmt(g?.rad,3)}% chord · Build error ±${x.manufacture}% of thickness. ${g?.smooth?(x.section.startsWith("p")?"STEP exports the original curve. The fitted curve is an approximation for editing. Analyse it again before use.":"STEP exports the smooth curve. Save curve exports its editable definition."):"STEP exports a segmented wire outline."}</p></article>
 ${c.rows.length?`<article><h2>Operating points</h2><p>Drag and margin use the least favourable successful start. Other numbers and curves show the first accepted solution.${w&&x.anglechange?` The margin is the lowest from ${x.anglechange}° below to ${x.anglechange}° above the angle that gives the lift. Room is how far the angle can move, below and above, before the margin falls to the allowance. The sign ≥ means that no limit was met that far.`:""}</p>
 ${table([w?(many?"Condition · kn":"kn"):"CL target",...(flapped?["Flap"]:[]),"Build","Angle","CL","Drag, N/m",...(w?["Margin","Room, below / above"]:["Transition, upper / lower"]),"Check"],c.rows.map((v,i)=>tr([button("row",i,(many?v.case+" · ":"")+fmt(w?v.kn:v.target,2)),...(flapped?[fmt(v.flap,1)+"°"]:[]),fmt(v.err,1)+"%",fmt(v.alpha,2),fmt(v.cl,4),fmt(v.drag,2),...(w?[fmt(v.margin,4),room(v)]:[fmt(v.top,2)+" / "+fmt(v.bottom,2)]),tag(v.reason,v.eligible?"ok":"hold")],i===row)))}</article>`:""}
 ${r?`<article><div class="bar"><h2>Selected condition</h2>${tag(r.evidence||r.quality)}</div>
 ${r.ok?`<div class="tiles">${tile("Drag CD",fmt(r.cd,5))}${tile("Moment Cm",fmt(r.cm,4))}${tile("Minimum Cp",fmt(r.cp,4))}${tile("Location",r.side+" "+pct(r.x))}</div>
 ${pressure(r,w?x.band-r.shallow:null)}<p>${w?`Condition ${r.case} · ${fmt(r.kn,2)} kn · load ${fmt(r.load,2)} kN · lift ${fmt(r.lift,2)} kN/m · depth ${fmt(r.depth,2)} m · flap ${fmt(r.flap,1)}° · `:""}Re ${fmt(r.re/1e6,3)} million · Transition x/c ${fmt(r.top,3)} upper and ${fmt(r.bottom,3)} lower. ${w?"Worst-start margin at nominal depth "+fmt(r.nominal,4)+" and shallow "+fmt(r.steadymargin,4)+", at the angle that gives the lift.":""} ${(r.panel==null?"No solution with finer panels at one of the angles":"With finer panels the lift changes by up to "+fmt(100*Math.abs(r.panel),1)+"%")+(r.panelmargin==null?".":" and the lowest margin is "+fmt(r.panelmargin,4)+".")}</p>${angleTable(r)}`:esc(r.reason)}
 <details><summary>Convergence record · ${r.attempts.length} ${r.attempts.length===1?"attempt":"attempts"}</summary><pre>${esc(JSON.stringify({attempts:r.attempts,stability:r.tests,...(r.angles?.length?{angles:r.angles.map(e=>({change:e.change,tries:e.tries}))}:{})},null,2))}</pre></details>
 </article>`:""}<p>${esc(d.method)}. Indicative results support comparisons only. Verify checks starting angles. ${w?"Pressure clearance does not establish cavitation-free operation.":"Transition locations are estimates."}</p>${airReference()}`;
}
$("result").onclick=async e=>{
 const b=e.target.dataset;
 if(b.choice!==undefined){idx=+b.choice;row=0;render();}
 if(b.row!==undefined){row=+b.row;render();}
 if(b.apply){
   const c=study.candidates[idx];e.target.disabled=true;
   try{await sendToLab(outline(c,c.rows[row]),b.apply==="shape"?null:c.rows[row],b.apply==="match");}
   catch(err){$("progress").textContent=err.message;}
   finally{e.target.disabled=false;}
 }
 if(b.export){
  const n=idx,cond=study.candidates[n].rows[row]?.case??1;
  try{const a=await request("export",{...study.settings,index:n+1,case:cond,format:b.export});save("section-"+(n+1)+(study.settings.kind==="Water"&&study.settings.cases.length>1?"-condition-"+cond:"")+"."+b.export,a.file,"text/plain");}
  catch(err){$("progress").textContent=err.message;}
 }
};
$("print").onclick=()=>window.print();
$("save").onclick=()=>save("airfoil-study.json",JSON.stringify(study));
// Lowest margin on one side of the required angle; empty when an angle has none and no known margin fails.
function sideMargin(r,side){
 const m=(r.angles||[]).filter(e=>e.change*side>0).map(e=>e.margin),known=m.filter(Number.isFinite),low=Math.min(...known);
 return known.length&&(known.length===m.length||low<=study.settings.band)?low:"";
}
$("csv").onclick=()=>{
 const rows=[["design","thickness_factor_pct","camber_factor_pct","flap_change_deg","decision","quality","reason","condition","speed_kn","load_kN","lift_kN_m","depth_m","flap_deg","build_pct","m_s","Re","target_CL","alpha_deg","CL","CD","Cm","drag_worst_N_m","min_Cp","margin_shallow_worst","margin_at_lift","angle_change_deg","margin_angle_minus","margin_angle_plus","limit_minus_deg","limit_plus_deg","panel_lift_change_pct","panel_min_margin","xtr_top","xtr_bottom","attempts","recovered","geometry"]];
 study.candidates.forEach((c,i)=>{for(const r of c.rows.length?c.rows:[{}])rows.push([i+1,c.thick,c.camber,c.flap,c.group,r.quality||c.quality,(r.reason||c.reason||"").replaceAll("°"," deg"),r.case,r.kn,r.load,r.lift,r.depth,r.flap,r.err,r.v,r.re,r.target,r.alpha,r.cl,r.cd,r.cm,r.drag,r.cp,r.margin,r.steadymargin,r.angles?.length?study.settings.anglechange:"",sideMargin(r,-1),sideMargin(r,1),...[0,1].map(i=>r.room&&!r.room[i].least?r.room[i].angle:""),r.panel==null?"":100*r.panel,r.panelmargin,r.top,r.bottom,r.attempts?.length,r.recovered,r.id]);});
 save("airfoil-results.csv",rows.map(a=>a.map(v=>'"'+String(v??"").replaceAll('"','""')+'"').join(",")).join("\r\n"),"text/csv");
};
function operatingRange(i=0){
 const a=DATA.points,p=a[i],f=p.fixed,m=p.matched;
 $("ac").innerHTML=`<div class="bar"><h1>${esc(DATA.title)}</h1><div class="actions">${button("download","ac","Study data")}</div></div>
 <div class="banner warn">Physical validation pending. The pressure screen uses a ±0.01 allowance and ±1% lift requirement. These thresholds are engineering choices. The two-phase checks remain unresolved.</div>
 <article><h2>Where does the pressure difference come from?</h2>
 <p>Compare the original flow calculation (W) with JXfoil at the same angle and again at the requested lift. A more negative pressure margin is less favourable.</p>
 ${table(["Point","Target CL","W margin","Same angle","At lift","Angle held Δ","Lift trim Δ","Pitch options"],a.map((v,j)=>tr([button("point",j,"P"+v.id),fmt(v.target,2),fmt(v.archive,4),fmt(v.fixed.margin,4),fmt(v.matched.margin,4),fmt(v.model,4),fmt(v.trim,4),v.samples.filter(t=>t.eligible).length+" / 5"],i===j)))}
 <p>Angle held Δ is the difference from W at unchanged angle. Lift trim Δ is the additional change when matching lift. Both faces are considered. Surface labels may differ near the nose.</p></article>
 <div class="side"><article><div class="bar"><h2>P${p.id} · matched lift</h2>${tag(m.reason,m.eligible?"":"hold")}</div>
 ${foil(DATA.library[i].profile)}${pressure(m,.01-p.sigma)}
 <p>${p.samePressureDecision?"Pressure classification agrees.":"Pressure classification differs or is incomplete."} JXfoil, trip 0.01 · Re ${fmt(p.re/1e6,1)} million · flap ${fmt(p.flap,2)}°. Same-angle lift error ${fmt(f.loadError,4)}. Difference from W at matched lift ${fmt(p.delta,4)}.</p></article>
 <article><h2>Pitch sensitivity · P${p.id}</h2><p>Original operating-range calculations. Each row is a separate calculation.</p>
 ${table(["Pitch °","CL","Margin","At load","Screen"],p.samples.map(v=>tr([fmt(v.pitch,2),fmt(v.cl,4),fmt(v.margin,4),v.lift?"Yes":"No",tag(v.flag,v.eligible?"ok":"")],!v.pitch)))}
 <p>A pitch qualifies only when both screens pass. The highlighted row is the original angle. No assumption is made between samples.</p>
 ${button("use",i,"Use outline in design brief")}<p>This transfers the shape only. Enter the intended boat loads and speed separately.</p></article></div>`;
}
$("ac").onclick=e=>{
 const b=e.target.dataset;
 if(b.point!==undefined)operatingRange(+b.point);
 if(b.use!==undefined&&!running){load({...DATA.preset,section:"p"+(+b.use+1)});dirty();tab("design");}
 if(b.download)save("operating-range.json",JSON.stringify({library:DATA.librarySHA,points:DATA.points}));
};
function trans(){
 const {pairs,tests}=DATA.aero;
 $("trans").innerHTML=`<div class="bar"><h1>RAE 2822 · design range</h1>${button("download","trans","Evidence data")}</div>
 <p>Archived compressible flow solutions · stock and optimized sections · Re 6.5 million · fully turbulent. Select the operating points required for a comparison.</p>
 <article><div class="bar"><h2>Worst drag at matched lift</h2><div class="actions">${button("pick","all","All 14") + button("pick","lift","Mach 0.734") + button("pick","mach","CL 0.824") +button("pick","none","Clear")}</div></div>
 <div id="compare" class="banner"></div>
 ${table(["Use","Mach","Target CL","Stock CD","Optimized CD","Drag change","History"],pairs.map((p,i)=>tr([`<input type="checkbox" class="selectcase" aria-label="Mach ${p.mach} lift ${p.cl}" value="${p.key}" checked>`,fmt(p.mach),fmt(p.cl),fmt(p.stock.cd,5),fmt(p.opt.cd,5),p.eligible?fmt(-p.benefit,1)+"%":"—",tag(p.eligible?"Stable loads":"Unresolved",p.eligible?"":"hold")])))}
 <p>Negative change favours the optimized section. Every selected pair must qualify. The last 40 recorded samples support lift and drag checks only. Pressure, moment and angle stability were unavailable.</p></article>
 <h2>Wind-tunnel pressure comparisons</h2><p>Separate baseline cases at 3% trip. Errors are computed at covered taps on the corresponding surface. No extrapolation.</p>
 <div class="side">${tests.map(v=>`<article><h2>Case ${v.case} · Mach ${v.mach}</h2><p>Re ${fmt(v.re/1e6,1)} million · ${v.alpha}° · ${esc(v.test.reason)}</p>
 ${pressure(v.curves,null,v.records)}<div class="tiles small">${tile("Taps used",v.covered+"/"+v.records.length)}${tile("Mean |ΔCp|",fmt(v.mae,4))}${tile("Peak |ΔCp|",fmt(v.peak,4))}</div></article>`).join("")}</div>
 <p>Cook, McDonald and Firmin · AGARD AR 138, Appendix A6. The baseline comparisons do not validate the optimized shape.</p>`;
}
async function compare(){
 const n=++version,keys=$$(".selectcase:checked").map(e=>e.value);
 $("compare").textContent=keys.length?"Checking selection…":"Choose at least one pair.";
 if(!keys.length)return;
 try{
  const c=await request("transonic",{keys});if(n!==version)return;
  $("compare").className="banner"+(c.ok?"":" warn");
  $("compare").textContent=keys.length+" pairs · "+c.verdict+(c.ok?" · Stock "+fmt(c.stock,5)+" / optimized "+fmt(c.opt,5):"");
 }catch(e){if(n===version)$("compare").textContent=e.message;}
}
$("trans").onchange=compare;
$("trans").onclick=e=>{
 const b=e.target.dataset;
 if(b.download)save("transonic.json",JSON.stringify(DATA.aero));
 if(b.pick){$$(".selectcase").forEach((el,i)=>{const p=DATA.aero.pairs[i];el.checked=b.pick==="all"||b.pick==="lift"&&p.mach===.734||b.pick==="mach"&&p.cl===.824;});compare();}
};
function evidenceView(){
 const e=DATA.evidence,box=$("evidence");
 box.innerHTML=`<div class="bar"><h1>Solver evidence</h1>
 <div class="actions"><label>Comparison<select id="topic"><option>Low-speed CFD</option><option>Water and cavitation</option><option>Transonic CFD</option><option>JXfoil and XFOIL</option></select></label>
 <button id="export-evidence">Download data</button></div></div><div id="reading"></div>`;
 if(!e){
   box.innerHTML='<article><h2>Solver evidence</h2><p>No verified local measurements loaded. Run a point and open Results for numerical checks and available reference comparisons.</p></article>';
   return;
 }
 $("export-evidence").onclick=()=>save("solver-evidence.json",JSON.stringify(e,null,2));
 const num=(v,n=2)=>Number.isFinite(v)?(v>0?"+":"")+fmt(v,n):"—";
 const delta=v=>Number.isFinite(v)?num(v,1)+"%":"—";
 const note=t=>`<div class="banner">${esc(t)}</div>`;
 const flags=r=>r.flags.length?esc(r.flags.join(" · ")):tag("Within checks","ok");
 const summary=(name,text)=>`<h3>${esc(name)}</h3><p>${esc(text)}</p>`;
 const details=(title,body)=>`<details><summary>${esc(title)}</summary>${body}</details>`;
 const method=r=>r.arm==="half"?"SST · standard":r.arm==="sa"?"SA · standard":"SST · shear 0.15";
 function plot(p,side,zoom){
   const rows=p.rows.filter(t=>t.side===side&&t.x<=zoom).sort((a,b)=>a.x-b.x);
   const v=rows.flatMap(t=>[t.measured,t.predicted]).filter(Number.isFinite);
   if(!v.length)return "<p>No measurements in this interval.</p>";
   const lo=Math.min(...v),hi=Math.max(...v),pad=Math.max(.04,(hi-lo)*.085),bottom=hi+pad,top=lo-pad;
   const X=x=>65+x/zoom*615,Y=y=>25+208*(y-top)/(bottom-top);
   let path="",pen=false;
   for(const t of rows){
     if(!Number.isFinite(t.predicted)){pen=false;continue;}
     path+=(pen?"L":"M")+X(t.x)+","+Y(t.predicted);pen=true;
   }
   const cp=ticks(top,bottom),along=ticks(0,zoom,5);
   const s=p.shock,shock=side==="upper"&&zoom===1&&s?.measured?.status==="resolved"?
     `<rect x="${X(s.measured.left)}" y="25" width="${X(s.measured.right)-X(s.measured.left)}" height="208" fill="var(--warn)" opacity=".23"/>`:"";
   return `<svg class="plot" viewBox="0 0 706 282" role="img" aria-label="Measured and calculated pressure at ${esc(side)} surface taps. Suction increases upward.">
   ${cp.values.map(t=>`<line x1="65" y1="${at(Y(t))}" x2="680" y2="${at(Y(t))}" stroke="var(--line)"/>
   <text x="56" text-anchor="end" y="${at(Y(t)+4)}">${fmt(t,cp.digits)}</text>`).join("")}
   ${along.values.map(t=>`<text x="${at(X(t))}" text-anchor="middle" y="252">${fmt(t,along.digits)}</text>`).join("")}
   <text x="54" y="14" text-anchor="end">Cp</text><text x="373" y="275" text-anchor="middle">Position along chord · x/c</text>
   ${shock}<path d="${path}" stroke="var(--series-1)" stroke-width="2.4" fill="none"/>
   ${rows.map(t=>`<circle cx="${X(t.x)}" cy="${Y(t.measured)}" r="3.5" stroke="var(--series-2)" stroke-width="1.8" fill="var(--surface)"><title>x/c ${fmt(t.x,4)} · Measured ${fmt(t.measured,4)} · Computed ${fmt(t.predicted,4)}</title></circle>`).join("")}</svg>
   <div class="legend"><span><i class="key tap"></i>Measured</span><span><i class="key upper"></i>Computed at the taps</span>${shock?'<span><i class="key band"></i>Where the measured shock lies</span>':""}</div>`;
 }
 function curves(items){
   const choices=items.filter(t=>t.p);
   if(!choices.length)return;
   $("curvebox").innerHTML=`<div class="bar"><h3>Surface pressure</h3><div class="actions">
     <select id="curve" aria-label="Pressure record">${choices.map((t,i)=>`<option value="${i}">${esc(t.label)}</option>`).join("")}</select>
     <select aria-label="Surface" id="face"><option value="upper">Upper</option><option value="lower">Lower</option></select>
     <select aria-label="Position range" id="zoom"><option value="1">Full chord</option><option value="0.1">First 10%</option></select></div></div><div id="plotted"></div>`;
   function draw(){
     const item=choices[+$("curve").value],p=item.p,s=p.shock,f=$("face"),a=p.all;
     f.hidden=!p.rows.some(t=>t.side==="lower");if(f.hidden)f.value="upper";
     $("plotted").innerHTML=`<div class="e-grid"><div>${plot(p,f.value,+$("zoom").value)}</div><aside>
       <h3>All measured faces, full chord</h3><div class="tiles small">
       ${tile("Taps covered",a.count+" / "+a.total)}${tile("Mean |ΔCp|",fmt(a.mae,4))}${tile("Maximum |ΔCp|",fmt(a.worst,4))}${tile("Mean bias",num(a.bias,4))}
       ${tile("First 10% · mean |ΔCp|",fmt(p.nose.mae,4))}${tile("Upper peak ΔCp",num(p.peak?.error,4))}
       ${s?tile("Shock x/c",s.computed.status==="resolved"?fmt(s.computed.x,4):s.computed.status)+tile("Measured x/c",s.measured.status==="resolved"?fmt(s.measured.x,4):s.measured.status):""}</div>
       <p>Upper minimum at common taps · computed ${fmt(p.peak?.computed)} at ${fmt(p.peak?.x,4)} c, measured ${fmt(p.peak?.measured)} at ${fmt(p.peak?.measured_x,4)} c.</p>
       <p>${esc(item.note)}</p></aside></div>`+
       details("All taps and signed differences",table(["Face","x/c","Measured Cp","Calculated Cp","ΔCp"],p.rows.map(t=>tr([esc(t.side),fmt(t.x,5),fmt(t.measured,5),fmt(t.predicted,5),Number.isFinite(t.predicted)?num(t.predicted-t.measured,5):"—"]))));
   }
   $("face").onchange=$("zoom").onchange=$("curve").onchange=draw;draw();
 }
 const A=e.archive;
 function low(){
   const fresh=e.fresh,saved=e.saved;
   $("reading").innerHTML=note("NACA 0012 · Compare forces at 6 million Reynolds number and pressure at 2.88 million separately. The sharp trailing edge, transition and tunnel Mach number limit the comparison.")+
     `<article><div class="bar"><h3>Lift and drag · earlier fine mesh</h3><label class="inline-field"><span>Surface trip</span><select id="grit"><option>80 grit · primary</option><option>120 grit</option><option>180 grit</option></select></label></div>
     <div id="forces"></div><p><button id="sharpdat">Download sharp NACA 0012</button> Import this DAT file for a like-for-like sharp section. A standard four-digit section has a different trailing edge.</p><p>Ladson, NASA TM 4074 · tripped at Mach 0.15. PBCav ran incompressible and fully turbulent. Differences are calculated minus measured. Matched lift uses the rising branch only. Review |ΔCL| above 0.05 or drag errors over 10%.</p></article>
     <article>${summary("Matched pressure check · 10°","Gregory & O’Reilly · approximate digitization, upper surface only. No drag in this record.")}<p>${fresh.qualified?tag("Steady","ok"):tag("Diagnostic only","hold")} ${flags(fresh)}</p>${saved?`<p>Separate saved-field run · ${saved.qualified?tag("Steady","ok"):tag("Diagnostic only","hold")} ${flags(saved)}. Both runs share the original step budget.</p>`:""}<div id="curvebox"></div></article>
     <article>${summary("Coverage and exclusions","Angles between records remain untested. Earlier runs use a previous solver revision. Mesh failures and unfinished points contribute no accuracy credit.")}
     ${table(["Angle","Recorded result","Lift","Drag","Use"],[...A.y,...A.b].map(r=>tr([fmt(r.a,0)+"°",esc(r.status||"Incomplete"),fmt(r.cl,4),fmt(r.cd,5),r.qualified?flags(r):esc(r.flags.join(" · "))])))}
     <p>Gregory pressure at 15° has no calculation at the same angle. The 0° run used an earlier mesh and different Reynolds number.</p></article>`;
   function force(){
     const i=$("grit").selectedIndex,t=A.stats[i];
     $("forces").innerHTML=`<div class="tiles">${tile("Eligible",t.eligible+" / "+t.total)}${tile("Mean |ΔCL|",fmt(t.lift.mae,4))}${tile("Mean |drag error|",fmt(t.drag.mae,1)+"%")}${tile("Matched lift · mean |error|",fmt(t.matched.mae,1)+"%")}</div>`+
      table(["Angle","CL","Tunnel CL","ΔCL","CD","Tunnel CD","Δ drag","Δ drag at equal lift","Use"],A.b.map(r=>{
        const m=r.forces[i];
        return tr([r.a+"°",fmt(r.cl,4),fmt(m.lift,4),num(m.err,4),fmt(r.cd,5),fmt(m.drag,5),delta(m.pct),delta(m.matched),!r.qualified?tag("Excluded","hold"):![m.err,m.pct,m.matched].every(Number.isFinite)?tag("Incomplete","hold"):Math.abs(m.err)>.05||Math.abs(m.pct)>10||Math.abs(m.matched)>10?tag("Review","hold"):tag("Within checks","ok")]);
      }));
   }
   $("grit").onchange=force;force();
   $("sharpdat").onclick=()=>save("naca0012-sharp.dat",e.sharp,"text/plain");
   curves([fresh,saved,...A.b,...A.y].filter(Boolean).map(r=>({label:r.a+"° · "+(r===saved?"Saved field":r.label),p:r.pressure,note:(r===fresh||r===saved?"Matched Reynolds number. ":"Different Reynolds number. ")+(r.qualified?"":"Diagnostic only. ")+r.flags.join(" · ")})));
 }
 function water(){
   const w=A.water;
   $("reading").innerHTML=note("Caltech NACA 66(MOD) · 9% thick, 4°, Reynolds number 2.05 million. Historical channel simulations. Use for diagnosing model limits. Neither run establishes a reliable design range for cavitation.")+
    `<article>${summary("Measured loads and cavity length","Averages from passes 9 through 12, 40 frames per run. Cavity length is based on the pressure recovery. Measurements bound its location between taps.")}
    ${table(["Test","σ","CL","Tunnel CL","CD","Tunnel CD","Length / c","Measured interval","Vapor spread"],w.map(r=>tr([r.run,fmt(r.sigma),fmt(r.cl,4),fmt(r.meascl),fmt(r.cd,5),fmt(r.meascd,4),fmt(r.length_c),r.bands.closure.map(x=>fmt(x,2)).join(" – "),pct(r.spread)])))}
    ${w.map(r=>`<p><b>Run ${r.run}</b> · ${flags(r)}</p>`).join("")}
    ${details("Window stability, conservation and original findings",table(["Test","Pass means · vapor volume","ΔCL","ΔCD","Relative mass error","Closure error","Retries"],w.map(r=>tr([r.run,r.passes.map(x=>fmt(x,5)).join(" / "),num(r.shift.cl,4),num(r.shift.cd,5),r.mass.toExponential(2),r.closure.toExponential(2),r.retries])))+"<p>Changes compare the last two passes with the preceding two. Review the range of four vapor volume means above 15% of their mean.</p>"+w.map(r=>`<p>${r.run} · ${esc(r.verdict)}</p>`).join(""))}
    </article><article id="curvebox"></article>
    <article>${summary("Current solver · water startup","Two-block numerical check at equal physical time. The step cap is a fraction of the largest accepted baseline step. Differences are relative to the smallest cap in each group. Peak vapor fraction uses local pressure and both phase masses. Reference composition is a separate model variable. This short interval cannot establish operating loads.")}
    ${table(["Factor","Cap","Steps","Retries","Mean Δt","CL","ΔCL","CD","ΔCD","Peak vapor fraction","Δ peak","Vapor volume","Δ volume","Peak reference composition","Smaller step"],e.refine.map((r,i)=>tr([fmt(r.m,2),r.divisor===1?"None":"1/"+r.divisor,r.steps,r.nr,r.mean_dt.toExponential(3),fmt(r.cl,5),num(r.delta_cl,5),fmt(r.cd,5),num(r.delta_cd,7),e.beta[i].peak.toExponential(5),(e.beta[i].peak-e.beta[i<3?2:5].peak).toExponential(2),e.beta[i].volume.toExponential(5),(e.beta[i].volume-e.beta[i<3?2:5].volume).toExponential(2),r.vapour.toExponential(3),r.divisor===1?"Baseline":r.reduced?"Yes":"Inconclusive"])))}</article>`;
   curves(w.map(r=>({label:"Run "+r.run+" · σ "+r.sigma,p:r.pressure,note:"Mean upper pressure over the historical window. "+r.flags.join(" · ")})));
 }
 function transonic(){
   const all=[...e.gas.rows,...e.sa.rows,...A.gas],rows=all.filter(r=>r.level===1).concat(all.filter(r=>r.level!==1));
   const label=r=>"Case "+r.n+" · "+method(r)+" · "+r.cells.toLocaleString("en-US")+" cells";
   $("reading").innerHTML=note("RAE 2822 · 3% prescribed transition. The numerical method comparison applies only to Case 6. Cases 9 and 10 come from earlier runs at their own corrected conditions.")+
     `<article>${summary("Suction peak and shock location",e.gas.winner==="unresolved"?"Neither flux has a clear advantage on Case 6. The production setting is unchanged.":"Case 6 favors "+method({arm:e.gas.winner})+" on the registered comparison. Check absolute errors before use. The production setting is unchanged.")}
     <p>Separate turbulence comparison · ${e.sa.winner==="unresolved"?"no clear advantage with the standard flux.":esc(method({arm:e.sa.winner}))+" meets the relative improvement test on Case 6. Inspect absolute errors separately."} SA denotes Spalart–Allmaras and SST denotes shear stress transport.</p>
     ${table(["Case","Method","Mach","Angle","Cells","Mean |ΔCp|","Peak ΔCp","Shock x/c","Tunnel x/c","Δx/c","Numerics"],rows.map(r=>{
       const p=r.pressure,s=p.shock;
       return tr([r.n,method(r),fmt(r.mach),fmt(r.a,2)+"°",r.cells,fmt(p.all.mae,4),num(p.peak?.error,4),s.computed.status==="resolved"?fmt(s.computed.x,4):esc(s.computed.status),s.measured.status==="resolved"?fmt(s.measured.x,4):esc(s.measured.status),num(s.error,4),r.qualified?tag("Settled","ok"):tag("Diagnostic","hold")]);
     }))}
     ${rows.filter(r=>r.level===1).map(r=>`<p>${esc(label(r))} · ${flags(r)}</p>`).join("")}
     <p>Review pressure error above 0.05, peak discrepancy above 0.10, or a shock error over 2% chord or half the tap interval, whichever is greater. The shock estimate uses one upward sonic crossing between 30% and 80% chord.</p>
     </article><article id="curvebox"></article>`;
   curves(rows.map(r=>({label:label(r),p:r.pressure,note:(r.qualified?"":"Diagnostic only. ")+r.flags.join(" · ")})));
 }
 function panels(){
   $("reading").innerHTML=note("Use the panel solvers to screen attached-flow designs. Small drag differences need an independent check at the required lift. These results cover one section and a limited set of angles.")+
    `<article>${summary("NACA 0012 · measured forces","Ladson wind tunnel at Mach 0.15, Reynolds number 6 million. Five angles for each of three grit settings. Both solver trips were set at 5% chord, with Ncrit 9.")}
    ${table(["Method","Mach","Usable","Mean |ΔCL|","Largest |ΔCL|","Mean |drag error|","Largest |drag error|"],e.panels.map(r=>tr([esc(r.name),fmt(r.mach,2),r.s.usable+" / "+r.s.total,fmt(r.s.meanCL,4),fmt(r.s.maxCL,4),fmt(r.s.meanCDpct,2)+"%",fmt(r.s.maxCDpct,2)+"%"])))}
    <p>Measured angles by grit · ${e.angles.map(r=>esc(r.grit)+" grit ("+r.values.map(x=>fmt(x,2)+"°").join(", ")+")").join(" · ")}.</p>
    ${details("All measured angles and signed errors",table(["Solver","Mach","Grit","Angle","CL","Tunnel CL","ΔCL","CD","Tunnel CD","Δ drag"],e.panelRows.map(r=>tr([r.method==="JX0"?"JXfoil":"XFOIL",r.method==="XF15"?"0.15":"0.00",r.grit,fmt(r.angle,2)+"°",fmt(r.cl,4),fmt(r.refcl,4),num(r.cl-r.refcl,4),fmt(r.cd,5),fmt(r.refcd,5),delta(100*(r.cd/r.refcd-1))]))))}
    <p>Historical reading after correction of the XFOIL pressure split at the nose. Force errors do not establish peak pressure accuracy or a stall boundary.</p></article>`;
 }
 $("topic").onchange=()=>[low,water,transonic,panels][$("topic").selectedIndex]();
 low();
}
function tab(k){
 if(k==="evidence"&&!$("evidence").children.length)evidenceView();
 for(const el of $$("main>section"))el.hidden=el.id!==k;
 for(const el of $$("nav button"))el.setAttribute("aria-selected",String(el.dataset.tab===k));
 if(k==="trans")compare();toTop();
}
for(const el of $$("nav button"))el.onclick=()=>tab(el.dataset.tab);


function take(){
 if(running)return;
 try{
  load({...inputs(),...currentSection()});dirty();tab("design");
  $("progress").textContent="Lab airfoil loaded. Check the operating range and constraints.";
 }catch(e){tab("design");$("progress").textContent=e.message;}
}
// Earlier studies: without a change of angle before 26 December 2026; with one speed, one depth and the lift per metre
// before 28 December 2026, which is the load on a span of one metre.
function completed(x){
 const {span,loading,speed,cases}=DATA.preset,water=x.kind==="Water";
 const old=x.cases?{}:water?{span:1,loading:1,speed,flap:0,cases:[{speed:x.speed,load:x.lift,depth:x.depth,flap:x.flap}]}:{span,loading,cases};
 return {anglechange:water?0:DATA.preset.anglechange,...x,...old};
}
const earlier=x=>x.kind==="Water"&&x.anglechange===undefined?" This study was saved without a change of angle, so Angle ± is 0.":"";
function compatible(x){
 return nums.every(k=>Number.isFinite(x[k]))&&goodCases(x.cases)&&typeof x.dat==="string"&&typeof x.naca==="string"&&
    ["Air","Water","Laminar"].includes(x.kind)&&["Explore","Design","Verify"].includes(x.mode)&&
    [...$("section").options].some(o=>o.value===x.section)&&(!String(x.section).startsWith("p")||Boolean(DATA.librarySHA&&x.librarySHA===DATA.librarySHA));
}
function restore(config){
 if(running){const old=job;job="";request("cancel",{id:old}).catch(()=>{});}
 const x=completed(config||DATA.preset);
 const valid=compatible(x);
 if(!valid){load(DATA.preset);$("progress").textContent="Saved settings or section library unavailable. Defaults restored.";return false;}
 load(x);if(config&&earlier(config))$("progress").textContent=earlier(config).trim();
 return true;
}
$("take").onclick=take;
if(DATA.points.length){
  $("cases").hidden=false;$("cases").textContent=DATA.title;operatingRange();
  $("example").hidden=false;
  $("example").onclick=()=>{if(!running){load({...DATA.preset,section:"p"+DATA.library.at(-1).id,sizechange:4,manufacture:1});dirty();tab("design");$("optim").open=true;}};
}
if(DATA.aero){$("aero").hidden=false;trans();}
load(DATA.preset);
return {capture:inputs,restore,take,showEvidence:()=>tab("evidence"),showBrief:()=>tab("design"),running:()=>running};
}
})();
