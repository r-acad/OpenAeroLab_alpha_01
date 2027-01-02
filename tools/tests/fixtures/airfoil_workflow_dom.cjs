/* Dependency-free DOM fixture for the actual browser workflow component.
 * This checks control movement and behavior, not rendering or browser layout. */
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict'),path=require('node:path');
const root=process.argv[2];let checks=0;
function ok(value,message){checks++;assert.ok(value,message);}
const all=node=>node.childNodes.flatMap(child=>child.nodeType===1?[child,...all(child)]:[]);
const list=selector=>selector.split(',').map(value=>value.trim());
function matches(node,selector,scope){
  const direct=selector.lastIndexOf('>');
  if(direct>=0){const left=selector.slice(0,direct).trim(),right=selector.slice(direct+1).trim();return matches(node,right,scope)&&!!node.parentElement&&(left===':scope'?node.parentElement===scope:matches(node.parentElement,left,scope));}
  const space=selector.lastIndexOf(' ');
  if(space>=0){const left=selector.slice(0,space).trim(),right=selector.slice(space+1);if(!matches(node,right,scope))return false;for(let p=node.parentElement;p;p=p.parentElement)if(matches(p,left,scope))return true;return false;}
  if(selector===':scope')return node===scope;
  const negations=[...selector.matchAll(/:not\(([^)]+)\)/g)];
  if(negations.some(match=>matches(node,match[1],scope)))return false;
  selector=selector.replace(/:not\([^)]+\)/g,'');
  for(const match of selector.matchAll(/\[([^\]=]+)(?:=(?:"([^"]*)"|'([^']*)'|([^\]]+)))?\]/g)){
    if(!node.hasAttribute(match[1]))return false;
    const value=match[2]??match[3]??match[4];if(value!==undefined&&node.getAttribute(match[1])!==value)return false;
  }
  selector=selector.replace(/\[[^\]]+\]/g,'');
  const tag=selector.match(/^[a-z][\w-]*/i);if(tag&&node.tagName!==tag[0].toUpperCase())return false;
  const id=selector.match(/#([\w-]+)/);if(id&&node.id!==id[1])return false;
  for(const match of selector.matchAll(/\.([\w-]+)/g))if(!node.classList.contains(match[1]))return false;
  return true;
}
class Text{constructor(text){this.nodeType=3;this.textContent=text;this.parentElement=null;}}
class Element{
  constructor(name,attributes={}){this.nodeType=1;this.tagName=name.toUpperCase();this.attrs={...attributes};this.childNodes=[];this.parentElement=null;this.events={};this.style={};
    this.dataset=new Proxy({},{get:(_,key)=>this.attrs['data-'+String(key).replace(/[A-Z]/g,c=>'-'+c.toLowerCase())],set:(_,key,value)=>{this.attrs['data-'+String(key).replace(/[A-Z]/g,c=>'-'+c.toLowerCase())]=String(value);return true;}});
    this.classList={contains:value=>(this.attrs.class||'').split(/\s+/).includes(value),add:(...values)=>values.forEach(value=>this.classList.toggle(value,true)),remove:(...values)=>values.forEach(value=>this.classList.toggle(value,false)),toggle:(value,force)=>{const values=new Set((this.attrs.class||'').split(/\s+/).filter(Boolean)),on=force===undefined?!values.has(value):force;on?values.add(value):values.delete(value);this.attrs.class=[...values].join(' ');return on;}};
  }
  get attributes(){return Object.entries(this.attrs).map(([name,value])=>({name,value}));}
  setAttribute(name,value){this.attrs[name]=String(value);}getAttribute(name){return this.attrs[name]??null;}hasAttribute(name){return name in this.attrs;}removeAttribute(name){delete this.attrs[name];}
  get id(){return this.attrs.id||'';}set id(value){this.attrs.id=value;}
  get className(){return this.attrs.class||'';}set className(value){this.attrs.class=value;}
  get children(){return this.childNodes.filter(child=>child.nodeType===1);}
  get hidden(){return this.hasAttribute('hidden');}set hidden(value){value?this.setAttribute('hidden',''):this.removeAttribute('hidden');}
  get disabled(){return this.hasAttribute('disabled');}set disabled(value){value?this.setAttribute('disabled',''):this.removeAttribute('disabled');}
  get checked(){return this._checked??this.hasAttribute('checked');}set checked(value){this._checked=!!value;}
  get open(){return this.hasAttribute('open');}set open(value){value?this.setAttribute('open',''):this.removeAttribute('open');}
  get options(){return all(this).filter(node=>node.tagName==='OPTION');}
  get type(){return this.attrs.type||(this.tagName==='INPUT'?'text':'');}set type(value){this.attrs.type=String(value);}
  get value(){if(this.tagName==='SELECT'&&this._value!==undefined)return this.options.some(node=>node.value===this._value)?this._value:'';return this._value??(this.tagName==='SELECT'?(this.options.find(node=>node.hasAttribute('selected'))||this.options[0])?.getAttribute('value')||'':this.getAttribute('value')||'');}set value(value){this._value=String(value);if(this.tagName==='SELECT'&&!this.options.some(node=>node.value===this._value))this._value='';}
  get textContent(){return this.childNodes.map(node=>node.textContent).join('');}set textContent(value){this.replaceChildren(new Text(String(value)));}
  get innerHTML(){throw new Error('Fixture must not inspect serialized HTML');}set innerHTML(value){this.replaceChildren();parse(value,this);}
  append(...nodes){for(let node of nodes){if(typeof node==='string')node=new Text(node);if(node.parentElement){const i=node.parentElement.childNodes.indexOf(node);node.parentElement.childNodes.splice(i,1);}this.childNodes.push(node);node.parentElement=this;}}
  appendChild(node){this.append(node);return node;}
  add(node){this.append(node);}remove(){if(!this.parentElement)return;const parent=this.parentElement;parent.childNodes.splice(parent.childNodes.indexOf(this),1);this.parentElement=null;}
  replaceChildren(...nodes){for(const child of this.childNodes)child.parentElement=null;this.childNodes=[];this.append(...nodes);}
  replaceWith(node){const parent=this.parentElement;if(!parent)return;const i=parent.childNodes.indexOf(this);parent.childNodes[i]=node;node.parentElement=parent;this.parentElement=null;}
  querySelectorAll(selector){return all(this).filter(node=>list(selector).some(value=>matches(node,value,this)));}querySelector(selector){return this.querySelectorAll(selector)[0]||null;}
  closest(selector){for(let p=this;p;p=p.parentElement)if(list(selector).some(value=>matches(p,value,this)))return p;return null;}
  addEventListener(event,handler){(this.events[event]??=[]).push(handler);}dispatchEvent(event){for(const handler of this.events[event.type]||[])handler({...event,target:this,preventDefault(){},stopPropagation(){}});return true;}
  focus(){document.activeElement=this;}click(){if(!this.disabled)this.dispatchEvent({type:'click'});}
  close(){this.open=false;}showModal(){this.open=true;}matches(selector){return list(selector).some(value=>matches(this,value,this));}
  get selectedIndex(){return Math.max(0,this.options.findIndex(node=>node.value===this.value));}get selectedOptions(){const node=this.options[this.selectedIndex];return node?[node]:[];}
  get nextElementSibling(){const peers=this.parentElement?.children||[];return peers[peers.indexOf(this)+1]||null;}toggleAttribute(name,force){const on=force===undefined?!this.hasAttribute(name):force;on?this.setAttribute(name,''):this.removeAttribute(name);return on;}
}
function parse(html,container){
  const voids=new Set('area base br col embed hr img input link meta param source track wbr'.split(' ')),stack=[container];
  for(const token of html.replace(/<!--[\s\S]*?-->/g,'').matchAll(/<\/?[A-Za-z][^>]*(?:>|$)|[^<]+/g)){
    const text=token[0];if(!text.startsWith('<')){stack.at(-1).append(new Text(text));continue;}
    const close=text.match(/^<\/([\w:-]+)/);if(close){if(stack.length>1)stack.pop();continue;}
    const tag=text.match(/^<([\w:-]+)/);if(!tag)continue;
    const attrs={};for(const attribute of text.slice(tag[0].length).replace(/\/?\s*>$/,'').matchAll(/([^\s=/>]+)(?:\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s>]+)))?/g))attrs[attribute[1]]=attribute[2]??attribute[3]??attribute[4]??'';
    const node=new Element(tag[1],attrs);stack.at(-1).append(node);if(!voids.has(tag[1].toLowerCase())&&!text.endsWith('/>'))stack.push(node);
  }
}
const document=new Element('document');document.createElement=name=>new Element(name);document.getElementById=id=>all(document).find(node=>node.id===id)||null;
parse(fs.readFileSync(path.join(root,'apps/airfoil_web/static/index.html'),'utf8'),document);document.body=document.querySelector('body');
const before=new Map(all(document).filter(node=>node.id&&['INPUT','SELECT','BUTTON'].includes(node.tagName)).map(node=>[node.id,node]));
const callbacks={},frames=[],state={result:null,preview:null,embeddedAirfoil:null,liveField:null,liveHistory:{},logLineCount:0,activeTab:'geometry',job:null};
const window={AirfoilStudies:{path:null},AirfoilBenchmarks:{current:()=>null},addEventListener:(event,handler)=>(callbacks[event]??=[]).push(handler)};
const el=Object.fromEntries(all(document).filter(node=>node.id).map(node=>[node.id,node]));
const context={window,document,state,el,console,requestAnimationFrame:fn=>frames.push(fn),MutationObserver:class{observe(){}},Event:class{constructor(type){this.type=type;}},fetch:()=>{throw Error('Unexpected network access');},setTimeout(){},clearTimeout(){},
  currentResult:()=>state.result?.results?.[0],currentMesh:()=>state.preview?.mesh,
  selectedBackends:value=>({both:['jxfoil','transonic'],cfd_both:['transonic','cavitation'],xfoil_cfd_both:['xfoil','transonic','cavitation'],xfoil_lowspeed:['xfoil','lowspeed']})[value]||[value],
  isCfdBackend:name=>['transonic','cavitation','lowspeed','lbm'].includes(name),switchTab:name=>{state.activeTab=name;}};
vm.createContext(context);
// The actual app.js functions are loaded by name; drawing, network and solver execution stay stubbed.
const appSource=fs.readFileSync(path.join(root,'apps/airfoil_web/static/scripts/app.js'),'utf8');
function appFunction(name){
  const start=appSource.indexOf('function '+name+'(');assert.ok(start>=0,name+' exists in app.js');
  const lineEnd=appSource.indexOf('\n',start),firstLine=appSource.slice(start,lineEnd).trim();
  const end=firstLine.endsWith('}')?lineEnd:appSource.indexOf('\n}',lineEnd)+2;
  assert.ok(end>start,name+' has a complete function body');return appSource.slice(start,end);
}
// workflow.js asks app.js which low-speed path applies, so that function exists before the workflow script runs.
context.gurneyEnabled=()=>document.getElementById('gurney-enabled').checked;
for(const name of ['lowspeedUsesCh','newtonMethodSelected','defaultViscosity'])vm.runInContext(appFunction(name),context,{filename:'app.js:'+name});
// The buttons that end the Mesh and Run steps press the existing buttons: count those presses.
const pressed={};
for(const id of ['create-mesh','run-button'])document.getElementById(id).addEventListener('click',()=>{pressed[id]=(pressed[id]||0)+1;});
for(const file of ['output_controls.js','workflow_help.js','workflow.js'])vm.runInContext(fs.readFileSync(path.join(root,'apps/airfoil_web/static/scripts',file),'utf8'),context,{filename:file});
const $=id=>document.getElementById(id),workflow=window.AirfoilWorkflow;
function refresh(){workflow.refresh();let n=0;while(frames.length){if(n++>20)throw Error('Refresh loop');frames.shift()();}}
function section(name){return document.querySelector(`details[data-airfoil-panel=${name}]`);}
function view(name){return $('tab-button-'+name);}
const sectionNames=['model','flow','mesh','solver','outputs'];
// One set-up column with every section in view, and one navigation in the header: no numbered steps, no second menu.
ok(!document.querySelector('.top-menu')&&!document.querySelector('.workflow-bar')&&!document.querySelector('[data-workflow-target]')&&!document.querySelector('[data-workflow-next]'),'No second navigation remains');
ok($('backend').closest('.setup-column')&&!$('backend').closest('[data-airfoil-panel]'),'The solver selector stands above the sections and belongs to none of them');
ok(document.querySelectorAll('details[data-airfoil-panel]').map(node=>node.dataset.airfoilPanel).join()===sectionNames.join(),'Sections follow the working order');
ok(sectionNames.every(name=>section(name).querySelector('summary').querySelector('.section-summary')===$('summary-'+name)),'Every section heading carries its one-line summary');
ok(section('model').open&&section('flow').open&&!section('mesh').open&&!section('solver').open&&!section('outputs').open,'Airfoil and Flow start open, the rest closed');
for(const name of sectionNames){
  workflow.select(name);
  ok(workflow.selected===name&&section(name).open&&effectivelyVisible($('backend')),'Selecting '+name+' opens its section; the solver stays in view');
}
ok(sectionNames.every(name=>section(name).open),'Opening one section closes no other');
for(const name of ['mesh','solver','outputs'])section(name).open=false;workflow.select('model');
ok(document.querySelectorAll('button').filter(node=>/^Run analysis$/.test(node.textContent)).length===1&&!$('run-step-button')&&!$('create-mesh-step'),'One Run button and one Create mesh button');
ok(!$('run-button').closest('details')&&$('create-mesh').closest('details')===section('mesh'),'Run is always in view; Create mesh is in Mesh');
refresh();
ok($('summary-flow').textContent.startsWith('Re ')&&$('summary-flow').textContent.includes('α'),'The Flow heading states the Reynolds number and the angle');
// Rarely needed settings: one Advanced group per section, closed until a loaded setup uses one.
const advancedGroups=document.querySelectorAll('.setup-column details.advanced-group');
ok(advancedGroups.length===4&&document.querySelectorAll('.setup-column details').length===advancedGroups.length+sectionNames.length,'The only disclosure widgets of the setup are the sections and their Advanced groups');
ok(advancedGroups.map(node=>node.closest('[data-airfoil-panel]').dataset.airfoilPanel).join()==='flow,mesh,solver,outputs','One Advanced group in each section that has rarely needed settings');
ok(advancedGroups.every(node=>!node.open),'Advanced groups are closed by default');
ok($('display-every').closest('details')===$('advanced-outputs')&&$('output-report').closest('details')===$('advanced-outputs')&&!document.querySelector('.output-makie-options'),'History cadence and reports join the Advanced group of Saved files');
ok($('output-profile').closest('details')===section('outputs')&&$('output-folder').closest('details')===section('outputs'),'Everyday output choices are outside the Advanced group');
// Removed controls and options are absent from the page.
for(const id of ['cfd-resolution','refine-mesh','gurney-refine','open-saved-airfoil','transport','lbm-wall-model','lowspeed-start','lowspeed-mut-base','rans-acceleration','rans-acceleration-line','rans-acceleration-note','tab-button-campaign','tab-campaign','setup-method','cfd-mesh','cfd-te-topology','cfd-n-base','lowspeed-topology','implicit-method-options','implicit-basis','saved-flow-overrides','clear-saved-flow-overrides','research-settings-note'])ok(!$(id),'Removed element is absent: '+id);
const values=id=>$(id).options.map(node=>node.value).join();
ok(values('backend')==='lowspeed,transonic,cavitation,lbm,jxfoil,xfoil,both,cfd_both,xfoil_cfd_both,xfoil_lowspeed'&&$('backend').options.every(node=>!node.disabled),'Solver selector offers the runnable solvers only');
ok(values('rans-method')==='standard,newton','The iteration methods are the standard one and Implicit Newton');
ok(values('lowspeed-resolution')==='auto,fine'&&values('lowspeed-march')==='steady,time'&&$('lowspeed-march').value==='steady','Low-speed: the steady mode is selected, and the time march is the one alternative');
ok(all(document).filter(node=>node.tagName==='OPTION'||node.tagName==='LABEL').every(node=>!/legacy/i.test(node.textContent)),'No control label or option says legacy');
for(const [id,node] of before)ok($(id)===node,'Existing control/listener node retained: '+id);
for(const [id,node] of Object.entries(el))ok(node===$(id),'Registered control or container refers to the live node: '+id);
ok(document.querySelectorAll('[id]').length===new Set(document.querySelectorAll('[id]').map(node=>node.id)).size,'Runtime IDs remain unique');
ok(sectionNames.every(name=>!section(name).hidden),'Every section is there for the low-speed solver');
ok(!view('geometry').hidden&&['results','field','polar','diagnostics','log'].every(name=>view(name).hidden),'Empty case: only the section view is offered');
ok($('sweep-enabled').closest('details')===section('flow'),'Several angles is in view inside Flow');
ok($('lowspeed-tu').closest('[data-airfoil-panel]').dataset.airfoilPanel==='flow','Freestream turbulence grouped with flow');
ok($('lowspeed-resolution').closest('[data-airfoil-panel]').dataset.airfoilPanel==='mesh'&&$('preview-resolution').closest('[data-airfoil-panel]').dataset.airfoilPanel==='mesh','Mesh resolution lives in Mesh only');
ok(!$('lowspeed-resolution').closest('label').hidden&&$('preview-resolution').closest('label').hidden,'Low-speed shows its own resolution, not the compressible one');
ok($('gurney-enabled').closest('[data-airfoil-panel]').dataset.airfoilPanel==='model'&&!$('gurney-group').hidden,'The Gurney flap is part of the Airfoil step for a solver that has it');
ok(['trailing-edge-thickness','streamline-align'].every(id=>$(id).closest('details')===$('advanced-mesh')),'The Advanced group of Mesh holds the trailing-edge thickness and the streamline alignment');
$('create-mesh').click();$('run-button').click();
ok(pressed['create-mesh']===1&&pressed['run-button']===1,'Create mesh and Run answer one press each');
state.preview={geometry:{x:[1,0,1],y:[-.001,0,.001]},mesh:{}};refresh();
el.backend.value='jxfoil';refresh();ok($('gurney-group').hidden,'Panel-only route hides unsupported flap');
ok(section('mesh').hidden&&$('create-mesh').hidden,'A panel method has no Mesh section and no Create mesh');
workflow.select('mesh');ok(workflow.selected==='model','A section the solver does not use cannot be selected');
ok($('lowspeed-tu').closest('label').hidden,'Low-speed physics hidden for panel solver');
ok($('trailing-edge-thickness').closest('label').hidden,'Compressible TE override hidden for panel solver');
ok($('advanced-flow').hidden&&$('advanced-mesh').hidden,'An Advanced group with nothing for the selected solver is not shown');
el.backend.value='transonic';refresh();ok(!section('solver').hidden&&!section('mesh').hidden&&$('gurney-group').hidden,'Compressible solver controls available, unsupported flap hidden');
ok(!$('preview-resolution').closest('label').hidden&&$('lowspeed-resolution').closest('label').hidden,'Compressible shows the one mesh resolution control');
el.backend.value='lowspeed';$('gurney-enabled').checked=true;refresh();
ok([...el.backend.options].find(node=>node.value==='transonic').hidden,'Unsupported solver choice hidden while flap is active');
$('gurney-enabled').checked=false;refresh();
state.result={results:[{backend:'lowspeed',alpha_deg:4,cl:1,fields:{full_artifact:'/api/jobs/example/fields'},diagnostics:{solver_outcome:'INCOMPLETE'}}]};refresh();
ok(!view('results').hidden&&!view('field').hidden,'Available fields/forces shown');
ok($('result-alpha-field').hidden&&$('result-backend-field').hidden,'One angle of one solver needs no selector');
ok($('tab-button-polar').hidden,'One angle does not offer an empty polar');
ok(!$('tab-button-diagnostics').hidden,'Actual solver diagnostics available');
state.result.results.push({backend:'lowspeed',alpha_deg:8,cl:1.5});refresh();ok(!$('tab-button-polar').hidden,'Two angles enable polar');
state.logLineCount=3;refresh();ok(!$('tab-button-log').hidden,'Actual log enables log view');
state.result={results:[{backend:'jxfoil',alpha_deg:4,cl:1,boundary_layer:{upper:[{}]}}]};refresh();
ok(!$('tab-button-field').hidden&&$('tab-button-field').textContent==='Boundary layer','Panel boundary-layer data remain accessible');
state.result={results:[{backend:'jxfoil',alpha_deg:4,cl:1,boundary_layer:{upper:{x:[0,1],ue:[1,1.1]},lower:{x:[],ue:[]}}}]};refresh();
ok(!$('tab-button-field').hidden&&$('tab-button-field').textContent==='Boundary layer','Boundary-layer data sent as columns, the JXfoil service form, open the view');
state.result={results:[{backend:'jxfoil',alpha_deg:4,cl:1,boundary_layer:{upper:{x:[],ue:[]},lower:{x:[],ue:[]}}}]};refresh();
ok($('tab-button-field').hidden,'Empty boundary-layer columns offer no view');
state.result=null;state.liveField={field:{samples:{x:[1],u:[.5]}}};refresh();ok(!$('tab-button-field').hidden,'Live field appears before a final point');
window.AirfoilStudies.path='C:\\studies\\NACA2412.ludwig-study';refresh();
ok($('output-folder').placeholder==='C:\\studies','Saved study folder shown as automatic destination');
ok($('study-result-location').textContent.includes('C:\\studies'),'Study shows result location');
state.job={results_directory:'C:\\studies\\20261112_run'};refresh();ok(!$('current-run-location').hidden&&$('current-run-location').textContent.includes('20261112_run'),'Current actual run folder shown');
window.LudwigOutputControls.setCapabilities({lowspeed:{surface_vtk:true,surface_lbmp:false,volume_vtk:true,numeric_slices:true,slice_png:false,csv_history:true,renders_3d:false,timed_snapshots:true}},['lowspeed']);
ok($('output-surface_lbmp').disabled&&$('output-surface_lbmp').closest('label').hidden,'Unsupported output hidden, not only disabled');
ok($('output-render').closest('label').hidden,'Unsupported 3D render hidden');
ok($('output-camera').closest('.output-two-fields').hidden,'Unused camera hidden');
ok(!$('snapshot-interval-field').hidden,'Supported timed snapshots retained');
state.result=null;state.liveField=null;state.liveHistory={};state.logLineCount=0;state.job=null;
window.LudwigOutputControls.render(null);refresh();
ok(view('results').hidden&&view('log').hidden&&$('output-results').closest('#tab-log')!==null,'Without a run there is no Results view, and the view with the files is not offered');
for(const status of ['failed','partial']){
  const warning='Requested export could not be written';
  state.job={exports:{status,files:[],warnings:[warning]}};
  window.LudwigOutputControls.render(state.job);refresh();
  ok(!view('log').hidden,status+' export status keeps the view with the files open, without solver data');
  ok($('output-results').textContent.includes(warning),status+' export warning remains readable');
  // "partial" covers every remark, also "this solver writes no such file": the remark itself says what is missing.
  ok($('output-results').textContent.includes('The files could not be written.')===(status==='failed'),status+': only a failed export is called failed');
}
state.job={exports:{status:'completed',folder:'C:\\studies\\run\\exports',files:[{name:'field.vtu',url:'/api/jobs/example/files/field.vtu'}]}};
window.LudwigOutputControls.render(state.job);refresh();
ok(!$('output-results').closest('section').hidden&&$('output-results').textContent.includes('field.vtu'),'Actual export files shown');
ok(!document.querySelector('[data-tab-target=campaign]')&&!document.querySelector('.campaign-panel'),'The development dashboard that was never shown is gone');
// One help window: the same button of the header on every page asks for it.
for(const handler of callbacks['workbench-help']||[])handler();
const helpText=$('field-help-dialog').textContent;
ok($('field-help-dialog').open&&$('field-help-dialog').querySelectorAll('ol').length===1,'The help window opens with the working order');
ok(helpText.includes('solver')&&helpText.includes('Run analysis')&&helpText.includes('Implicit Newton')&&helpText.includes('not validated'),'The help covers the solver choice, the run and the Implicit Newton method');
$('field-help-dialog').close();
// Exercise the actual study open/save implementation and request builder.
// Drawing, native file dialogs and solver execution are intentionally stubbed;
// no implementation of numerical setting serialization is duplicated here.
// Visible: no ancestor hides the node, and it does not sit inside a closed <details> (an Advanced group).
function effectivelyVisible(node){for(let p=node;p;p=p.parentElement)if(p.hidden||p.classList?.contains('hidden')||p!==node&&p.tagName==='DETAILS'&&!p.open)return false;return true;}
Object.assign(context,{finite:value=>typeof value==='number'&&Number.isFinite(value),labelBackend:value=>value,
  geometrySourceKey:()=>'',gurneyEnabled:()=>$('gurney-enabled').checked,gurneyFlow:()=>({}),streamlineFlow:()=>({}),streamlineEnabled:()=>$('streamline-align').checked,
  gurneyBackendRefusal:()=>'',streamlineRefusal:()=>'',updateLowspeedSetup(){},updateGurneySetup(){},updateStreamlineSetup(){},
  lowSpeedOverride(){},
  chartMemory:new Map(),spatialMemory:{geometry:null,field:null},resetLog(){},clearError(){},renderSelection(){},renderPolars(){},renderTable(){},
  displayError:error=>{throw error;},scheduleGeometryPreview(){},loadAirfoils:()=>{throw Error('Unexpected catalog fetch');},
  gurneyRules:{}});
Object.assign(state,{fullMeshes:new Map(),meshLoading:new Map(),fullFields:new Map(),fieldLoading:new Map(),fieldErrors:new Map(),pollGeneration:0,previewGeneration:0,cavitationReferenceSelection:0,serviceRevision:29,presetFlow:{}});
window.AirfoilBenchmarks.restore=async()=>{};
for(const name of ['selectedBackends','selectedCavitationReference','selectedSourceId','portableAirfoil','inputNumber','applyReferenceTripControls','finiteTrailingEdge','usesCoupledCh','coupledChForControls','updateSetup','updateLowspeedSetup','lowspeedPredictsTransition','matchLowspeedTransition','restoreLowspeedMethod','matchXfoilTransition','lowspeedChoiceChanged','controlEnabled','controlSettings','withControl','controlRefusal','controlNoseText','updateControlSetup','restoreControlSurface','clearRefusedOutline','emptyOutline','collectCase','previewCase','applySavedRequestToForm'])vm.runInContext(appFunction(name),context,{filename:'app.js:'+name});
vm.runInContext(appSource.split('\n').find(line=>line.startsWith('const controlRules=')).replace('const ','var '),context,{filename:'app.js:controlRules'});
vm.runInContext(appSource.split('\n').find(line=>line.startsWith('const speciesFiniteEdgeRefusal=')).replace('const ','var '),context,{filename:'app.js:speciesFiniteEdgeRefusal'});
vm.runInContext(fs.readFileSync(path.join(root,'apps/airfoil_web/static/scripts/studies.js'),'utf8'),context,{filename:'studies.js'});

(async()=>{
  const studies=window.AirfoilStudies;
  const removedKeys=flow=>Object.keys(flow).filter(key=>['cfd_mesh','cfd_te_topology','cfd_n_base','cfd_irsj','cfd_sfd_enabled','lowspeed_topology','lowspeed_start','lowspeed_turb_mut_base','rans_acceleration'].includes(key)||key.startsWith('cfd_implicit_'));
  let opened,captured;
  const studyService=async(url,options)=>{
    const value=JSON.parse(options.body);
    if(url.endsWith('/open'))return {ok:true,json:async()=>({path:value.path,etag:'open-tag',study:opened,message:'Opened',results_available:false})};
    if(url.endsWith('/save')){captured=value;return {ok:true,json:async()=>({path:value.path,etag:'saved-tag',study:{results:null},message:'Saved'})};}
    throw Error('Unexpected network request '+url);
  };
  context.fetch=studyService;
  state.job=null;state.result=null;state.preview=null;state.liveField=null;state.embeddedAirfoil=null;
  const closed={x:[1,.5,0,.5,1],y:[0,.05,0,-.05,0]},blunt={x:[1,.5,0,.5,1],y:[.002,.05,0,-.05,-.002]};
  // A study with current settings opens, repeats its request and saves it again.
  const current={airfoil:{kind:'naca4',id:'2412'},backends:['transonic'],flow:{mach:.3,reynolds:3e6,alpha_deg:4,cfd_resolution:'fine',cfd_steps:5000,cfd_time_mode:'steady',rans_method:'standard',cfd_gpu:true}};
  opened={request:structuredClone(current),controls:{},geometry:blunt,results:null,view:{}};
  ok(await studies.openPath('C:\\studies\\current.ludwig-study'),'A study with current settings opens');
  ok($('rans-method').value==='standard'&&$('preview-resolution').value==='fine'&&$('cfd-steps').value==='5000','The saved request restores the method, the mesh resolution and the step limit');
  let run=vm.runInContext('collectCase()',context),preview=vm.runInContext('previewCase(true)',context);
  for(const key of ['mach','reynolds','alpha_deg','cfd_resolution','cfd_steps','cfd_time_mode','rans_method','cfd_gpu'])ok(run.flow[key]===current.flow[key],'Run repeats the saved '+key);
  ok(removedKeys(run.flow).length===0&&removedKeys(preview.flow).length===0,'Run and Create mesh send no removed option');
  ok(run.flow.cfd_transition_model==='fully_turbulent'&&run.flow.cfd_viscosity_model==='sutherland','A NACA four-digit section has a finite trailing edge: it runs on C+H, without a topology choice');
  ok(await studies.save()&&captured.request.flow.rans_method==='standard'&&removedKeys(captured.request.flow).length===0,'Saving stores the same current request');
  // A study saved with options that were removed: the page applies what it still has and sends none of the rest.
  // (The server refuses such a study when it is opened; this is the page's behaviour if one reaches it.)
  opened={request:{airfoil:{kind:'naca4',id:'2412'},backends:['transonic'],flow:{mach:.3,reynolds:3e6,alpha_deg:4,cfd_mesh:'aplus_uniform_quality',cfd_te_topology:'aplus',cfd_n_base:6,cfd_resolution:'fine',
      cfd_steps:5000,cfd_time_mode:'steady',rans_method:'jfnk_native',cfd_implicit_basis:60,cfd_implicit_preconditioner:'kinetic_block_adi',cfd_gpu:true}},
    controls:{'cfd-mesh':'aplus_uniform_quality','cfd-te-topology':'aplus','cfd-n-base':'6','implicit-basis':'60','rans-method':'jfnk_native'},geometry:blunt,results:null,view:{}};
  ok(await studies.openPath('C:\\studies\\removed_options.ludwig-study'),'A study saved with removed options does not break the page');
  ok($('rans-method').value==='standard'&&values('rans-method')==='standard,newton','A removed iteration method leaves the selector at its default and adds no option');
  ok(!all(document).some(node=>node.tagName==='OPTION'&&(node.dataset.savedSetting||/^Saved setting/.test(node.textContent))),'No option is created for a saved value that was removed');
  run=vm.runInContext('collectCase()',context);preview=vm.runInContext('previewCase(true)',context);
  ok(removedKeys(run.flow).length===0&&removedKeys(preview.flow).length===0&&run.flow.rans_method==='standard','The rebuilt request carries no removed option');
  ok(run.flow.cfd_resolution==='fine'&&run.flow.cfd_steps===5000,'Settings that still exist are restored');
  ok(await studies.save()&&removedKeys(captured.request.flow).length===0,'Saving the study again stores a current request');
  workflow.select('solver');workflow.revealAdvanced({collapse:true});
  // Low-speed: its solver settings, and an Advanced group that opens for a non-default value.
  $('backend').value='lowspeed';vm.runInContext('updateSetup()',context);
  workflow.select('solver');workflow.revealAdvanced({collapse:true});
  ok(effectivelyVisible($('lowspeed-gpu'))&&!effectivelyVisible($('cfd-steps')),'Switching to low-speed shows its solver controls and hides the compressible ones');
  ok(!$('advanced-solver').hidden&&!$('advanced-solver').open&&!effectivelyVisible($('lowspeed-steady-tol'))&&!$('lowspeed-steady-tol').closest('label').hidden,'Steady limits wait in the closed Advanced group');
  $('lowspeed-steady-tol').value='1e-5';workflow.revealAdvanced();
  ok($('advanced-solver').open&&effectivelyVisible($('lowspeed-steady-tol')),'A non-default value in an Advanced group opens it');
  $('lowspeed-steady-tol').value='1e-6';
  ok(removedKeys(vm.runInContext('collectCase()',context).flow).length===0,'A low-speed request names no topology and no removed option');
  // Compressible: physical time has no steady iteration method.
  $('backend').value='transonic';$('source-kind').value='rae2822';$('cfd-time-mode').value='physical';vm.runInContext('updateSetup()',context);
  ok($('rans-method-line').classList.contains('hidden')&&vm.runInContext('collectCase()',context).flow.rans_method===undefined,'Physical time shows and sends no steady iteration method');
  $('cfd-time-mode').value='steady';$('rans-method').value='standard';vm.runInContext('updateSetup()',context);
  ok(!$('rans-method-line').classList.contains('hidden')&&effectivelyVisible($('cfd-steps')),'Steady compressible mode shows the method and its run settings');
  // Species on a finite trailing edge: the free-fluid domain runs on the C+H pair in physical time. Steady air and air in
  // the tunnel have one C block and are refused before anything is sent, each with its own message.
  $('source-kind').value='naca4';$('naca-code').value='0012';$('backend').value='cavitation';$('cav-fluid').value='air';$('cav-domain').value='free_fluid';$('cav-air-mode').value='steady';$('mach').value='0.2';vm.runInContext('updateSetup()',context);
  assert.throws(()=>vm.runInContext('collectCase()',context),/finite trailing edge \(C\+H mesh\) runs in physical time/);checks++;
  $('cav-air-mode').value='physical';vm.runInContext('updateSetup()',context);
  const finiteAir=vm.runInContext('collectCase()',context);
  ok(finiteAir.flow.cav_fluid==='air'&&finiteAir.flow.cav_domain==='free_fluid'&&finiteAir.flow.cav_air_mode==='physical'&&removedKeys(finiteAir.flow).length===0,'Species air in a free stream on a finite trailing edge is sent in physical time (C+H)');
  $('cav-domain').value='tunnel';vm.runInContext('updateSetup()',context);
  assert.throws(()=>vm.runInContext('collectCase()',context),/Species air in the tunnel runs on one C block/);checks++;
  $('cav-fluid').value='water';$('cav-domain').value='free_fluid';vm.runInContext('updateSetup()',context);
  const finiteWater=vm.runInContext('collectCase()',context);
  ok(finiteWater.flow.cav_fluid==='water'&&finiteWater.flow.cav_domain==='free_fluid'&&finiteWater.flow.sigma>0&&removedKeys(finiteWater.flow).length===0,'Free-fluid water on a finite trailing edge is sent (C+H)');
  $('cav-domain').value='tunnel';vm.runInContext('updateSetup()',context);
  ok(removedKeys(vm.runInContext('collectCase()',context).flow).length===0,'Water in the tunnel keeps a finite trailing edge (C+H) and sends no removed option');
  $('source-kind').value='rae2822';$('cav-fluid').value='air';$('cav-domain').value='free_fluid';$('cav-air-mode').value='steady';vm.runInContext('updateSetup()',context);
  const species=vm.runInContext('collectCase()',context);
  ok(species.flow.cav_fluid==='air'&&removedKeys(species.flow).length===0,'Species air on a sharp-edged section is sent, without a mesh profile');
  // Result rows: the solver's own status decides whether a point is a polar point.
  Object.assign(context,{numberText:value=>Number(value).toPrecision(4),refreshPointOverlays(){},syncRunStatusDetails(){},putChart(){},polyline:()=>null,
    colors:{blue:'#00f',transonic:'#f00',jxfoil:'#0f0',cavitation:'#09f'}});
  for(const name of ['validCfdPolarPoint','lowspeedSteady','isPhysicalPoint'])vm.runInContext(appFunction(name),context,{filename:'app.js:'+name});
  for(const outcome of ['STEADY','INCOMPLETE']){
    context.polarPoint={backend:'lowspeed',status:'completed',cd:.02,diagnostics:{solver_outcome:outcome}};
    ok(vm.runInContext('validCfdPolarPoint(polarPoint)',context)===(outcome==='STEADY'),'Low-speed keeps its strict native '+outcome+' rule');
  }
  const newtonPoint={backend:'transonic',status:'completed',alpha_deg:2,cl:.3,cd:.01,diagnostics:{rans_method:'newton',time_mode:'steady',physical_sanity:true,convergence_guard:{status:'early_stop_eligible'}}};
  context.polarPoint=newtonPoint;
  ok(vm.runInContext('validCfdPolarPoint(polarPoint)',context),'A settled Implicit Newton point is a polar point');
  newtonPoint.status='not_converged';newtonPoint.diagnostics.convergence_guard.status='loads_not_settled';
  ok(!vm.runInContext('validCfdPolarPoint(polarPoint)',context),'An unsettled Implicit Newton point is not a polar point');
  // The bands come from the file that Validation/tools/validation.jl writes, loaded before app.js; here with numbers that the page does not know.
  const page=fs.readFileSync(path.join(root,'apps/airfoil_web/static/index.html'),'utf8');
  ok(page.indexOf('/static/scripts/error_bands.js')>0&&page.indexOf('/static/scripts/error_bands.js')<page.indexOf('/static/scripts/app.js'),'The error bands are loaded before app.js');
  const written=vm.runInNewContext(fs.readFileSync(path.join(root,'apps/airfoil_web/static/scripts/error_bands.js'),'utf8')+';ERROR_BANDS');
  const band=(sections,low,high,range=null)=>({percent:true,unit:'%',setting:'',sections,low,high,mean:0,range});
  context.ERROR_BANDS={lowspeed_largest_predicted:band(6,9,22,[25,60]),lowspeed_largest_turbulent:band(2,-20,25),lowspeed_largest_corrected:band(8,-7,5,[-20,0]),lowspeed_largest_control:band(1,40,40),
    lowspeed_lift_predicted:band(6,0,0,[-3.3,8.7]),lowspeed_lift_turbulent:band(2,1,12),lowspeed_drag_ncrit9:band(6,0,0,[-27,-3]),lowspeed_drag_suited:band(5,0,0,[-14,-1]),lowspeed_drag_turbulent:band(1,2,2),
    panel_largest_thin:band(4,9,31),panel_largest_middle:band(15,0,0,[-3,12]),panel_largest_thick:band(6,0,0,[5,27]),panel_largest_low_re:band(3,-6,14),panel_drag_at_lift:band(11,0,0,[-7,4]),panel_drag_low_re:band(3,-3,1)};
  ok(Object.keys(context.ERROR_BANDS).every(id=>written[id]&&written[id].sections>0),'Every band the page asks for is in the written file');
  ok(Object.values(written).every(b=>(b.range===null)===(b.sections<5)),'A range is given from five sections on, and only then');
  for(const name of ['bandPercent','bandSpan','bandSections','lowspeedCompared','largestLiftNote','attachedLoadsNote','outlineThickness','panelBandNote'])vm.runInContext(appFunction(name),context,{filename:'app.js:'+name});
  const lifts=(pairs,flow,control)=>{context.liftArgs=[pairs.map(([a,cl,settled=true])=>({backend:'lowspeed',status:'converged',alpha_deg:a,cl,cd:.01,diagnostics:{solver_outcome:settled?'STEADY':'INCOMPLETE'}})),flow,control];return vm.runInContext('largestLiftNote(...liftArgs)',context);};
  const sweep=[[0,.1],[8,1],[12,1.4],[14,1.3]];
  ok(lifts(sweep,{lowspeed_transition:'predicted',reynolds:3e6})==='Largest lift at a settled angle: 1.40 at 12°. A wind tunnel would probably measure 0.87 to 1.12: on a new section this setting is +25 to +60 % off, four times in five (6 sections compared).','The largest lift is told with the range of its own setting');
  ok(lifts(sweep,{lowspeed_transition:'turbulent'})==='Largest lift at a settled angle: 1.40 at 12°. On the 2 sections compared with this setting it was −20 to +25 % off, which would mean 1.12 to 1.75 in a wind tunnel; that is too few sections for a range.','Too few sections: what was seen, and no range');
  ok(lifts([[0,.1],[4,.5],[8,1]])===''&&lifts([[12,1.4],[14,1.3]])==='','A sweep that has not seen its top says nothing');
  const open=lifts([[0,.1],[8,1],[12,1.4],[14,1.6,false],[13,1.5,false]]);
  ok(open.startsWith('Largest lift at a settled angle: 1.40 at 12°. 13°, 14° did not settle and are not counted, so the largest lift may lie higher.'),'An angle that did not settle is named and never the largest lift');
  ok(/probably measure 1\.40 to 1\.75: .* −20 to 0 % off.*\(8 sections compared\)\.$/.test(lifts(sweep,{lowspeed_transition:'predicted',lowspeed_separation:'corrected'})),'The stall correction has its own range');
  ok(/On the 1 section compared with this setting it was \+40 % off, which would mean 1\.00 in a wind tunnel/.test(lifts(sweep,{},{hinge:.7,angle_deg:20})),'A control turned down has its own comparison');
  for(const [flow,control] of [[{},{hinge:.7,angle_deg:-20}],[{lowspeed_separation:'corrected'},{hinge:.7,angle_deg:20}],[{gurney_height:.01},null],[{reynolds:3e5},null]])
    ok(/No band is given for this setting/.test(lifts(sweep,flow,control)),'A setting that was not compared gets no band: '+JSON.stringify([flow,control]));
  const loads=(flow,control)=>{context.loadArgs=[[{backend:'lowspeed',status:'converged',alpha_deg:0,cl:.1,cd:.01,diagnostics:{solver_outcome:'STEADY'}}],flow,control];return vm.runInContext('attachedLoadsNote(...loadArgs)',context);};
  ok(loads({lowspeed_transition:'predicted',ncrit:9})==='Below the stall, smooth section, against wind tunnels, four times in five: lift −3 to +9 %, drag −27 to −3 % (6 sections and 6 compared; Ncrit 9 whatever the tunnel).','Lift and drag below the stall have their bands');
  ok(/drag −14 to −1 % .*chosen to suit the tunnel/.test(loads({lowspeed_transition:'predicted',ncrit:7}))&&/too few for a range/.test(loads({lowspeed_transition:'turbulent'})),'Drag goes by the disturbance level, and two sections give no range');
  ok(loads({lowspeed_transition:'predicted'},{hinge:.7,angle_deg:5})===''&&loads({lowspeed_transition:'predicted',reynolds:2e5})==='','No band for a turned control or a Reynolds number that was not compared');
  // An outline from the trailing edge over the upper side to the nose and back, as thick as asked.
  const outline=t=>{const s=[...Array(41).keys()].map(i=>1-i/40),half=x=>t*2*Math.sqrt(x*(1-x));return {x:[...s,...s.slice(0,-1).reverse()],y:[...s.map(x=>half(x)/2),...s.slice(0,-1).reverse().map(x=>-half(x)/2)]};};
  const panel=(flow,t=.12,control=null,converged=true)=>{context.panelArgs=[[0,4,8].map(a=>({backend:'jxfoil',status:converged?'ok':'nonconverged',converged,alpha_deg:a,cl:.1*a,cd:.01})),flow,outline(t),control];return vm.runInContext('panelBandNote(...panelArgs)',context);};
  context.outlineArg=outline(.12);ok(Math.abs(vm.runInContext('outlineThickness(outlineArg)',context)-.12)<1e-3,'The thickness is read from the outline');
  ok(panel({reynolds:3e6})==='JXfoil against wind tunnels, smooth sections 11 to 20 % thick: largest lift −3 to +12 % (15 sections), drag at the same lift −7 to +4 % (11 sections).','The panel method has its band by thickness');
  ok(/under 11 % thick: largest lift \+9 to \+31 % \(4 sections, too few for a range\)/.test(panel({reynolds:3e6},.09))&&/over 20 % thick: largest lift \+5 to \+27 %/.test(panel({reynolds:3e6},.24))&&/Reynolds number 100 000 to 300 000: largest lift −6 to \+14 %/.test(panel({reynolds:2e5})),'Thin, thick and low Reynolds number have their own');
  for(const args of [[{reynolds:8e5}],[{reynolds:3e6,mach:.5}],[{reynolds:3e6,trip_upper:.05,trip_lower:.05}],[{reynolds:3e6},.12,{angle_deg:10}],[{reynolds:3e6},.12,null,false]])ok(panel(...args)==='','The panel method says nothing outside its comparisons: '+JSON.stringify(args));
  // Validation presets apply their case: RAE 2822 on one C block, ONERA OAT15A on C+H with its trips, viscosity law and
  // (the unsteady angles) physical time, NACA 0012 in the low-speed solver.
  context.Option=function(text,value){const option=document.createElement('option');option.textContent=text;option.value=value;return option;};
  context.CustomEvent=class{constructor(type){this.type=type;}};
  window.dispatchEvent=event=>{for(const callback of callbacks[event.type]||[])callback(event);};
  context.renderPoint=()=>{};
  const presetErrors=[];context.displayError=error=>presetErrors.push(error);
  const presets=[['rae2822-case9','rae2822',.734,6.5e6,2.79,'transonic'],['oat15a-2.5','oat15a',.73,3e6,2.5,'transonic'],['oat15a-3.5','oat15a',.73,3e6,3.5,'transonic'],['naca0012-stall','naca4',.15,6e6,10,'lowspeed']].map(([id,kind,mach,reynolds,alpha,backend])=>{
    const oat=kind==='oat15a',unsteady=oat&&alpha>=3.25,trip=oat?.07:.03;
    return {id,kind,label:id,default:id!=='oat15a-3.5',unsteady,note:'Published fixture conditions',numerics_note:'Component fixture',conditions_url:'/conditions',
      case:{backends:[backend],flow:{mach,reynolds,alpha_deg:alpha,ncrit:9,trip_upper:trip,trip_lower:trip,cfd_viscosity_model:oat?'sutherland':'constant_kinematic',cfd_freestream_temperature_k:oat?271:288.15,
        cfd_time_mode:unsteady?'physical':'steady',...(unsteady?{cfd_duration_ctu:100,cfd_burnin_ctu:20}:{}),lowspeed_max_steps:12000,lowspeed_wall_cap_s:7200}},
      reference:{points:[{cp:{upper:[],lower:[]}}],note:'Fixture reference',source_url:'/source'}};});
  context.fetch=async url=>{ok(url==='/api/airfoil/benchmarks','Preset click uses the bundled benchmark catalog');return {ok:true,json:async()=>({items:presets})};};
  vm.runInContext(fs.readFileSync(path.join(root,'apps/airfoil_web/static/scripts/benchmarks.js'),'utf8'),context,{filename:'benchmarks.js'});
  ok(document.querySelectorAll('[data-validation]').map(node=>node.dataset.validation).join()==='rae2822-case9,oat15a-2.5,naca0012-stall','Validation offers the RAE 2822, ONERA OAT15A and NACA 0012 presets');
  for(const preset of presets){
    // The unsteady OAT15A angles are chosen in the published-case list, not by a Validation button.
    if(preset.id==='naca0012-stall')$('lowspeed-transition').value='predicted';           // the preset must set it back
    const button=document.querySelector(`[data-validation="${preset.id}"]`);
    if(button){
      ok(button.closest('details')===null,'Validation preset is a visible top-level section action');
      for(const handler of button.events.click||[])await handler({type:'click',target:button,preventDefault(){},stopPropagation(){}});
    }else{await window.AirfoilBenchmarks.catalog();window.AirfoilBenchmarks.apply(preset);}
    ok(presetErrors.length===0,'Preset click succeeds');
    ok($('source-kind').value===preset.kind&&Number($('reynolds').value)===preset.case.flow.reynolds,'Preset click applies its source and Reynolds number');
    ok(Number($('alpha').value)===preset.case.flow.alpha_deg&&window.AirfoilBenchmarks.selectedId===preset.id,'Preset click applies its angle and selected reference');
    const applied=vm.runInContext('collectCase()',context);
    ok(removedKeys(applied.flow).length===0,'The applied preset sends no removed option');
    if(preset.id==='rae2822-case9')ok(applied.flow.trip_upper===.03&&applied.flow.cfd_transition_model===undefined&&applied.flow.rans_method==='standard','RAE 2822 has a closed trailing edge: one C block with the prescribed trips');
    if(preset.kind==='oat15a'){
      ok(applied.flow.trip_upper===.07&&applied.flow.trip_lower===.07&&applied.flow.cfd_transition_model===undefined,'OAT15A has a finite trailing edge: C+H with the prescribed trips, not the fully turbulent model');
      ok(applied.flow.cfd_viscosity_model==='sutherland'&&applied.flow.cfd_freestream_temperature_k===271,'OAT15A on C+H keeps its Sutherland law and temperature');
      ok(!$('cfd-viscosity-model').disabled&&!$('cfd-time-mode').disabled&&!$('transition-mode').disabled,'C+H leaves the viscosity, time and transition controls usable');
      ok(applied.flow.cfd_time_mode===(preset.unsteady?'physical':'steady')&&window.AirfoilBenchmarks.isMatch(preset,applied),'The applied OAT15A request matches its published case, time mode included');
      if(preset.unsteady)ok(applied.flow.cfd_duration_ctu===100&&applied.flow.cfd_burnin_ctu===20&&applied.flow.cfd_auto_stop===false&&applied.flow.cfd_steps===2000000&&applied.flow.rans_method===undefined,
        'An unsteady OAT15A angle runs in physical time: its duration and burn-in, no smart stop, no steady iteration method');
    }
    if(preset.id==='naca0012-stall')ok($('naca-code').value==='0012'&&$('sweep-enabled').checked&&applied.flow.lowspeed_max_steps===12000&&applied.flow.lowspeed_wall_cap_s===7200&&$('lowspeed-transition').value==='turbulent','Stall preset selects NACA 0012, its sweep, its step and time limits and a turbulent layer');
  }
  // Implicit Newton (CPU): the request names the method; the controls that do not apply are hidden and not sent.
  // NACA 0012 has a finite trailing edge: without the method this section uses the coupled C+H driver.
  $('backend').value='transonic';$('cfd-time-mode').value='steady';
  $('mach').value='0.5';$('cfd-steps').value='300';$('cfd-gpu').checked=false;state.presetFlow={};
  $('rans-method').value='newton';vm.runInContext('updateSetup()',context);$('cfd-viscosity-model').value='sutherland';vm.runInContext('updateSetup()',context);refresh();
  ok($('cfd-gpu').closest('label').classList.contains('hidden')&&$('cfd-sfd-field').classList.contains('hidden')&&$('cfd-rk-field').classList.contains('hidden'),'Implicit Newton hides the GPU switch, SFD precision and RK weights');
  ok($('streamline-align').closest('label').hidden,'Streamline alignment is not offered with Implicit Newton');
  ok(!$('cfd-viscosity-model').disabled&&!$('cfd-time-mode').disabled&&$('cfd-viscosity-model').value==='sutherland','Implicit Newton is not handled as the coupled C+H driver');
  $('streamline-align').checked=true;
  const newtonRun=vm.runInContext('collectCase()',context),newtonPreview=vm.runInContext('previewCase(true)',context);
  ok(newtonRun.flow.rans_method==='newton'&&newtonRun.flow.cfd_gpu===false&&removedKeys(newtonRun.flow).length===0,'Implicit Newton run names the method, on the CPU, without a mesh profile');
  ok(newtonRun.flow.cfd_viscosity_model==='sutherland'&&newtonRun.flow.cfd_steps===300&&newtonRun.flow.cfd_sfd_storage===undefined,'The CPU viscosity check does not block Implicit Newton; inapplicable keys are not sent');
  ok(newtonRun.flow.cfd_streamline_align===undefined&&newtonPreview.flow.cfd_streamline_align===undefined,'A ticked alignment is not sent with Implicit Newton, which refuses it');
  ok(newtonPreview.flow.rans_method==='newton'&&removedKeys(newtonPreview.flow).length===0,'Create mesh requests the mesh of the Implicit Newton method by the method name');
  $('streamline-align').checked=false;
  $('rans-method').value='standard';vm.runInContext('updateSetup()',context);refresh();
  ok(!$('cfd-gpu').closest('label').classList.contains('hidden')&&!$('streamline-align').closest('label').hidden,'Another method shows the GPU switch and the alignment again');
  // A section with a control: the form takes the section itself and the control beside it, and sends both back as they were.
  context.savedControl={airfoil:{kind:'dat',id:'NACA 2412 control +20 deg at 0.7c.dat',coordinates:{x:[1,0,1],y:[0,0,0]},control:{hinge:.7,angle_deg:20,height:.9},base:{kind:'naca4',id:'2412'}},backends:['jxfoil'],flow:{reynolds:3e6,mach:0,alpha_deg:2,ncrit:9}};
  ok(vm.runInContext('applySavedRequestToForm(savedControl)',context),'A saved section with a control is applied to the form');
  ok($('control-enabled').checked&&$('source-kind').value==='naca4'&&$('naca-code').value==='2412'&&$('control-hinge').value==='0.7'&&$('control-angle').value==='20'&&$('control-height').value==='0.9','The form shows the section itself and the control');
  const turned=vm.runInContext('collectCase()',context).airfoil;
  ok(turned.kind==='naca4'&&turned.id==='2412'&&turned.control.hinge===.7&&turned.control.angle_deg===20&&turned.control.height===.9,'The request sends the section with its control');
  // The note about the control's nose, from the radii that the server returns with the outline.
  const shown=context.state.preview,noseNote=(angle,height,up,low,cut)=>{context.state.preview={geometry:{x:[1,0,1],y:[0,0,0],control:{station:.7,angle_deg:angle,height,radius_upper:up,radius_lower:low,cut_back:cut}}};
    context.noseOf={hinge:.7,angle_deg:angle,height};return vm.runInContext('controlNoseText(noseOf)',context);};
  ok(noseNote(20,.5,.03143,.03143,false)===' The nose of the control is round about the hinge, radius 3.14 % chord.','A hinge midway: one radius');
  ok(/radius 4\.70 % chord on the upper side, which opens\.$/.test(noseNote(20,.25,.047,.0157,false))&&/radius 1\.57 % chord on the lower side, which opens\. This turn needs the nose cut back on the other side\.$/.test(noseNote(-20,.25,.047,.0157,true)),'Off the middle: the radius of the side that opens, and whether the other nose is cut back');
  ok(/4\.70 % chord on the upper side \(trailing edge down\), 1\.57 % on the lower side \(up\)/.test(noseNote(0,.25,.047,.0157,false)),'A control that is not turned: both radii');
  const roundNose=(height,angle)=>{context.placed=[height,angle];vm.runInContext('restoreControlSurface({hinge:.7,angle_deg:placed[1],height:placed[0]})',context);try{vm.runInContext('collectCase()',context);return '';}catch(error){return error.message;}};
  ok(/lies on the upper surface.*no round nose/.test(roundNose(1,20))&&/lies on the lower surface.*no round nose/.test(roundNose(0,-20))&&/too close/.test(roundNose(.95,20))&&/too close/.test(roundNose(.05,-20))&&[[.9,20],[.1,-20],[0,20],[1,-20],[1,0]].every(place=>roundNose(...place)===''),'A hinge on the surface that opens is refused: the nose of the control is always round');
  // An old run or study with the hinge on the surface that opens: the note says why, the outline shown before it goes, and its place leaves the list with it.
  context.Option=function(text,value){const option=document.createElement('option');option.textContent=text;option.value=value;return option;};
  roundNose(1,20);vm.runInContext('updateSetup()',context);
  ok(/lies on the upper surface.*no round nose/.test($('control-note').textContent)&&vm.runInContext('previewCase(false)',context)===null&&/On the upper surface/.test($('control-height').options.map(node=>node.textContent).join()),'The note gives the reason of the refusal');
  let drawn=0;context.renderSelectedGeometry=()=>{drawn++;};context.state.preview={geometry:{x:[1,0,1],y:[0,0,0]}};vm.runInContext('clearRefusedOutline()',context);
  ok(context.state.preview===null&&drawn===1&&/no round nose/.test(context.state.outlineRefusal),'A refused control leaves no other section in view');
  context.spatialViews={};context.putChart=(id,content,text)=>{context.drawnText=text;};$('control-angle').value='';vm.runInContext('clearRefusedOutline()',context);
  ok(drawn===1&&/no round nose/.test(context.state.outlineRefusal),'A number that is being typed changes nothing');
  $('control-enabled').checked=false;vm.runInContext('clearRefusedOutline()',context);ok(context.state.outlineRefusal===''&&/when the section is complete/.test(context.drawnText)&&$('geometry-title').textContent==='Airfoil geometry','Switched off with an incomplete section: the refusal goes');
  vm.runInContext('restoreControlSurface(null)',context);ok(values('control-height')==='0.5,0.1,0.9'&&$('control-height').value==='0.5','A case without a control takes the old place of the hinge out of the list');
  roundNose(.5,20);context.state.preview=shown;vm.runInContext('clearRefusedOutline()',context);ok(context.state.preview===shown&&drawn===1&&context.state.outlineRefusal==='','A control that is accepted keeps its outline');
  ok(values('control-height')==='0.5,0.1,0.9','The page offers three places of the hinge, all with a round nose on either side');
  opened={request:{airfoil:{kind:'dat',id:'turned.dat',coordinates:closed,control:{hinge:.7,angle_deg:20,height:.9},base:{kind:'naca4',id:'2412'}},backends:['jxfoil'],flow:{reynolds:3e6,mach:0,alpha_deg:2,ncrit:9}},
    controls:{'control-enabled':true,'control-hinge':'0.7','control-angle':'20','control-height':'1'},geometry:closed,results:null,view:{}};
  context.fetch=studyService;const errorsBefore=context.displayError;context.displayError=error=>{throw error;};
  if(studies.dirty)await studies.save();
  ok(await studies.openPath('C:\\studies\\turned.ludwig-study')&&$('control-height').value==='0.9'&&vm.runInContext('collectCase()',context).airfoil.control.height===.9,'An older study opens with the place of the hinge that the server gives, not the one its controls hold');
  context.displayError=errorsBefore;while(frames.length)frames.shift()();
  context.noseOf={hinge:.8,angle_deg:20,height:.5};ok(vm.runInContext('controlNoseText(noseOf)',context)==='','No radius from the outline of another control');context.state.preview=shown;
  $('control-angle').value='80';let refusedAngle='';try{vm.runInContext('collectCase()',context);}catch(error){refusedAngle=error.message;}
  ok(/control angle between/.test(refusedAngle),'An angle beyond the limit is refused with its limits');
  $('control-angle').value='20';$('control-enabled').checked=false;
  ok(vm.runInContext('collectCase()',context).airfoil.control===undefined,'Without the tick no control is sent');
  // A saved Implicit Newton request restores its method and step limit; its cfd_gpu=false is not the user's switch.
  $('cfd-gpu').checked=true;$('cfd-steps').value='500000';
  context.savedNewton={airfoil:{kind:'naca4',id:'0012'},backends:['transonic'],flow:{mach:.5,reynolds:3e6,alpha_deg:2,rans_method:'newton',cfd_gpu:false,cfd_steps:300,cfd_time_mode:'steady',cfd_resolution:'standard',cfd_viscosity_model:'sutherland',cfd_freestream_temperature_k:288.15}};
  ok(vm.runInContext('applySavedRequestToForm(savedNewton)',context),'A saved Implicit Newton request is applied to the form');
  ok($('rans-method').value==='newton'&&$('cfd-steps').value==='300','The saved request restores the method and the step limit');
  ok($('cfd-gpu').checked===true,'The fixed CPU setting of the method does not switch the GPU control off');
  const reopenedNewton=vm.runInContext('collectCase()',context);
  ok(reopenedNewton.flow.rans_method==='newton'&&reopenedNewton.flow.cfd_gpu===false&&reopenedNewton.flow.cfd_steps===300,'The restored form requests the same method again');
  // ---- The actual Gurney, low-speed and override code builds the requests below.
  vm.runInContext(appSource.split('\n').find(line=>line.startsWith('const gurneyRules=')).replace('const ','var '),context,{filename:'app.js:gurneyRules'});
  for(const name of ['gurneyFlow','lowSpeedOverride'])vm.runInContext(appFunction(name),context,{filename:'app.js:'+name});
  const build=()=>{vm.runInContext('updateSetup()',context);refresh();return {run:vm.runInContext('collectCase()',context),preview:vm.runInContext('previewCase(true)',context)};};
  // The preset clicks above marked the study as changed: save it, so that opening another study asks nothing.
  context.fetch=studyService;context.displayError=error=>{throw error;};
  ok(await studies.save()&&!studies.dirty,'The edited study saves before another one is opened');
  // A low-speed study saved with the coarse mesh and an explicit topology, both removed: the offered values are used.
  opened={request:{airfoil:{kind:'naca4',id:'0012'},backends:['lowspeed'],flow:{reynolds:3e6,alpha_deg:4,lowspeed_resolution:'demo',lowspeed_topology:'ch_native',lowspeed_march:'time',lowspeed_start:'projection',lowspeed_turb_mut_base:'extrapolated',gurney_height:.02,gurney_mode:'lower',gurney_refine:'fine'}},
    controls:{'lowspeed-resolution':'demo','lowspeed-topology':'ch_native'},geometry:blunt,results:null,view:{workflow_panel:'flap'}};
  ok(await studies.openPath('C:\\studies\\removed_lowspeed.ludwig-study'),'A low-speed study saved with removed options opens on the page');
  while(frames.length)frames.shift()();
  ok(workflow.selected==='model','A study saved on the former Flap tab opens on Airfoil, where the flap now is');
  ok($('lowspeed-resolution').value==='auto'&&values('lowspeed-resolution')==='auto,fine','The removed coarse mesh leaves the resolution at its default and adds no option');
  ok($('lowspeed-march').value==='time'&&$('gurney-enabled').checked,'Saved values that are still offered are restored');
  ok(!$('advanced-mesh').open&&$('advanced-solver').open,'The restored non-default method opens its Advanced group, and no other group opens');
  let rebuilt=build();
  ok(rebuilt.run.flow.lowspeed_resolution===undefined&&rebuilt.run.flow.lowspeed_topology===undefined&&rebuilt.preview.flow.lowspeed_topology===undefined,'The rebuilt low-speed request names neither the removed mesh nor a topology');
  ok(rebuilt.run.flow.gurney_height===.02&&rebuilt.run.flow.gurney_refine===undefined&&removedKeys(rebuilt.run.flow).length===0&&rebuilt.run.flow.lowspeed_march==='time','The flap settings and the method of the reopened study are sent again; its removed start and base settings are not');
  ok(await studies.newStudy()===undefined&&$('lowspeed-resolution').value==='auto'&&$('lowspeed-march').value==='steady'&&$('rans-method').value==='standard'&&advancedGroups.every(node=>!node.open),'A new study returns to the defaults with every Advanced group closed');
  // A law chosen by one setup (here by the reopened study or a published case) does not reach the next new study.
  $('cfd-viscosity-model').dataset.chosen='1';await studies.newStudy();
  ok(!$('cfd-viscosity-model').dataset.chosen,'A new study starts with the default viscosity law of its method');
  // Low-speed: the solution method is always sent by name, on sharp and blunt trailing edges alike.
  $('source-kind').value='naca4';$('naca-code').value='0012';$('backend').value='lowspeed';$('lowspeed-march').value='time';
  state.preview={geometry:closed};rebuilt=build();
  ok(rebuilt.run.flow.lowspeed_march==='time'&&rebuilt.preview.flow.lowspeed_march==='time','The time march is requested by name for a sharp section');
  ok(!$('lowspeed-resolution').options.find(option=>option.value==='fine').hidden&&/1.7 times/.test($('lowspeed-resolution').options.find(option=>option.value==='fine').textContent),'A sharp section offers its own Fine mesh');
  state.preview={geometry:blunt};rebuilt=build();
  ok(rebuilt.run.flow.lowspeed_march==='time','The same method is sent for a blunt section, which runs on C+H');
  $('lowspeed-march').value='steady';rebuilt=build();
  ok(rebuilt.run.flow.lowspeed_march==='steady'&&rebuilt.preview.flow.lowspeed_march==='steady'&&/four times/.test($('lowspeed-resolution').options.find(option=>option.value==='fine').textContent),'The steady mode is the default and is named; a blunt section offers the nested Fine mesh');
  ok(rebuilt.run.flow.display_every===undefined&&rebuilt.run.display_every===100,'The history cadence travels once, at the top level');
  // The laminar layer up to the predicted transition is the steady mode's default: it shows Ncrit and goes with a flap; the time march is turbulent.
  const change=(id,value)=>{$(id).value=value;vm.runInContext(`lowspeedChoiceChanged("${id}")`,context);};
  change('lowspeed-transition','turbulent');rebuilt=build();
  ok(rebuilt.run.flow.lowspeed_transition==='turbulent'&&rebuilt.run.flow.ncrit===undefined&&$('ncrit').closest('.field').classList.contains('hidden'),'Turbulent from the nose is sent by name, without Ncrit');
  change('lowspeed-march','time');change('lowspeed-march','steady');ok($('lowspeed-transition').value==='turbulent','A chosen turbulent layer stays');
  change('lowspeed-transition','predicted');rebuilt=build();
  ok(rebuilt.run.flow.lowspeed_transition==='predicted'&&rebuilt.run.flow.ncrit===9&&!$('ncrit').closest('.field').classList.contains('hidden'),'The predicted transition is sent with its Ncrit');
  $('gurney-enabled').checked=true;rebuilt=build();ok(rebuilt.run.flow.lowspeed_transition==='predicted'&&rebuilt.run.flow.gurney_height>0,'The predicted transition goes with a Gurney flap');
  $('gurney-enabled').checked=false;change('lowspeed-march','time');rebuilt=build();
  ok(rebuilt.run.flow.lowspeed_transition==='turbulent'&&$('lowspeed-transition').disabled,'The time march is turbulent from the nose');
  change('lowspeed-march','steady');rebuilt=build();
  ok(rebuilt.run.flow.lowspeed_transition==='predicted'&&!$('lowspeed-transition').disabled,'The steady mode gets its predicted transition back');
  change('lowspeed-march','time');$('lowspeed-march').value='steady';rebuilt=build();
  ok(rebuilt.run.flow.lowspeed_transition==='turbulent','A study or preset that sets the steady mode and a turbulent layer keeps the layer');
  const lowspeedAlone=$('backend').value;$('backend').value='xfoil_lowspeed';change('lowspeed-transition','predicted');const free=$('transition-mode').value;change('lowspeed-transition','turbulent');
  ok(free==='default'&&$('transition-mode').value==='forced'&&Number($('trip-upper').value)>0,'XFOIL beside it has free transition for a laminar layer and fixed transition for a turbulent one');
  $('transition-mode').value='default';$('trip-upper').value='';$('trip-lower').value='';$('backend').value=lowspeedAlone;change('lowspeed-transition','predicted');
// The two selectors act through the page's own listeners.
vm.runInContext(appSource.split('\n').find(line=>line.startsWith('["lowspeed-march","lowspeed-transition"].forEach')),context,{filename:'app.js:lowspeed listeners'});
const pick=(id,value)=>{$(id).value=value;$(id).dispatchEvent({type:'change'});};
pick('lowspeed-march','time');ok($('lowspeed-transition').value==='turbulent'&&$('lowspeed-transition').disabled,'Choosing the time march shows a turbulent layer');
pick('lowspeed-march','steady');ok($('lowspeed-transition').value==='predicted','Choosing the steady mode again brings the prediction back');
// The strips of the stall preset's experiment make the layer turbulent: a predicted transition is not its match.
const stallCase={airfoil:{kind:'naca4',id:'0012'},backends:['lowspeed'],flow:{reynolds:6e6,mach:.15,lowspeed_transition:'turbulent'}},stallPreset=presets.at(-1);
ok(window.AirfoilBenchmarks.isMatch(stallPreset,stallCase)&&!window.AirfoilBenchmarks.isMatch(stallPreset,{...stallCase,flow:{...stallCase.flow,lowspeed_transition:'predicted'}}),'Only a turbulent layer matches the tripped polar');
// Saved studies: the opened request decides on the method and the layer, not the controls that an earlier version saved.
const reopen=async (backends,flow,controls)=>{
  context.fetch=studyService;if(studies.dirty)await studies.save();
  opened={request:{airfoil:{kind:'naca4',id:'0012'},backends,flow:{reynolds:3e6,alpha_deg:4,...flow}},controls,geometry:closed,results:null,view:{}};
  ok(await studies.openPath('C:\\studies\\layer.ludwig-study'),'A saved study opens');while(frames.length)frames.shift()();
  return build().run.flow;
};
let layer=await reopen(['lowspeed'],{lowspeed_march:'steady'},{backend:'lowspeed','lowspeed-march':'steady'});
ok(layer.lowspeed_transition==='turbulent'&&layer.lowspeed_march==='steady','A low-speed study without a named layer stays turbulent');
layer=await reopen(['lowspeed'],{lowspeed_march:'steady',lowspeed_transition:'predicted'},{backend:'lowspeed','lowspeed-march':'time','lowspeed-transition':'predicted'});
ok(layer.lowspeed_transition==='predicted'&&layer.lowspeed_march==='steady','The method that the server resolved is kept against the saved controls');
await reopen(['jxfoil'],{},{backend:'jxfoil','lowspeed-march':'steady','lowspeed-transition':'turbulent'});
$('backend').value='lowspeed';layer=build().run.flow;
ok(layer.lowspeed_transition==='predicted'&&layer.lowspeed_march==='steady','A study of another solver does not bring back the former default');
pick('lowspeed-march','time');                                                       // the page now remembers a prediction to bring back
await reopen(['lowspeed'],{lowspeed_march:'time',lowspeed_transition:'turbulent'},{backend:'lowspeed','lowspeed-march':'time','lowspeed-transition':'turbulent'});
pick('lowspeed-march','steady');ok(build().run.flow.lowspeed_transition==='turbulent','An opened study does not depend on the clicks made before it');
context.oldJob={airfoil:{kind:'naca4',id:'0012'},backends:['lowspeed'],flow:{reynolds:3e6,alpha_deg:4,lowspeed_march:'time',lowspeed_transition:'predicted'}};
vm.runInContext('applySavedRequestToForm(oldJob)',context);layer=build().run.flow;
ok(layer.lowspeed_transition==='predicted'&&layer.lowspeed_march==='steady','A reopened job with a time march and a prediction takes the steady mode, as the server does');
  pick('lowspeed-march','time');context.oldJob.flow.lowspeed_transition='turbulent';vm.runInContext('applySavedRequestToForm(oldJob)',context);
  pick('lowspeed-march','steady');ok(build().run.flow.lowspeed_transition==='turbulent','Nor does a reopened job depend on them');
await studies.newStudy();$('source-kind').value='naca4';$('naca-code').value='0012';
state.preview=null;
// One mesh resolution control, used by Create mesh and by Run.
  $('backend').value='transonic';$('mach').value='0.5';$('rans-method').value='standard';$('preview-resolution').value='very_fine';rebuilt=build();
  ok(rebuilt.run.flow.cfd_resolution==='very_fine'&&rebuilt.preview.flow.cfd_resolution==='very_fine','Compressible Run and Create mesh use the one resolution control');
  $('transition-mode').value='forced';$('trip-upper').value='0.1';$('trip-lower').value='0.2';rebuilt=build();
  ok(rebuilt.run.flow.cfd_transition_model===undefined&&rebuilt.run.flow.trip_upper===.1&&rebuilt.run.flow.trip_lower===.2,'C+H with prescribed trips sends them, per side, without the fully turbulent key');
  $('transition-mode').value='default';rebuilt=build();
  ok(rebuilt.run.flow.ncrit===undefined&&rebuilt.run.flow.cfd_transition_model==='fully_turbulent'&&rebuilt.run.flow.trip_upper===undefined&&removedKeys(rebuilt.run.flow).length===0&&removedKeys(rebuilt.preview.flow).length===0,'C+H: fully turbulent by default, no Ncrit, no removed option');
  $('backend').value='both';rebuilt=build();
  ok(rebuilt.run.flow.ncrit===9,'Ncrit is sent when a panel method runs');
  $('backend').value='cavitation';$('cav-fluid').value='water';$('cav-domain').value='tunnel';$('mach').value='0.1';rebuilt=build();
  ok(rebuilt.run.flow.cfd_resolution==='very_fine'&&rebuilt.preview.flow.cfd_resolution==='very_fine'&&removedKeys(rebuilt.preview.flow).length===0,'The water tunnel runs the resolution its Create mesh shows');
  $('preview-resolution').value='standard';
  // Implicit Newton: the scaled mass ceiling is hidden and the explicit-march settings are not sent.
  $('backend').value='transonic';$('mach').value='0.5';$('rans-method').value='newton';$('cfd-steps').value='300';rebuilt=build();
  ok($('cfd-mass-ceiling-field').classList.contains('hidden')&&rebuilt.run.flow.cfd_mass_ceiling===undefined&&rebuilt.run.flow.cfd_auto_stop===undefined&&rebuilt.run.flow.cfd_rk_weight_closure===undefined,'Implicit Newton hides the scaled mass ceiling and sends no explicit-march setting');
  $('rans-method').value='standard';$('cfd-steps').value='500000';rebuilt=build();
  ok(!$('cfd-mass-ceiling-field').classList.contains('hidden')&&rebuilt.run.flow.cfd_mass_ceiling===.1&&rebuilt.run.flow.cfd_auto_stop===true,'The standard method shows and sends them again');
  // The marched mesh report states what was measured: the geometric check and each comparative limit it lies outside.
  for(const line of appSource.split('\n').filter(line=>line.startsWith('const comparativeLimitNames=')))vm.runInContext(appSource.slice(appSource.indexOf(line),appSource.indexOf('};',appSource.indexOf(line))+2).replace('const ','var '),context,{filename:'app.js:comparativeLimitNames'});
  for(const name of ['meshBlocks','streamlineMeshText','marchedMeshReport','marchedMeshText','meshTopologyText','meshQualityText'])vm.runInContext(appFunction(name),context,{filename:'app.js:'+name});
  context.marched={kind:'structured_blocks',mesh_topology:'marched_C_H',quality_passed:false,quality_failures:['G2a theta_max=71.25 > 65.0','G2i minang=17.5 < 20.0'],solver_supported:true,blocks:[{},{}],
    quality:{geometric_gate:{passed:true,criteria:'positive cell areas in both blocks, checked by the mesher'},air_reference_gates:{passed:false,failed:['G2a theta_max=71.25 > 65.0','G2i minang=17.5 < 20.0'],applicability:'comparative CMeshQualityV1 air thresholds of the app\'s C+H mesh; the marched mesh is built by another rule'}}};
  const marchedText=vm.runInContext('meshTopologyText(marched)',context);
  ok(marchedText.includes('geometric check passed (positive cell areas in both blocks, checked by the mesher)')&&!marchedText.includes('FAILED'),'Marched mesh: the passed geometric check is stated, nothing is called failed');
  ok(marchedText.includes('outside 2 of the comparative limits'),'Marched mesh: each comparative limit it lies outside is counted');
  context.marchedSingle={kind:'structured',ni:3,nj:3,quality:{near_foil:{},geometric_gate:{passed:true,criteria:'strictly positive corner Jacobians, convex cells, finite metrics and positive area'},air_reference_gates:{passed:true,failed:[],applicability:'comparative CMeshQualityV1 air thresholds, as reported for the app\'s nested-refinement profile; the marched mesh is built by another rule'}}};
  ok(vm.runInContext('meshTopologyText(marchedSingle)',context).includes('convex cells')&&vm.runInContext('meshTopologyText(marchedSingle)',context).includes('inside all comparative limits'),'Marched single block: the geometric check and the comparative limits are both reported');
  context.ordinary={kind:'structured_blocks',mesh_topology:'conformal_C_H_v1',quality_passed:false,quality_failures:['G2a theta_max=71.25 > 65.0'],blocks:[{},{}]};
  ok(vm.runInContext('meshTopologyText(ordinary)',context).includes('mesh checks FAILED'),'The limits of the app\'s own C+H mesh keep their verdict: nothing is relaxed');
  console.log('PASS '+checks+' browser-component assertions (DOM fixture; actual study open/save/run, not rendered UI)');
})().catch(error=>{console.error(error);process.exitCode=1;});
