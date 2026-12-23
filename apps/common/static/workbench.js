/* Shared by the workbench pages: the colour theme and the result palette selector. */
(() => {
  'use strict';
  const $=id=>document.getElementById(id);
  function applyTheme(){
    let preference='dark';try{preference=localStorage.getItem('airfoil-theme')||'dark';}catch{}
    if(!['auto','light','dark'].includes(preference))preference='dark';
    const select=$('theme-mode');if(select)select.value=preference;
    document.documentElement.dataset.theme=preference==='auto'?(window.matchMedia?.('(prefers-color-scheme: dark)').matches?'dark':'light'):preference;
  }
  $('theme-mode')?.addEventListener('change',event=>{try{localStorage.setItem('airfoil-theme',event.target.value);}catch{}applyTheme();});
  window.matchMedia?.('(prefers-color-scheme: dark)').addEventListener?.('change',applyTheme);
  applyTheme();
  const palette=$('results-palette');
  if(palette&&window.LudwigPalettes){
    for(const [value,label] of Object.entries(window.LudwigPalettes.labels)){const option=document.createElement('option');option.value=value;option.textContent=label;palette.appendChild(option);}
    palette.value=window.LudwigPalettes.get();
    palette.addEventListener('change',()=>window.LudwigPalettes.set(palette.value));
    document.documentElement.style.setProperty('--result-ramp',window.LudwigPalettes.gradient());
  }
})();

/* Find any applicable setup control without disturbing the current solver.
   Targets use the existing workflow to open the step and reveal the field. */
(() => {
  const foil=document.body.dataset.workbench==="airfoil";
  if(!foil && document.body.dataset.workbench!=="aero")return;
  const header=document.querySelector(".header-meta");
  if(!header)return;
  const open=document.createElement("button");
  open.type="button";open.className="wb-find";open.textContent="Find a control";
  open.title="Jump to a setup step or setting (Ctrl + K)";
  open.setAttribute("aria-keyshortcuts","Control+k Meta+k");
  header.prepend(open);
  const dialog=document.createElement("dialog");dialog.className="wb-picker";dialog.setAttribute("aria-label","Find a control");
  dialog.innerHTML='<form method="dialog"><label>Find a control<input type="search" placeholder="Search setup, results and study tools" autocomplete="off"></label><button aria-label="Close search">Esc</button></form><div class="wb-options"></div><small>↑ ↓ to choose · Enter to open · Esc to close</small>';
  document.body.append(dialog);
  const input=dialog.querySelector("input"),list=dialog.querySelector(".wb-options");
  let items=[],index=0;
  function choices(){
    const out=[];
    const stepSelector=foil?"[data-workflow-target]":"nav [data-parameter-target]";
    for(const step of document.querySelectorAll(stepSelector)){
      if(step.disabled||step.hidden)continue;
      const name=step.dataset.workflowTarget||step.dataset.parameterTarget;
      const title=step.textContent.trim().replace(/^\d+\s*/,"");
      const panel=document.querySelector(foil?'[data-airfoil-panel="'+name+'"]':'[data-parameter-panel="'+name+'"]');
      const jump=()=>foil?window.AirfoilWorkflow.select(name):window.LudwigAeroLayout.selectParameters(name);
      out.push({title,group:"Step",jump});
      if(!panel)continue;
      const controls=panel.shadowRoot||panel;
      for(const field of controls.querySelectorAll('input[id]:not([type=hidden]),select[id],button[id]')){
        if(field.disabled||field.hidden||field.matches(":disabled")||field.type==="file")continue;
        if(panel.shadowRoot&&!field.closest("form"))continue;
        let hidden=false;
        for(let p=field;p&&p!==panel;p=p.parentElement)if(p!==controls.querySelector("#design")&&(p.hidden||p.classList.contains("hidden")))hidden=true;
        if(hidden)continue;
        const label=field.closest("label");
        const labelText=label?.querySelector("span")?.textContent||label?.firstChild?.textContent;
        const text=(field.getAttribute("aria-label")||labelText||(field.tagName==="BUTTON"?field.textContent:"")||field.id.replaceAll("-"," ")).trim();
        if(!text)continue;
        out.push({title:text.slice(0,90),group:title,keywords:field.id.replaceAll("-"," "),jump:()=>{
          jump();
          if(panel.shadowRoot)window.SectionEngineering?.showBrief();
          for(let p=field.parentElement;p&&p!==panel;p=p.parentElement)if(p.tagName==="DETAILS")p.open=true;
          requestAnimationFrame(()=>{field.scrollIntoView({block:"center"});field.focus({preventScroll:true});});
        }});
      }
    }
    return out;
  }
  function focusRow(){
    [...list.children].forEach((el,i)=>el.classList.toggle("current",i===index));
    list.children[index]?.scrollIntoView({block:"nearest"});
  }
  function select(i){const item=items[i];if(item){dialog.close();item.jump();}}
  function refresh(){
    const words=input.value.toLowerCase().trim().split(/\s+/);
    items=choices().filter(o=>words.every(w=>(o.title+" "+o.group+" "+(o.keywords||"")).toLowerCase().includes(w)));
    list.replaceChildren();index=0;
    for(const [i,item] of items.entries()){
      const b=document.createElement("button"),group=document.createElement("span");b.type="button";
      group.textContent=item.group;b.append(group,item.title);b.onclick=()=>select(i);list.append(b);
    }
    if(!items.length)list.textContent="No matching controls for this solver.";
    focusRow();
  }
  input.addEventListener("input",refresh);
  input.addEventListener("keydown",event=>{
    if(event.key==="Enter"){event.preventDefault();select(index);}
    if(items.length&&["ArrowUp","ArrowDown"].includes(event.key)){
      event.preventDefault();index=(index+(event.key==="ArrowUp"?-1:1)+items.length)%items.length;focusRow();
    }
  });
  open.onclick=()=>{
    dialog.showModal();input.value="";refresh();input.focus();
    if(foil)window.SectionEngineering?.open();
  };
  window.addEventListener("design-mounted",()=>{if(dialog.open)refresh();});
  document.addEventListener("keydown",event=>{
    if((event.ctrlKey||event.metaKey)&&event.key.toLowerCase()==="k"&&!document.querySelector("dialog[open]")){
      event.preventDefault();open.click();
    }
  });
})();
