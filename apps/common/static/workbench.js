/* Shared by every page: the colour theme, the header's search, help and theme buttons, the result palette selector,
   and choices drawn as a row of buttons. */
(() => {
  'use strict';
  const $=id=>document.getElementById(id);
  const icons={
    search:'<circle cx="8" cy="8" r="5"/><path d="m12 12 4 4"/>',
    help:'<circle cx="9" cy="9" r="7"/><path d="M7 7a2 2 0 1 1 2.6 1.9c-.4.2-.6.5-.6 1v.4M9 12.8v.1"/>',
    dark:'<path d="M15 10.5A6.5 6.5 0 0 1 7.5 3 6.5 6.5 0 1 0 15 10.5Z"/>',
    light:'<circle cx="9" cy="9" r="3.2"/><path d="M9 1.5v2M9 14.5v2M1.5 9h2M14.5 9h2M3.700 3.700l1.400 1.400M12.900 12.900l1.400 1.400M3.700 14.300l1.400-1.400M12.900 5.100l1.400-1.400"/>'};
  const icon=name=>`<svg viewBox="0 0 18 18" aria-hidden="true">${icons[name]}</svg>`;
  // The theme: the saved choice, else dark ("auto", saved by earlier versions, follows the system). One button switches it;
  // the pages redraw on the event.
  const system=window.matchMedia?.('(prefers-color-scheme: light)');
  function saved(){try{return localStorage.getItem('airfoil-theme');}catch{return null;}}
  function theme(){const choice=saved();return ['light','dark'].includes(choice)?choice:choice==='auto'&&system?.matches?'light':'dark';}
  let button;
  function applyTheme(){
    const now=theme(),changed=document.documentElement.dataset.theme!==now;
    document.documentElement.dataset.theme=now;
    if(button){const other=now==='dark'?'light':'dark';button.innerHTML=icon(other);button.title=`Switch to the ${other} theme`;button.setAttribute('aria-label',button.title);}
    if(changed)window.dispatchEvent(new Event('workbench-theme'));
  }
  const tools=document.querySelector('.header-tools');
  function headerButton(name,title,action){
    const node=document.createElement('button');node.type='button';node.className='icon-button';node.innerHTML=icon(name);
    node.title=title;node.setAttribute('aria-label',title);node.addEventListener('click',action);tools.append(node);return node;
  }
  if(tools){
    if(['airfoil','aero'].includes(document.body.dataset.workbench)){      // the other pages have no settings to find
      headerButton('search','Find a setting (Ctrl+K)',()=>window.dispatchEvent(new Event('workbench-find')));
      headerButton('help','How to use this page',()=>window.dispatchEvent(new Event('workbench-help')));
    }
    button=headerButton('light','',()=>{const other=theme()==='dark'?'light':'dark';try{localStorage.setItem('airfoil-theme',other);}catch{}applyTheme();});
  }
  system?.addEventListener?.('change',applyTheme);
  window.addEventListener('storage',event=>{if(event.key==='airfoil-theme')applyTheme();});
  applyTheme();

  const palette=$('results-palette');
  if(palette&&window.LudwigPalettes){
    for(const [value,label] of Object.entries(window.LudwigPalettes.labels)){const option=document.createElement('option');option.value=value;option.textContent=label;palette.appendChild(option);}
    palette.value=window.LudwigPalettes.get();
    palette.addEventListener('change',()=>window.LudwigPalettes.set(palette.value));
    document.documentElement.style.setProperty('--result-ramp',window.LudwigPalettes.gradient());
  }

  // <select data-segmented> is shown as a row of buttons. The select stays the one place that holds the value, so the
  // page scripts read it, set it and listen to it as they do any other.
  for(const select of document.querySelectorAll('select[data-segmented]')){
    const host=document.createElement('div');host.className='segmented segmented-host';host.setAttribute('role','group');
    host.setAttribute('aria-label',select.getAttribute('aria-label')||'');
    select.after(host);select.hidden=true;
    const native=Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype,'value');
    let drawn='';
    function draw(){
      const options=[...select.options].filter(option=>!option.hidden),key=JSON.stringify(options.map(option=>[option.value,option.textContent,option.disabled,option.title]));
      if(key!==drawn){
        drawn=key;
        host.replaceChildren(...options.map(option=>{
          const node=document.createElement('button');node.type='button';node.dataset.value=option.value;node.textContent=option.textContent;node.disabled=option.disabled;node.title=option.title;
          node.addEventListener('click',()=>{if(select.value===option.value)return;select.value=option.value;select.dispatchEvent(new Event('change',{bubbles:true}));});
          return node;
        }));
      }
      for(const node of host.children)node.setAttribute('aria-pressed',String(node.dataset.value===native.get.call(select)));
    }
    Object.defineProperty(select,'value',{configurable:true,get(){return native.get.call(select);},set(value){native.set.call(select,value);draw();}});
    select.addEventListener('change',draw);
    new MutationObserver(draw).observe(select,{childList:true,subtree:true,attributes:true,characterData:true});
    draw();
  }
})();

/* In a narrow window the results stand under the set-up: a run that is opened or started brings them into view. */
window.addEventListener('workbench-show-results',()=>{
  if(window.matchMedia?.('(max-width:900px)').matches)document.querySelector('.stage')?.scrollIntoView({block:'start'});
});

/* A long note shows its first lines; a click, Enter or Space opens the rest. A note that limits what a result may be
   used for is never cut. */
(() => {
  if(typeof ResizeObserver!=='function')return;
  function fit(note){
    if(!note.offsetParent)return;                            // hidden: measured when it is shown
    const open=note.classList.contains('is-open');
    note.classList.remove('is-open','is-short');
    const cut=!/not validated|unvalidated|diagnostic only/i.test(note.textContent)&&note.scrollHeight>note.clientHeight+2;
    note.classList.toggle('is-short',!cut);note.classList.toggle('is-open',cut&&open);
    if(cut){note.tabIndex=0;note.setAttribute('role','button');note.setAttribute('aria-expanded',String(open));note.title='Click to read all of it';}
    else for(const name of ['tabindex','role','aria-expanded','title'])note.removeAttribute(name);
  }
  const toggle=note=>{if(!note.classList.contains('is-short'))note.setAttribute('aria-expanded',String(note.classList.toggle('is-open')));};
  const sizes=new ResizeObserver(entries=>{for(const entry of entries)fit(entry.target);});
  const words=new MutationObserver(records=>{for(const note of new Set(records.map(record=>record.target.nodeType===1?record.target:record.target.parentElement))){const host=note?.closest('.clamped');if(host){host.classList.remove('is-open');fit(host);}}});
  for(const note of document.querySelectorAll('.clamped')){
    note.addEventListener('click',()=>toggle(note));
    note.addEventListener('keydown',event=>{if(['Enter',' '].includes(event.key)){event.preventDefault();toggle(note);}});
    sizes.observe(note);words.observe(note,{childList:true,characterData:true,subtree:true});
  }
})();

/* Find any setting of the selected solver by name: opens its section and puts the cursor in it. */
(() => {
  const foil=document.body.dataset.workbench==='airfoil';
  if(!foil&&document.body.dataset.workbench!=='aero')return;
  const dialog=document.createElement('dialog');dialog.className='wb-picker';dialog.setAttribute('aria-label','Find a setting');
  dialog.innerHTML='<form method="dialog"><input type="search" aria-label="Find a setting" placeholder="Find a setting: angle, mesh, GPU…" autocomplete="off"></form><div class="wb-options"></div><small>↑ ↓ to choose · Enter to open · Esc to close</small>';
  document.body.append(dialog);
  const input=dialog.querySelector('input'),list=dialog.querySelector('.wb-options');
  let items=[],index=0;
  const shown=(field,root)=>{
    for(let node=field;node&&node!==root;node=node.parentElement)if(node.hidden||node.classList.contains('hidden'))return false;
    return true;
  };
  function nameOf(field){
    const label=field.closest('label'),span=label?.querySelector('span');
    const text=field.getAttribute('aria-label')||(span?[...span.childNodes].filter(node=>node.nodeType===3||!node.matches?.('button')).map(node=>node.textContent).join(''):label?.firstChild?.textContent)||
      (field.tagName==='BUTTON'?field.textContent:'')||field.id.replaceAll('-',' ');
    return text.trim();
  }
  function choices(){
    const out=[],design=foil&&document.body.classList.contains('show-engineering');
    const add=(root,group,open)=>{
      for(const field of root.querySelectorAll('input[id]:not([type=hidden]),select[id],button[id]')){
        if(field.disabled||field.matches(':disabled')||field.type==='file'||!shown(field,root))continue;
        const title=nameOf(field);if(!title)continue;
        out.push({title:title.slice(0,90),group,keywords:field.id.replaceAll('-',' '),jump:()=>{
          open();
          for(let node=field.parentElement;node&&node!==root.parentNode;node=node.parentElement)if(node.tagName==='DETAILS')node.open=true;
          requestAnimationFrame(()=>{field.scrollIntoView({block:'center'});field.focus({preventScroll:true});});
        }});
      }
    };
    if(design){
      const root=document.getElementById('engineering-workspace').shadowRoot;
      for(const form of root?.querySelectorAll('form')||[])add(form,'Design brief',()=>window.SectionEngineering?.showBrief());
      return out;
    }
    const solver=document.querySelector('.solver-choice');if(solver)add(solver,'Solver',()=>{});
    for(const section of document.querySelectorAll('.setup-section')){
      if(section.hidden)continue;
      const title=section.querySelector('.section-title')?.textContent||'';
      const open=()=>{section.open=true;section.dispatchEvent(new CustomEvent('workbench-reveal',{bubbles:true}));};   // a pane that is closed shows itself
      out.push({title,group:'Section',jump:()=>{open();section.scrollIntoView({block:'start'});}});
      add(section.querySelector('.section-body'),title,open);
    }
    return out;
  }
  function focusRow(){
    [...list.children].forEach((node,i)=>node.classList.toggle('current',i===index));
    list.children[index]?.scrollIntoView({block:'nearest'});
  }
  function select(i){const item=items[i];if(item){dialog.close();item.jump();}}
  function refresh(){
    const words=input.value.toLowerCase().trim().split(/\s+/);
    items=choices().filter(item=>words.every(word=>(item.title+' '+item.group+' '+(item.keywords||'')).toLowerCase().includes(word)));
    list.replaceChildren();index=0;
    for(const [i,item] of items.entries()){
      const row=document.createElement('button'),group=document.createElement('span');row.type='button';
      group.textContent=item.group;row.append(group,item.title);row.onclick=()=>select(i);list.append(row);
    }
    if(!items.length)list.textContent='No setting of this solver has that name.';
    focusRow();
  }
  input.addEventListener('input',refresh);
  input.addEventListener('keydown',event=>{
    if(event.key==='Enter'){event.preventDefault();select(index);}
    if(items.length&&['ArrowUp','ArrowDown'].includes(event.key)){
      event.preventDefault();index=(index+(event.key==='ArrowUp'?-1:1)+items.length)%items.length;focusRow();
    }
  });
  function open(){if(document.querySelector('dialog[open]'))return;dialog.showModal();input.value='';refresh();input.focus();}
  window.addEventListener('workbench-find',open);
  window.addEventListener('design-mounted',()=>{if(dialog.open)refresh();});
  document.addEventListener('keydown',event=>{
    if((event.ctrlKey||event.metaKey)&&event.key.toLowerCase()==='k'){event.preventDefault();open();}
  });
})();
