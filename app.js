import {Editor,moleculeSVG} from './editor.js';
import {rules,conditionsFor} from './reactions.js';
import {findRoute} from './search.js';
import {clone,formula,validate} from './chem.js';
const $=s=>document.querySelector(s);
const results=$('#results'),search=$('#search'),depth=$('#depth');
let currentController=null,version=0,active=new Set(rules.map(r=>r.id)),lastResult=null;
const start=new Editor($('#start-editor'),{label:'Starting material',onChange:invalidate}),target=new Editor($('#target-editor'),{label:'Target product',onChange:invalidate});
const examples=[['C=C','CC(=O)O'],['C1=CCCCC1','O=C1CCCCC1'],['CCC=O','CCC(O)C'],['CC(=O)OC','CCO'],['CC(=O)CCC','CC(O)C(Br)CC']];
function invalidate(){version++;currentController?.abort();search.disabled=false;search.innerHTML='Find synthesis <span>→</span>';lastResult=null;results.innerHTML='<div class="results-head"><div><span class="eyebrow">03 / ROUTE</span><h2>Synthesis pathway</h2></div><span class="pill">Ready to explore</span></div><div class="empty-results"><div class="empty-icon">⬡ <span>···</span> ⬡</div><strong>Ready to search</strong><p>Find a synthesis to explore the selected structures.</p></div>';}
function header(status){results.replaceChildren();const h=document.createElement('div');h.className='results-head';h.innerHTML='<div><span class="eyebrow">03 / ROUTE</span><h2>Synthesis pathway</h2></div><span class="pill"></span>';h.lastElementChild.textContent=status;results.append(h);}
function message(title,subtitle,loading=false){const e=document.createElement('div');e.className='empty-results';const h=document.createElement('strong');h.textContent=title;const p=document.createElement('p');p.textContent=subtitle;e.append(h,p);if(loading){const bar=document.createElement('div');bar.className='loading-bar';e.append(bar);}results.append(e);}
function preview(g){const el=document.createElement('div');el.className='preview';el.append(moleculeSVG(g));const m=document.createElement('small');m.textContent=formula(g);el.append(m);return el;}
function make(tag,cls,text){const e=document.createElement(tag);if(cls)e.className=cls;if(text!==undefined)e.textContent=text;return e;}
function render(r,selected=0,jump=false){
 lastResult=r;if(r.status==='cancelled')return;
 const all=r.routes||[r.steps||[]],steps=all[selected]||[];
 header(r.status==='found'?(all.length>1?'Route '+(selected+1)+' of '+all.length:'Route found'):r.status==='bounded'?'Search limit reached':r.status==='unsupported-target'?'Check target structure':'No modeled route');
 const metrics=document.createElement('div');metrics.className='route-summary';
 for(const [val,label] of [...(r.status==='found'?[[steps.length,'steps']]:[]),[r.visited,'structures explored'],[(r.elapsed/1000).toFixed(2)+' s','search time']]){const m=make('div','metric');m.append(make('strong','',val),document.createTextNode(label));metrics.append(m);}results.append(metrics);
 if(r.status==='found'&&steps.length){
  const route=make('div','route');
  steps.forEach((s,i)=>{
   const d=make('div','step');d.tabIndex=-1;
   const num=make('div','step-num',String(i+1).padStart(2,'0'));
   const info=make('div','reaction-name');
   const guide=conditionsFor(s);
   for(const [tag,cls,t] of [['span','type',s.rule.family],['div','',s.rule.name],['span','arrow','⟶'],['p','',s.rule.description]])info.append(make(tag,cls,t));
   const reagent=make('div','reagent-card');
   reagent.append(make('span','reagent-kicker','EXAMPLE REAGENTS & CONDITIONS'),make('strong','reagent-value',guide.reagents),make('p','reagent-note',guide.note));
   if(guide.reference){const link=make('a','reagent-source','Reaction reference ↗');link.href=guide.reference;link.target='_blank';link.rel='noopener';reagent.append(link);}
   info.append(reagent);d.append(num,preview(s.before),info,preview(s.after));route.append(d);
  });
  results.append(route);
  const copy=make('button','secondary route-copy','Copy route summary');
  copy.onclick=async()=>{const text=steps.map((s,i)=>{const guide=conditionsFor(s);return (i+1)+'. '+formula(s.before)+' → '+formula(s.after)+' | '+s.rule.name+'\n   '+guide.reagents+'\n   '+guide.note;}).join('\n');
   try{await navigator.clipboard.writeText(text);copy.textContent='Copied!';}catch{const t=document.createElement('textarea');t.value=text;results.append(t);t.select();copy.textContent='Select and copy text below';}};
  results.append(copy);
  if(all.length>1){
   const details=make('details','alternatives');
   const toggle=make('summary','alternative-toggle');
   toggle.append(make('span','', 'View alternative routes ('+(all.length-1)+')'),make('span','alternative-chevron','⌄'));
   details.append(toggle,make('p','alternative-hint','Select a route to show its full pathway above.'));
   all.forEach((alt,index)=>{
    if(index===selected)return;
    const card=make('button','alternative-card');card.type='button';
    card.setAttribute('aria-label','Show route '+(index+1)+', '+alt.length+' steps: '+alt.map(s=>conditionsFor(s).short).join(', '));
    const meta=make('span','alt-meta');meta.append(make('strong','', 'Route '+(index+1)),make('small','',alt.length+' '+(alt.length===1?'step':'steps')));
    const chain=make('span','alt-chain');
    if(alt.length>4)chain.classList.add('alt-chain-long');
    const mini=g=>{
      const node=make('span','alt-molecule');
      node.title=formula(g);
      node.append(moleculeSVG(g,190,130));
      return node;
    };
    if(alt.length)chain.append(mini(alt[0].before));
    alt.forEach(s=>{
      const transition=make('span','alt-transition');
      const label=conditionsFor(s).short;
      const arrow=make('span','alt-arrow');
      arrow.title=s.rule.name;
      arrow.append(make('span','alt-arrow-glyph','⟶'),make('span','alt-reaction-label',label));
      transition.append(arrow,mini(s.after));
      chain.append(transition);
    });
    card.append(meta,chain,make('span','alt-launch','↗'));card.addEventListener('click',()=>render(r,index,true));details.append(card);
   });
   results.append(details);
  }
  if(jump){requestAnimationFrame(()=>{const first=route.firstElementChild;if(first){first.focus({preventScroll:true});first.scrollIntoView({behavior:matchMedia('(prefers-reduced-motion: reduce)').matches?'instant':'smooth',block:'start'});}});}
 }else if(r.status==='unsupported-target'){const a=r.advisories[0];message(a.title,a.description);const ref=make('a','diagnostic-link','Read about halohydrin formation (OpenStax) ↗');ref.href=a.reference;ref.target='_blank';ref.rel='noopener';results.append(ref);
 }else if(r.status==='found'){message('Starting material already matches the target.','No transformations are necessary.');}
 else{message(r.status==='bounded'?'The search reached its exploration budget.':'No route was found within this model.', 'Try more steps, more reaction rules, or a simpler intermediate. A missing route does not mean a real-world synthesis is impossible.');}
 const w=make('p','result-warning','A route is a graph-based educational hypothesis, not a validated procedure. Reagent examples describe reaction classes, not verified conditions for your exact substrate. Selectivity, stereochemistry and compatibility require independent verification. '+(r.alternativesLimited&&r.status==='found'?'Additional alternatives may exist beyond the search budget.':''));results.append(w);
}
search.onclick=async()=>{const a=validate(start.graph),b=validate(target.graph);header('Checking input');if(a||b){message(a?'Starting material: '+a:'Target product: '+b,'Correct the drawing or enter a supported SMILES string.');return;}if(!active.size){message('No reactions enabled','Enable at least one rule in the reaction library.');return;}const id=++version;currentController?.abort();currentController=new AbortController();search.disabled=true;search.textContent='Searching…';header('Searching');message('Exploring reaction network…','Comparing distinct molecular graphs.',true);try{const r=await findRoute(clone(start.graph),clone(target.graph),{maxSteps:+depth.value,maxRoutes:4,enabled:rules.filter(r=>active.has(r.id)),signal:currentController.signal,onProgress:p=>{if(id===version){const line=results.querySelector('.empty-results p');if(line)line.textContent=p.visited+' unique structures · depth '+p.depth+(p.found?' · comparing routes':'');}}});if(id===version)render(r);}catch(e){if(id===version){header('Search error');message(e.message,'Check the structures and try again.');}}finally{if(id===version||currentController.signal.aborted){search.disabled=false;search.innerHTML='Find synthesis <span>→</span>';}}};
document.querySelectorAll('[data-example]').forEach(b=>b.onclick=()=>{const [a,c]=examples[+b.dataset.example];start.load(a);target.load(c);});
$('#swap').onclick=()=>{const a=clone(start.graph),b=clone(target.graph),s=start.input.value,t=target.input.value;start.save();target.save();start.graph=b;target.graph=a;start.input.value=t;target.input.value=s;start.selected=target.selected=null;start.changed();target.changed();};
depth.onchange=invalidate;
function drawRules(){const list=$('#rule-list');list.replaceChildren();for(const family of [...new Set(rules.map(r=>r.family))]){const h=document.createElement('div');h.className='family-title';h.textContent=family;list.append(h);for(const r of rules.filter(x=>x.family===family)){const label=document.createElement('label');label.className='rule-row';const c=document.createElement('input');c.type='checkbox';c.checked=active.has(r.id);c.onchange=()=>{if(c.checked)active.add(r.id);else active.delete(r.id);$('#enabled-count').textContent=active.size+' rules enabled';invalidate();};const t=document.createElement('span');const b=document.createElement('strong');b.textContent=r.name;const s=document.createElement('small');s.textContent=r.description;t.append(b,s);label.append(c,t);list.append(label);}}}
$('#rule-count').textContent=rules.length;$('#enabled-count').textContent=rules.length+' rules enabled';$('#open-rules').onclick=()=>{drawRules();$('#library').showModal();};$('#close-rules').onclick=$('#done-rules').onclick=()=>$('#library').close();$('#all-rules').onclick=()=>{active=new Set(rules.map(r=>r.id));$('#enabled-count').textContent=rules.length+' rules enabled';drawRules();invalidate();};
