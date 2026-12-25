import {empty,clone,atom,addAtom,removeAtom,setBond,validate,formula,parseSmiles,hydrogen,neighbors} from './chem.js';
import {autoLayout,gridPoints,snap,bondDestination} from './layout.js';
const NS='http://www.w3.org/2000/svg';
const svgEl=(tag,attrs={})=>{const e=document.createElementNS(NS,tag);for(const [k,v] of Object.entries(attrs))e.setAttribute(k,v);return e;};
const colors={C:'#233147',O:'#cf3d4d',N:'#3768be',F:'#008269',Cl:'#008269',Br:'#a65322',I:'#7042a4',S:'#a36b0e'};
export function drawMolecule(svg,g,coords,{editor=false,selected=null}={}){const root=svgEl('g',{'class':'molecule'});svg.append(root);const labels=new Set(g.atoms.filter(a=>a.el!=='C'||g.atoms.length===1).map(a=>a.id));for(const b of g.bonds){const p=coords.get(b.a),q=coords.get(b.b);if(!p||!q)continue;const dx=q.x-p.x,dy=q.y-p.y,d=Math.hypot(dx,dy)||1,ux=dx/d,uy=dy/d;const padA=labels.has(b.a)?12:0,padB=labels.has(b.b)?12:0;for(const offset of b.o===1?[0]:b.o===2?[-3,3]:[-5,0,5]){root.append(svgEl('line',{x1:p.x+ux*padA-uy*offset,y1:p.y+uy*padA+ux*offset,x2:q.x-ux*padB-uy*offset,y2:q.y-uy*padB+ux*offset,stroke:'#243449','stroke-width':2.4,'stroke-linecap':'round'}));}}
for(const a of g.atoms){const p=coords.get(a.id);if(!p)continue;if(editor&&(selected===a.id||a.el==='C'))root.append(svgEl('circle',{cx:p.x,cy:p.y,r:selected===a.id?11:3,fill:selected===a.id?'#b1e5d6':'#243449',opacity:selected===a.id?.9:.28}));if(labels.has(a.id)){const t=svgEl('text',{x:p.x,y:p.y+5,'text-anchor':'middle','font-size':15,'font-weight':650,fill:colors[a.el]||'#243449','paint-order':'stroke',stroke:'white','stroke-width':5,'stroke-linejoin':'round'});let h=Math.max(0,hydrogen(g,a.id));t.textContent=a.el==='C'?a.el:a.el+(h?'H'+(h>1?String(h).replace(/\d/g,d=>'₀₁₂₃₄₅₆₇₈₉'[d]):''):'');root.append(t);}}
return root;}
export function moleculeSVG(g,w=320,h=170){const svg=svgEl('svg',{viewBox:'0 0 '+w+' '+h,role:'img','aria-label':'Molecule '+formula(g),class:'mol-preview'});drawMolecule(svg,g,autoLayout(g,w,h));return svg;}
export class Editor{
 constructor(host,{label,onChange=()=>{}}){this.host=host;this.graph=empty();this.history=[];this.mode='bond';this.order=1;this.element='C';this.selected=null;this.pending=null;this.w=520;this.h=270;this.grid=gridPoints(this.w,this.h,28);this.edges=[];for(let i=0;i<this.grid.length;i++)for(let j=i+1;j<this.grid.length;j++){const a=this.grid[i],b=this.grid[j];if(Math.abs(Math.hypot(a.x-b.x,a.y-b.y)-28)<.15)this.edges.push([a,b]);}this.change=onChange;host.innerHTML=`
 <div class="editor-header"><div><span class="eyebrow">${label==='Starting material'?'01 / REACTANT':'02 / PRODUCT'}</span><h2>${label}</h2></div><span class="formula">Empty</span></div>
 <div class="tools" role="toolbar" aria-label="${label} drawing controls"><div class="toolgroup"><button data-mode="bond" data-order="1" title="Single bond" aria-label="Single bond">—</button><button data-mode="bond" data-order="2" title="Double bond" aria-label="Double bond">═</button><button data-mode="bond" data-order="3" title="Triple bond" aria-label="Triple bond">≡</button></div><div class="toolgroup elements">${['C','O','N','Cl','Br','F','I','S'].map(e=>'<button data-el="'+e+'" title="Set '+e+' atom">'+e+'</button>').join('')}</div><button data-mode="ring" title="Add cyclohexane ring" aria-label="Six membered ring">⬡</button><button data-mode="erase" title="Erase atom or bond" aria-label="Erase">⌫</button></div>
 <div class="canvas"><svg viewBox="0 0 520 270" role="img" aria-label="${label} hexagonal drawing grid" tabindex="0"></svg><div class="canvas-tip">Drag from an atom to preview and place a bond • Click a grid edge to start</div></div>
 <div class="editor-actions"><button data-act="undo">↶ Undo</button><button data-act="clear">Clear</button><button data-act="tidy" title="Rearrange the sketch without changing connectivity">Clean up</button><span class="valence"></span></div>
 <form class="smiles-form"><label>SMILES <input type="text" spellcheck="false" placeholder="e.g. CCO" aria-label="${label} SMILES"></label><button type="submit">Load</button></form>`;
 this.svg=host.querySelector('svg');this.input=host.querySelector('input');this.status=host.querySelector('.valence');this.svg.addEventListener('pointerdown',e=>this.down(e));this.svg.addEventListener('pointerup',e=>this.up(e));this.svg.addEventListener('pointermove',e=>this.move(e));this.svg.addEventListener('pointercancel',()=>{this.pending=null;this.render();});this.svg.addEventListener('keydown',e=>{if(e.key==='Escape'){this.selected=null;this.pending=null;this.render();}else if((e.key==='Delete'||e.key==='Backspace')&&this.selected!==null){e.preventDefault();this.save();removeAtom(this.graph,this.selected);this.selected=null;this.changed();}});
 host.querySelectorAll('[data-mode]').forEach(b=>b.onclick=()=>{this.mode=b.dataset.mode;if(b.dataset.order)this.order=+b.dataset.order;this.selected=null;this.render();});
 host.querySelectorAll('[data-el]').forEach(b=>b.onclick=()=>{this.element=b.dataset.el;this.mode='atom';this.selected=null;this.render();});
 host.querySelector('[data-act=undo]').onclick=()=>{if(this.history.length){this.graph=this.history.pop();this.selected=null;this.changed();}};host.querySelector('[data-act=clear]').onclick=()=>{this.save();this.graph=empty();this.input.value='';this.selected=null;this.changed();};
 host.querySelector('[data-act=tidy]').onclick=()=>{if(!this.graph.atoms.length)return;this.save();const pts=autoLayout(this.graph,this.w,this.h,28);for(const a of this.graph.atoms)Object.assign(a,pts.get(a.id));this.selected=null;this.changed();};
 host.querySelector('form').onsubmit=e=>{e.preventDefault();try{this.load(this.input.value);}catch(err){this.status.textContent=err.message;this.status.className='valence bad';}};
 this.render();}
 save(){this.history.push(clone(this.graph));if(this.history.length>80)this.history.shift();}
 load(s){const g=parseSmiles(s);this.save();const initial=autoLayout(g,this.w,this.h,28);for(const a of g.atoms){const p=initial.get(a.id);a.x=p.x;a.y=p.y;}this.graph=g;this.selected=null;this.input.value=s;this.changed();}
 changed(){this.render();this.change(this.graph);}
 point(e){const p=this.svg.createSVGPoint();p.x=e.clientX;p.y=e.clientY;return p.matrixTransform(this.svg.getScreenCTM().inverse());}
 nearestAtom(p){return this.graph.atoms.filter(a=>Math.hypot(a.x-p.x,a.y-p.y)<10).sort((a,b)=>Math.hypot(a.x-p.x,a.y-p.y)-Math.hypot(b.x-p.x,b.y-p.y))[0];}
 gridEdge(p){return this.edges.find(([a,c])=>{const dx=c.x-a.x,dy=c.y-a.y,t=((p.x-a.x)*dx+(p.y-a.y)*dy)/(dx*dx+dy*dy);return t>.25&&t<.75&&Math.hypot(p.x-a.x-t*dx,p.y-a.y-t*dy)<5;});}
 nearestBond(p){return this.graph.bonds.find(b=>{const a=atom(this.graph,b.a),c=atom(this.graph,b.b),dx=c.x-a.x,dy=c.y-a.y,t=((p.x-a.x)*dx+(p.y-a.y)*dy)/(dx*dx+dy*dy);return t>.16&&t<.84&&Math.hypot(p.x-a.x-t*dx,p.y-a.y-t*dy)<8;});}
 at(p){const found=this.nearestAtom(p);if(found)return found;const q=snap(p,this.grid);return this.graph.atoms.find(a=>Math.hypot(a.x-q.x,a.y-q.y)<.2)||{...q};}
 getId(p){return p.id??addAtom(this.graph,'C',p.x,p.y);}
 down(e){if(e.button!==0)return;e.preventDefault();this.svg.setPointerCapture(e.pointerId);const p=this.point(e);this.pending={p,start:this.at(p),mode:this.mode};}
 destination(start,p){return bondDestination(this.graph,start,p,this.grid,this.w,this.h,this.mode==='atom'?1:this.order);}
 move(e){const p=this.point(e);if(this.pending&&['bond','atom'].includes(this.mode)){
  if(Math.hypot(p.x-this.pending.p.x,p.y-this.pending.p.y)>5)this.pending.to=this.destination(this.pending.start,p);
  else this.pending.to=null;
  this.render();
 }}
 up(e){if(!this.pending)return;const p=this.point(e),{p:start,start:origin}=this.pending;this.pending=null;const drag=Math.hypot(start.x-p.x,start.y-p.y)>5;const a=this.nearestAtom(p),b=this.nearestBond(p);
 if(drag&&['bond','atom'].includes(this.mode)){
   const dest=this.destination(origin,p);
   if(!dest||origin.id===dest.id&&origin.id!==undefined){this.render();return;}
   this.save();const x=this.getId(origin),y=dest.id??addAtom(this.graph,this.mode==='atom'?this.element:'C',dest.x,dest.y);
   const order=this.mode==='atom'?1:this.order;setBond(this.graph,x,y,order);
   if(hydrogen(this.graph,x)<0||hydrogen(this.graph,y)<0){this.graph=this.history.pop();this.render();return;}
   this.selected=null;this.changed();return;
 }
 if(this.mode==='erase'){if(a||b){this.save();if(a)removeAtom(this.graph,a.id);else setBond(this.graph,b.a,b.b,0);this.selected=null;this.changed();}else this.render();return;}
 if(this.mode==='atom'){this.save();if(a)a.el=this.element;else{const t=this.at(p);if(t.id!==undefined)atom(this.graph,t.id).el=this.element;else addAtom(this.graph,this.element,t.x,t.y);}this.selected=null;this.changed();return;}
 if(this.mode==='ring'){this.save();const center=p,ids=[];for(let i=0;i<6;i++){const t=(60*i-90)*Math.PI/180;const pos=this.at({x:center.x+28*Math.cos(t),y:center.y+28*Math.sin(t)});const id=this.getId(pos);ids.push(id);}if(new Set(ids).size===6)for(let i=0;i<6;i++)setBond(this.graph,ids[i],ids[(i+1)%6],1);else this.graph=this.history.pop();this.selected=null;this.changed();return;}

 if(b&&!a){this.save();setBond(this.graph,b.a,b.b,this.order);this.selected=null;this.changed();return;}
 const edge=this.selected===null&&!a?this.gridEdge(p):null;if(edge){this.save();const x=this.getId(this.at(edge[0])),y=this.getId(this.at(edge[1]));setBond(this.graph,x,y,this.order);this.changed();return;}
 const dest=this.at(p);if(this.selected!==null){this.save();const y=this.getId(dest);if(this.selected!==y)setBond(this.graph,this.selected,y,this.order);this.selected=null;this.changed();}else{if(dest.id===undefined){this.save();this.selected=this.getId(dest);this.changed();}else{this.selected=dest.id;this.render();}}}
 render(){this.svg.replaceChildren();const grid=svgEl('g',{'stroke':'#dce4eb','stroke-width':.8});for(const [p,q] of this.edges)grid.append(svgEl('line',{x1:p.x,y1:p.y,x2:q.x,y2:q.y}));this.svg.append(grid);drawMolecule(this.svg,this.graph,new Map(this.graph.atoms.map(a=>[a.id,a])),{editor:true,selected:this.selected});if(this.pending?.to){const a=this.pending.start,b=this.pending.to,dx=b.x-a.x,dy=b.y-a.y,d=Math.hypot(dx,dy)||1,ux=dx/d,uy=dy/d;
 const order=this.mode==='atom'?1:this.order,group=svgEl('g',{'class':'ghost-bond','pointer-events':'none'});
 const el=this.mode==='atom'?this.element:'C';
 for(const offset of order===1?[0]:order===2?[-3,3]:[-5,0,5])group.append(svgEl('line',{x1:a.x-uy*offset,y1:a.y+ux*offset,x2:b.x-ux*(el==='C'?0:10)-uy*offset,y2:b.y-uy*(el==='C'?0:10)+ux*offset,stroke:'#a4aebc','stroke-width':2.4,'stroke-linecap':'round'}));
 if(b.id===undefined&&el!=='C'){const t=svgEl('text',{x:b.x,y:b.y+5,'text-anchor':'middle',fill:'#9da6b3','font-size':15,'font-weight':650});t.textContent=el;group.append(t);}else group.append(svgEl('circle',{cx:b.x,cy:b.y,r:3,fill:'#a4aebc'}));
 this.svg.append(group);}
 const err=validate(this.graph);this.host.querySelector('.formula').textContent=this.graph.atoms.length?formula(this.graph):'Empty';this.status.textContent=this.graph.atoms.length?(err||'Valid structure'):'No atoms';this.status.className='valence '+(this.graph.atoms.length&&!err?'good':this.graph.atoms.length?'bad':'');this.host.querySelectorAll('.tools button').forEach(b=>{const active=(b.dataset.mode===this.mode&&(!b.dataset.order||+b.dataset.order===this.order))||(this.mode==='atom'&&b.dataset.el===this.element);b.classList.toggle('active',!!active);b.setAttribute('aria-pressed',!!active);});}
}
