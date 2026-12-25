import {neighbors,atom} from './chem.js';
const TAU=Math.PI*2;
export function gridPoints(w,h,s=27){const p=[];const dx=Math.sqrt(3)*s;for(let row=-1;row<h/(1.5*s)+2;row++)for(let col=-2;col<w/dx+2;col++){const cx=col*dx+(row%2?dx/2:0)+w/2%dx,cy=row*1.5*s+h/2%(1.5*s);for(let i=0;i<6;i++){const a=(60*i-90)*Math.PI/180,x=cx+s*Math.cos(a),y=cy+s*Math.sin(a);if(x>8&&x<w-8&&y>8&&y<h-8&&!p.some(t=>Math.hypot(t.x-x,t.y-y)<.2))p.push({x,y});}}return p;}
// A single simple ring is the degree-two core after peeling off terminal branches.
function ringCore(g){const core=new Set(g.atoms.map(a=>a.id));let change=true;while(change){change=false;for(const id of [...core])if(neighbors(g,id).filter(n=>core.has(n.id)).length<2){core.delete(id);change=true;}}
 if(core.size<3||[...core].some(id=>neighbors(g,id).filter(n=>core.has(n.id)).length!==2))return [];
 const start=[...core].sort((a,b)=>neighbors(g,b).length-neighbors(g,a).length||a-b)[0],cycle=[start];let prev=null,cur=start;while(true){const n=neighbors(g,cur).find(n=>core.has(n.id)&&n.id!==prev);if(!n||n.id===start)break;if(cycle.includes(n.id))return [];cycle.push(n.id);prev=cur;cur=n.id;}return cycle.length===core.size?cycle:[];}
export function autoLayout(g,w=450,h=250,bondLength=42){if(!g.atoms.length)return new Map();const coords=new Map(),placed=new Set(),root=g.atoms.find(a=>neighbors(g,a.id).length===1)||g.atoms[0];const length=bondLength;const cycle=ringCore(g),fixed=new Set(cycle);
// Lay out tree branches around the incoming bond, preserving trigonal/linear geometry
// and giving four-coordinate atoms four distinct directions in the 2-D projection.
function visit(id,heading){const p=coords.get(id),parent=neighbors(g,id).filter(n=>placed.has(n.id));
 const children=neighbors(g,id).filter(n=>!placed.has(n.id)).sort((a,b)=>(atom(g,b.id).el==='C')-(atom(g,a.id).el==='C')||a.id-b.id);
 const degree=parent.length+children.length;
 const linear=neighbors(g,id).some(n=>n.o===3)||neighbors(g,id).filter(n=>n.o===2).length===2;
 let angles;
 if(fixed.has(id))angles=children.length===1?[heading]:[heading-Math.PI/5,heading+Math.PI/5];
 else if(!parent.length)angles=children.map((_,i)=>heading+TAU*i/Math.max(degree,1));
 else {const back=Math.atan2(coords.get(parent[0].id).y-p.y,coords.get(parent[0].id).x-p.x);
 if(degree===2)angles=[linear?back+Math.PI:back+(Math.sin(back)>0? -2*Math.PI/3:2*Math.PI/3)];
 else angles=children.map((_,i)=>back+TAU*(i+1)/degree);
 // Prefer the carbon backbone progressing to the right.
 angles.sort((a,b)=>Math.cos(b)-Math.cos(a));}
 children.forEach((ch,i)=>{if(placed.has(ch.id))return;let a=angles[i]??heading;const options=[0,Math.PI/6,-Math.PI/6,Math.PI/3,-Math.PI/3];
 for(const offset of options){const t=a+offset,test={x:p.x+length*Math.cos(t),y:p.y+length*Math.sin(t)};if(![...coords.values()].some(q=>Math.hypot(q.x-test.x,q.y-test.y)<length*.72)){a=t;break;}}
 coords.set(ch.id,{x:p.x+length*Math.cos(a),y:p.y+length*Math.sin(a)});placed.add(ch.id);visit(ch.id,a);});}
if(cycle.length){const radius=length/(2*Math.sin(Math.PI/cycle.length));for(let i=0;i<cycle.length;i++){const theta=-Math.PI/2+TAU*i/cycle.length;coords.set(cycle[i],{x:radius*Math.cos(theta),y:radius*Math.sin(theta)});placed.add(cycle[i]);}for(let i=0;i<cycle.length;i++)visit(cycle[i],-Math.PI/2+TAU*i/cycle.length);}
else{coords.set(root.id,{x:0,y:0});placed.add(root.id);visit(root.id,0);}
// Relax all edges toward the same bond length and separate overlaps. Keep deterministic initial arrangement.
for(let pass=0;pass<45;pass++){for(const b of g.bonds){const a=coords.get(b.a),c=coords.get(b.b);if(!a||!c)continue;const dx=c.x-a.x,dy=c.y-a.y,d=Math.hypot(dx,dy)||1,force=(d-length)*.11;if(!fixed.has(b.a)){a.x+=dx/d*force;a.y+=dy/d*force;}if(!fixed.has(b.b)){c.x-=dx/d*force;c.y-=dy/d*force;}}for(let i=0;i<g.atoms.length;i++)for(let j=i+1;j<g.atoms.length;j++){const a=coords.get(g.atoms[i].id),b=coords.get(g.atoms[j].id);if(!a||!b)continue;let dx=b.x-a.x,dy=b.y-a.y,d=Math.hypot(dx,dy)||.1;if(d<length*.78){const f=(length*.78-d)*.12;if(!fixed.has(g.atoms[i].id)){a.x-=dx/d*f;a.y-=dy/d*f;}if(!fixed.has(g.atoms[j].id)){b.x+=dx/d*f;b.y+=dy/d*f;}}}}
const all=[...coords.values()],minX=Math.min(...all.map(p=>p.x)),maxX=Math.max(...all.map(p=>p.x)),minY=Math.min(...all.map(p=>p.y)),maxY=Math.max(...all.map(p=>p.y)),scale=Math.min(bondLength===28?1:1.3,(w-66)/Math.max(1,maxX-minX),(h-58)/Math.max(1,maxY-minY));for(const p of all){p.x=(p.x-(minX+maxX)/2)*scale+w/2;p.y=(p.y-(minY+maxY)/2)*scale+h/2;}return coords;}
export function snap(p,points,used=[]){return points.filter(q=>!used.some(r=>Math.hypot(r.x-q.x,r.y-q.y)<.2)).reduce((best,q)=>!best||Math.hypot(p.x-q.x,p.y-q.y)<Math.hypot(p.x-best.x,p.y-best.y)?q:best,null);}

// Relative directional snapping, independent of the honeycomb's global vertices.
// A fourth substituent is placed in an open angular sector, not on top of a bond.
export function bondDestination(g,start,p,grid,w=520,h=270,order=1){
 const L=28,dist=(a,b)=>Math.hypot(a.x-b.x,a.y-b.y),TAU=2*Math.PI;
 const nearest=g.atoms.filter(a=>a.id!==start.id).sort((a,b)=>dist(a,p)-dist(b,p))[0];
 if(nearest&&dist(nearest,p)<9)return nearest;
 const adj=start.id===undefined?[]:neighbors(g,start.id).map(n=>({...n,...atom(g,n.id)}));
 const ref=Math.atan2(p.y-start.y,p.x-start.x),delta=(a,b)=>Math.abs(Math.atan2(Math.sin(a-b),Math.cos(a-b)));
 const occupied=adj.map(a=>Math.atan2(a.y-start.y,a.x-start.x));
 let angles=[];
 if(occupied.length===1&& (adj[0].o===3||order===3||(adj[0].o===2&&order===2)))angles=[occupied[0]+Math.PI];
 else if(occupied.length===1)angles=[occupied[0]+TAU/3,occupied[0]-TAU/3];
 else if(occupied.length===2&&order===1&&adj.every(a=>a.o===1)){
   const a=occupied.slice().sort((x,y)=>x-y);
   const gaps=[{angle:(a[0]+a[1])/2,gap:a[1]-a[0]},{angle:(a[1]+a[0]+TAU)/2,gap:a[0]+TAU-a[1]}];
   angles=gaps.filter(x=>x.gap>=Math.PI*.70).map(x=>x.angle);
   if(!angles.length)angles=[gaps.sort((a,b)=>b.gap-a.gap)[0].angle];
 } else if(occupied.length>=2){
   const a=occupied.slice().sort((x,y)=>x-y);
   angles=a.map((v,i)=>{const end=i+1<a.length?a[i+1]:a[0]+TAU;return {angle:(end+v)/2,gap:end-v};}).filter(x=>x.gap>=Math.PI/2-.03).map(x=>x.angle);
 } else angles=Array.from({length:6},(_,i)=>Math.PI/6+i*Math.PI/3);
 if(!angles.length)return null;
 const candidates=angles.map(angle=>({angle,x:start.x+L*Math.cos(angle),y:start.y+L*Math.sin(angle)}))
   .filter(q=>q.x>13&&q.x<w-13&&q.y>13&&q.y<h-22&&!g.atoms.some(a=>a.id!==start.id&&dist(a,q)<13));
 candidates.sort((a,b)=>delta(a.angle,ref)-delta(b.angle,ref));
 return candidates[0]||null;
}
