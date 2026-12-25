import {validate,isomorphic,uniquePush,formula} from './chem.js';
import {rules,products,targetAdvisories} from './reactions.js';
// Breadth-first traversal guarantees the shortest path in the modeled network only
// if the state/time bounds have not been reached. Molecule identity uses graph isomorphism.
export async function findRoute(start,target,{maxSteps=5,maxStates=6500,maxMs=3500,enabled=rules,onProgress=()=>{},signal}={}){
  for(const [label,g] of [['Starting material',start],['Target',target]]){const err=validate(g);if(err)throw Error(label+': '+err);}
  const t0=performance.now();if(isomorphic(start,target))return {status:'found',steps:[],visited:1,elapsed:0};
  const advisories=targetAdvisories(target);
  if(advisories.length)return {status:'unsupported-target',advisories,visited:0,elapsed:performance.now()-t0};
  // Rank each breadth-first layer by elemental and local bond-pattern similarity.
  // This improves exploration order under a budget without skipping graph states.
  const profile=g=>{const bins={};const add=k=>bins[k]=(bins[k]||0)+1;
    for(const a of g.atoms)add(a.el);
    const byId=new Map(g.atoms.map(a=>[a.id,a.el]));
    for(const b of g.bonds)add([byId.get(b.a),byId.get(b.b)].sort().join('-')+':'+b.o);
    return bins;};
  const targetProfile=profile(target);
  const score=g=>{const p=profile(g);return [...new Set([...Object.keys(p),...Object.keys(targetProfile)])].reduce((sum,k)=>sum+Math.abs((p[k]||0)-(targetProfile[k]||0)),0);};
  const seen=new Map();uniquePush(seen,start);
  const queue=[{graph:start,parent:-1,rule:null,depth:0}];let cursor=0,visited=1,limit=false,layerEnd=1;
  const atomCap=Math.min(22,Math.max(start.atoms.length,target.atoms.length)+2);
  while(cursor<queue.length){
    if(signal?.aborted)return {status:'cancelled',visited,elapsed:performance.now()-t0};
    if(visited>=maxStates||performance.now()-t0>maxMs){limit=true;break;}
    if(cursor===layerEnd){const layer=queue.slice(cursor).sort((a,b)=>a.score-b.score);queue.splice(cursor,queue.length-cursor,...layer);layerEnd=queue.length;}
    const idx=cursor++,node=queue[idx];
    if(node.depth>=maxSteps)continue;
    for(const {graph,rule} of products(node.graph,enabled)){
      if(graph.atoms.length>atomCap)continue;
      if(!uniquePush(seen,graph))continue;
      const next={graph,parent:idx,rule,depth:node.depth+1,score:score(graph)};queue.push(next);visited++;
      if(formula(graph)===formula(target)&&isomorphic(graph,target)){
        const steps=[];let p=queue.length-1;
        while(queue[p].parent!==-1){const item=queue[p];steps.unshift({before:queue[item.parent].graph,after:item.graph,rule:item.rule});p=item.parent;}
        return {status:'found',steps,visited,elapsed:performance.now()-t0};
      }
      if(visited>=maxStates){limit=true;break;}
    }
    if(cursor%35===0){onProgress({visited,depth:node.depth,frontier:queue.length-cursor});await new Promise(r=>setTimeout(r,0));}
  }
  return {status:limit?'bounded':'not-found',visited,elapsed:performance.now()-t0};
}
