import {validate,isomorphic,fingerprint} from './chem.js';
import {rules,products,targetAdvisories} from './reactions.js';

// Target-guided, layer-by-layer search over a graph of molecular states.
// Each state is interned once; several simple paths can reach it, so alternatives
// can share intermediates or use different reaction families without making cycles.
export async function findRoute(start,target,{maxSteps=5,maxStates=6500,maxMs=3500,maxRoutes=1,enabled=rules,onProgress=()=>{},signal}={}){
  for(const [label,g] of [['Starting material',start],['Target',target]]){const err=validate(g);if(err)throw Error(label+': '+err);}
  const t0=performance.now(),elapsed=()=>performance.now()-t0;
  if(isomorphic(start,target))return {status:'found',steps:[],routes:[[]],visited:1,elapsed:0};
  const advisories=targetAdvisories(target);
  if(advisories.length)return {status:'unsupported-target',advisories,visited:0,elapsed:elapsed()};
  maxRoutes=Math.max(1,Math.min(4,maxRoutes));
  const profile=g=>{const bins={};const add=k=>bins[k]=(bins[k]||0)+1;
    for(const a of g.atoms)add(a.el);
    const byId=new Map(g.atoms.map(a=>[a.id,a.el]));
    for(const b of g.bonds)add([byId.get(b.a),byId.get(b.b)].sort().join('-')+':'+b.o);
    return bins;};
  const targetProfile=profile(target),targetKey=fingerprint(target);
  const score=g=>{const p=profile(g);return [...new Set([...Object.keys(p),...Object.keys(targetProfile)])].reduce((sum,k)=>sum+Math.abs((p[k]||0)-(targetProfile[k]||0)),0);};
  const states=[],buckets=new Map(),arrivals=new Map();
  const atomCap=Math.min(22,Math.max(start.atoms.length,target.atoms.length)+2);
  const intern=g=>{
    const key=fingerprint(g),bucket=buckets.get(key)||[];
    const prior=bucket.find(id=>isomorphic(states[id].graph,g));
    if(prior!==undefined)return prior;
    if(states.length>=maxStates)return null;
    const id=states.length;states.push({graph:g,score:score(g),target:key===targetKey&&isomorphic(g,target),edges:null});
    bucket.push(id);buckets.set(key,bucket);return id;
  };
  const root=intern(start);let layer=[{id:root,ids:[root],steps:[]}],limit=false,firstDepth=null,expanded=0;
  const matches=[],routeKeys=new Set(),graphKeys=new Set(),arrivalCap=maxRoutes===1?1:8;
  arrivals.set(root,1);
  const result=()=>{
    // Keep the shortest result as the default, then prefer alternatives with
    // different intermediates over variants that only use a different rule.
    const primary=matches[0],ordered=primary?[primary]:[],used=new Set(primary?[primary.graphKey]:[]);
    for(const length of [...new Set(matches.map(m=>m.steps.length))]){
      const same=matches.filter(m=>m.steps.length===length&&!ordered.includes(m));
      for(const m of same)if(!used.has(m.graphKey)&&ordered.length<maxRoutes){ordered.push(m);used.add(m.graphKey);}
      for(const m of same)if(!ordered.includes(m)&&ordered.length<maxRoutes)ordered.push(m);
    }
    const routes=ordered.map(m=>m.steps);
    return {status:routes.length?'found':limit?'bounded':'not-found',steps:routes[0]||[],routes,visited:states.length,elapsed:elapsed(),alternativesLimited:limit};
  };
  for(let d=0;d<maxSteps&&layer.length;d++){
    if(firstDepth!==null&&d>=Math.min(maxSteps,firstDepth+2))break;
    layer.sort((a,b)=>states[a.id].score-states[b.id].score);
    const next=[];
    for(const path of layer){
      if(signal?.aborted)return {status:'cancelled',visited:states.length,elapsed:elapsed()};
      if(states.length>=maxStates||elapsed()>maxMs||expanded>=maxStates*arrivalCap){limit=true;return result();}
      const state=states[path.id];expanded++;
      if(!state.edges){
        state.edges=[];
        for(const {graph,rule} of products(state.graph,enabled,{distinctRules:maxRoutes>1})){
          if(graph.atoms.length>atomCap)continue;
          const id=intern(graph);
          if(id===null){limit=true;break;}
          state.edges.push({id,graph,rule});
        }
      }
      for(const edge of state.edges){
        if(path.ids.includes(edge.id))continue; // no repeating molecule within a route
        const ids=[...path.ids,edge.id],steps=[...path.steps,{before:state.graph,after:edge.graph,rule:edge.rule}];
        if(states[edge.id].target){
          const graphKey=ids.join(','),key=graphKey+'|'+steps.map(s=>s.rule.id).join(',');
          if(!routeKeys.has(key)){routeKeys.add(key);graphKeys.add(graphKey);matches.push({steps,graphKey});firstDepth??=steps.length;}
          if(maxRoutes===1||graphKeys.size>=maxRoutes||matches.length>=maxRoutes*5)return result();
          continue;
        }
        if(d+1>=maxSteps||(firstDepth!==null&&d+1>=firstDepth+2))continue;
        const count=arrivals.get(edge.id)||0;
        if(count>=arrivalCap)continue;
        arrivals.set(edge.id,count+1);next.push({id:edge.id,ids,steps});
      }
      if(expanded%35===0){onProgress({visited:states.length,depth:d,frontier:layer.length+next.length,found:matches.length});await new Promise(r=>setTimeout(r,0));}
    }
    layer=next;
  }
  return result();
}
