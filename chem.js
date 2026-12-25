// Molecular graphs use neutral, implicit-hydrogen heavy atoms and integral bond orders.
export const VALENCE = { C:4, O:2, N:3, F:1, Cl:1, Br:1, I:1, S:2 };
export const empty=()=>({atoms:[],bonds:[]});
export const clone=g=>({atoms:g.atoms.map(a=>({...a})),bonds:g.bonds.map(b=>({...b}))});
export const atom=(g,id)=>g.atoms.find(a=>a.id===id);
export const neighbors=(g,id)=>g.bonds.filter(b=>b.a===id||b.b===id).map(b=>({id:b.a===id?b.b:b.a,o:b.o,b}));
export const hydrogen=(g,id)=>VALENCE[atom(g,id).el]-neighbors(g,id).reduce((s,n)=>s+n.o,0);
export const addAtom=(g,el,x,y)=>{const id=Math.max(-1,...g.atoms.map(a=>a.id))+1;g.atoms.push({id,el,...(Number.isFinite(x)&&Number.isFinite(y)?{x,y}:{})});return id;};
export function setBond(g,a,b,o=1){if(a===b)return;const old=g.bonds.find(e=>(e.a===a&&e.b===b)||(e.a===b&&e.b===a));if(old){if(o===0)g.bonds=g.bonds.filter(x=>x!==old);else old.o=o;}else if(o>0)g.bonds.push({a,b,o});}
export function removeAtom(g,id){g.atoms=g.atoms.filter(a=>a.id!==id);g.bonds=g.bonds.filter(b=>b.a!==id&&b.b!==id);}
export function component(g,root){const seen=new Set([root]),q=[root];while(q.length){for(const n of neighbors(g,q.shift()))if(!seen.has(n.id)){seen.add(n.id);q.push(n.id);}}return {atoms:g.atoms.filter(a=>seen.has(a.id)).map(a=>({...a})),bonds:g.bonds.filter(b=>seen.has(b.a)&&seen.has(b.b)).map(b=>({...b}))};}
// Aromatic bond perception is deliberately outside this educational model.
function aromaticLike(g){
 for(const a of g.atoms.filter(x=>x.el==='C')){
  function walk(id,path,orders){ if(path.length===6){const b=neighbors(g,id).find(n=>n.id===a.id);return !!b&&[...orders,b.o].every((o,i,x)=>[1,2].includes(o)&&o!==x[(i+1)%x.length]);}
   return neighbors(g,id).some(n=>atom(g,n.id).el==='C'&&!path.includes(n.id)&&[1,2].includes(n.o)&&(!orders.length||n.o!==orders.at(-1))&&walk(n.id,[...path,n.id],[...orders,n.o])); }
  if(walk(a.id,[a.id],[]))return true;
 } return false;
}
export function validate(g){if(!g.atoms.length)return 'Draw or enter a molecule first.';if(g.atoms.length>22)return 'Use 22 heavy atoms or fewer.';const ids=new Set(g.atoms.map(a=>a.id));if(ids.size!==g.atoms.length)return 'Duplicate atom identifier.';const pairs=new Set();for(const b of g.bonds){const p=[b.a,b.b].sort().join(':');if(!ids.has(b.a)||!ids.has(b.b)||b.a===b.b||![1,2,3].includes(b.o)||pairs.has(p))return 'Invalid bond.';pairs.add(p);}for(const a of g.atoms)if(!(a.el in VALENCE)||hydrogen(g,a.id)<0)return 'Unsupported element or invalid valence at '+a.el+'.';if(component(g,g.atoms[0].id).atoms.length!==g.atoms.length)return 'Use a single connected molecule.';if(aromaticLike(g))return 'Aromatic rings are outside this model.';return null;}
export function formula(g){const counts={};for(const a of g.atoms){counts[a.el]=(counts[a.el]||0)+1;const h=hydrogen(g,a.id);if(h>0)counts.H=(counts.H||0)+h;}return ['C','H',...Object.keys(counts).filter(k=>k!=='C'&&k!=='H').sort()].filter(k=>counts[k]).map(k=>k+(counts[k]===1?'':counts[k])).join('');}
// Deliberately limited SMILES reader: neutral C/N/O/halogens/S, branches, ring digits and bond orders.
export function parseSmiles(s){const g=empty(),stack=[],rings=new Map();let current=null,order=1; s=s.trim();if(!s)throw Error('Enter a molecule.');
for(let i=0;i<s.length;i++){const c=s[i];if(c==='('){if(current===null)throw Error('Branch needs an atom.');stack.push(current);continue;}if(c===')'){if(!stack.length)throw Error('Unmatched branch.');current=stack.pop();continue;}if('=-#'.includes(c)){order={'=':2,'-':1,'#':3}[c];continue;}if(/[0-9]/.test(c)){if(current===null)throw Error('Ring needs an atom.');if(rings.has(c)){const p=rings.get(c);if(current===p.id)throw Error('Invalid ring.');setBond(g,p.id,current,order!==1?order:p.order);rings.delete(c);}else rings.set(c,{id:current,order});order=1;continue;}
let el=s.slice(i,i+2);if(el==='Cl'||el==='Br')i++;else el=c;if(!(el in VALENCE))throw Error('Unsupported token "'+c+'". Use neutral uppercase atoms, explicit single/double/triple bonds and ring digits.');const id=addAtom(g,el);if(current!==null)setBond(g,current,id,order);current=id;order=1;}
if(stack.length||rings.size||order!==1)throw Error('Incomplete branch, ring, or bond.');const err=validate(g);if(err)throw Error(err);return g;}
const label=(g,a)=>a.el+':'+hydrogen(g,a.id)+':'+neighbors(g,a.id).map(n=>n.o).sort().join('');
// Weisfeiler–Lehman-style refinement yields a stable bucket; exact isomorphism handles collisions.
const hash=s=>{let h=2166136261;for(let i=0;i<s.length;i++)h=Math.imul(h^s.charCodeAt(i),16777619);return (h>>>0).toString(36);};
export function fingerprint(g){let labels=new Map(g.atoms.map(a=>[a.id,label(g,a)]));for(let k=0;k<Math.min(g.atoms.length,6);k++)labels=new Map(g.atoms.map(a=>[a.id,hash(labels.get(a.id)+'|'+neighbors(g,a.id).map(n=>n.o+':'+labels.get(n.id)).sort().join(','))]));return formula(g)+'|'+[...labels.values()].sort().join('.');}
export function isomorphic(a,b){if(a.atoms.length!==b.atoms.length||a.bonds.length!==b.bonds.length||formula(a)!==formula(b))return false;const l=new Map(b.atoms.map(x=>[x.id,label(b,x)]));const opts=new Map(a.atoms.map(x=>[x.id,b.atoms.filter(y=>l.get(y.id)===label(a,x)).map(y=>y.id)]));const seq=[...a.atoms].sort((x,y)=>opts.get(x.id).length-opts.get(y.id).length||neighbors(a,y.id).length-neighbors(a,x.id).length);const map=new Map(),used=new Set();const bo=(g,x,y)=>neighbors(g,x).find(n=>n.id===y)?.o||0;function go(i){if(i===seq.length)return true;const x=seq[i].id;for(const y of opts.get(x)){if(used.has(y))continue;if([...map].some(([p,q])=>bo(a,x,p)!==bo(b,y,q)))continue;map.set(x,y);used.add(y);if(go(i+1))return true;map.delete(x);used.delete(y);}return false;}return go(0);}
export function uniquePush(buckets,g){const key=fingerprint(g),bucket=buckets.get(key)||[];if(bucket.some(x=>isomorphic(x,g)))return false;bucket.push(g);buckets.set(key,bucket);return true;}
export function graphText(g){return formula(g)+' · '+g.atoms.length+' heavy atoms';}
