import test from 'node:test';
import assert from 'node:assert/strict';
import {parseSmiles,formula,isomorphic,validate,fingerprint,clone,addAtom,setBond} from './chem.js';
import {rules,products} from './reactions.js';
import {findRoute} from './search.js';
const m=parseSmiles;
test('implicit hydrogens and formula',()=>{assert.equal(formula(m('CCO')),'C2H6O');assert.equal(formula(m('O=C1CCCCC1')),'C6H10O');});
test('branches / order independent isomorphism',()=>{assert.ok(isomorphic(m('CC(O)C'),m('OC(C)C')));assert.equal(fingerprint(m('CC(O)C')),fingerprint(m('OC(C)C')));assert.ok(!isomorphic(m('CCCO'),m('CC(O)C')));assert.ok(isomorphic(m('C1CCCCC1'),m('C1(CCCCC1)')));});
test('reject valence and malformed structures',()=>{assert.throws(()=>m('C(C)(C)(C)(C)C'));assert.throws(()=>m('C1CC'));assert.throws(()=>m('c1ccccc1'));assert.throws(()=>m('CC.O'));});
const check=(id,reactant,product)=>{const rule=rules.find(r=>r.id===id);assert.ok(rule,id);const p=products(m(reactant),[rule]);assert.ok(p.some(x=>isomorphic(x.graph,m(product))),id+' failed '+reactant+' → '+product);};
test('alkene regioselectivity and additions',()=>{check('hydration','CC=C','CC(O)C');check('hydroboration','CC=C','CCCO');check('alkene-hydrogenation','CC=C','CCC');check('diol','C=C','OCCO');check('epoxidation','C=C','C1CO1');check('epoxide-open','C1CO1','OCCO');});
test('oxidation, reduction and exclusions',()=>{check('alcohol-oxidation','CCO','CC=O');check('alcohol-oxidation','CC(O)C','CC(=O)C');assert.equal(products(m('CC(C)(C)O'),rules.filter(r=>r.id==='alcohol-oxidation')).length,0);check('aldehyde-oxidation','CC=O','CC(=O)O');check('carbonyl-reduction','CC(=O)C','CC(O)C');check('acid-reduction','CC(=O)O','CCO');});
test('elimination and substitution',()=>{check('dehydration','CCO','C=C');check('alkyl-substitution','CCBr','CCO');check('alkyl-elimination','CCBr','C=C');assert.equal(products(m('CC(C)(C)Br'),rules.filter(r=>r.id==='alkyl-substitution')).length,0);});
test('acyl substitution and carbon growth',()=>{check('methyl-ester','CC(=O)O','CC(=O)OC');check('ester-hydrolysis','CC(=O)OC','CC(=O)O');check('amide-formation','CC(=O)O','CC(=O)N');check('amide-hydrolysis','CC(=O)N','CC(=O)O');check('methyl-addition','CCC=O','CCC(O)C');assert.equal(products(m('OCCC=O'),rules.filter(r=>r.id==='methyl-addition')).length,0);});
test('alkyne net transformations',()=>{check('alkyne-partial','CC#C','CC=C');check('alkyne-hydrogenation','CC#C','CCC');check('alkyne-carbonyl','CC#C','CC(=O)C');check('alkyne-aldehyde','CC#C','CCC=O');});
test('multi-step graph search and shortest route',async()=>{const a=m('C=C'),b=m('CC(=O)O'),r=await findRoute(a,b);assert.equal(r.status,'found');assert.equal(r.steps.length,2);assert.ok(isomorphic(r.steps.at(-1).after,b));assert.deepEqual(r.steps.map(x=>x.rule.id),['hydration','primary-alcohol-acid']);assert.equal((await findRoute(a,b,{maxSteps:1})).status,'not-found');});
test('cyclic route, C-C addition and ester route',async()=>{for(const [a,b,n] of [['C1=CCCCC1','O=C1CCCCC1',2],['CCC=O','CCC(O)C',1],['CC(=O)OC','CCO',1]]){const r=await findRoute(m(a),m(b));assert.equal(r.status,'found');assert.equal(r.steps.length,n);}});
test('zero steps, state bound and disabled rules',async()=>{assert.equal((await findRoute(m('CCO'),m('OCC'))).steps.length,0);assert.equal((await findRoute(m('C=C'),m('CC(=O)O'),{maxStates:2})).status,'bounded');assert.equal((await findRoute(m('C=C'),m('CC(=O)O'),{enabled:[]})).status,'not-found');});
test('reaction rules preserve valid graphs and do not mutate inputs',()=>{for(const s of ['C=C','CC#C','CCO','CC(=O)O','CC(=O)OC','CC(=O)N','C1CO1','CCBr','CC(O)C']){const g=m(s),old=clone(g);for(const p of products(g))assert.equal(validate(p.graph),null);assert.deepEqual(g,old);}});
test('unsupported alternating aromatic ring is rejected',()=>{assert.throws(()=>m('C1=CC=CC=C1'),/Aromatic/);});

import {autoLayout} from './layout.js';
test('simple ring layout puts carbonyl oxygen outside the ring',()=>{
 const g=m('O=C1CCCCC1'), pts=autoLayout(g,520,270);
 const c=g.atoms.filter(a=>a.el==='C').map(a=>pts.get(a.id));
 const center={x:c.reduce((v,p)=>v+p.x,0)/c.length,y:c.reduce((v,p)=>v+p.y,0)/c.length};
 const r=p=>Math.hypot(p.x-center.x,p.y-center.y);
 assert.ok(r(pts.get(g.atoms[0].id))>Math.max(...c.map(r))*1.7);
});

import {bondDestination,gridPoints} from './layout.js';
import {targetAdvisories} from './reactions.js';
test('new alkene halogenation and halohydrin rules',()=>{
 check('bromohydrin','CC=C','CC(O)CBr');check('chlorohydrin','CC=C','CC(O)CCl');
 check('alkene-hbr','CC=C','CC(Br)C');check('alkene-hcl','CC=C','CC(Cl)C');
 check('alkene-dibromide','CC=C','CC(Br)CBr');check('alkene-dichloride','CC=C','CC(Cl)CCl');
 check('epoxide-hbr','CC1CO1','CC(O)CBr');check('epoxide-hcl','CC1CO1','CC(O)CCl');
 assert.equal(products(m('CC=C'),rules.filter(r=>r.id==='bromohydrin')).some(p=>isomorphic(p.graph,m('CC(O)(Br)C'))),false);
});
test('new carbonyl alpha halogenation and alcohol substitution rules',()=>{
 check('alpha-bromination','CC(=O)CCC','CC(=O)C(Br)CC');
 check('alpha-chlorination','CC(=O)CCC','CC(=O)C(Cl)CC');
 check('alcohol-bromide','CCO','CCBr');check('alcohol-chloride','CCO','CCCl');
 assert.equal(products(m('CC(C)(C)O'),rules.filter(r=>r.id==='alcohol-bromide')).length,0);
 assert.equal(products(m('CCF'),rules.filter(r=>r.id==='alkyl-substitution')).length,0);
});
test('pictured same-carbon bromohydrin is identified, corrected adjacent target succeeds',async()=>{
 const start=m('CC(=O)CCC'),bad=m('CC(O)(Br)CCC'),good=m('CC(O)C(Br)CC');
 assert.equal(targetAdvisories(bad)[0].code,'geminal-halohydrin');assert.equal(targetAdvisories(good).length,0);
 const invalid=await findRoute(start,bad);assert.equal(invalid.status,'unsupported-target');
 const r=await findRoute(start,good);assert.equal(r.status,'found');assert.equal(r.steps.length,2);
 assert.deepEqual(r.steps.map(s=>s.rule.id),['alpha-bromination','carbonyl-reduction']);
 assert.ok(isomorphic(r.steps.at(-1).after,good));
});
test('bond ghost snapping is fixed length and avoids occupied direction',()=>{
 const g=m('CC'),[a,b]=g.atoms;Object.assign(a,{x:150,y:120});Object.assign(b,{x:178,y:120});
 const p=bondDestination(g,b,{x:190,y:100},gridPoints(520,270,28));
 assert.ok(p);assert.ok(Math.abs(Math.hypot(p.x-b.x,p.y-b.y)-28)<1e-6);
 assert.ok(p.x>b.x&&p.y<b.y);
 const back=bondDestination(g,b,{x:151,y:120},gridPoints(520,270,28));
 assert.equal(back.id,a.id);
});
test('four-coordinate carbon layout separates each substituent',()=>{
 const g=m('CC(O)(Br)CCC'),c=g.atoms[1],pts=autoLayout(g,520,270,28),p=pts.get(c.id);
 const n=g.bonds.filter(b=>b.a===c.id||b.b===c.id).map(b=>pts.get(b.a===c.id?b.b:b.a));
 const angles=n.map(q=>Math.atan2(q.y-p.y,q.x-p.x)).sort((a,b)=>a-b);
 const gaps=angles.map((a,i)=>(angles[(i+1)%angles.length]-a+2*Math.PI)%(2*Math.PI));
 assert.ok(gaps.every(a=>a>Math.PI/3));
});

import {reactionGuide,conditionsFor} from './reactions.js';
test('alternative routes are bounded, shortest-first, connected and cycle-free',async()=>{
 const a=m('C=C'),b=m('CC(=O)O'),r=await findRoute(a,b,{maxRoutes:4});
 assert.equal(r.status,'found');assert.ok(r.routes.length>1&&r.routes.length<=4);
 assert.equal(r.routes[0],r.steps);assert.equal(r.steps.length,2);
 const keys=new Set();
 for(let i=0;i<r.routes.length;i++){
  const route=r.routes[i];assert.ok(route.length>=2&&route.length<=4);
  if(i)assert.ok(route.length>=r.routes[i-1].length);
  assert.ok(isomorphic(route[0].before,a));assert.ok(isomorphic(route.at(-1).after,b));
  const history=[a];
  for(const s of route){assert.ok(isomorphic(history.at(-1),s.before));assert.ok(!history.some(g=>isomorphic(g,s.after)));history.push(s.after);assert.ok(s.rule.apply(s.before).some(g=>!validate(g)&&isomorphic(g,s.after)));}
  const key=route.map(s=>s.rule.id).join();assert.ok(!keys.has(key));keys.add(key);
 }
});
test('alternative paths can use distinct rules for an identical intermediate',async()=>{
 const enabled=rules.filter(r=>['hydration','hydroboration','primary-alcohol-acid'].includes(r.id));
 const r=await findRoute(m('C=C'),m('CC(=O)O'),{enabled,maxRoutes:4});
 assert.equal(r.routes.length,2);assert.deepEqual(r.routes.map(s=>s[0].rule.id),['hydration','hydroboration']);
 const limited=await findRoute(m('C=C'),m('CCO'),{enabled,maxRoutes:4,maxSteps:1});
 assert.equal(limited.routes.length,2);
});
test('a unique route is not duplicated; search depth and enabled rules are respected',async()=>{
 const enabled=rules.filter(r=>['carbonyl-reduction'].includes(r.id));
 const r=await findRoute(m('CC=O'),m('CCO'),{enabled,maxRoutes:4,maxSteps:3});
 assert.equal(r.routes.length,1);assert.equal(r.routes[0].length,1);
 assert.equal((await findRoute(m('CC=O'),m('CCO'),{enabled:[],maxRoutes:4})).status,'not-found');
 assert.equal((await findRoute(m('CC=O'),m('CCO'),{enabled,maxRoutes:4,maxSteps:0})).status,'not-found');
});
test('every rule has reagent conditions, short route label and reference',()=>{
 assert.equal(Object.keys(reactionGuide).length,rules.length);
 for(const rule of rules){const g=reactionGuide[rule.id];assert.ok(g.short&&g.reagents&&g.note&&g.reference.startsWith('https://openstax.org/'),rule.id);}
 assert.match(reactionGuide['hydration'].reagents,/Hg\(OAc\)₂/);
 assert.match(reactionGuide['alkyne-aldehyde'].reagents,/Disiamylborane/);
 assert.match(reactionGuide['alkene-dibromide'].reagents,/nonaqueous/);
 assert.match(reactionGuide['bromohydrin'].reagents,/H₂O/);
});
test('acid and ester direct transformations and reagent specificity',()=>{
 check('primary-alcohol-acid','CCO','CC(=O)O');check('ester-reduction','CC(=O)OC','CCO');
 const e=rules.find(r=>r.id==='alkyl-elimination'),a=m('CC(Br)CC'),p=e.apply(a).find(p=>isomorphic(p,m('C=CCC')));
 assert.match(conditionsFor({rule:e,before:a,after:p}).reagents,/Bulky base/);
 const d=rules.find(r=>r.id==='dehydration'),b=m('CCO'),q=d.apply(b)[0];
 assert.match(conditionsFor({rule:d,before:b,after:q}).reagents,/H₂SO₄/);
});
test('epoxide halide regioselectivity distinguishes primary/secondary from tertiary ring carbons',()=>{
 check('epoxide-hcl','CC1CO1','CC(O)CCl');check('epoxide-hcl','CC1(C)CO1','CC(C)(Cl)CO');
 const r=rules.find(r=>r.id==='epoxide-hcl');
 assert.ok(!products(m('CC1CO1'),[r]).some(x=>isomorphic(x.graph,m('CC(Cl)CO'))));
});
