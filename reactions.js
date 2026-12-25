import {atom,neighbors,hydrogen,clone,addAtom,setBond,removeAtom,component,validate,uniquePush} from './chem.js';
const el=(g,id)=>atom(g,id).el;
const ns=(g,id,e,o)=>neighbors(g,id).filter(n=>(!e||el(g,n.id)===e)&&(!o||n.o===o));
const carb=(g,id)=>ns(g,id,'C').length;
const hal=new Set(['F','Cl','Br','I']);
const carbonyl=(g)=>g.bonds.flatMap(b=>b.o!==2?[]:el(g,b.a)==='C'&&el(g,b.b)==='O'?[[b.a,b.b]]:el(g,b.b)==='C'&&el(g,b.a)==='O'?[[b.b,b.a]]:[]);
const cc=(g,o)=>g.bonds.filter(b=>b.o===o&&el(g,b.a)==='C'&&el(g,b.b)==='C');
const alcohols=g=>g.atoms.flatMap(a=>a.el==='O'&&hydrogen(g,a.id)===1?ns(g,a.id,'C',1).filter(n=>ns(g,n.id,null,1).length===neighbors(g,n.id).length).map(n=>[n.id,a.id]):[]);
const aldeKet=(g,c)=>neighbors(g,c).every(n=>el(g,n.id)==='C'||n.o===2&&el(g,n.id)==='O');
const acidOH=(g,c)=>ns(g,c,'O',1).filter(n=>hydrogen(g,n.id)===1);
const edits=(g,f)=>{const q=clone(g);return f(q)||q;};
function append(q,c,e,o=1){const x=addAtom(q,e);setBond(q,c,x,o);return x;}
function orientations(g,b,mode){const [a,c]=[b.a,b.b],s=carb(g,a)-carb(g,c);return s===0?[a,c]:mode==='more'?[s>0?a:c]:[s<0?a:c];}
function addition(g,b,e,mode){return orientations(g,b,mode).map(c=>edits(g,q=>{setBond(q,b.a,b.b,1);append(q,c,e);}));}
const rule=(id,name,family,description,apply)=>({id,name,family,description,apply});
export const rules=[
rule('alkene-hydrogenation','Alkene hydrogenation','Reduction','C=C → C–C. Reduces an alkene without changing its carbon skeleton.',g=>cc(g,2).map(b=>edits(g,q=>setBond(q,b.a,b.b,1)))),
rule('alkyne-hydrogenation','Alkyne hydrogenation','Reduction','C≡C → C–C (complete reduction).',g=>cc(g,3).map(b=>edits(g,q=>setBond(q,b.a,b.b,1)))),
rule('alkyne-partial','Partial alkyne reduction','Reduction','C≡C → C=C. Cis/trans stereochemistry is not modeled.',g=>cc(g,3).map(b=>edits(g,q=>setBond(q,b.a,b.b,2)))),
rule('hydration','Markovnikov alkene hydration','Addition','Adds OH at the more substituted carbon. Rearrangements are excluded.',g=>cc(g,2).flatMap(b=>addition(g,b,'O','more'))),
rule('hydroboration','Hydroboration–oxidation','Addition','Adds OH at the less substituted carbon. Syn stereochemistry is not modeled.',g=>cc(g,2).flatMap(b=>addition(g,b,'O','less'))),
rule('epoxidation','Alkene epoxidation','Addition','Converts the double bond to a three-membered cyclic ether.',g=>cc(g,2).map(b=>edits(g,q=>{setBond(q,b.a,b.b,1);const o=append(q,b.a,'O');setBond(q,o,b.b,1);}))),
rule('epoxide-open','Epoxide hydrolysis','Hydrolysis','Opens a three-membered cyclic ether to a vicinal diol.',g=>g.atoms.flatMap(a=>{const n=ns(g,a.id,'C',1);if(a.el!=='O'||n.length!==2||!ns(g,n[0].id,'C',1).some(x=>x.id===n[1].id))return [];return [edits(g,q=>{setBond(q,a.id,n[1].id,0);append(q,n[1].id,'O');})];})),
rule('diol','Alkene dihydroxylation','Addition','Adds OH to both carbons of the double bond.',g=>cc(g,2).map(b=>edits(g,q=>{setBond(q,b.a,b.b,1);append(q,b.a,'O');append(q,b.b,'O');}))),
rule('alcohol-oxidation','Alcohol oxidation','Oxidation','Primary alcohol → aldehyde; secondary alcohol → ketone. Excludes tertiary alcohols.',g=>alcohols(g).filter(([c])=>hydrogen(g,c)>=1&&neighbors(g,c).every(n=>el(g,n.id)==='C'||el(g,n.id)==='O')&&ns(g,c,'O').length===1).map(([c,o])=>edits(g,q=>setBond(q,c,o,2)))),
rule('aldehyde-oxidation','Aldehyde oxidation','Oxidation','Aldehyde → carboxylic acid.',g=>carbonyl(g).filter(([c])=>aldeKet(g,c)&&hydrogen(g,c)>=1).map(([c])=>edits(g,q=>{append(q,c,'O');}))),
rule('carbonyl-reduction','Aldehyde / ketone reduction','Reduction','C=O → alcohol. Retains the carbon skeleton.',g=>carbonyl(g).filter(([c])=>aldeKet(g,c)).map(([c,o])=>edits(g,q=>setBond(q,c,o,1)))),
rule('acid-reduction','Carboxylic acid reduction','Reduction','COOH → primary alcohol (formal net transformation).',g=>carbonyl(g).flatMap(([c,o])=>acidOH(g,c).map(n=>edits(g,q=>{removeAtom(q,n.id);setBond(q,c,o,1);})))) ,
rule('dehydration','Alcohol dehydration','Elimination','Removes OH and an adjacent hydrogen to form C=C. Enumerates regioisomers; not a product-ratio prediction.',g=>alcohols(g).flatMap(([c,o])=>ns(g,c,'C',1).filter(n=>hydrogen(g,n.id)>0&&neighbors(g,n.id).every(x=>x.o===1)).map(n=>edits(g,q=>{removeAtom(q,o);setBond(q,c,n.id,2);})))) ,
rule('alkyl-substitution','Alkyl halide hydrolysis (formal SN2)','Substitution','Primary/secondary sp³ alkyl halide → alcohol. Competing elimination and stereochemistry excluded.',g=>g.atoms.flatMap(a=>hal.has(a.el)?ns(g,a.id,'C',1).filter(n=>carb(g,n.id)<=2&&neighbors(g,n.id).every(x=>x.o===1)).map(n=>edits(g,q=>{atom(q,a.id).el='O';})):[])),
rule('alkyl-elimination','Alkyl halide elimination','Elimination','Removes halogen and an adjacent hydrogen, forming an alkene. Enumerates regioisomers.',g=>g.atoms.flatMap(a=>hal.has(a.el)?ns(g,a.id,'C',1).filter(n=>neighbors(g,n.id).every(x=>x.o===1)).flatMap(n=>ns(g,n.id,'C',1).filter(z=>hydrogen(g,z.id)>0&&neighbors(g,z.id).every(x=>x.o===1)).map(z=>edits(g,q=>{removeAtom(q,a.id);setBond(q,n.id,z.id,2);} ))):[])),
rule('methyl-ester','Methyl ester formation','Acyl substitution','Carboxylic acid → methyl ester. Methanol is treated as an external one-carbon building block.',g=>carbonyl(g).flatMap(([c])=>acidOH(g,c).map(n=>edits(g,q=>{append(q,n.id,'C');})))) ,
rule('ester-hydrolysis','Ester hydrolysis (acid fragment)','Acyl substitution','Ester → carboxylic acid; retains the acyl fragment and omits the separate alcohol coproduct.',g=>carbonyl(g).flatMap(([c])=>ns(g,c,'O',1).flatMap(n=>ns(g,n.id,'C',1).filter(z=>z.id!==c).map(z=>edits(g,q=>{setBond(q,n.id,z.id,0);return component(q,c);}))))),
rule('amide-hydrolysis','Amide hydrolysis (acid fragment)','Acyl substitution','Amide → carboxylic acid; omits the separate nitrogen-containing coproduct.',g=>carbonyl(g).flatMap(([c])=>ns(g,c,'N',1).map(n=>edits(g,q=>{setBond(q,c,n.id,0);append(q,c,'O');return component(q,c);})))) ,
rule('amide-formation','Primary amide formation (formal)','Acyl substitution','Carboxylic acid → primary amide. Activation/dehydration details are not represented.',g=>carbonyl(g).flatMap(([c])=>acidOH(g,c).map(n=>edits(g,q=>{atom(q,n.id).el='N';})))) ,
rule('methyl-addition','Carbonyl methyl addition (Grignard motif)','Carbon–carbon','Aldehyde or ketone → alcohol with one additional methyl carbon. Other reactive functionality is excluded.',g=>carbonyl(g).filter(([c])=>aldeKet(g,c)&&!g.atoms.some(a=>['O','N','S'].includes(a.el)&&hydrogen(g,a.id)>0)).map(([c,o])=>edits(g,q=>{setBond(q,c,o,1);append(q,c,'C');}))),
rule('alkyne-carbonyl','Terminal alkyne hydration','Addition','Terminal alkyne → methyl ketone (or aldehyde for acetylene). Tautomerization is included as a net change.',g=>cc(g,3).filter(b=>hydrogen(g,b.a)>0||hydrogen(g,b.b)>0).flatMap(b=>orientations(g,b,'more').map(c=>edits(g,q=>{setBond(q,b.a,b.b,1);append(q,c,'O',2);})))) ,
rule('alkyne-aldehyde','Terminal alkyne hydroboration–oxidation','Addition','Terminal alkyne → aldehyde; tautomerization is included as a net change.',g=>cc(g,3).filter(b=>hydrogen(g,b.a)>0||hydrogen(g,b.b)>0).flatMap(b=>orientations(g,b,'less').map(c=>edits(g,q=>{setBond(q,b.a,b.b,1);append(q,c,'O',2);})))) ,
];
export function products(g,enabled=rules){const bucket=new Map(),out=[];for(const r of enabled)for(const p of r.apply(g)){if(!validate(p)&&uniquePush(bucket,p))out.push({graph:p,rule:r});}return out;}
