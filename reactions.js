import {atom,neighbors,hydrogen,clone,addAtom,setBond,removeAtom,component,validate,uniquePush} from './chem.js';
const el=(g,id)=>atom(g,id).el;
const ns=(g,id,e,o)=>neighbors(g,id).filter(n=>(!e||el(g,n.id)===e)&&(!o||n.o===o));
const carb=(g,id)=>ns(g,id,'C').length;
const hal=new Set(['Cl','Br','I']);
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
const sp3=(g,id)=>el(g,id)==='C'&&neighbors(g,id).every(n=>n.o===1);
function pairAddition(g,b,x,y){return orientations(g,b,'more').map(c=>edits(g,q=>{setBond(q,b.a,b.b,1);append(q,c,x);append(q,c===b.a?b.b:b.a,y);}));}
function alphaHalogen(g,e){return carbonyl(g).filter(([c])=>aldeKet(g,c)).flatMap(([c])=>ns(g,c,'C',1).filter(n=>sp3(g,n.id)&&hydrogen(g,n.id)>0&&!neighbors(g,n.id).some(z=>hal.has(el(g,z.id)))).map(n=>edits(g,q=>{append(q,n.id,e);})));}
function alcoholHalide(g,e){return alcohols(g).filter(([c,o])=>carb(g,c)<=2&&neighbors(g,c).every(n=>el(g,n.id)==='C'||n.id===o)).map(([c,o])=>edits(g,q=>{atom(q,o).el=e;}));}
function epoxyHalide(g,e){return g.atoms.flatMap(a=>{const n=ns(g,a.id,'C',1);if(a.el!=='O'||n.length!==2||!ns(g,n[0].id,'C',1).some(x=>x.id===n[1].id))return [];const b={a:n[0].id,b:n[1].id};return orientations(g,b,'more').map(c=>edits(g,q=>{setBond(q,a.id,c,0);append(q,c,e);}));});}
export function targetAdvisories(g){return g.atoms.filter(a=>a.el==='C'&&sp3(g,a.id)).flatMap(a=>{
 const n=neighbors(g,a.id), hasOH=n.some(x=>el(g,x.id)==='O'&&hydrogen(g,x.id)===1), hasHal=n.some(x=>['F','Cl','Br','I'].includes(el(g,x.id)));
 return hasOH&&hasHal?[{code:'geminal-halohydrin',title:'OH and halogen share the same carbon',description:'This is a geminal haloalcohol, not the usual vicinal halohydrin. Alkene halohydrin formation places OH and halogen on adjacent carbons. No standard introductory synthesis rule is modeled for this target. Check whether the halogen belongs on a neighboring carbon.',reference:'https://openstax.org/books/organic-chemistry/pages/8-3-halohydrins-from-alkenes-addition-of-ho-x'}]:[];
 });}

export const rules=[
rule('alkene-hydrogenation','Alkene hydrogenation','Reduction','C=C → C–C. Reduces an alkene without changing its carbon skeleton.',g=>cc(g,2).map(b=>edits(g,q=>setBond(q,b.a,b.b,1)))),
rule('alkyne-hydrogenation','Alkyne hydrogenation','Reduction','C≡C → C–C (complete reduction).',g=>cc(g,3).map(b=>edits(g,q=>setBond(q,b.a,b.b,1)))),
rule('alkyne-partial','Partial alkyne reduction','Reduction','C≡C → C=C. Cis/trans stereochemistry is not modeled.',g=>cc(g,3).map(b=>edits(g,q=>setBond(q,b.a,b.b,2)))),
rule('hydration','Markovnikov alkene hydration','Addition','Adds OH at the more substituted carbon. Rearrangements are excluded.',g=>cc(g,2).flatMap(b=>addition(g,b,'O','more'))),
rule('hydroboration','Hydroboration–oxidation','Addition','Adds OH at the less substituted carbon. Syn stereochemistry is not modeled.',g=>cc(g,2).flatMap(b=>addition(g,b,'O','less'))),
rule('bromohydrin','Alkene bromohydrin formation','Addition','Adds OH and Br to adjacent alkene carbons; OH favors the more substituted carbon. Anti stereochemistry not modeled.',g=>cc(g,2).flatMap(b=>pairAddition(g,b,'O','Br'))),
rule('chlorohydrin','Alkene chlorohydrin formation','Addition','Adds OH and Cl to adjacent alkene carbons; OH favors the more substituted carbon.',g=>cc(g,2).flatMap(b=>pairAddition(g,b,'O','Cl'))),
rule('alkene-hbr','Alkene hydrobromination','Addition','Adds Br at the more substituted alkene carbon; rearrangements are excluded.',g=>cc(g,2).flatMap(b=>addition(g,b,'Br','more'))),
rule('alkene-hcl','Alkene hydrochlorination','Addition','Adds Cl at the more substituted alkene carbon; rearrangements are excluded.',g=>cc(g,2).flatMap(b=>addition(g,b,'Cl','more'))),
rule('alkene-dibromide','Alkene bromination','Addition','Adds Br to both alkene carbons (vicinal dibromide). Anti stereochemistry excluded.',g=>cc(g,2).flatMap(b=>pairAddition(g,b,'Br','Br'))),
rule('alkene-dichloride','Alkene chlorination','Addition','Adds Cl to both alkene carbons (vicinal dichloride). Anti stereochemistry excluded.',g=>cc(g,2).flatMap(b=>pairAddition(g,b,'Cl','Cl'))),
rule('epoxide-hbr','Epoxide opening with bromide','Addition','Opens a protonated epoxide to a vicinal bromohydrin; substitution tends toward the more substituted carbon. Stereochemistry excluded.',g=>epoxyHalide(g,'Br')),
rule('epoxide-hcl','Epoxide opening with chloride','Addition','Opens a protonated epoxide to a vicinal chlorohydrin; stereochemistry excluded.',g=>epoxyHalide(g,'Cl')),
rule('epoxidation','Alkene epoxidation','Addition','Converts the double bond to a three-membered cyclic ether.',g=>cc(g,2).map(b=>edits(g,q=>{setBond(q,b.a,b.b,1);const o=append(q,b.a,'O');setBond(q,o,b.b,1);}))),
rule('epoxide-open','Epoxide hydrolysis','Hydrolysis','Opens a three-membered cyclic ether to a vicinal diol.',g=>g.atoms.flatMap(a=>{const n=ns(g,a.id,'C',1);if(a.el!=='O'||n.length!==2||!ns(g,n[0].id,'C',1).some(x=>x.id===n[1].id))return [];return [edits(g,q=>{setBond(q,a.id,n[1].id,0);append(q,n[1].id,'O');})];})),
rule('diol','Alkene dihydroxylation','Addition','Adds OH to both carbons of the double bond.',g=>cc(g,2).map(b=>edits(g,q=>{setBond(q,b.a,b.b,1);append(q,b.a,'O');append(q,b.b,'O');}))),
rule('alcohol-oxidation','Alcohol oxidation','Oxidation','Primary alcohol → aldehyde; secondary alcohol → ketone. Excludes tertiary alcohols.',g=>alcohols(g).filter(([c])=>hydrogen(g,c)>=1&&neighbors(g,c).every(n=>el(g,n.id)==='C'||el(g,n.id)==='O')&&ns(g,c,'O').length===1).map(([c,o])=>edits(g,q=>setBond(q,c,o,2)))),
rule('aldehyde-oxidation','Aldehyde oxidation','Oxidation','Aldehyde → carboxylic acid.',g=>carbonyl(g).filter(([c])=>aldeKet(g,c)&&hydrogen(g,c)>=1).map(([c])=>edits(g,q=>{append(q,c,'O');}))),
rule('carbonyl-reduction','Aldehyde / ketone reduction','Reduction','C=O → alcohol. Retains the carbon skeleton.',g=>carbonyl(g).filter(([c])=>aldeKet(g,c)).map(([c,o])=>edits(g,q=>setBond(q,c,o,1)))),
rule('acid-reduction','Carboxylic acid reduction','Reduction','COOH → primary alcohol (formal net transformation).',g=>carbonyl(g).flatMap(([c,o])=>acidOH(g,c).map(n=>edits(g,q=>{removeAtom(q,n.id);setBond(q,c,o,1);})))) ,
rule('dehydration','Alcohol dehydration','Elimination','Removes OH and an adjacent hydrogen to form C=C. Enumerates regioisomers; not a product-ratio prediction.',g=>alcohols(g).flatMap(([c,o])=>ns(g,c,'C',1).filter(n=>hydrogen(g,n.id)>0&&neighbors(g,n.id).every(x=>x.o===1)).map(n=>edits(g,q=>{removeAtom(q,o);setBond(q,c,n.id,2);})))) ,
rule('alcohol-bromide','Alcohol to alkyl bromide','Substitution','Primary or secondary alcohol → alkyl bromide. Excludes polyfunctional centers and stereochemical outcomes.',g=>alcoholHalide(g,'Br')),
rule('alcohol-chloride','Alcohol to alkyl chloride','Substitution','Primary or secondary alcohol → alkyl chloride. Excludes polyfunctional centers and stereochemical outcomes.',g=>alcoholHalide(g,'Cl')),
rule('alpha-bromination','Carbonyl alpha bromination','Carbonyl chemistry','Aldehyde or ketone → alpha-bromo carbonyl through enol chemistry. Alternative alpha sites are enumerated; regioselectivity is not predicted.',g=>alphaHalogen(g,'Br')),
rule('alpha-chlorination','Carbonyl alpha chlorination','Carbonyl chemistry','Aldehyde or ketone → alpha-chloro carbonyl; alternative alpha sites are enumerated, not ranked.',g=>alphaHalogen(g,'Cl')),
rule('alkyl-substitution','Alkyl halide hydrolysis (formal SN2)','Substitution','Primary/secondary sp³ alkyl halide → alcohol. Competing elimination and stereochemistry excluded.',g=>g.atoms.flatMap(a=>hal.has(a.el)?ns(g,a.id,'C',1).filter(n=>carb(g,n.id)<=2&&neighbors(g,n.id).every(x=>x.o===1&&(x.id===a.id||el(g,x.id)==='C'))).map(n=>edits(g,q=>{atom(q,a.id).el='O';})):[])),
rule('alkyl-elimination','Alkyl halide elimination','Elimination','Removes halogen and an adjacent hydrogen, forming an alkene. Enumerates regioisomers.',g=>g.atoms.flatMap(a=>hal.has(a.el)?ns(g,a.id,'C',1).filter(n=>neighbors(g,n.id).every(x=>x.o===1)).flatMap(n=>ns(g,n.id,'C',1).filter(z=>hydrogen(g,z.id)>0&&neighbors(g,z.id).every(x=>x.o===1)).map(z=>edits(g,q=>{removeAtom(q,a.id);setBond(q,n.id,z.id,2);} ))):[])),
rule('methyl-ester','Methyl ester formation','Acyl substitution','Carboxylic acid → methyl ester. Methanol is treated as an external one-carbon building block.',g=>carbonyl(g).flatMap(([c])=>acidOH(g,c).map(n=>edits(g,q=>{append(q,n.id,'C');})))) ,
rule('ester-hydrolysis','Ester hydrolysis (acid fragment)','Acyl substitution','Ester → carboxylic acid; retains the acyl fragment and omits the separate alcohol coproduct.',g=>carbonyl(g).flatMap(([c])=>ns(g,c,'O',1).flatMap(n=>ns(g,n.id,'C',1).filter(z=>z.id!==c).map(z=>edits(g,q=>{setBond(q,n.id,z.id,0);return component(q,c);}))))),
rule('amide-hydrolysis','Amide hydrolysis (acid fragment)','Acyl substitution','Amide → carboxylic acid; omits the separate nitrogen-containing coproduct.',g=>carbonyl(g).flatMap(([c])=>ns(g,c,'N',1).map(n=>edits(g,q=>{setBond(q,c,n.id,0);append(q,c,'O');return component(q,c);})))) ,
rule('amide-formation','Primary amide formation (formal)','Acyl substitution','Carboxylic acid → primary amide. Activation/dehydration details are not represented.',g=>carbonyl(g).flatMap(([c])=>acidOH(g,c).map(n=>edits(g,q=>{atom(q,n.id).el='N';})))) ,
rule('methyl-addition','Carbonyl methyl addition (Grignard motif)','Carbon–carbon','Aldehyde or ketone → alcohol with one additional methyl carbon. Other reactive functionality is excluded.',g=>carbonyl(g).filter(([c])=>aldeKet(g,c)&&!g.atoms.some(a=>['O','N','S'].includes(a.el)&&hydrogen(g,a.id)>0)).map(([c,o])=>edits(g,q=>{setBond(q,c,o,1);append(q,c,'C');}))),
rule('alkyne-carbonyl','Terminal alkyne hydration','Addition','Terminal alkyne → methyl ketone (or aldehyde for acetylene). Tautomerization is included as a net change.',g=>cc(g,3).filter(b=>hydrogen(g,b.a)>0||hydrogen(g,b.b)>0).flatMap(b=>orientations(g,b,'more').map(c=>edits(g,q=>{setBond(q,b.a,b.b,1);append(q,c,'O',2);})))) ,
rule('alkyne-aldehyde','Terminal alkyne hydroboration–oxidation','Addition','Terminal alkyne → aldehyde; tautomerization is included as a net change.',g=>cc(g,3).filter(b=>hydrogen(g,b.a)>0||hydrogen(g,b.b)>0).flatMap(b=>orientations(g,b,'less').map(c=>edits(g,q=>{setBond(q,b.a,b.b,1);append(q,c,'O',2);})))) ,
];
export function products(g,enabled=rules){const bucket=new Map(),out=[];for(const r of enabled)for(const p of r.apply(g)){if(!validate(p)&&!targetAdvisories(p).length&&uniquePush(bucket,p))out.push({graph:p,rule:r});}return out;}
