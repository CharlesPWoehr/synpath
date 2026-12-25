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
function epoxyHalide(g,e){return g.atoms.flatMap(a=>{const n=ns(g,a.id,'C',1);if(a.el!=='O'||n.length!==2||!ns(g,n[0].id,'C',1).some(x=>x.id===n[1].id))return [];const b={a:n[0].id,b:n[1].id};const mode=Math.max(carb(g,b.a),carb(g,b.b))>=3?'more':'less';return orientations(g,b,mode).map(c=>edits(g,q=>{setBond(q,a.id,c,0);append(q,c,e);}));});}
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
rule('epoxide-hbr','Epoxide opening with bromide','Addition','Opens a protonated epoxide to a vicinal bromohydrin; attack favors the less substituted carbon unless one epoxide carbon is tertiary. Stereochemistry excluded.',g=>epoxyHalide(g,'Br')),
rule('epoxide-hcl','Epoxide opening with chloride','Addition','Opens a protonated epoxide to a vicinal chlorohydrin; attack favors the less substituted carbon unless one is tertiary.',g=>epoxyHalide(g,'Cl')),
rule('epoxidation','Alkene epoxidation','Addition','Converts the double bond to a three-membered cyclic ether.',g=>cc(g,2).map(b=>edits(g,q=>{setBond(q,b.a,b.b,1);const o=append(q,b.a,'O');setBond(q,o,b.b,1);}))),
rule('epoxide-open','Epoxide hydrolysis','Hydrolysis','Opens a three-membered cyclic ether to a vicinal diol.',g=>g.atoms.flatMap(a=>{const n=ns(g,a.id,'C',1);if(a.el!=='O'||n.length!==2||!ns(g,n[0].id,'C',1).some(x=>x.id===n[1].id))return [];return [edits(g,q=>{setBond(q,a.id,n[1].id,0);append(q,n[1].id,'O');})];})),
rule('diol','Alkene dihydroxylation','Addition','Adds OH to both carbons of the double bond.',g=>cc(g,2).map(b=>edits(g,q=>{setBond(q,b.a,b.b,1);append(q,b.a,'O');append(q,b.b,'O');}))),
rule('alcohol-oxidation','Alcohol oxidation','Oxidation','Primary alcohol → aldehyde; secondary alcohol → ketone. Excludes tertiary alcohols.',g=>alcohols(g).filter(([c])=>hydrogen(g,c)>=1&&neighbors(g,c).every(n=>el(g,n.id)==='C'||el(g,n.id)==='O')&&ns(g,c,'O').length===1).map(([c,o])=>edits(g,q=>setBond(q,c,o,2)))),
rule('primary-alcohol-acid','Primary alcohol oxidation to acid','Oxidation','Primary alcohol → carboxylic acid with a strong aqueous oxidant; includes aldehyde oxidation as a net change.',g=>alcohols(g).filter(([c,o])=>carb(g,c)<=1&&hydrogen(g,c)>=2&&neighbors(g,c).every(n=>n.id===o||el(g,n.id)==='C')).map(([c,o])=>edits(g,q=>{setBond(q,c,o,2);append(q,c,'O');}))),
rule('aldehyde-oxidation','Aldehyde oxidation','Oxidation','Aldehyde → carboxylic acid.',g=>carbonyl(g).filter(([c])=>aldeKet(g,c)&&hydrogen(g,c)>=1).map(([c])=>edits(g,q=>{append(q,c,'O');}))),
rule('carbonyl-reduction','Aldehyde / ketone reduction','Reduction','C=O → alcohol. Retains the carbon skeleton.',g=>carbonyl(g).filter(([c])=>aldeKet(g,c)).map(([c,o])=>edits(g,q=>setBond(q,c,o,1)))),
rule('acid-reduction','Carboxylic acid reduction','Reduction','COOH → primary alcohol (formal net transformation).',g=>carbonyl(g).flatMap(([c,o])=>acidOH(g,c).map(n=>edits(g,q=>{removeAtom(q,n.id);setBond(q,c,o,1);})))) ,
rule('ester-reduction','Ester reduction (acyl fragment)','Reduction','Ester → primary alcohol from its acyl fragment; the other alcohol coproduct is omitted.',g=>carbonyl(g).flatMap(([c,o])=>ns(g,c,'O',1).flatMap(n=>ns(g,n.id,'C',1).filter(z=>z.id!==c).map(()=>edits(g,q=>{setBond(q,c,n.id,0);setBond(q,c,o,1);return component(q,c);}))))),
rule('dehydration','Alcohol dehydration','Elimination','Removes OH and an adjacent hydrogen to form C=C. Enumerates regioisomers; not a product-ratio prediction.',g=>alcohols(g).flatMap(([c,o])=>ns(g,c,'C',1).filter(n=>hydrogen(g,n.id)>0&&neighbors(g,n.id).every(x=>x.o===1&&el(g,x.id)==='C')).map(n=>edits(g,q=>{removeAtom(q,o);setBond(q,c,n.id,2);})))) ,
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
export function products(g,enabled=rules,{distinctRules=false}={}){const bucket=new Map(),out=[];for(const r of enabled){const local=distinctRules?new Map():bucket;for(const p of r.apply(g)){if(!validate(p)&&!targetAdvisories(p).length&&uniquePush(local,p))out.push({graph:p,rule:r});}}return out;}

// Reagent examples are independently authored teaching annotations, linked to
// textbook references. They are reaction-class examples, not optimized protocols.
const refBase='https://openstax.org/books/organic-chemistry/pages/';
const cond=(short,reagents,note,section)=>({short,reagents,note,reference:refBase+section});
export const reactionGuide={
 'alkene-hydrogenation':cond('Hydrogenation','H₂, Pd/C (or Pt catalyst)','Other reducible groups may react; alkene stereochemistry is not modeled.','8-6-reduction-of-alkenes-hydrogenation'),
 'alkyne-hydrogenation':cond('Full hydrogenation','H₂, Pd/C; complete catalytic reduction','Unpoisoned catalyst gives the alkane rather than stopping at an alkene.','9-5-reduction-of-alkynes'),
 'alkyne-partial':cond('Partial reduction','H₂, Lindlar catalyst','Normally gives a cis (Z) alkene when applicable; the graph omits E/Z information.','9-5-reduction-of-alkynes'),
 'hydration':cond('Markovnikov hydration','1) Hg(OAc)₂, H₂O/THF; 2) NaBH₄','Oxymercuration–demercuration avoids carbocation skeletal rearrangements; mercury reagents are hazardous.','8-4-hydration-of-alkenes-addition-of-h2o-by-oxymercuration'),
 'hydroboration':cond('Hydroboration–oxidation','1) BH₃·THF; 2) H₂O₂, aqueous NaOH','The alcohol is on the less substituted carbon; H/OH addition is syn.','8-5-hydration-of-alkenes-addition-of-h2o-by-hydroboration'),
 'bromohydrin':cond('Bromohydrin formation','Br₂, H₂O (aqueous conditions)','OH favors the more substituted carbon and Br the neighboring carbon; usually anti addition.','8-3-halohydrins-from-alkenes-addition-of-ho-x'),
 'chlorohydrin':cond('Chlorohydrin formation','Cl₂, H₂O (aqueous conditions)','OH favors the more substituted carbon; anti addition is not tracked.','8-3-halohydrins-from-alkenes-addition-of-ho-x'),
 'alkene-hbr':cond('Hydrobromination','HBr; no peroxide or radical initiator','Ionic Markovnikov addition; rearrangements and competing additions may occur.','8-summary-of-reactions'),
 'alkene-hcl':cond('Hydrochlorination','HCl; ionic addition conditions','Markovnikov addition; carbocation rearrangements may change the major product.','8-summary-of-reactions'),
 'alkene-dibromide':cond('Dibromide formation','Br₂, nonaqueous inert solvent (e.g. CH₂Cl₂)','Exclude water when seeking the dibromide rather than a halohydrin. Anti addition.','8-summary-of-reactions'),
 'alkene-dichloride':cond('Dichloride formation','Cl₂, nonaqueous inert solvent (e.g. CH₂Cl₂)','Water can divert this reaction to chlorohydrin formation. Anti addition.','8-summary-of-reactions'),
 'epoxide-hbr':cond('Epoxide opening · Br','Anhydrous HBr, ether','Usually attacks a less hindered primary/secondary carbon; a tertiary epoxide carbon tends to be attacked preferentially. Anti opening.','18-5-reactions-of-epoxides-ring-opening'),
 'epoxide-hcl':cond('Epoxide opening · Cl','Anhydrous HCl, ether','Usually attacks a less hindered primary/secondary carbon; a tertiary epoxide carbon tends to be attacked preferentially. Anti opening.','18-5-reactions-of-epoxides-ring-opening'),
 'epoxidation':cond('Epoxidation','mCPBA (peroxyacid), CH₂Cl₂','Alkene geometry is retained in the epoxide; other oxidizable groups may react.','8-7-oxidation-of-alkenes-epoxidation-and-hydroxylation'),
 'epoxide-open':cond('Epoxide hydrolysis','Dilute aqueous acid (H₃O⁺), H₂O','Anti ring opening gives a vicinal diol; stereochemistry not tracked.','18-5-reactions-of-epoxides-ring-opening'),
 'diol':cond('Syn dihydroxylation','Catalytic OsO₄, NMO; aqueous organic medium','Syn diol rather than oxidative cleavage; osmium tetroxide is highly hazardous.','8-7-oxidation-of-alkenes-epoxidation-and-hydroxylation'),
 'alcohol-oxidation':cond('Alcohol oxidation','Dess–Martin periodinane (DMP), CH₂Cl₂','A nonaqueous oxidation can stop at an aldehyde from a primary alcohol; secondary alcohols give ketones.','17-summary-of-reactions'),
 'primary-alcohol-acid':cond('Alcohol → acid','CrO₃, aqueous H₂SO₄, acetone (Jones oxidation)','Aqueous oxidation carries a primary alcohol through the aldehyde to the acid. Other oxidizable groups may react.','17-summary-of-reactions'),
 'aldehyde-oxidation':cond('Aldehyde oxidation','CrO₃, aqueous H₂SO₄, acetone (Jones oxidation)','Water permits aldehyde oxidation to the acid; alcohols and other oxidizable sites may also react.','19-3-oxidation-of-aldehydes-and-ketones'),
 'carbonyl-reduction':cond('Carbonyl reduction','NaBH₄, alcoholic solvent; aqueous workup','NaBH₄ is typically suitable for aldehydes and ketones rather than carboxylic acids. Other carbonyls may also reduce.','17-4-alcohols-from-carbonyl-compounds-reduction'),
 'acid-reduction':cond('Acid reduction','1) LiAlH₄, dry ether or THF; 2) aqueous workup','Do not substitute NaBH₄ for this carboxylic acid reduction; other reducible groups may react.','17-4-alcohols-from-carbonyl-compounds-reduction'),
 'ester-reduction':cond('Ester reduction','1) LiAlH₄, dry ether or THF; 2) aqueous workup','Both ester fragments give alcohol products; only the acyl-derived alcohol is tracked. Other reducible sites can react.','17-4-alcohols-from-carbonyl-compounds-reduction'),
 'dehydration':cond('Alcohol dehydration','POCl₃, pyridine (secondary/tertiary alcohols)','Elimination regiochemistry depends on structure; the selected alkene may be a minor isomer.','17-6-reactions-of-alcohols'),
 'alcohol-bromide':cond('Alcohol → bromide','PBr₃; dry organic solvent','Primary or secondary alcohol substitution; inversion at a stereocenter is not represented.','17-6-reactions-of-alcohols'),
 'alcohol-chloride':cond('Alcohol → chloride','SOCl₂, pyridine','For primary/secondary alcohols; stereochemical outcome depends on conditions and is unmodeled.','17-6-reactions-of-alcohols'),
 'alpha-bromination':cond('α-Bromination','Br₂, acidic medium (enol pathway)','One α substitution is modeled; regioselectivity depends on which enol is formed. Strongly basic conditions can cause further halogenation.','22-3-alpha-halogenation-of-aldehydes-and-ketones'),
 'alpha-chlorination':cond('α-Chlorination','Cl₂, acidic medium (enol pathway)','One α substitution is modeled; regioselectivity depends on which enol is formed.','22-3-alpha-halogenation-of-aldehydes-and-ketones'),
 'alkyl-substitution':cond('Halide → alcohol','Aqueous NaOH or KOH; substitution-favoring conditions','Most suitable for unhindered primary halides; secondary substrates can compete with E2.','11-12-a-summary-of-reactivity-sn1-sn2-e1-e1cb-and-e2'),
 'alkyl-elimination':cond('E2 elimination','NaOEt, EtOH; elimination-favoring conditions','Requires an accessible anti-periplanar β H; a small base generally favors the more substituted alkene.','11-8-the-e2-reaction-and-the-deuterium-isotope-effect'),
 'methyl-ester':cond('Methyl esterification','CH₃OH, catalytic H₂SO₄; equilibrium favors ester with excess alcohol','Fischer esterification is reversible; acid-sensitive functionality may be incompatible.','21-3-reactions-of-carboxylic-acids'),
 'ester-hydrolysis':cond('Ester hydrolysis','1) Aqueous NaOH, warming; 2) acidic workup','The graph retains the carboxylic acid fragment; an alcohol coproduct is omitted.','21-6-chemistry-of-esters'),
 'amide-hydrolysis':cond('Amide hydrolysis','Aqueous acid and heat','The graph retains the acid fragment; nitrogen-containing coproduct is omitted. Other hydrolyzable groups may react.','21-7-chemistry-of-amides'),
 'amide-formation':cond('Amide formation','1) SOCl₂ (acid chloride formation); 2) NH₃ in excess','Two operations collapsed into one net graph step. Mixing the acid and ammonia alone normally gives a salt.','21-4-chemistry-of-acid-halides'),
 'methyl-addition':cond('Methyl Grignard addition','1) CH₃MgBr, dry ether or THF; 2) H₃O⁺ workup','Requires absence of proton donors; additional electrophilic sites can compete.','17-summary-of-reactions'),
 'alkyne-carbonyl':cond('Markovnikov alkyne hydration','HgSO₄, aqueous H₂SO₄','Terminal alkyne gives a methyl ketone (acetylene gives acetaldehyde) via tautomerization.','9-4-hydration-of-alkynes'),
 'alkyne-aldehyde':cond('Alkyne hydroboration','1) Disiamylborane (Sia₂BH), THF; 2) H₂O₂, aqueous NaOH','Bulky borane limits double addition; terminal alkyne gives an aldehyde after tautomerization.','9-4-hydration-of-alkynes')
};
export function conditionsFor(step){
 const base=reactionGuide[step.rule.id];
 if(!base)return {short:step.rule.name,reagents:'Not documented',note:'Consult a reaction reference.'};
 const guide={...base}, g=step.before, p=step.after;
 if(step.rule.id==='dehydration'){
  const site=alcohols(g).find(([c,o])=>!atom(p,o));
  if(site&&carb(g,site[0])<=1){guide.reagents='Concentrated H₂SO₄, heat (primary alcohol dehydration)';guide.note='High-temperature elimination competes with ether formation. Rearrangements or other reactions are substrate-dependent.';}
 }
 if(step.rule.id==='alkyl-elimination'||step.rule.id==='dehydration'){
  const formed=cc(p,2).find(b=>!cc(g,2).some(x=>(x.a===b.a&&x.b===b.b)||(x.a===b.b&&x.b===b.a)));
  if(formed){const degree=b=>carb(p,b.a)+carb(p,b.b);
   const variants=step.rule.apply(g).filter(q=>!validate(q));
   const max=Math.max(degree(formed),...variants.map(q=>{const b=cc(q,2).find(b=>!cc(g,2).some(x=>(x.a===b.a&&x.b===b.b)||(x.a===b.b&&x.b===b.a)));return b?carb(q,b.a)+carb(q,b.b):0;}));
   if(degree(formed)<max){
    if(step.rule.id==='alkyl-elimination'){guide.reagents='Bulky base (e.g. KOtBu), tert-butanol; E2 conditions';guide.note='The less substituted alkene may be favored by a bulky base; verify geometry and competing reactions.';}
    else guide.note+=' This target is less substituted than another possible alkene; selectively obtaining it requires additional validation.';
   }
  }
 }
 if(step.rule.id.startsWith('alpha-')){
  const added=p.atoms.find(a=>!atom(g,a.id)&&hal.has(a.el));
  const c=added&&neighbors(p,added.id)[0]?.id;
  if(c!==undefined){
    const sites=carbonyl(g).filter(([x])=>aldeKet(g,x)).flatMap(([x])=>ns(g,x,'C',1).filter(n=>sp3(g,n.id)&&hydrogen(g,n.id)>0));
    if(sites.some(n=>carb(g,n.id)>carb(g,c)))guide.note+=' The drawn site is less substituted than an alternative α site; acid conditions may favor another product, so site-selective conditions need verification.';
  }
 }
 if(['alkene-hydrogenation','alkyne-hydrogenation','alkyne-partial','hydration','hydroboration','bromohydrin','chlorohydrin','alkene-hbr','alkene-hcl','alkene-dibromide','alkene-dichloride','epoxidation','diol'].includes(step.rule.id)&&cc(g,2).length+cc(g,3).length>1)guide.note+=' Multiple unsaturated sites are present; selective conversion of only the drawn bond is not established.';
 if(step.rule.id==='carbonyl-reduction'&&g.atoms.some(a=>hal.has(a.el)))guide.note+=' Check retention of the halogen; α-halo carbonyls and haloalcohols can undergo side reactions.';
 return guide;
}
