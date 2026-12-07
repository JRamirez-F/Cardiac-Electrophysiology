'use strict';
// Pure planner. No clinical dose, drug combination, state reset, or outcome logic.
// A plan is an absolute, complete set of factors relative to the frozen control.
const registry=require('./intervention_registry.json');
const regions=Object.keys(registry.regions), targets=registry.targets;
const own=(o,k)=>Object.prototype.hasOwnProperty.call(o,k);
function plan(request){
 if(!Array.isArray(request))throw new Error('Expected array of {region,target,factor}');
 const factors=Object.fromEntries(regions.map(r=>[r,targets.map(()=>1)])), applied=[], skipped=[],seen=new Set();
 for(const row of request){
  if(!row||!own(row,'region')||!own(row,'target')||!own(row,'factor'))throw new Error('Malformed intervention');
  const {region,target,factor}=row;
  if(region!=='all'&&!regions.includes(region))throw new Error('Unknown region: '+region);
  if(!targets.includes(target))throw new Error('Unknown target: '+target);
  if(typeof factor!=='number'||!Number.isFinite(factor)||factor<.25||factor>2)throw new Error('Factor outside PH-01a exploratory range [0.25,2]');
  for(const r of region==='all'?regions:[region]){
   const id=r+'/'+target;if(seen.has(id))throw new Error('Overlapping requests: '+id+'; combine explicitly before applying');seen.add(id);
   const meta=registry.regions[r][target];const item={region:r,target,factor,availability:meta.availability,parameter:meta.parameter};
   if(meta.availability==='inactive'||meta.availability==='absent'){skipped.push({...item,reason:'Target is not active in the frozen baseline'});continue;}
   factors[r][targets.indexOf(target)]=factor;applied.push(item);
  }
 }
 return {version:'PH-01a',factors,applied,skipped,semantics:'Absolute factors relative to control; no stacking; changes must be committed at a common simulation boundary.'};
}
function fromPreset(id){const p=registry.presets.find(x=>x.id===id);if(!p)throw new Error('Unknown preset');throw new Error('Named profiles remain locked pending local validation: '+p.status);}
// Payload for the two numerical workers. Existing electrolyte and autonomic inputs are separate.
function payload(planResult){const f=planResult.factors,p=f.Purkinje,v=f.Ventricle;return {upstream:{SAN:[...f.SAN],Atrium:[...f.Atrium],AVN:[...f.AVN]},pvj:{purkinje:{na:p[0],cal:p[1],kr:p[2],ks:p[3],nal:p[4]},ventricle:{na:v[0],cal:v[1],kr:v[2],ks:v[3],nal:v[4]}}};}
module.exports={plan,fromPreset,payload};
