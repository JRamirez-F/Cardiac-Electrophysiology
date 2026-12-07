/* Candidate numerical engine. Exponential midpoint with step doubling; no state clamps. */
'use strict';
(function(){
const M=globalThis.CardiacModel,N=M.INITIAL.length;
const arr=()=>new Float64Array(N);
class Engine{
 constructor({rtol=2e-5,maxStep=.2,atolScale=10}={}){
  this.y=Float64Array.from(M.INITIAL);this.p=Float64Array.from(M.DEFAULT_PARAMS);this.t=0;this.rtol=rtol;this.maxStep=maxStep;this.h=.01;this.bpm=60;this.nextOn=10;this.lastOn=-Infinity;this.off=Infinity;this.pace=0;this.accepted=0;this.rejected=0;
  this.mid=arr();this.dy=arr();this.rate=arr();this.startDy=arr();this.startRate=arr();this.full=arr();this.half=arr();this.fine=arr();this.obs=new Float64Array(M.OBS_NAMES.length+1);
  this.atol=Float64Array.from(M.STATE_NAMES,n=>atolScale*(n==='membrane.v'?1e-6:n.startsWith('intracellular_ions.ca')?1e-10:n.startsWith('intracellular_ions.')?1e-7:1e-9));
 }
 update(bpm,k,herg,na=0,ca=0){
  if(![bpm,k,herg,na,ca].every(Number.isFinite)||bpm<30||bpm>240||k<2.5||k>10||[herg,na,ca].some(x=>x<0||x>75))throw Error('Invalid parameter');
  // Apply new BCL after the next scheduled pulse. Preserve state and pulse already in progress.
  this.bpm=bpm;this.p[0]=k;this.p[1]=M.DEFAULT_PARAMS[1]*(1-herg/100);this.p[2]=M.DEFAULT_PARAMS[2]*(1-na/100);this.p[3]=M.DEFAULT_PARAMS[3]*(1-ca/100);this.h=Math.min(this.h,.01);
 }
 stage(y,t,h,out,reuse=false){
  const {dy,rate,mid,p,pace}=this;
  if(!reuse) M.evaluate(y,p,pace,t,this.startDy,this.startRate,null);
  const d0=this.startDy,r0=this.startRate;
  for(let i=0;i<N;i++)mid[i]=y[i]+d0[i]*(r0[i]?-Math.expm1(-r0[i]*h/2)/r0[i]:h/2);
  M.evaluate(mid,p,pace,t+h/2,dy,rate,null);
  for(let i=0;i<N;i++)out[i]=y[i]+(dy[i]+rate[i]*(mid[i]-y[i]))*(rate[i]?-Math.expm1(-rate[i]*h)/rate[i]:h);
 }
 events(){
  if(this.t>=this.off-1e-9){this.pace=0;this.off=Infinity;this.h=Math.min(this.h,.005);}
  if(this.t>=this.nextOn-1e-9){this.pace=1;this.lastOn=this.nextOn;this.off=this.nextOn+1;this.nextOn+=60000/this.bpm;this.h=Math.min(this.h,.005);}
 }
 advance(target){
  if(target<this.t-1e-8)throw Error('Cannot integrate backwards');
  let attempts=0;
  while(this.t<target-1e-10){
   if(++attempts>1000000)throw Error('step budget exhausted');
   this.events();const limit=Math.min(target,this.nextOn,this.off);const h=Math.min(this.h,this.maxStep,limit-this.t);
   if(h<1e-10){this.t=limit;continue;}
   this.stage(this.y,this.t,h,this.full);this.stage(this.y,this.t,h/2,this.half,true);this.stage(this.half,this.t+h/2,h/2,this.fine);
   let err=0;
   for(let i=0;i<N;i++){
    const z=Math.abs(this.fine[i]-this.full[i])/(3*(this.atol[i]+this.rtol*Math.max(Math.abs(this.y[i]),Math.abs(this.fine[i]))));
    if(!Number.isFinite(z)){err=Infinity;break;}err=Math.max(err,z);
   }
   for(let i=2;i<=11;i++)if(!(this.fine[i]>0))err=Infinity;
   if(err<=1){this.y.set(this.fine);this.t+=h;this.accepted++;}else{this.rejected++;if(h<1e-8)throw Error('Numerical step underflow at '+this.t);}
   const factor=err===0?2:Math.max(.15,Math.min(2,.85*Math.pow(err,-1/3)));
   // Do not penalize next step for a short output boundary unless error requires it.
   this.h=Math.min(this.maxStep,err<=1&&h<this.h*.5?Math.max(this.h,h*factor):h*factor);
  }
  this.t=target;this.events();return this;
 }
 sample(){M.evaluate(this.y,this.p,this.pace,this.t,this.dy,this.rate,this.obs);return this.obs;}
}
globalThis.CardiacEngine=Engine;
})();
