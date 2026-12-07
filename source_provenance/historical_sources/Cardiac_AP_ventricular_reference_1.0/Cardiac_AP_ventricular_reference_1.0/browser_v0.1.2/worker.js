'use strict';
// Integration is independent of the display. Maintain a short look-ahead,
// never skip physiological time; yield frequently to parameter messages.
const e=new CardiacEngine();
const AHEAD=300,BUDGET=12,REPORT=400;
let running=true,wallOrigin=performance.now(),simOrigin=0,compute=0,simCompute=0,seq=0,lastReport=0,controls={bpm:60,k:5,herg:0,na:0,ca:0},metrics=null,beat=null,lastSample=null;
let displayTime=0;
let lastWindowCompute=0,lastWindowSim=0,maxChunk=0,scheduled=false;
const stateSnapshot=()=>Array.from(e.y);
function updateMetric(t,o){
 const stim=o[15]<0;
 if(stim&&(!lastSample||!lastSample.stim))beat={on:t,rest:lastSample?lastSample.v:o[0],peak:o[0],peakCa:o[1]*1e6,minNa:o[2],dv:-Infinity,act:t,apd:null,preCa:o[1]*1e6};
 if(beat){const b=beat;b.peak=Math.max(b.peak,o[0]);b.peakCa=Math.max(b.peakCa,o[1]*1e6);b.minNa=Math.min(b.minNa,o[2]);if(t-b.on<20&&o[19]>b.dv){b.dv=o[19];b.act=t;}const th=b.rest+.1*(b.peak-b.rest);if(b.apd===null&&t-b.on>10&&lastSample&&lastSample.v>th&&o[0]<=th){b.apd=lastSample.t+(t-lastSample.t)*(lastSample.v-th)/(lastSample.v-o[0])-b.act;metrics={...b};}}
 lastSample={stim,v:o[0],t};
}
const channel=new MessageChannel();channel.port1.onmessage=()=>{scheduled=false;loop()};
function schedule(delay=0){if(scheduled||!running)return;scheduled=true;if(delay)setTimeout(()=>{scheduled=false;loop()},delay);else channel.port2.postMessage(0);}
function loop(){
 if(!running)return;
 try{
  const ts=performance.now(),desired=simOrigin+(ts-wallOrigin),target=Math.max(e.t,Math.min(desired+AHEAD,displayTime+600)),rows=[],before=e.t;
  // 12 ms soft budget: one sample advance can overrun it, but never a whole beat.
  while(e.t<target-1e-8 && performance.now()-ts<BUDGET){
   const since=e.t-e.lastOn,close=e.pace||e.nextOn-e.t<.5||since<4&&since>=0;
   const h=close?.01:.5,dest=Math.min(target,e.t+h,e.nextOn,e.off);
   if(dest<=e.t+1e-9){e.events();continue;}
   e.advance(dest);const o=e.sample();updateMetric(e.t,o);
   rows.push([e.t,o[0],o[1]*1e6,o[2],o[3],o[4],(1-o[10])*o[6]*o[7]+o[10]*o[8]*o[9],o[14],o[11],o[12],o[13]]);
  }
  const duration=performance.now()-ts;if(rows.length){compute+=duration;simCompute+=e.t-before;maxChunk=Math.max(maxChunk,duration);postMessage({type:'samples',rows});}
  const now=performance.now(),expected=simOrigin+(now-wallOrigin);
  if(now-lastReport>REPORT){lastReport=now;const work=compute-lastWindowCompute,advance=simCompute-lastWindowSim;postMessage({type:'diag',solver:{rtol:e.rtol,maxStep:e.maxStep,atol:Array.from(e.atol)},sim:e.t,computeFactor:simCompute/Math.max(compute,1e-9),recentComputeFactor:work>0?advance/work:null,lag:Math.max(0,expected-e.t),lead:e.t-expected,maxChunkMs:maxChunk,accepted:e.accepted,rejected:e.rejected,metrics,controls,state:stateSnapshot(),sequence:seq});lastWindowCompute=compute;lastWindowSim=simCompute;}
  schedule(e.t>=Math.min(expected+AHEAD,displayTime+600)-10?8:0);
 }catch(err){running=false;postMessage({type:'error',message:String(err),t:e.t});}
}
onmessage=ev=>{try{const m=ev.data;if(m.type==='displayClock'){if(Number.isFinite(m.t))displayTime=m.t;}else if(m.type==='controls'){const before=stateSnapshot();e.update(m.bpm,m.k,m.herg,m.na,m.ca);controls={bpm:m.bpm,k:m.k,herg:m.herg,na:m.na,ca:m.ca};seq++;postMessage({type:'ack',sequence:seq,t:e.t,stateDelta:Math.max(...before.map((v,i)=>Math.abs(v-e.y[i]))),controls});}else if(m.type==='pause'){running=false;}else if(m.type==='resume'){if(!running){running=true;wallOrigin=performance.now();simOrigin=e.t;schedule();}}}catch(err){postMessage({type:'error',message:String(err),t:e.t});}};
postMessage({type:'ready',states:e.y.length});schedule();
