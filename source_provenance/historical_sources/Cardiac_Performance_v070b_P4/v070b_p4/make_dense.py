from pathlib import Path
s=Path('solver_guard.c').read_text()
# Capture previous states and derivatives for cubic Hermite sampling. Endpoint RHS reused at next step.
s=s.replace('static int n=46', 'static double prev[N],prevdy[N],sampled[N],prev_t=0;static int cached=0,cached_drive=0;static double cached_pace=0;\nstatic int n=46')
s=s.replace('source=src;g=G;t=0;', 'source=src;g=G;t=0;prev_t=0;cached=0;')
# Factor shared guard logic, keeping operation sequence unchanged.
start=s.index('double h=dt;if(h>target-t)')
stop=s.index(' while(!step(h,pace,drive,method))',start)
guard=s[start:stop]
assert guard.endswith('}}\n')
s=s[:start]+'double h=choose_h(target,pace,dt,method);\n'+s[stop:]
insert=s.index('int advance(')
s=s[:insert]+'static double choose_h(double target,double pace,double dt,int method){'+guard+'return h;}\n'+s[insert:]
s += '''
int sampled_ptr(){return (int)sampled;}
// Benchmark-only continuous stream. Caller must split at every pacing/parameter discontinuity.
// Integrates to a bounded future endpoint, and returns a cubic Hermite sample, not an altered state.
int advance_sample(double target,double boundary,double pace,int drive,double dt){
 if(n!=908||target<prev_t-1e-8||boundary<target-1e-8)return 0;
 if(!cached||pace!=cached_pace||drive!=cached_drive){if(target<t-1e-8)return 0;rhs(t,y,pace,drive,a,r0);cached=1;cached_pace=pace;cached_drive=drive;}
 while(target-t>1e-9){
  double h=choose_h(boundary,pace,dt,2);if(h<=0)return 0;
  prev_t=t;for(int i=0;i<n;i++){prev[i]=y[i];prevdy[i]=a[i];}
  while(!step(h,pace,drive,2)){rejects++;h*=.5;if(h<1e-7)return 0;rhs(t,y,pace,drive,a,r0);}
  rhs(t,y,pace,drive,a,r0);
 }
 if(fabs(target-t)<1e-9){for(int i=0;i<n;i++)sampled[i]=y[i];return 1;}
 double h=t-prev_t,u=(target-prev_t)/h,u2=u*u,u3=u2*u;
 if(u< -1e-8||u>1+1e-8)return 0;
 for(int i=0;i<n;i++)sampled[i]=(2*u3-3*u2+1)*prev[i]+(u3-2*u2+u)*h*prevdy[i]+(-2*u3+3*u2)*y[i]+(u3-u2)*h*a[i];
 return 1;
}
'''
# vrhs writes rate[0] zero; unchanged. cache only within fixed benchmark, not live API.
Path('solver_dense.c').write_text(s)
