#include "ionic_tables.c"
#define N 908
static double y[N],a[N],b[N],c[N],d[N],z[N],r[N],r0[N],out[20],p[7]={5.4,1.8,1,1,1,1,1},vp[4]={5,.0321,11.7802,.000083757};
static double x2[N],x3[N],x4[N],ef[N]; static int idxif[48],nif=0;
static double prev[N],prevdy[N],sampled[N],prev_t=0;static int cached=0,cached_drive=0;static double cached_pace=0;
static int n=46,mode=0,source=1;static double g=100,t=0,minstep=1;static int rejects=0,steps=0;
int state_ptr(){return (int)y;} int params_ptr(){return (int)p;} int vparams_ptr(){return (int)vp;} int obs_ptr(){return (int)out;} int derivative_ptr(){return (int)a;}
void reset(int tissue,int src,double G){init_tables();n=tissue?908:46;nif=0;if(tissue){for(int j=0;j<8;j++){idxif[nif++]=46*j+13;idxif[nif++]=46*j+14;idxif[nif++]=46*j+19;}for(int j=0;j<12;j++){idxif[nif++]=368+45*j+12;idxif[nif++]=368+45*j+17;}}source=src;g=G;t=0;prev_t=0;cached=0;minstep=1;rejects=steps=0;}
int rejected(){return rejects;} int accepted(){return steps;} double min_step(){return minstep;}
static void rhs(double time,const double*s,double pace,int drive,double*dy,double*rate){
 if(n==46){if(rate)for(int i=0;i<46;i++)rate[i]=0;prhs(time,s,pace,p,dy,0,rate);return;}
 for(int j=0;j<20;j++){int k=j<8?46*j:368+45*(j-8);if(j<8){if(rate)for(int i=0;i<46;i++)rate[k+i]=0;prhs(time,s+k,drive==1&&j<4?pace:0,p,dy+k,0,rate?rate+k:0);}else{double temp[45];vrhs(s+k,vp,drive==2&&j>=12?pace:0,time,dy+k,rate?rate+k:temp,0);}}
 // Capacitance normalized current; native P stimulus -66 A/F, V -53 A/F.
 for(int j=0;j<19;j++){int l=j<8?46*j:368+45*(j-8),rr=j+1<8?46*(j+1):368+45*(j+1-8);double cl=j<8?399.1393461825*source:153.3576,cr=j+1<8?399.1393461825*source:153.3576;double ge=j==7?g:j<7?cl*.9/.0625:cl*.1171/.0625;double i=ge*(s[l]-s[rr]);dy[l]-=i/cl;dy[rr]+=i/cr;}
}
void deriv(double pace,int drive){rhs(t,y,pace,drive,a,0);} void sample(double pace){prhs(t,y,pace,p,a,out,0);}
static int valid(const double*x){for(int j=0;j<(n==46?1:20);j++){int k=j<8?46*j:368+45*(j-8),pnode=j<8,m=pnode?46:45;for(int i=0;i<m;i++){double q=x[k+i];if(!isfinite(q)||(i==0&&(q< -200||q>100)))return 0;if(pnode){if(i>=1&&i<=12&&q<=0)return 0;if(((i>=13&&i<=41)||i>=44)&&(q< -1e-8||q>1+1e-8))return 0;}else{if(i>=2&&i<=11&&q<=0)return 0;if(i>=12&&i<=42&&(q< -1e-7||q>1+1e-7))return 0;}}}return 1;}
static double phi(double rate,double h){return rate?-expm1(-rate*h)/rate:h;}
static int step(double h,double pace,int drive,int method){
 if(method==1){rhs(t,y,pace,drive,a,r0);for(int i=0;i<n;i++)z[i]=y[i]+a[i]*phi(r0[i],h*.5);rhs(t+h*.5,z,pace,drive,b,r);for(int i=0;i<n;i++)z[i]=y[i]+(b[i]+r[i]*(z[i]-y[i]))*phi(r[i],h);}
 else if(method==2){
 // Lawson integrating-factor RK4: only the ventricular m and mL rates are frozen per step.
 // All other states, including membrane voltage and electrical coupling, remain ordinary RK4.
 // Ordinary RK4 for all states; correct only the 24 transformed states.
 for(int i=0;i<n;i++)z[i]=y[i]+h*.5*a[i];
 for(int j=0;j<nif;j++){int i=idxif[j];ef[i]=exp(-r0[i]*h*.5);x2[i]=h*.5*ef[i]*a[i];z[i]=y[i]+x2[i];}
 rhs(t+h*.5,z,pace,drive,b,0);
 for(int i=0;i<n;i++)z[i]=y[i]+h*.5*b[i];
 for(int j=0;j<nif;j++){int i=idxif[j];x3[i]=h*.5*(b[i]+r0[i]*x2[i]);z[i]=y[i]+x3[i];}
 rhs(t+h*.5,z,pace,drive,c,0);
 for(int i=0;i<n;i++)z[i]=y[i]+h*c[i];
 for(int j=0;j<nif;j++){int i=idxif[j];x4[i]=h*ef[i]*(c[i]+r0[i]*x3[i]);z[i]=y[i]+x4[i];}
 rhs(t+h,z,pace,drive,d,0);
 for(int i=0;i<n;i++)z[i]=y[i]+h/6*(a[i]+2*b[i]+2*c[i]+d[i]);
 for(int j=0;j<nif;j++){int i=idxif[j];double rate=r0[i];z[i]=y[i]+h/6*(ef[i]*ef[i]*a[i]+2*ef[i]*(b[i]+rate*x2[i])+2*ef[i]*(c[i]+rate*x3[i])+d[i]+rate*x4[i]);}
 }
 else {for(int i=0;i<n;i++)z[i]=y[i]+h*a[i]/2;rhs(t+h/2,z,pace,drive,b,0);for(int i=0;i<n;i++)z[i]=y[i]+h*b[i]/2;rhs(t+h/2,z,pace,drive,c,0);for(int i=0;i<n;i++)z[i]=y[i]+h*c[i];rhs(t+h,z,pace,drive,d,0);for(int i=0;i<n;i++)z[i]=y[i]+h*(a[i]+2*b[i]+2*c[i]+d[i])/6;}
 if(!valid(z))return 0;for(int i=0;i<n;i++)y[i]=z[i];t+=h;steps++;if(h<minstep)minstep=h;return 1;
}
static double choose_h(double target,double pace,double dt,int method){double h=dt;if(h>target-t)h=target-t;
 if(method!=1){for(int j=0;j<(n==46?1:8);j++){int k=j*46;double cap=(p[0]<3.5||pace||fabs(a[k])>.5)?.01:dt;if(h>cap)h=cap;if(n==46||method!=2){double v=y[k],hf=1/(3.686e-6*exp(-(v+2+3.8875)/7.8579)+16*exp((v+2-.4963)/9.1843)),m=1/(6.765*exp((v-2+11.64)/34.77)+8.552*exp(-(v-2+77.42)/5.955));if(h>1.5*hf)h=1.5*hf;if(h>1.5*m)h=1.5*m;}else{for(int i=13;i<=41;i++)if(i!=13&&i!=14&&i!=19&&r0[k+i]>0&&h>1.5/r0[k+i])h=1.5/r0[k+i];}}
 if(n>46){if(h>.04)h=.04;for(int j=0;j<12;j++){int k=368+45*j;if(fabs(a[k])>.5&&h>.005)h=.005;for(int i=12;i<=42;i++){double rate=r0[k+i];if(rate>0&&(method!=2||(i!=12&&i!=17))&&h>1.5/rate)h=1.5/rate;}}}}
return h;}
int advance(double target,double pace,int drive,double dt,int method){while(target-t>1e-9){rhs(t,y,pace,drive,a,n>46&&method!=1?r0:0);double h=choose_h(target,pace,dt,method);
 while(!step(h,pace,drive,method)){rejects++;h*=.5;if(h<1e-7)return 0;if(method!=1)rhs(t,y,pace,drive,a,n>46?r0:0);}}
 t=target;return 1;}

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
