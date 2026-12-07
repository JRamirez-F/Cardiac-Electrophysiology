from pathlib import Path
s=Path('solver_extended_if_04.c').read_text()
old='double v=y[k],hf=1/(3.686e-6*exp(-(v+2+3.8875)/7.8579)+16*exp((v+2-.4963)/9.1843)),m=1/(6.765*exp((v-2+11.64)/34.77)+8.552*exp(-(v-2+77.42)/5.955));'
assert old in s
s=s.replace(old,'').replace('if(n==46||method!=2){if(h>1.5*hf)', 'if(n==46||method!=2){'+old+'if(h>1.5*hf)')
Path('solver_guard.c').write_text(s)
s=s.replace('static int n=46', 'static int split=0;\nstatic int n=46').replace('for(int j=0;j<19;j++){int l=', 'if(!split)for(int j=0;j<19;j++){int l=')
pos=s.index('static double phi(')
s=s[:pos]+'''static void diffusion(double *state,double dt){
 double lower[20],diag[20],upper[20],bvec[20],cap[20],edge[19],v[20];int ix[20];
 for(int j=0;j<20;j++){ix[j]=j<8?46*j:368+45*(j-8);cap[j]=j<8?399.1393461825*source:153.3576;v[j]=state[ix[j]];}
 for(int j=0;j<19;j++)edge[j]=j==7?g:j<7?cap[j]*.9/.0625:cap[j]*.1171/.0625;
 for(int j=0;j<20;j++){double l=j?dt*.5*edge[j-1]/cap[j]:0,u=j<19?dt*.5*edge[j]/cap[j]:0;lower[j]=-l;upper[j]=-u;diag[j]=1+l+u;bvec[j]=(1-l-u)*v[j]+(j?l*v[j-1]:0)+(j<19?u*v[j+1]:0);}
 for(int j=1;j<20;j++){double m=lower[j]/diag[j-1];diag[j]-=m*upper[j-1];bvec[j]-=m*bvec[j-1];}
 v[19]=bvec[19]/diag[19];for(int j=18;j>=0;j--)v[j]=(bvec[j]-upper[j]*v[j+1])/diag[j];for(int j=0;j<20;j++)state[ix[j]]=v[j];
}
static double backup[N];
''' +s[pos:]
s=s.replace('static int step(double h,double pace,int drive,int method){','static int step(double h,double pace,int drive,int method){\n if(split){for(int i=0;i<n;i++)backup[i]=y[i];diffusion(y,h*.5);rhs(t,y,pace,drive,a,r0);}')
s=s.replace('if(!valid(z))return 0;', 'if(split)diffusion(z,h*.5);if(!valid(z)){if(split)for(int i=0;i<n;i++)y[i]=backup[i];return 0;}')
s=s.replace('while(target-t>1e-9){rhs', 'while(target-t>1e-9){split=0;rhs')
s=s.replace('double h=dt;if(h>target-t)', 'double h=dt;if(n>46&&method==2&&!pace){split=1;for(int j=0;j<20;j++){int k=j<8?46*j:368+45*(j-8);if(fabs(a[k])>.1||y[k]>-60){split=0;break;}}}if(h>target-t)')
s=s.replace('if(h>.04)h=.04;', 'if(!split&&h>.04)h=.04;').replace('if(method!=1)rhs(t,y,pace,drive,a,n>46?r0:0);', 'if(method!=1){int saved=split;split=0;rhs(t,y,pace,drive,a,n>46?r0:0);split=saved;}').replace('t=target;return 1;', 'split=0;t=target;return 1;')
Path('solver_split.c').write_text(s)
