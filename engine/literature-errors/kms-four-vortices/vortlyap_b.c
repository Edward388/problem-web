/* vortlyap_b.c - point vortices on S^2, including surface s2z (S^2 dynamics, strengths with zero sum, level -1 only).
   Point vortices on RP^2 (lifted to antipodal pairs on S^2, Balabanova-Montaldi)
   and on S^2 (control). Two-trajectory Benettin largest Lyapunov exponent, DOPRI5 adaptive, renormalisation every unit time.
   Usage: vortlyap SURF N LEVEL SEED COUNT T
     SURF  rp2 | s2 ; N number of vortices (3 or 4)
     LEVEL alpha in degrees for the momentum construction (see make_ic); -1 = generic (no constraint)
   Output: one line per orbit:  ORBIT surf N level seed k rho lam_T4 lam_T2 lam_T dH dL status
   status OK, or FAIL_STEP (step size underflow / too many steps). Floating point only. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 8
static int NV, SURF; /* SURF 0 = rp2, 1 = s2, 2 = s2z (S^2, strengths with zero sum) */
static double G[MAXN];
static const double FPI = 4.0*M_PI;
static unsigned long long rs;
static double urand(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return (double)(rs>>11)*(1.0/9007199254740992.0); }
static double nrand(void){ double u=urand(),v=urand(); if(u<1e-300)u=1e-300; return sqrt(-2*log(u))*cos(2*M_PI*v); }
static void cross(const double*a,const double*b,double*c){ c[0]=a[1]*b[2]-a[2]*b[1]; c[1]=a[2]*b[0]-a[0]*b[2]; c[2]=a[0]*b[1]-a[1]*b[0]; }
static void rhs1(const double*x,double*f){ /* x: 3*NV */
  for(int i=0;i<3*NV;i++) f[i]=0;
  for(int i=0;i<NV;i++) for(int j=0;j<NV;j++){ if(i==j) continue;
    const double*xi=x+3*i,*xj=x+3*j; double c=xi[0]*xj[0]+xi[1]*xj[1]+xi[2]*xj[2];
    double w = SURF==0 ? 2.0/(1.0-c*c) : 1.0/(1.0-c);
    double cr[3]; cross(xi,xj,cr);
    for(int a=0;a<3;a++) f[3*i+a]+=G[j]*w*cr[a]/FPI; }
}
static void rhs(const double*y,double*f){ rhs1(y,f); rhs1(y+3*NV,f+3*NV); }
static double ham(const double*x){ double h=0; for(int i=0;i<NV;i++) for(int j=i+1;j<NV;j++){
  const double*xi=x+3*i,*xj=x+3*j; double c=xi[0]*xj[0]+xi[1]*xj[1]+xi[2]*xj[2];
  h += -G[i]*G[j]*(SURF==0 ? log((1-c)/(1+c)) : log(1-c))/FPI; } return h; }
static void mom(const double*x,double*L){ L[0]=L[1]=L[2]=0; for(int i=0;i<NV;i++) for(int a=0;a<3;a++) L[a]+=G[i]*x[3*i+a]; }
/* DOPRI5 */
static const double c2=1./5,c3=3./10,c4=4./5,c5=8./9;
static const double a21=1./5,a31=3./40,a32=9./40,a41=44./45,a42=-56./15,a43=32./9,
 a51=19372./6561,a52=-25360./2187,a53=64448./6561,a54=-212./729,
 a61=9017./3168,a62=-355./33,a63=46732./5247,a64=49./176,a65=-5103./18656,
 a71=35./384,a73=500./1113,a74=125./192,a75=-2187./6784,a76=11./84;
static const double e1=71./57600,e3=-71./16695,e4=71./1920,e5=-17253./339200,e6=22./525,e7=-1./40;
static long nsteps;
static int integrate(double*y,double t1,double*hp,double rtol){
  int n=6*NV; double k1[6*MAXN*3/3*3],k2[48],k3[48],k4[48],k5[48],k6[48],k7[48],yt[48],yn[48];
  (void)k1; double K1[48]; double t=0,h=*hp; rhs(y,K1);
  while(t<t1){ if(t+h>t1) h=t1-t; if(h<1e-14) return 1; if(++nsteps>200000000L) return 1;
    for(int i=0;i<n;i++) yt[i]=y[i]+h*a21*K1[i]; rhs(yt,k2);
    for(int i=0;i<n;i++) yt[i]=y[i]+h*(a31*K1[i]+a32*k2[i]); rhs(yt,k3);
    for(int i=0;i<n;i++) yt[i]=y[i]+h*(a41*K1[i]+a42*k2[i]+a43*k3[i]); rhs(yt,k4);
    for(int i=0;i<n;i++) yt[i]=y[i]+h*(a51*K1[i]+a52*k2[i]+a53*k3[i]+a54*k4[i]); rhs(yt,k5);
    for(int i=0;i<n;i++) yt[i]=y[i]+h*(a61*K1[i]+a62*k2[i]+a63*k3[i]+a64*k4[i]+a65*k5[i]); rhs(yt,k6);
    for(int i=0;i<n;i++) yn[i]=y[i]+h*(a71*K1[i]+a73*k3[i]+a74*k4[i]+a75*k5[i]+a76*k6[i]); rhs(yn,k7);
    double err=0; for(int i=0;i<n;i++){ double e=h*(e1*K1[i]+e3*k3[i]+e4*k4[i]+e5*k5[i]+e6*k6[i]+e7*k7[i]);
      double sc=rtol*(1e-3+fmax(fabs(y[i]),fabs(yn[i]))); double r=e/sc; err+=r*r; } err=sqrt(err/n);
    if(err<=1.0){ t+=h; memcpy(y,yn,n*sizeof(double)); memcpy(K1,k7,n*sizeof(double)); }
    double fac=0.9*pow(err>1e-10?err:1e-10,-0.2); if(fac>5)fac=5; if(fac<0.2)fac=0.2; h*=fac; }
  *hp=h; (void)c2;(void)c3;(void)c4;(void)c5; return 0; }
static void unit(double*v){ double s=sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]); for(int a=0;a<3;a++) v[a]/=s; }
static void randunit(double*v){ for(int a=0;a<3;a++) v[a]=nrand(); unit(v); }
/* rotate v by angle th about unit axis k (Rodrigues) */
static void rot(const double*v,const double*k,double th,double*o){ double cr[3]; cross(k,v,cr); double kv=k[0]*v[0]+k[1]*v[1]+k[2]*v[2];
  for(int a=0;a<3;a++) o[a]=v[a]*cos(th)+cr[a]*sin(th)+k[a]*kv*(1-cos(th)); }
static double mindist(const double*x){ double m=9; for(int i=0;i<NV;i++) for(int j=i+1;j<NV;j++){ const double*a=x+3*i,*b=x+3*j;
  double c=a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; double d = SURF==0 ? 1-fabs(c) : 1-c; if(d<m)m=d; } return m; }
/* initial condition: strengths 4 pi * U(0.5,1.5) (all positive: on RP^2 the sign is a gauge, (G,x)~(-G,-x));
   level < 0: x_i uniform; level >= 0: x_1..x_{N-1} uniform, v = sum G_i x_i, G_N = |v|, x_N = R_alpha(-v/|v|) (alpha = level degrees),
   so |L| = 2 |v| sin(alpha/2); alpha = 0 gives L = 0 exactly (up to rounding). Rejects configurations with two vortices
   (or a vortex and an image) closer than 1-cos = 0.02. */
static void make_ic(double*x,double level){
  for(;;){ for(int i=0;i<NV;i++){ G[i]=FPI*(0.5+urand()); randunit(x+3*i);}
    if(SURF==2){ /* zero total circulation: signs (+,...,+,-) on the first N-1, last fixed by the sum; |G_N| >= 0.3*4pi */
      G[NV-2]=-G[NV-2]; double s=0; for(int i=0;i<NV-1;i++) s+=G[i]; if(fabs(s)<0.3*FPI) continue; G[NV-1]=-s; }
    if(level>=0){ double v[3]={0,0,0}; for(int i=0;i<NV-1;i++) for(int a=0;a<3;a++) v[a]+=G[i]*x[3*i+a];
      double nv=sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]); if(nv<1e-3) continue; G[NV-1]=nv; double mv[3]={-v[0]/nv,-v[1]/nv,-v[2]/nv};
      double k[3]; randunit(k); double kd=k[0]*mv[0]+k[1]*mv[1]+k[2]*mv[2]; for(int a=0;a<3;a++) k[a]-=kd*mv[a]; unit(k);
      rot(mv,k,level*M_PI/180.0,x+3*(NV-1)); }
    if(mindist(x)>0.02) return; }
}
int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage\n"); return 2; }
  SURF = strcmp(argv[1],"rp2")==0 ? 0 : (strcmp(argv[1],"s2z")==0 ? 2 : 1); if(SURF==2 && atof(argv[3])>=0){ fprintf(stderr,"s2z: level must be -1\n"); return 2; } NV=atoi(argv[2]); double level=atof(argv[3]); unsigned long long seed=strtoull(argv[4],0,10);
  int count=atoi(argv[5]); double T=atof(argv[6]); rs=seed*2654435761ULL+12345ULL; for(int i=0;i<20;i++) urand();
  for(int k=0;k<count;k++){
    double y[48]; make_ic(y,level); double d0=1e-8; double dv[24]; for(int i=0;i<3*NV;i++) dv[i]=nrand();
    double s=0; for(int i=0;i<3*NV;i++) s+=dv[i]*dv[i]; s=sqrt(s);
    for(int i=0;i<3*NV;i++) y[3*NV+i]=y[i]+d0*dv[i]/s; for(int i=0;i<NV;i++) unit(y+3*NV+3*i);
    double H0=ham(y),L0[3]; mom(y,L0); double nG=0; for(int i=0;i<NV;i++) nG+=fabs(G[i]);
    double rho=sqrt(L0[0]*L0[0]+L0[1]*L0[1]+L0[2]*L0[2])/nG;
    double h=1e-3,acc=0,l4=0,l2=0; int fail=0; nsteps=0; int nT=(int)T;
    for(int t=1;t<=nT;t++){ if(integrate(y,1.0,&h,1e-12)){fail=1;break;}
      double dd=0; for(int i=0;i<3*NV;i++){ double e=y[3*NV+i]-y[i]; dd+=e*e;} dd=sqrt(dd); acc+=log(dd/d0);
      for(int i=0;i<3*NV;i++) y[3*NV+i]=y[i]+(y[3*NV+i]-y[i])*d0/dd; for(int i=0;i<NV;i++) unit(y+3*NV+3*i);
      for(int i=0;i<NV;i++) unit(y+3*i);
      if(t==nT/4) l4=acc/t; if(t==nT/2) l2=acc/t; }
    double H1=ham(y),L1[3]; mom(y,L1); double dL=0; for(int a=0;a<3;a++) dL+=fabs(L1[a]-L0[a]);
    printf("ORBIT %s %d %g %llu %d rho=%.6g lamT4=%.6g lamT2=%.6g lamT=%.6g dH=%.3g dL=%.3g %s\n",argv[1],NV,level,seed,k,rho,l4,l2,fail?NAN:acc/nT,
      fabs(H1-H0)/(fabs(H0)+1e-300),dL/nG, fail?"FAIL_STEP":"OK"); fflush(stdout); }
  return 0; }
