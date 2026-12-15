/* W1A refute-side search (window 6, 2026-12-14). Rank-5 vector configurations over F_p, p prime (large p ~ generic).
   Flat counter: lines = closures of pairs, planes = closures of (line, point), solids = closures of (plane, point),
   deduplicated as 64-bit masks (n <= 64). Objective R = W2*W4/W3^2; R > 1 is a counterexample to W3^2 >= W2*W4.
   Moves: re-randomise a point; put a point on the span of 2, 3 or 4 others (random combination); add / delete a point.
   Usage: gfsearch p n0 nmax iters seed T0 restarts */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#define D 5
typedef long long ll; typedef uint64_t u64;
static ll p; static int n; static ll V[64][D];
static ll md(ll a){a%=p;return a<0?a+p:a;}
static ll pw(ll a,ll e){ll r=1;a=md(a);while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}
static ll iv(ll a){return pw(a,p-2);}
/* null space of k vectors (rank k assumed) -> D-k normals */
static int nullsp(ll B[][D],int k,ll Nm[][D]){ ll M[64][D]; memcpy(M,B,sizeof(ll)*D*k); int piv[D],r=0; int isp[D]={0};
  for(int c=0;c<D&&r<k;c++){ int s=-1; for(int i=r;i<k;i++) if(M[i][c]){s=i;break;} if(s<0)continue;
    if(s!=r) for(int j=0;j<D;j++){ll t=M[s][j];M[s][j]=M[r][j];M[r][j]=t;}
    ll a=iv(M[r][c]); for(int j=0;j<D;j++) M[r][j]=M[r][j]*a%p;
    for(int i=0;i<k;i++) if(i!=r&&M[i][c]){ll f=M[i][c];for(int j=0;j<D;j++)M[i][j]=md(M[i][j]-f*M[r][j]);}
    piv[r]=c; isp[c]=1; r++; }
  int m=0; for(int c=0;c<D;c++) if(!isp[c]){ for(int j=0;j<D;j++)Nm[m][j]=0; Nm[m][c]=1; for(int i=0;i<r;i++) Nm[m][piv[i]]=md(-M[i][c]); m++; }
  return r; }
static u64 closure(u64 basismask,int *rk){ ll B[64][D]; int k=0; for(int i=0;i<n;i++) if(basismask>>i&1) memcpy(B[k++],V[i],sizeof(ll)*D);
  ll Nm[D][D]; int r=nullsp(B,k,Nm); *rk=r; int m=D-r; u64 c=0;
  for(int i=0;i<n;i++){ int in=1; for(int a=0;a<m&&in;a++){ ll s=0; for(int j=0;j<D;j++) s=(s+Nm[a][j]*V[i][j])%p; if(s)in=0;} if(in) c|=1ULL<<i; }
  return c; }
/* hash set */
#define HS (1<<20)
static u64 *H[5]; static int hc[5]; static u64 *lst[5];
static int hins(int d,u64 x){ u64 h=(x*0x9E3779B97F4A7C15ULL)>>44; while(H[d][h]){ if(H[d][h]==x) return 0; h=(h+1)&(HS-1);} H[d][h]=x; lst[d][hc[d]++]=x; return 1; }
static int counts(ll W[6]){ for(int d=2;d<=4;d++){ for(int i=0;i<hc[d];i++){ u64 x=lst[d][i]; u64 h=(x*0x9E3779B97F4A7C15ULL)>>44; while(H[d][h]!=x)h=(h+1)&(HS-1); H[d][h]=0; } hc[d]=0; }
  /* rank check */ int rk; u64 all=(n==64)?~0ULL:((1ULL<<n)-1); /* rank of all */
  for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ u64 c=closure((1ULL<<i)|(1ULL<<j),&rk); if(rk==2) hins(2,c); else return -1; /* parallel/loop: reject */ }
  for(int a=0;a<hc[2];a++){ u64 L=lst[2][a]; int i0=__builtin_ctzll(L); u64 L2=L&~(1ULL<<i0); int i1=__builtin_ctzll(L2);
    for(int x=0;x<n;x++) if(!(L>>x&1)){ u64 c=closure((1ULL<<i0)|(1ULL<<i1)|(1ULL<<x),&rk); hins(3,c);} }
  for(int a=0;a<hc[3];a++){ u64 P=lst[3][a]; /* need a basis of P: 3 independent pts */
    int b[3]; int bi=0; u64 cur=0; for(int i=0;i<n&&bi<3;i++) if(P>>i&1){ u64 t=cur|(1ULL<<i); int r2; closure(t,&r2); if(r2==bi+1){cur=t;b[bi++]=i;} }
    for(int x=0;x<n;x++) if(!(P>>x&1)){ u64 c=closure(cur|(1ULL<<x),&rk); hins(4,c);} }
  W[1]=n; W[2]=hc[2]; W[3]=hc[3]; W[4]=hc[4]; closure(all,&rk); return rk; }
static int OBJ=0;
static double sco(ll*W){ double R=(double)W[2]*W[4]/((double)W[3]*W[3]); if(OBJ==1){double m=W[1]; R*=4.0*(m-2)/(3.0*(m-3));} return R; }
static void randvec(ll*v){ for(int j=0;j<D;j++) v[j]=rand()%p; }
int main(int argc,char**argv){ p=atoll(argv[1]); int n0=atoi(argv[2]),nmax=atoi(argv[3]); long iters=atol(argv[4]); srand(atoi(argv[5])); double T0=atof(argv[6]); int rest=atoi(argv[7]); OBJ=argc>8?atoi(argv[8]):0;
  for(int d=2;d<=4;d++){H[d]=calloc(HS,8);lst[d]=malloc(8*HS);} double gb=0;
  for(int rs=0;rs<rest;rs++){ n=n0; for(int i=0;i<n;i++) randvec(V[i]); ll W[6]; while(counts(W)!=5) for(int i=0;i<n;i++) randvec(V[i]);
    double cur=sco(W), best=cur; ll BV[64][D]; int bn=n; memcpy(BV,V,sizeof V); ll BW[6]; memcpy(BW,W,sizeof W);
    for(long it=0;it<iters;it++){ double T=T0*(1-(double)it/iters); ll old[64][D]; int on=n; memcpy(old,V,sizeof V);
      int mv=rand()%6;
      if(mv==0){ randvec(V[rand()%n]); }
      else if(mv<=3){ int k=mv+1; int x=rand()%n; ll v[D]={0}; for(int t=0;t<k;t++){ int y=rand()%n; if(y==x)continue; ll c=1+rand()%(p-1); for(int j=0;j<D;j++) v[j]=(v[j]+c*V[y][j])%p; } memcpy(V[x],v,sizeof v); }
      else if(mv==4){ if(n<nmax){ int k=2+rand()%3; ll v[D]={0}; for(int t=0;t<k;t++){int y=rand()%n; ll c=1+rand()%(p-1); for(int j=0;j<D;j++) v[j]=(v[j]+c*V[y][j])%p;} if(rand()%3==0) randvec(v); memcpy(V[n++],v,sizeof v);} }
      else { if(n>7){ int x=rand()%n; memcpy(V[x],V[n-1],sizeof(ll)*D); n--; } }
      ll W2[6]; int r=counts(W2); if(r!=5){ memcpy(V,old,sizeof V); n=on; continue; }
      double sc=sco(W2);
      if(sc>=cur || (T>0 && exp((sc-cur)/T)>rand()/(double)RAND_MAX)){ cur=sc; if(sc>best){best=sc; memcpy(BV,V,sizeof V); bn=n; memcpy(BW,W2,sizeof W2);} }
      else { memcpy(V,old,sizeof V); n=on; } }
    printf("restart %d obj%d n=%d best=%.6f W=(1,%lld,%lld,%lld,%lld,1)%s\n",rs,OBJ,bn,best,BW[1],BW[2],BW[3],BW[4],(BW[2]*BW[4]>BW[3]*BW[3])?" COUNTEREXAMPLE":(OBJ==1&&best>1+1e-12?" ULTRA_VIOLATION":"")); 
    if(best>gb){ gb=best; printf("BESTSET p=%lld n=%d:",p,bn); for(int i=0;i<bn;i++){printf(" (");for(int j=0;j<D;j++)printf("%lld%s",BV[i][j],j<D-1?",":"");printf(")");} printf("\n"); }
    fflush(stdout); }
  return 0; }
