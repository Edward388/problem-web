/* klzga.c: copy of ../src/klzg.c with long-double vectors and a guard on the size of the coordinates (used by the
 * AG-D4 refutation search, 2026-12-13/14; see ../results/attack_refutation_search.md). Original header follows. */
/* klzg.c (window 6, AG/rep agent, 2026-12-13): klz.c for an arbitrary Coxeter matrix, truncated at length <= BOUND.
 * Usage: klzg NAME MATRIX BOUND [seed] [NMAX: element cap; the last incomplete length level is dropped]   MATRIX = rows separated by '/', entries by ',', 0 = infinity, e.g. 1,3,2/3,1,5/2,5,1
 * Tests Z (IC open piece), rank, Q~, unimodality, top/bottom-heaviness on all intervals inside the ideal. No F/N.
 * Derived from klz.c:
 * Exhaustive / sampled tests on Bruhat intervals [u,v] of a finite Weyl group:
 *   Z_{u,v}(q)  = sum_{y in [u,v]} q^{l(y)-l(u)} P_{y,v}(q)              (Candidate 1, IC-Brenti)
 *   F_{u,v}(q)  = sum_{x in [u,v]} Q_{u,x}(q) q^{l(v)-l(x)} P_{x,v}(1/q)  (IC point count of the closed
 *                 Richardson variety X_v^u; Q_{u,x}=P_{w0 x, w0 u})
 *   N_{u,v}(q)  = sum_{u<=x<=y<=v} R_{x,y}(q)                           (Candidate 3, Richardson count)
 *   rank(u,v)   rank generating function (Brenti Conj. 2.11)
 *   Qt_{u,v}    R~_{u,v}(q) = q^e Qt(q^2)  (Brenti Conj. 2.4 / Gaetz)
 * Group from a Cartan matrix; elements are w(rho) in fundamental-weight coordinates.
 * Usage: klz TYPE FRAC [rich=0/1] [seed] [samplefile]
 *   TYPE in A2..A8, B2..B6, D4..D6, E6, F4, G2;  FRAC in (0,1]: fraction of pairs tested
 *   (pairs with u=e or v=w0 are always tested).
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif
typedef uint64_t u64;
#define MAXR 8
#define MD 80
static int R, N, LMAX, NW;
static int A[MAXR][MAXR];
typedef long double real; static real *WV; static int64_t *KEY; static real BM[MAXR][MAXR]; static long double VMAX=0; static int BOUND, INF=1, NMAX=1<<22;
static int *LEN, *LM, *PAR, *PARS, *W0, *LV;
static u64 *DOWN, *UP, *OFF;
static uint32_t *CNT, *PID, *RID;

/* ---------- polynomial table ---------- */
static int32_t *PC; static u64 PCcap, PCn;
static u64 *PST; static uint8_t *PLN; static u64 NPOLY, PCAPP;
static uint32_t *HT; static u64 HMASK;
static u64 hpoly(const int32_t *c, int n){ u64 h=1469598103934665603ULL^n; for(int i=0;i<n;i++){h^=(uint32_t)c[i]; h*=1099511628211ULL;} return h; }
static void hgrow(void);
static uint32_t intern(int32_t *c, int n){
  while(n>0 && c[n-1]==0) n--;
  if(n==0) return 0;
  u64 h=hpoly(c,n)&HMASK;
  while(HT[h]){ uint32_t id=HT[h]; if(PLN[id]==n && !memcmp(PC+PST[id],c,4*n)) return id; h=(h+1)&HMASK; }
  if(NPOLY+1>=PCAPP){ PCAPP*=2; PST=realloc(PST,8*PCAPP); PLN=realloc(PLN,PCAPP); }
  if(PCn+n>PCcap){ PCcap*=2; PC=realloc(PC,4*PCcap); }
  uint32_t id=(uint32_t)NPOLY++; PST[id]=PCn; PLN[id]=(uint8_t)n; memcpy(PC+PCn,c,4*n); PCn+=n; HT[h]=id;
  if(NPOLY*2>HMASK) hgrow();
  return id;
}
static void hgrow(void){
  u64 nm=HMASK*2+1; free(HT); HT=calloc(nm+1,4); HMASK=nm;
  for(u64 id=1; id<NPOLY; id++){ u64 h=hpoly(PC+PST[id],PLN[id])&HMASK; while(HT[h]) h=(h+1)&HMASK; HT[h]=(uint32_t)id; }
}
/* ---------- bitset helpers ---------- */
static inline int bit(const u64 *b, int x){ return (b[x>>6]>>(x&63))&1; }
static inline uint32_t rnk(int w, int x){ const u64 *b=DOWN+(u64)w*NW; return CNT[(u64)w*NW+(x>>6)] + __builtin_popcountll(b[x>>6] & ((1ULL<<(x&63))-1)); }
static inline uint32_t getP(int x, int w){ if(!bit(DOWN+(u64)w*NW,x)) return 0; return PID[OFF[w]+rnk(w,x)]; }
static inline uint32_t getRt(int x, int w){ if(!bit(DOWN+(u64)w*NW,x)) return 0; return RID[OFF[w]+rnk(w,x)]; }

static void coxmat(const char *m){
  int i=0,j=0; const char *p=m; int M[MAXR][MAXR];
  while(*p){ M[i][j]=(int)strtol(p,(char**)&p,10); if(*p==','){p++; j++;} else if(*p=='/'){p++; i++; j=0;} else if(*p) {fprintf(stderr,"bad matrix\n");exit(1);} }
  R=i+1; for(int a=0;a<R;a++) for(int b=0;b<R;b++) BM[a][b]= a==b?1.0L:(M[a][b]==0?-1.0L:-cosl(3.14159265358979323846264338327950288L/M[a][b]));
}
static void sact(real *v, int s){ real c=v[s]; for(int t=0;t<R;t++) v[t]-= 2*BM[s][t]*c; } /* contragredient action, f_t <- f_t - 2B_st f_s */
static void mkkey(const real *v,int64_t *k){ for(int i=0;i<R;i++){ long double a=fabsl(v[i]); if(a>VMAX) VMAX=a; k[i]=llroundl(v[i]*1e5L);} }
static u64 *VH; static u64 VHM;
/* optional lower Bruhat ideal [e,v] (env IDEAL = 1-based word of v, left-to-right product): only its elements are built */
static int64_t *IK; static u64 *IH; static u64 IHM; static int IN=0;
static u64 khash(const int64_t *k);
static int ifind(const int64_t *k){ u64 h=khash(k)&IHM; while(IH[h]){ int id=(int)(IH[h]-1); if(!memcmp(IK+(u64)id*R,k,8*R)) return id; h=(h+1)&IHM; } return -1; }
static void iins(const int64_t *k){ if(ifind(k)>=0) return; memcpy(IK+(u64)IN*R,k,8*R); u64 h=khash(k)&IHM; while(IH[h]) h=(h+1)&IHM; IH[h]=++IN; }
static real *IVV;
static int buildideal(const char *w){
  int word[512], k=0; const char *p=w; while(*p){ word[k++]=(int)strtol(p,(char**)&p,10)-1; if(*p==',') p++; }
  int cap=1<<21; IK=malloc(8*(u64)cap*R); IVV=malloc(sizeof(real)*(u64)cap*R); IHM=(1<<23)-1; IH=calloc(IHM+1,8);
  int64_t key[MAXR]; for(int i=0;i<R;i++) IVV[i]=1; mkkey(IVV,key); iins(key);
  for(int j=k-1;j>=0;j--){ int n0=IN; for(int a=0;a<n0;a++){ real t[MAXR]; memcpy(t,IVV+(u64)a*R,sizeof(real)*R); sact(t,word[j]); mkkey(t,key); if(ifind(key)<0){ if(IN>=cap){fprintf(stderr,"ideal too big\n");exit(1);} memcpy(IVV+(u64)IN*R,t,sizeof(real)*R); iins(key);} } }
  return k;
}
static u64 khash(const int64_t *k){ u64 h=1469598103934665603ULL; for(int i=0;i<R;i++){h^=(u64)k[i]; h*=1099511628211ULL;} return h; }
static int vfind(const real *v){ int64_t k[MAXR]; mkkey(v,k); u64 h=khash(k)&VHM; while(VH[h]){ int id=(int)(VH[h]-1); if(!memcmp(KEY+(u64)id*R,k,8*R)) return id<N?id:-1; h=(h+1)&VHM;} return -1; }
static void vins(int id){ u64 h=khash(KEY+(u64)id*R)&VHM; while(VH[h]) h=(h+1)&VHM; VH[h]=id+1; }
static void buildgroup(void){
  int cap=1<<22; WV=malloc(sizeof(real)*(u64)cap*R); KEY=malloc(8*(u64)cap*R); LEN=malloc(4*(u64)cap); PAR=malloc(4*(u64)cap); PARS=malloc(4*(u64)cap);
  VHM=(1<<24)-1; VH=calloc(VHM+1,8);
  for(int i=0;i<R;i++) WV[i]=1; mkkey(WV,KEY); LEN[0]=0; PAR[0]=-1; PARS[0]=-1; vins(0); N=1;
  real tmp[MAXR];
  for(int a=0;a<N;a++){
    if(LEN[a]>=BOUND) continue;
    for(int i=0;i<R;i++){ if(WV[(u64)a*R+i]<=0) continue;
      memcpy(tmp,WV+(u64)a*R,sizeof(real)*R); sact(tmp,i);
      if(vfind(tmp)<0){ if(IN){ int64_t kk[MAXR]; mkkey(tmp,kk); if(ifind(kk)<0) continue; } if(N>=cap||N>=NMAX){ goto trunc; } memcpy(WV+(u64)N*R,tmp,sizeof(real)*R); mkkey(tmp,KEY+(u64)N*R); LEN[N]=LEN[a]+1; PAR[N]=a; PARS[N]=i; vins(N); N++; }
    }
  }
  goto done;
  trunc: { int l=LEN[N-1]; int k=N; while(k>0 && LEN[k-1]==l) k--; /* drop the incomplete last level */
    if(l>LEN[0]) { N=k; BOUND=l-1; } printf("element cap reached: truncated to length <= %d\n",BOUND); }
  done:;
  LM=malloc(4*(u64)N*R);
  for(int a=0;a<N;a++) for(int i=0;i<R;i++){ memcpy(tmp,WV+(u64)a*R,sizeof(real)*R); sact(tmp,i); LM[(u64)a*R+i]=vfind(tmp); }
  LMAX=LEN[N-1]; LV=calloc(LMAX+2,4); for(int a=0;a<N;a++) LV[LEN[a]+1]++; for(int l=1;l<=LMAX+1;l++) LV[l]+=LV[l-1];
  W0=malloc(4*(u64)N); for(int x=0;x<N;x++) W0[x]=x; /* unused */
}
static void printword(FILE *f,int w){ fputc('[',f); int a=w; int first=1; while(a>0){ fprintf(f,first?"%d":",%d",PARS[a]+1); first=0; a=PAR[a]; } fputc(']',f); }
static int leftdesc(int w){ for(int i=0;i<R;i++) if(WV[(u64)w*R+i]<0) return i; return -1; }

/* ---------- tests ---------- */
static int lc(const int64_t *a, int n, double *ratio){ /* log-concave, no internal zeros; ratio=min a_i^2/(a_{i-1}a_{i+1}) */
  int lo=0, hi=n-1; while(lo<n && a[lo]==0) lo++; while(hi>=0 && a[hi]==0) hi--; *ratio=1e300; if(lo>hi) return 1;
  int ok=1; for(int i=lo;i<=hi;i++) if(a[i]<=0) ok=0;
  for(int i=lo+1;i<hi;i++){ __int128 l=(__int128)a[i]*a[i], r=(__int128)a[i-1]*a[i+1]; if(l<r) ok=0; if(a[i-1]>0&&a[i+1]>0){ double q=(double)a[i]*(double)a[i]/((double)a[i-1]*(double)a[i+1]); if(q<*ratio)*ratio=q; } }
  return ok;
}
static int unimodal(const int64_t *a,int n){ int i=0; while(i+1<n && a[i+1]>=a[i]) i++; while(i+1<n && a[i+1]<=a[i]) i++; return i>=n-1; }
#define NT 9
static const char *TN[NT]={"Z(IC open)","F(IC Richardson)","N(Richardson count)","rank","Qtilde(Brenti2.4)","Z unimodal","F palindromic&nonneg","Z topheavy","Z bottomheavy"};
typedef struct { u64 tested, fail[NT]; double minr[NT]; int au[NT],av[NT]; int nex[NT]; int exu[NT][4],exv[NT][4]; int64_t exs[NT][4][MD]; int exn[NT][4];
  u64 nonpalZ, Nneg; int mfl, mfL, mfu, mfv, mfn; int64_t mfz[MD]; u64 hZm1[201], hFm1[201]; u64 bigZm1, bigFm1; } acc_t;
static void rec(acc_t *a,int t,int u,int v,const int64_t *s,int n){ a->fail[t]++; if(a->nex[t]<4){ int k=a->nex[t]++; a->exu[t][k]=u; a->exv[t][k]=v; a->exn[t][k]=n; memcpy(a->exs[t][k],s,8*n);} }
static void margin(acc_t *a,int t,double r,int u,int v){ if(r<a->minr[t]){a->minr[t]=r;a->au[t]=u;a->av[t]=v;} }
static u64 mix(u64 x){ x^=x>>33; x*=0xff51afd7ed558ccdULL; x^=x>>33; x*=0xc4ceb9fe1a85ec53ULL; x^=x>>33; return x; }

int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"usage\n");return 1;}
  const char *ty=argv[1]; BOUND=atoi(argv[3]); if(argc>5) NMAX=atoi(argv[5]); double frac=1.0; int rich=0; u64 seed=argc>4?strtoull(argv[4],0,10):1; const char *sf=NULL;
  coxmat(argv[2]); { const char *iw=getenv("IDEAL"); if(iw&&*iw){ int k=buildideal(iw); printf("ideal of length-%d word: %d elements\n",k,IN); BOUND=k; if(getenv("ONLYIDEAL")) return 0; } }
  buildgroup(); if(LMAX+2>=MD){ printf("ABORT: length %d exceeds polynomial buffer MD=%d\n",LMAX,MD); return 2; } NW=(N+63)/64;
  printf("group %s matrix %s BOUND %d elements %d maxcoord %.3Le\n",ty,argv[2],BOUND,N,VMAX); if(VMAX>1e12L){ printf("ABORT: coordinates too large for exact keys\n"); return 3; } fflush(stdout);
  DOWN=calloc((u64)N*NW,8); CNT=malloc(4*(u64)N*NW); OFF=malloc(8*(u64)(N+1));
  DOWN[0]|=1;
  for(int w=1;w<N;w++){ int s=leftdesc(w), v=LM[(u64)w*R+s]; u64 *d=DOWN+(u64)w*NW, *dv=DOWN+(u64)v*NW; memcpy(d,dv,8*NW);
    for(int k=0;k<NW;k++){ u64 m=dv[k]; while(m){ int b=__builtin_ctzll(m); m&=m-1; int x=k*64+b; int sx=LM[(u64)x*R+s]; d[sx>>6]|=1ULL<<(sx&63);} } }
  OFF[0]=0; for(int w=0;w<N;w++){ uint32_t c=0; u64 *d=DOWN+(u64)w*NW; for(int k=0;k<NW;k++){ CNT[(u64)w*NW+k]=c; c+=__builtin_popcountll(d[k]); } OFF[w+1]=OFF[w]+c; }
  u64 NP=OFF[N]; printf("Bruhat pairs %llu\n",(unsigned long long)NP); fflush(stdout);
  UP=calloc((u64)N*NW,8);
  for(int w=0;w<N;w++){ u64 *d=DOWN+(u64)w*NW; for(int k=0;k<NW;k++){ u64 m=d[k]; while(m){int b=__builtin_ctzll(m); m&=m-1; int x=k*64+b; UP[(u64)x*NW+(w>>6)]|=1ULL<<(w&63);} } }
  /* chains count */
  { long double ch=0; for(int y=0;y<N;y++){ u64 a=0; for(int k=0;k<NW;k++) a+=__builtin_popcountll(UP[(u64)y*NW+k]); ch+=(long double)a*(OFF[y+1]-OFF[y]); } printf("triples u<=y<=v: %.4Le\n",ch); fflush(stdout); }
  /* polys */
  PCcap=1<<24; PC=malloc(4*PCcap); PCn=0; PCAPP=1<<20; PST=malloc(8*PCAPP); PLN=malloc(PCAPP); NPOLY=1; HMASK=(1<<22)-1; HT=calloc(HMASK+1,4);
  PID=malloc(4*NP); RID=malloc(4*NP);
  int32_t one[1]={1}; uint32_t ONE=intern(one,1); PID[0]=ONE; RID[0]=ONE;
  int32_t acc[MD]; int *zs=malloc(4*(u64)N), *zm=malloc(4*(u64)N);
  for(int w=1;w<N;w++){
    int s=leftdesc(w), v=LM[(u64)w*R+s]; u64 *d=DOWN+(u64)w*NW, *dv=DOWN+(u64)v*NW; int nz=0;
    for(int k=0;k<NW;k++){ u64 m=dv[k]; while(m){int b=__builtin_ctzll(m); m&=m-1; int z=k*64+b; if(z==v) continue; int dd=LEN[v]-LEN[z]; if(!(dd&1)) continue;
        uint32_t p=getP(z,v); if(PLN[p]==(dd-1)/2+1 && LEN[LM[(u64)z*R+s]]<LEN[z]){ zs[nz]=z; zm[nz]=PC[PST[p]+PLN[p]-1]; nz++; } } }
    uint32_t r=0;
    for(int k=0;k<NW;k++){ u64 m=d[k]; while(m){int b=__builtin_ctzll(m); m&=m-1; int x=k*64+b; int sx=LM[(u64)x*R+s]; int c=LEN[sx]<LEN[x];
        /* KL */
        if(c){ PID[OFF[w]+r]=PID[OFF[w]+rnk(w,sx)]; }
        else { memset(acc,0,sizeof acc); uint32_t p1=getP(sx,v), p2=getP(x,v);
          for(int i=0;i<PLN[p1];i++) acc[i+1]+=PC[PST[p1]+i];
          for(int i=0;i<PLN[p2];i++) acc[i]+=PC[PST[p2]+i];
          for(int j=0;j<nz;j++){ int z=zs[j]; if(!bit(DOWN+(u64)z*NW,x)) continue; uint32_t p=getP(x,z); int sh=(LEN[w]-LEN[z])/2; for(int i=0;i<PLN[p];i++) acc[i+sh]-=zm[j]*PC[PST[p]+i]; }
          int n=MD; PID[OFF[w]+r]=intern(acc,n); }
        /* R~ */
        if(c){ RID[OFF[w]+r]=getRt(sx,v); }
        else { memset(acc,0,sizeof acc); uint32_t p1=getRt(sx,v), p2=getRt(x,v);
          for(int i=0;i<PLN[p1];i++) acc[i]+=PC[PST[p1]+i];
          for(int i=0;i<PLN[p2];i++) acc[i+1]+=PC[PST[p2]+i];
          RID[OFF[w]+r]=intern(acc,MD); }
        r++; } }
  }
  printf("KL and R~ done; distinct polys %llu\n",(unsigned long long)NPOLY); fflush(stdout);
  /* negativity check of KL */
  { u64 neg=0; for(u64 i=0;i<NP;i++){ uint32_t p=PID[i]; for(int j=0;j<PLN[p];j++) if(PC[PST[p]+j]<0) neg++; } printf("negative KL coefficients: %llu\n",(unsigned long long)neg); }
  /* R from R~ for every poly id (assumes deg = l) */
  int64_t *RC=malloc(8*(u64)NPOLY*MD); memset(RC,0,8*(u64)NPOLY*MD);
  { static int64_t bn[MD][MD]; for(int i=0;i<MD;i++){bn[i][0]=1; for(int j=1;j<=i;j++) bn[i][j]=bn[i-1][j-1]+(j<i?bn[i-1][j]:0);}
    for(u64 id=1;id<NPOLY;id++){ int l=PLN[id]-1; int32_t *a=PC+PST[id]; int64_t *c=RC+id*MD; if(l>=MD) continue;
      for(int i=0;i<=l;i++){ if(!a[i]) continue; if((l-i)&1) continue; int sh=(l-i)/2; for(int j=0;j<=i;j++) c[sh+j]+= a[i]*bn[i][j]*(((i-j)&1)?-1:1); } } }
  /* identity check: sum_y R_{x,y} P_{y,w} = q^{l(w)-l(x)} P_{x,w}(1/q) on random pairs */
  { u64 bad=0, tot=0; for(int t=0;t<3000;t++){ int w=(int)(mix(seed*7919+t)%N); u64 cntw=OFF[w+1]-OFF[w]; u64 k=mix(t+12345)%cntw; int x=-1; uint32_t rr=0;
      for(int kk=0;kk<NW && x<0;kk++){ u64 m=DOWN[(u64)w*NW+kk]; while(m){int b=__builtin_ctzll(m); m&=m-1; if(rr++==k){x=kk*64+b;break;}} }
      int64_t lhs[MD]={0}, rhs[MD]={0}; int L=LEN[w]-LEN[x];
      for(int y=0;y<N;y++){ if(!bit(UP+(u64)x*NW,y)||!bit(DOWN+(u64)w*NW,y)) continue; uint32_t ri=getRt(x,y), pi=getP(y,w); int64_t *rc=RC+(u64)ri*MD; int32_t *pc=PC+PST[pi];
        for(int i=0;i<MD;i++) if(rc[i]) for(int j=0;j<PLN[pi];j++) lhs[i+j]+=rc[i]*pc[j]; }
      uint32_t pi=getP(x,w); for(int j=0;j<PLN[pi];j++) rhs[L-j]+=PC[PST[pi]+j];
      tot++; if(memcmp(lhs,rhs,sizeof lhs)) bad++; }
    printf("KL/R identity check: %llu bad of %llu\n",(unsigned long long)bad,(unsigned long long)tot); fflush(stdout); }
  /* ---------- analysis ---------- */
  int nth=1;
#ifdef _OPENMP
  nth=omp_get_max_threads();
#endif
  acc_t *AC=calloc(nth,sizeof(acc_t)); for(int t=0;t<nth;t++){ for(int k=0;k<NT;k++) AC[t].minr[k]=1e300; AC[t].mfl=1<<30; AC[t].mfL=1<<30; }
  u64 thr=(frac>=1.0)?~0ULL:(u64)(frac*18446744073709551615.0);
  FILE *SF=sf?fopen(sf,"w"):NULL;
  int w0=-1;
  #pragma omp parallel
  {
    int tid=0;
#ifdef _OPENMP
    tid=omp_get_thread_num();
#endif
    acc_t *a=&AC[tid];
    int64_t *K=rich?malloc(8*(u64)N*MD):NULL; int *ys=malloc(4*(u64)N);
    #pragma omp for schedule(dynamic,1)
    for(int v=N-1;v>=0;v--){
      u64 *dv=DOWN+(u64)v*NW; int nv=0;
      for(int k=0;k<NW;k++){u64 m=dv[k]; while(m){int b=__builtin_ctzll(m); m&=m-1; ys[nv++]=k*64+b;}}
      int anysel=0; for(int j=0;j<nv;j++){ int u=ys[j]; if(u==0||v==w0||mix(seed^((u64)u*1000003ULL+(u64)v*0x9E3779B97F4A7C15ULL))<=thr){anysel=1;break;} }
      if(!anysel) continue;
      if(rich){ /* K_x = sum_{y in [x,v]} R_{x,y} */
        for(int j=0;j<nv;j++){ int x=ys[j]; int64_t *kx=K+(u64)j*MD; memset(kx,0,8*MD); int L=LEN[v]-LEN[x];
          for(int k=x>>6;k<NW;k++){ u64 m=UP[(u64)x*NW+k]&dv[k]; while(m){int b=__builtin_ctzll(m); m&=m-1; int y=k*64+b; int64_t *rc=RC+(u64)getRt(x,y)*MD; for(int i=0;i<=L;i++) kx[i]+=rc[i];}} } }
      for(int j=0;j<nv;j++){ int u=ys[j];
        if(!(u==0||v==w0||mix(seed^((u64)u*1000003ULL+(u64)v*0x9E3779B97F4A7C15ULL))<=thr)) continue;
        int L=LEN[v]-LEN[u]; int64_t Z[MD]={0},F[MD]={0},Nn[MD]={0},rk[MD]={0},Qt[MD]={0};
        int k0=LV[LEN[u]]>>6, k1=(LV[LEN[v]+1]-1)>>6; 
        for(int k=k0;k<=k1;k++){ u64 m=UP[(u64)u*NW+k]&dv[k]; while(m){int b=__builtin_ctzll(m); m&=m-1; int y=k*64+b; int dd=LEN[y]-LEN[u];
            rk[dd]++; uint32_t p=PID[OFF[v]+rnk(v,y)]; int32_t *pc=PC+PST[p]; int pl=PLN[p];
            for(int i=0;i<pl;i++) Z[dd+i]+=pc[i];
            
            if(rich){ int64_t *kx=K+(u64)rnk(v,y)*MD; for(int i=0;i<=L;i++) Nn[i]+=kx[i]; } } }
        { uint32_t rt=RID[OFF[v]+rnk(v,u)]; int32_t *c=PC+PST[rt]; for(int i=(L&1);i<PLN[rt];i+=2) Qt[i/2]=c[i]; }
        a->tested++; double r;
        if(!lc(Z,L+1,&r)){ rec(a,0,u,v,Z,L+1); if(LEN[v]<a->mfl || (LEN[v]==a->mfl && L<a->mfL)){ a->mfl=LEN[v]; a->mfL=L; a->mfu=u; a->mfv=v; a->mfn=L+1; memcpy(a->mfz,Z,8*(L+1)); } } margin(a,0,r,u,v);
        
        if(rich){ int neg=0; for(int i=0;i<=L;i++) if(Nn[i]<0) neg=1; if(neg) a->Nneg++; if(!lc(Nn,L+1,&r)) rec(a,2,u,v,Nn,L+1); margin(a,2,r,u,v); }
        if(!lc(rk,L+1,&r)) rec(a,3,u,v,rk,L+1); margin(a,3,r,u,v);
        if(!lc(Qt,L/2+1,&r)) rec(a,4,u,v,Qt,L/2+1); margin(a,4,r,u,v);
        if(!unimodal(Z,L+1)) rec(a,5,u,v,Z,L+1);
        
        { int ok=1; for(int i=0;2*i<L;i++) if(Z[i]>Z[L-i]) ok=0; if(!ok) rec(a,7,u,v,Z,L+1); }
        { int ok=1; for(int i=0;2*i<L;i++) if(Z[i]<Z[L-i]) ok=0; if(!ok) rec(a,8,u,v,Z,L+1); }
        { int pal=1; for(int i=0;i<=L;i++) if(Z[i]!=Z[L-i]) pal=0; if(!pal) a->nonpalZ++; }
        { int64_t zm=0,fm=0; for(int i=0;i<=L;i++){ zm+=(i&1)?-Z[i]:Z[i]; fm+=(i&1)?-F[i]:F[i]; }
          if(zm>=-100&&zm<=100) a->hZm1[zm+100]++; else a->bigZm1++; if(fm>=-100&&fm<=100) a->hFm1[fm+100]++; else a->bigFm1++; }
        if(SF && (mix(seed*31+(u64)u*77777+(u64)v)%200000==0)){
          #pragma omp critical
          { fprintf(SF,"%d %d %d Z",u,v,L); for(int i=0;i<=L;i++) fprintf(SF," %lld",(long long)Z[i]); fprintf(SF," F"); for(int i=0;i<=L;i++) fprintf(SF," %lld",(long long)F[i]);
            fprintf(SF," rk"); for(int i=0;i<=L;i++) fprintf(SF," %lld",(long long)rk[i]); fprintf(SF,"\n"); }
        }
      }
    }
    free(ys); if(K) free(K);
  }
  /* merge */
  acc_t T; memset(&T,0,sizeof T); for(int k=0;k<NT;k++) T.minr[k]=1e300;
  for(int t=0;t<nth;t++){ acc_t *a=&AC[t]; T.tested+=a->tested; T.nonpalZ+=a->nonpalZ; T.Nneg+=a->Nneg; T.bigZm1+=a->bigZm1; T.bigFm1+=a->bigFm1;
    for(int i=0;i<201;i++){T.hZm1[i]+=a->hZm1[i]; T.hFm1[i]+=a->hFm1[i];}
    for(int k=0;k<NT;k++){ T.fail[k]+=a->fail[k]; if(a->minr[k]<T.minr[k]){T.minr[k]=a->minr[k];T.au[k]=a->au[k];T.av[k]=a->av[k];}
      for(int e=0;e<a->nex[k] && T.nex[k]<4;e++){ int q=T.nex[k]++; T.exu[k][q]=a->exu[k][e]; T.exv[k][q]=a->exv[k][e]; T.exn[k][q]=a->exn[k][e]; memcpy(T.exs[k][q],a->exs[k][e],8*MD);} } }
  printf("RESULT type %s frac %g intervals tested %llu (nonpalindromic Z: %llu)\n",ty,frac,(unsigned long long)T.tested,(unsigned long long)T.nonpalZ);
  for(int k=0;k<NT;k++){ if(k==2&&!rich) continue; printf("  test %-22s failures %llu",TN[k],(unsigned long long)T.fail[k]);
    if(k<5){ printf("  min ratio %.6f at u=",T.minr[k]); printword(stdout,T.au[k]); printf(" v="); printword(stdout,T.av[k]); }
    printf("\n");
    for(int e=0;e<T.nex[k];e++){ printf("     ex u="); printword(stdout,T.exu[k][e]); printf(" v="); printword(stdout,T.exv[k][e]); printf(" seq"); for(int i=0;i<T.exn[k][e];i++) printf(" %lld",(long long)T.exs[k][e][i]); printf("\n"); } }
  if(rich) printf("  N with negative coefficient: %llu\n",(unsigned long long)T.Nneg);
  printf("  Z(-1) histogram:"); for(int i=0;i<201;i++) if(T.hZm1[i]) printf(" %d:%llu",i-100,(unsigned long long)T.hZm1[i]); printf(" |>100|:%llu\n",(unsigned long long)T.bigZm1);
  printf("  F(-1) histogram:"); for(int i=0;i<201;i++) if(T.hFm1[i]) printf(" %d:%llu",i-100,(unsigned long long)T.hFm1[i]); printf(" |>100|:%llu\n",(unsigned long long)T.bigFm1);
  { int bt=-1; for(int t=0;t<nth;t++) if(AC[t].mfl<(1<<30) && (bt<0 || AC[t].mfl<AC[bt].mfl || (AC[t].mfl==AC[bt].mfl && AC[t].mfL<AC[bt].mfL))) bt=t;
    if(bt>=0){ acc_t *b=&AC[bt]; printf("  MINFAIL l(v)=%d L=%d u=",b->mfl,b->mfL); printword(stdout,b->mfu); printf(" v="); printword(stdout,b->mfv); printf(" Z"); for(int i=0;i<b->mfn;i++) printf(" %lld",(long long)b->mfz[i]); printf("\n"); }
    else printf("  MINFAIL none\n"); }
  printf("  words are left-to-right products of simple reflections (1-based), w = s_a s_b ...\n");
  if(SF) fclose(SF);
  return 0;
}
