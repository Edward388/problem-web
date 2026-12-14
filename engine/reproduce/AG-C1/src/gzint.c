/* gzint.c  (window 6, AG/rep field agent, 2026-12-13)
 * Kazhdan-Lusztig polynomials P_{y,v} for all y in ONE Bruhat interval [u,v] of S_n, computed inside the interval
 * only, without the rest of the group.
 *
 * Method.  KL inversion  q^{l(v)-l(x)} P_{x,v}(1/q) = sum_{x<=y<=v} R_{x,y}(q) P_{y,v}(q)  together with Dyer's
 * formula  R~_{x,y}(q) = sum over paths x=x0->x1->...->xk=y in the Bruhat graph with increasing labels in a
 * reflection order of q^k  (Bjorner-Brenti, Combinatorics of Coxeter groups, Thm 5.3.4), and
 * R_{x,y}(q) = q^{l(x,y)/2} R~_{x,y}(q^{1/2}-q^{-1/2}).  All intermediate elements of such paths lie in [x,y], so the
 * computation is closed in [u,v].  Since the weight factors as q^{-l(x)/2} * prod(edge factors) * q^{l(y)/2}, one
 * top-down sweep gives every P_{x,v}:
 *   H(z,t) = P_{z,v} + sum_{edges z->z' (label t' > t)} (q^{(d+1)/2} - q^{(d-1)/2}) H(z',t'),   d = l(z')-l(z),
 *   S(x)   = sum_{all edges x->z'} (q^{(d+1)/2} - q^{(d-1)/2}) H(z',t')   satisfies  q^L P(1/q) - P = S,  L = l(x,v),
 * so P_{x,v}[i] = -S[i] for 2i < L; the coefficients with 2i >= L are used as a consistency check.
 * Bruhat graph edges: z -> z*(i j) (swap POSITIONS i<j, z(i)<z(j)); labels = transpositions (i j) in lexicographic
 * order (1 2)<(1 3)<...<(1 n)<(2 3)<..., a reflection order of S_n.
 * Arithmetic is in Z/2^32 (ring operations only), exact while the true values are below 2^31 in absolute value.
 * A forward sweep from u with the same edges gives R~_{u,v} (Gaetz's Q_{u,v}).
 *
 * Usage:  gzint one n  u1,...,un  v1,...,vn        one interval: sizes, ranks, Z, R~_{u,v}, checks
 *         gzint all n                                every interval of S_n: lines "L Z ... rk ..." (cross-check)
 * One-line notation: z = [z(1),...,z(n)]; length = number of inversions.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
typedef uint64_t u64;
#define MAXN 16
#ifndef D
#define D 32            /* coefficient slots per polynomial: needs D > l(u,v); compile with -DD=... for longer */
#endif
static int n, NT;       /* NT = n(n-1)/2 labels */
static int TI[128], TJ[128];
static int VR[MAXN][MAXN+1];

static inline int get(u64 p,int i){ return (p>>(4*i))&15; }
static inline u64 swp(u64 p,int i,int j){ u64 a=(p>>(4*i))&15, b=(p>>(4*j))&15; p&=~((15ULL<<(4*i))|(15ULL<<(4*j))); return p|(a<<(4*j))|(b<<(4*i)); }
static int inv(u64 p){ int c=0; for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) if(get(p,i)>get(p,j)) c++; return c; }
static void rankm(u64 p,int R[MAXN][MAXN+1]){ /* R[i][k] = #{a<=i : p(a) >= k}, values 0-based */
  int c[MAXN+1]; memset(c,0,sizeof c);
  for(int i=0;i<n;i++){ int x=get(p,i); for(int k=0;k<=x;k++) c[k]++; for(int k=0;k<=n;k++) R[i][k]=c[k]; } }
static int lev(u64 p){ int R[MAXN][MAXN+1]; rankm(p,R); for(int i=0;i<n;i++) for(int k=0;k<=n;k++) if(R[i][k]>VR[i][k]) return 0; return 1; }

/* ---- hash map perm -> index ---- */
static u64 *HK; static int32_t *HV; static u64 HM;
static inline u64 hh(u64 k){ k^=k>>33; k*=0xff51afd7ed558ccdULL; k^=k>>33; k*=0xc4ceb9fe1a85ec53ULL; k^=k>>33; return k; }
static int32_t hget(u64 k){ u64 h=hh(k)&HM; while(HV[h]>=0){ if(HK[h]==k) return HV[h]; h=(h+1)&HM; } return -1; }
static void hput(u64 k,int32_t v){ u64 h=hh(k)&HM; while(HV[h]>=0){ if(HK[h]==k) return; h=(h+1)&HM; } HK[h]=k; HV[h]=v; }

/* ---- interval data ---- */
static u64 *EL; static int *LN; static int64_t NE_, CAP;
static int64_t *LVS; static int NL;
static int64_t *OO, *IO;           /* out / in edge offsets */
static int32_t *OT; static uint8_t *OL; static int32_t *OS;  /* out edge: target, label, slot in target's in-list */
static uint8_t *IL;                /* in-edge labels (sorted increasing) */

static void build(u64 u,u64 v,int verbose){
  rankm(v,VR);
  int lu=inv(u), lv=inv(v); NL=lv-lu+1;
  CAP=1024; EL=malloc(8*CAP); LN=malloc(4*CAP); NE_=0;
  HM=(1ULL<<12)-1; HK=malloc(8*(HM+1)); HV=malloc(4*(HM+1)); memset(HV,0xff,4*(HM+1));
  LVS=malloc(8*(NL+1));
  EL[0]=u; LN[0]=lu; NE_=1; hput(u,0); LVS[0]=0; LVS[1]=1;
  for(int L=1;L<NL;L++){
    int64_t a=LVS[L-1], b=LVS[L];
    /* candidates: covers z*(i j) of level L-1 elements that are <= v */
    int64_t cnt=b-a; u64 *cand=malloc(8*(cnt*NT+1)); int64_t nc=0;
    #pragma omp parallel
    { u64 *loc=malloc(8*NT*64); int64_t ln=0;
      #pragma omp for schedule(dynamic,256)
      for(int64_t e=a;e<b;e++){ u64 z=EL[e];
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ int zi=get(z,i), zj=get(z,j); if(zi>zj) continue;
          int ok=1; for(int k=i+1;k<j;k++){ int zk=get(z,k); if(zk>zi && zk<zj){ ok=0; break; } }
          if(!ok) continue; u64 y=swp(z,i,j); if(!lev(y)) continue;
          loc[ln++]=y; if(ln==NT*64){
            #pragma omp critical
            { memcpy(cand+nc,loc,8*ln); nc+=ln; } ln=0; } } }
      #pragma omp critical
      { memcpy(cand+nc,loc,8*ln); nc+=ln; }
      free(loc); }
    for(int64_t c=0;c<nc;c++){ u64 y=cand[c]; if(hget(y)>=0) continue;
      if(NE_+1>=CAP){ CAP*=2; EL=realloc(EL,8*CAP); LN=realloc(LN,4*CAP); }
      EL[NE_]=y; LN[NE_]=lu+L; hput(y,(int32_t)NE_); NE_++;
      if((u64)NE_*2>HM){ u64 nm=HM*2+1; u64 *nk=malloc(8*(nm+1)); int32_t *nv=malloc(4*(nm+1)); memset(nv,0xff,4*(nm+1));
        u64 *ok=HK; int32_t *ov=HV; u64 om=HM; HK=nk; HV=nv; HM=nm;
        for(u64 h=0;h<=om;h++) if(ov[h]>=0) hput(ok[h],ov[h]); free(ok); free(ov); } }
    free(cand); LVS[L+1]=NE_;
    if(verbose){ printf("  level %d: %lld\n",L,(long long)(LVS[L+1]-LVS[L])); fflush(stdout); }
  }
  /* edges */
  int64_t N=NE_; OO=calloc(N+1,8); IO=calloc(N+1,8);
  int32_t *ic=calloc(N,4);
  #pragma omp parallel for schedule(dynamic,256)
  for(int64_t z=0;z<N;z++){ u64 p=EL[z]; int c=0, d=0;
    for(int t=0;t<NT;t++){ int i=TI[t], j=TJ[t]; u64 y=swp(p,i,j);
      if(get(p,i)<get(p,j)){ if(hget(y)>=0) c++; } else { if(hget(y)>=0) d++; } }
    OO[z+1]=c; IO[z+1]=d; }
  for(int64_t z=0;z<N;z++){ OO[z+1]+=OO[z]; IO[z+1]+=IO[z]; }
  int64_t E=OO[N];
  if(IO[N]!=E){ fprintf(stderr,"edge count mismatch\n"); exit(2); }
  OT=malloc(4*E); OL=malloc(E); OS=malloc(4*E); IL=malloc(E);
  #pragma omp parallel for schedule(dynamic,256)
  for(int64_t z=0;z<N;z++){ u64 p=EL[z]; int64_t c=OO[z], d=IO[z];
    for(int t=0;t<NT;t++){ int i=TI[t], j=TJ[t]; u64 y=swp(p,i,j); int32_t k=hget(y); if(k<0) continue;
      if(get(p,i)<get(p,j)){ OT[c]=k; OL[c]=(uint8_t)t; c++; } else { IL[d]=(uint8_t)t; d++; } } }
  /* slot of each out edge in its target's in-list (in-lists are sorted by label) */
  #pragma omp parallel for schedule(dynamic,256)
  for(int64_t e=0;e<E;e++){ int32_t k=OT[e]; int64_t s=IO[k]; while(IL[s]!=OL[e]) s++; OS[e]=(int32_t)(s-IO[k]); }
  free(ic); free(HK); free(HV); HK=NULL; HV=NULL; free(EL); EL=NULL;
  if(verbose){ printf("interval size %lld, Bruhat-graph edges %lld\n",(long long)N,(long long)E); fflush(stdout); }
}
static void freeall(void){ free(EL); free(LN); free(HK); free(HV); free(LVS); free(OO); free(IO); free(OT); free(OL); free(OS); free(IL); }

/* Coefficients are stored mod 2^32 (uint32, ring operations only): exact for P as long as |coefficients| < 2^31.
 * H(z,t) has degree <= l(v)-l(z), so the in-edge slots of z use stride l(v)-l(z)+1; forward values R~_{u,z} have
 * degree <= l(z)-l(u), stride l(z)-l(u)+1. */
typedef uint32_t cf;
static inline void addf(cf *acc,const cf *h,int hl,int d){ /* acc += (q^{(d+1)/2} - q^{(d-1)/2}) h,  h has hl coefficients */
  int a=(d+1)/2, b=(d-1)/2; for(int i=0;i<hl && i+a<D;i++) acc[i+a]+=h[i]; for(int i=0;i<hl && i+b<D;i++) acc[i+b]-=h[i]; }

/* returns number of failed consistency checks; fills Z[0..L], rk[0..L], Rt (R~_{u,v} coefficients) */
static long run(u64 u,u64 v,int verbose,int64_t *Z,int64_t *rk,int64_t *Rt,long *negc,long *maxc){
  build(u,v,verbose);
  int64_t N=NE_, E=OO[N]; int lv=inv(v), lu=inv(u), L=lv-lu;
  if(L>=D){ fprintf(stderr,"l(u,v) >= D; recompile with larger -DD\n"); exit(1); }
  cf *P=calloc((size_t)N*D,sizeof(cf));
  int64_t *HB=malloc(8*(N+1)); HB[0]=0;
  for(int64_t z=0;z<N;z++) HB[z+1]=HB[z]+(IO[z+1]-IO[z])*(int64_t)(lv-LN[z]+1);
  if(verbose){ printf("H storage %.2f GB\n",HB[N]*4.0/1e9); fflush(stdout); }
  cf *H=calloc((size_t)HB[N]+1,sizeof(cf));
#define HSLOT(k,sl) (H+HB[k]+(int64_t)(sl)*(lv-LN[k]+1))
  long bad=0, neg=0; long mx=0;
  for(int Lv=NL-1;Lv>=0;Lv--){
    #pragma omp parallel for schedule(dynamic,64) reduction(+:bad,neg) reduction(max:mx)
    for(int64_t z=LVS[Lv];z<LVS[Lv+1];z++){
      cf S[D]; memset(S,0,sizeof S); int Lz=lv-LN[z];
      cf *pz=P+(size_t)z*D;
      if(Lz==0){ pz[0]=1; }
      else {
        for(int64_t e=OO[z];e<OO[z+1];e++){ int32_t k=OT[e]; addf(S,HSLOT(k,OS[e]),lv-LN[k]+1,LN[k]-LN[z]); }
        for(int i=0;2*i<Lz;i++) pz[i]=-S[i];
        for(int i=0;i<D;i++){ cf want=(2*i>Lz && Lz-i>=0)?pz[Lz-i]:0; if(2*i>=Lz && S[i]!=want) bad++; }
        for(int i=0;2*i<Lz;i++){ int32_t c=(int32_t)pz[i]; if(c<0) neg++; if(c>mx) mx=c; }
      }
      /* H(z,t) for in-labels t: P + sum over out edges with label > t (suffix sums, out edges sorted by label) */
      cf acc[D]; memset(acc,0,sizeof acc);
      int64_t e=OO[z+1]-1;
      for(int64_t s=IO[z+1]-1;s>=IO[z];s--){ int t=IL[s];
        while(e>=OO[z] && OL[e]>t){ int32_t k=OT[e]; addf(acc,HSLOT(k,OS[e]),lv-LN[k]+1,LN[k]-LN[z]); e--; }
        cf *hz=HSLOT(z,s-IO[z]); for(int i=0;i<=Lz;i++) hz[i]=acc[i]+pz[i];
        for(int i=Lz+1;i<D;i++) if(acc[i]+pz[i]) bad++; }   /* degree bound check */
    }
  }
#undef HSLOT
  for(int i=0;i<=L;i++){ Z[i]=0; rk[i]=LVS[i+1]-LVS[i]; }
  for(int64_t z=0;z<N;z++){ int d=LN[z]-lu; for(int i=0;i+d<=L && i<D;i++) Z[i+d]+=(int64_t)(int32_t)P[(size_t)z*D+i]; }
  free(P); free(H);
  /* forward sweep: R~_{u,y}; value per in-edge slot = paths from u ending with that edge */
  HB[0]=0; for(int64_t z=0;z<N;z++) HB[z+1]=HB[z]+(IO[z+1]-IO[z])*(int64_t)(LN[z]-lu+1);
  H=calloc((size_t)HB[N]+1,sizeof(cf));
#define FSLOT(k,sl) (H+HB[k]+(int64_t)(sl)*(LN[k]-lu+1))
  cf Rv[D]; memset(Rv,0,sizeof Rv);
  for(int Lv=0;Lv<NL;Lv++){
    #pragma omp parallel for schedule(dynamic,64)
    for(int64_t z=LVS[Lv];z<LVS[Lv+1];z++){
      int lz=LN[z]-lu; cf pre[D]; memset(pre,0,sizeof pre); if(z==0) pre[0]=1;   /* empty path at u */
      int64_t s=IO[z];
      for(int64_t e=OO[z];e<OO[z+1];e++){ int t=OL[e];
        while(s<IO[z+1] && IL[s]<t){ cf *f=FSLOT(z,s-IO[z]); for(int i=0;i<=lz;i++) pre[i]+=f[i]; s++; }
        int32_t k=OT[e]; int lk=LN[k]-lu; cf *g=FSLOT(k,OS[e]); g[0]=0; for(int i=0;i<=lz && i+1<=lk;i++) g[i+1]=pre[i]; } }
  }
  { int64_t zv=N-1; for(int64_t s=IO[zv];s<IO[zv+1];s++){ cf *f=FSLOT(zv,s-IO[zv]); for(int i=0;i<=L;i++) Rv[i]+=f[i]; }
    if(N==1) Rv[0]=1; }
#undef FSLOT
  for(int i=0;i<D;i++) Rt[i]=(int64_t)Rv[i];
  free(H); free(HB); freeall();
  *negc=neg; *maxc=mx; return bad;
}

static u64 parse(const char *s){ u64 p=0; int i=0; const char *c=s; while(*c){ int x=atoi(c); p|=(u64)(x-1)<<(4*i); i++; while(*c && *c!=',') c++; if(*c) c++; } if(i!=n){ fprintf(stderr,"bad perm\n"); exit(1);} return p; }
static void lcchk(const char *name,const int64_t *a,int m){
  int lo=0, hi=m-1; while(lo<m && a[lo]==0) lo++; while(hi>=0 && a[hi]==0) hi--;
  int ok=1, iz=0; double mr=1e300; int at=-1;
  for(int i=lo;i<=hi;i++) if(a[i]==0) iz=1;
  for(int i=lo+1;i<hi;i++){ long double l=(long double)a[i]*a[i], r=(long double)a[i-1]*a[i+1];
    if(l<r){ if(ok) printf("  %s: log-concavity FAILS at index %d: %lld^2 = %.0Lf < %lld*%lld = %.0Lf\n",name,i,(long long)a[i],l,(long long)a[i-1],(long long)a[i+1],r); ok=0; }
    if(r>0 && (double)(l/r)<mr){ mr=(double)(l/r); at=i; } }
  printf("  %s: %s, internal zeros: %s, min ratio a_i^2/(a_{i-1}a_{i+1}) = %.6f at i=%d\n",name,ok?"log-concave":"NOT log-concave",iz?"yes":"no",mr,at);
}

int main(int argc,char **argv){
  if(argc<3){ fprintf(stderr,"usage\n"); return 1; }
  n=atoi(argv[2]); NT=0; for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ TI[NT]=i; TJ[NT]=j; NT++; }
  int64_t Z[D+1], rk[D+1], Rt[D]; long neg, mx;
  if(!strcmp(argv[1],"one")){
    u64 u=parse(argv[3]), v=parse(argv[4]); int lu=inv(u), lv=inv(v);
    printf("n=%d  l(u)=%d l(v)=%d l(u,v)=%d\n",n,lu,lv,lv-lu);
    rankm(v,VR); if(!lev(u)){ printf("u is not <= v\n"); return 1; }
    long bad=run(u,v,1,Z,rk,Rt,&neg,&mx); int L=lv-lu;
    printf("consistency check (coefficients 2i>=L of q^L P(1/q) - P = S): %ld bad\n",bad);
    printf("negative KL coefficients: %ld; largest KL coefficient: %ld\n",neg,mx);
    printf("rank sequence:"); for(int i=0;i<=L;i++) printf(" %lld",(long long)rk[i]); printf("\n");
    printf("Z coefficients (q^0..q^%d):",L); for(int i=0;i<=L;i++) printf(" %lld",(long long)Z[i]); printf("\n");
    printf("R~_{u,v} coefficients (q^0..):"); for(int i=0;i<=L;i++) printf(" %lld",(long long)Rt[i]); printf("\n");
    int64_t Q[D]; int m=0; for(int i=(L&1);i<=L;i+=2) Q[m++]=Rt[i];
    printf("Gaetz Q_{u,v} coefficients (q^0..q^%d):",m-1); for(int i=0;i<m;i++) printf(" %lld",(long long)Q[i]); printf("\n");
    lcchk("Z",Z,L+1); lcchk("rank",rk,L+1); lcchk("Q",Q,m);
    printf("Z(1) = %lld\n",(long long)({int64_t s=0; for(int i=0;i<=L;i++) s+=Z[i]; s;}));
    return 0;
  }
  /* all intervals of S_n */
  int64_t f=1; for(int i=2;i<=n;i++) f*=i;
  u64 *perm=malloc(8*f); int a[MAXN]; for(int i=0;i<n;i++) a[i]=i;
  for(int64_t c=0;c<f;c++){ u64 p=0; for(int i=0;i<n;i++) p|=(u64)a[i]<<(4*i); perm[c]=p;
    int i=n-2; while(i>=0 && a[i]>a[i+1]) i--; if(i<0) break; int j=n-1; while(a[j]<a[i]) j--; int t=a[i];a[i]=a[j];a[j]=t;
    for(int x=i+1,y=n-1;x<y;x++,y--){ t=a[x];a[x]=a[y];a[y]=t; } }
  long totbad=0, totneg=0, cnt=0;
#ifdef _OPENMP
  omp_set_num_threads(1);
#endif
  for(int64_t vi=0;vi<f;vi++){ rankm(perm[vi],VR); int VRc[MAXN][MAXN+1]; memcpy(VRc,VR,sizeof VR);
    for(int64_t ui=0;ui<f;ui++){ memcpy(VR,VRc,sizeof VR); if(!lev(perm[ui])) continue;
      long bad=run(perm[ui],perm[vi],0,Z,rk,Rt,&neg,&mx); totbad+=bad; totneg+=neg; cnt++;
      int L=inv(perm[vi])-inv(perm[ui]);
      printf("%d Z",L); for(int i=0;i<=L;i++) printf(" %lld",(long long)Z[i]); printf(" rk"); for(int i=0;i<=L;i++) printf(" %lld",(long long)rk[i]); printf("\n"); } }
  fprintf(stderr,"intervals %ld, consistency bad %ld, negative %ld\n",cnt,totbad,totneg);
  return 0;
}
