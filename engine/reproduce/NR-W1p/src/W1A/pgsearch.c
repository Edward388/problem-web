/* W1A refute-side search (window 6, 2026-12-14).
   Rank-5 point sets S in PG(4,p), p prime. Flats of the matroid S <-> subspaces spanned by points of S.
   Counts W2 (lines), W3 (planes), W4 (solids) by running over all subspaces of PG(4,p) and testing whether
   S ∩ V spans V. Objective: R = W2*W4/W3^2 (counterexample to W3^2 >= W2 W4 iff R > 1).
   Search: simulated annealing / hill climbing on S (flip one point), restarts.
   Usage: pgsearch p iters seed temp0 [init_density]   -> prints best per restart and global best set. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define D 5
static int p, N;            /* number of points */
static int (*pts)[D];
static int nsub[5]; static int *sublen[5]; static int **subpts[5];
static int inv[64];
static void normalize(int *v){int i,j;for(i=0;i<D&&v[i]==0;i++);if(i==D)return;int a=inv[v[i]];for(j=0;j<D;j++)v[j]=v[j]*a%p;}
static int ptindex(int *v){ /* point list in lexicographic order of normalized vectors: compute by search */
  int w[D];memcpy(w,v,sizeof w);normalize(w);
  int lo=0,hi=N-1;while(lo<=hi){int m=(lo+hi)/2;int c=memcmp(pts[m],w,sizeof w);
   /* compare lexicographically on ints */ c=0;for(int k=0;k<D;k++){if(pts[m][k]!=w[k]){c=pts[m][k]<w[k]?-1:1;break;}}
   if(c==0)return m; if(c<0)lo=m+1; else hi=m-1;} return -1;}
static int rankvecs(int idx[], int k, int cap){ /* rank of points idx[0..k-1], stop at cap */
  int M[200][D]; int r=0; for(int a=0;a<k;a++){ int v[D]; memcpy(v,pts[idx[a]],sizeof v);
    for(int b=0;b<r;b++){ int c=0; while(M[b][c]==0)c++; if(v[c]){int f=v[c]; for(int j=0;j<D;j++) v[j]=((v[j]-f*M[b][j])%p+p)%p;} }
    int c=0; while(c<D&&v[c]==0)c++; if(c==D)continue; int a2=inv[v[c]]; for(int j=0;j<D;j++)v[j]=v[j]*a2%p;
    /* reduce others to keep echelon: ensure pivot cols distinct: since we reduce new vec by old pivots, ok */
    memcpy(M[r],v,sizeof v); r++; if(r>=cap)return r; }
  return r; }
/* enumerate subspaces of dim d as sets of point indices: use hashing of sorted lists */
typedef struct {int *a; int len;} Sub;
static int cmpint(const void*x,const void*y){return *(int*)x-*(int*)y;}
static void gen(int d){
  /* generate dim-d subspaces from all d-tuples would be big for p=5,d=4; instead: dim 4 via normals; dim 3 via pairs of normals; dim 2 via triples of normals? use duality */
  int cap=1<<20; int **lst=malloc(sizeof(int*)*cap); int *ln=malloc(sizeof(int)*cap); int cnt=0;
  int k=D-d; /* codimension: subspace = common zeros of a k-dim dual subspace */
  /* enumerate k-dim dual subspaces as RREF k x D matrices */
  int piv[D]; 
  /* iterate pivot sets */
  for(int mask=0;mask<(1<<D);mask++){ if(__builtin_popcount(mask)!=k)continue; int np=0; for(int c=0;c<D;c++) if(mask>>c&1) piv[np++]=c;
    /* free entries: for row r, columns c>piv[r], c not pivot */
    int fc[64][2]; int nf=0; for(int r=0;r<k;r++) for(int c=piv[r]+1;c<D;c++) if(!(mask>>c&1)){fc[nf][0]=r;fc[nf][1]=c;nf++;}
    long tot=1; for(int i=0;i<nf;i++) tot*=p;
    for(long t=0;t<tot;t++){ int A[D][D]; memset(A,0,sizeof A); long u=t; for(int r=0;r<k;r++)A[r][piv[r]]=1;
      for(int i=0;i<nf;i++){A[fc[i][0]][fc[i][1]]=u%p;u/=p;}
      int *buf=malloc(sizeof(int)*N); int bl=0;
      for(int x=0;x<N;x++){ int ok=1; for(int r=0;r<k&&ok;r++){int s=0;for(int j=0;j<D;j++)s+=A[r][j]*pts[x][j]; if(s%p)ok=0;} if(ok)buf[bl++]=x; }
      lst[cnt]=buf; ln[cnt]=bl; cnt++; } }
  nsub[d]=cnt; sublen[d]=ln; subpts[d]=lst; }
static int *S;
static void counts(long long W[5]){
  int buf[4000]; W[1]=0; for(int x=0;x<N;x++) W[1]+=S[x];
  for(int d=2;d<=4;d++){ long long c=0; for(int s=0;s<nsub[d];s++){ int bl=0; int *a=subpts[d][s]; int L=sublen[d][s];
      for(int i=0;i<L;i++) if(S[a[i]]) buf[bl++]=a[i];
      if(bl<d) continue; if(rankvecs(buf,bl,d)==d) c++; } W[d]=c; } }
static int fullrank(void){ int buf[4000],bl=0; for(int x=0;x<N;x++) if(S[x]) buf[bl++]=x; return rankvecs(buf,bl,5)==5; }
static int OBJ=0; /* 0: R = W2W4/W3^2; 1: U = R * 4(n-2)/(3(n-3)) (Mason ultra form at i=3) */
static double score(long long W[5]){ double R=(double)W[2]*(double)W[4]/((double)W[3]*(double)W[3]); if(OBJ==1){double n=W[1]; R*=4.0*(n-2)/(3.0*(n-3));} return R; }
int main(int argc,char**argv){
  p=atoi(argv[1]); long iters=atol(argv[2]); int seed=atoi(argv[3]); double T0=atof(argv[4]); double dens=argc>5?atof(argv[5]):0.5;
  int restarts=argc>6?atoi(argv[6]):10; OBJ=argc>7?atoi(argv[7]):0;
  srand(seed); for(int a=1;a<p;a++)for(int b=1;b<p;b++)if(a*b%p==1)inv[a]=b;
  N=0; int tot=1; for(int i=0;i<D;i++)tot*=p; pts=malloc(sizeof(int)*D*tot);
  for(int t=1;t<tot;t++){ int v[D]; int u=t; for(int j=D-1;j>=0;j--){v[j]=u%p;u/=p;} int i=0; while(v[i]==0)i++; if(v[i]!=1)continue; memcpy(pts[N++],v,sizeof v);} 
  /* pts are in lexicographic order since t increases with v read big-endian */
  for(int d=2;d<=4;d++) gen(d);
  fprintf(stderr,"p=%d N=%d lines=%d planes=%d solids=%d\n",p,N,nsub[2],nsub[3],nsub[4]);
  S=calloc(N,sizeof(int)); int *B=calloc(N,sizeof(int)); double gbest=0; int *G=calloc(N,sizeof(int)); long long GW[5];
  for(int rs=0;rs<restarts;rs++){
    for(int x=0;x<N;x++) S[x]=(rand()/(double)RAND_MAX)<dens; while(!fullrank()){S[rand()%N]=1;}
    long long W[5]; counts(W); double cur=score(W), best=cur; memcpy(B,S,sizeof(int)*N);
    for(long it=0;it<iters;it++){ double T=T0*(1.0-(double)it/iters); int x=rand()%N; S[x]^=1;
      if(!fullrank()){S[x]^=1;continue;} long long W2[5]; counts(W2); double sc=score(W2);
      if(sc>=cur || (T>0 && exp((sc-cur)/T) > rand()/(double)RAND_MAX)){cur=sc; if(sc>best){best=sc;memcpy(B,S,sizeof(int)*N);} }
      else S[x]^=1; }
    memcpy(S,B,sizeof(int)*N); counts(W);
    printf("restart %d obj%d best=%.6f",rs,OBJ,best); printf(" R=%.6f W=(1,%lld,%lld,%lld,%lld,1)\n",W[2]*(double)W[4]/((double)W[3]*W[3]),W[1],W[2],W[3],W[4]); fflush(stdout);
    if(best>gbest){gbest=best;memcpy(G,B,sizeof(int)*N);memcpy(GW,W,sizeof W);} 
    if(W[2]*W[4]>W[3]*W[3]){printf("COUNTEREXAMPLE\n");} if(OBJ==1&&best>1.0+1e-12) printf("ULTRA_VIOLATION\n");
  }
  printf("GLOBAL p=%d R=%.6f W=(1,%lld,%lld,%lld,%lld,1) S=",p,gbest,GW[1],GW[2],GW[3],GW[4]);
  for(int x=0;x<N;x++) if(G[x]){printf("[");for(int j=0;j<D;j++)printf("%d",pts[x][j]);printf("]");} printf("\n");
  return 0; }
