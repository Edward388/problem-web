/* btile.c (round 77): periodic tilings of Z^d by a finite set D through a finite abelian group G.
   Searches homomorphisms phi: Z^d -> G (images of unit vectors) and a set B (0 in B, |B| = |G|/|D|) such that phi is
   injective on D and the translates A + b (A = phi(D), b in B) are pairwise disjoint; since |A||B| = |G| this is a tiling
   A (+) B = G, and then Z^d = D (+) phi^{-1}(B). B = {0} gives lattice tilings (G of order |D|).
   B is enumerated (all subsets containing 0 of the given size, or a single B given on the command line); for each B the
   generator images are found by backtracking with pruning: new image not in A and (new - a) not in (B - B) \ {0}.
   Usage: btile m1,m2,... [b1,b2,...] < shape   (shape line: d n full x..)
   Prints FOUND with g's and B, or NONE with the number of B tried. Exhaustive (no symmetry reduction). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int d,n,P[512][64],r,m[8],N,k;
static int *ADD,*NEG; static char F[4096],inA[4096]; static int A[512],na,g[64];
static int order[512],uses[512]; static long nodes=0;
static int enc(int*v){int x=0;for(int j=0;j<r;j++)x=x*m[j]+v[j];return x;}
static void dec(int x,int*v){for(int j=r-1;j>=0;j--){v[j]=x%m[j];x/=m[j];}}
static int imgp(int p){int x=0;for(int i=0;i<d;i++){for(int c=0;c<P[p][i];c++)x=ADD[x*N+g[i]];}return x;}
/* points grouped by last coordinate used */
static int grp_start[65],grp[512];
static int found=0;
static int place(int i){ /* add points of group i (all coords < = i known); return number added or -1 */
  int added=0;
  for(int t=grp_start[i];t<grp_start[i+1];t++){int p=grp[t];int a=imgp(p);
    if(inA[a]) goto fail;
    for(int s=0;s<na;s++){int df=ADD[a*N+NEG[A[s]]]; if(F[df]) goto fail;}
    inA[a]=1;A[na++]=a;added++; continue;
  fail: for(int z=0;z<added;z++){na--;inA[A[na]]=0;} return -1; }
  return added; }
static void rec(int i){ if(found)return; if(i==d){found=1;return;}
  for(int e=0;e<N;e++){ g[i]=e; nodes++; int ad=place(i); if(ad<0) continue; rec(i+1); if(found) return;
    for(int z=0;z<ad;z++){na--;inA[A[na]]=0;} } }
static int B[64];
static int tryB(void){ memset(F,0,N); for(int a=0;a<k;a++)for(int b=0;b<k;b++)if(a!=b)F[ADD[B[a]*N+NEG[B[b]]]]=1;
  memset(inA,0,N); na=0; found=0; inA[0]=1;A[na++]=0; /* origin */ rec(0); return found; }
static long nB=0;
static int pf=0;
static int encB(int idx,int last){ if(idx==k){ if(pf&&r==1){int c[64]={0};for(int a=0;a<k;a++)c[B[a]%pf]++;for(int a=1;a<pf;a++)if(c[a]!=c[0])return 0;} nB++;return tryB();} for(int b=last+1;b<N;b++){B[idx]=b; if(encB(idx+1,b))return 1;} return 0;}
int main(int argc,char**argv){ r=0;N=1;char*s=argv[1];while(*s){m[r]=atoi(s);N*=m[r];r++;while(*s&&*s!=',')s++;if(*s==',')s++;}
  int full; if(scanf("%d %d %d",&d,&n,&full)!=3)return 1; for(int p=0;p<n;p++)for(int i=0;i<d;i++)scanf("%d",&P[p][i]);
  if(N%n){printf("N not multiple of n\n");return 1;} k=N/n;
  ADD=malloc(sizeof(int)*N*N);NEG=malloc(sizeof(int)*N);
  for(int a=0;a<N;a++){int va[8],vb[8],vc[8];dec(a,va);for(int b=0;b<N;b++){dec(b,vb);for(int j=0;j<r;j++)vc[j]=(va[j]+vb[j])%m[j];ADD[a*N+b]=enc(vc);}
    for(int j=0;j<r;j++)vc[j]=(m[j]-va[j])%m[j];NEG[a]=enc(vc);}
  /* groups: point p (nonzero) goes to group = last nonzero coordinate */
  int cnt[65]={0}; for(int p=0;p<n;p++){int l=-1;for(int i=0;i<d;i++)if(P[p][i])l=i; uses[p]=l; if(l>=0)cnt[l]++;}
  grp_start[0]=0;for(int i=0;i<d;i++)grp_start[i+1]=grp_start[i]+cnt[i]; int pos[65];for(int i=0;i<d;i++)pos[i]=grp_start[i];
  for(int p=0;p<n;p++)if(uses[p]>=0)grp[pos[uses[p]]++]=p;
  B[0]=0; int ok; if(getenv("PFILT")) pf=atoi(getenv("PFILT"));
  if(argc>2){ char*t=argv[2]; int idx=1; while(*t){B[idx++]=atoi(t);while(*t&&*t!=',')t++;if(*t==',')t++;} if(idx!=k){printf("B size mismatch\n");return 1;} nB=1; ok=tryB(); }
  else ok=encB(1,0);
  if(ok){ printf("FOUND G=%s B={",argv[1]); for(int a=0;a<k;a++)printf("%d%s",B[a],a<k-1?",":""); printf("} g=");
    for(int i=0;i<d;i++){int v[8];dec(g[i],v);printf("[");for(int j=0;j<r;j++)printf("%d%s",v[j],j<r-1?",":"");printf("]");} printf(" nodes=%ld\n",nodes);}
  else printf("NONE G=%s Btried=%ld nodes=%ld\n",argv[1],nB,nodes);
  return 0; }
