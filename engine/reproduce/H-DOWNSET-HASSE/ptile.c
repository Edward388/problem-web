/* ptile.c - adviser's own periodic-tiling search (round 77, H-DOWNSET-HASSE). Written independently of btile.c.
   Searches G = Z_m1 x ... x Z_mr (|G| = k|D|), a set B with 0 in B, |B| = k, and generator images g_1..g_d in G such that
   the sets phi(D) + b (b in B) are pairwise disjoint (then they cover G and Z^d = D (+) phi^{-1}(B), a periodic tiling).
   k = 1 is the lattice test. Option SYM=1 (only for shapes invariant under all coordinate permutations, e.g. the balls
   B(n,t,k,0)) restricts to g_1 <= g_2 <= ... <= g_d (as element indices), which loses no solutions for such shapes.
   Usage: ptile m1,m2,.. k [b_index_list] < shape   (shape: "d n p11 .. p1d p21 ..")
   Output: one line per B tried "B ... none nodes=N" or "FOUND ..." (then stops); last line "DONE found=0|1 Btried=..".
   Element index: mixed radix, last modulus fastest. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int r,m[8],N,d,n,k,P[2048][32],sym=0;
static int *ADD; static int Bs[64]; static unsigned char *cov; static int gen[32];
static int nlev[33],lev[33][2048]; static long long nodes=0; static int found=0;
static int add(int a,int b){return ADD[(long)a*N+b];}
static int pimg(int p){int s=0;for(int i=0;i<d;i++)for(int c=0;c<P[p][i];c++)s=add(s,gen[i]);return s;}
static int stk[65536],sp=0;
static int place(int i){ int base=sp;
  for(int t=0;t<nlev[i];t++){int a=pimg(lev[i][t]);
    for(int j=0;j<k;j++){int c=add(a,Bs[j]); if(cov[c]){ while(sp>base){cov[stk[--sp]]=0;} return 0;} cov[c]=1; stk[sp++]=c;}}
  return 1;}
static void rec(int i){ if(found)return; if(i==d){found=1;return;}
  int lo=(sym&&i>0)?gen[i-1]:0;
  for(int e=lo;e<N;e++){gen[i]=e;nodes++;int base=sp; if(!place(i))continue; rec(i+1); if(found)return; while(sp>base)cov[stk[--sp]]=0;}}
int main(int argc,char**argv){
  char*s=argv[1];r=0;N=1;while(*s){m[r]=atoi(s);N*=m[r];r++;while(*s&&*s!=',')s++;if(*s==',')s++;}
  k=atoi(argv[2]); if(getenv("SYM"))sym=atoi(getenv("SYM"));
  if(scanf("%d %d",&d,&n)!=2)return 1; for(int p=0;p<n;p++)for(int i=0;i<d;i++)if(scanf("%d",&P[p][i])!=1)return 1;
  if(N!=k*n){printf("ERROR |G| != k|D|\n");return 2;}
  ADD=malloc(sizeof(int)*(long)N*N); cov=calloc(N,1);
  for(int a=0;a<N;a++)for(int b=0;b<N;b++){int x=a,y=b,res=0,mul=1;for(int j=r-1;j>=0;j--){int u=x%m[j],v=y%m[j];x/=m[j];y/=m[j];res+=((u+v)%m[j])*mul;mul*=m[j];}ADD[(long)a*N+b]=res;}
  /* levels: point goes to the level of its last nonzero coordinate; origin handled separately */
  int zero=-1; for(int p=0;p<n;p++){int l=-1;for(int i=0;i<d;i++)if(P[p][i])l=i; if(l<0){zero=p;continue;} lev[l][nlev[l]++]=p;}
  if(zero<0){printf("ERROR no origin\n");return 2;}
  long Btried=0; Bs[0]=0;
  /* enumerate B = {0 < b1 < ... < b_{k-1}} or the given list */
  int idx[64]; int fixedB=(argc>3);
  if(fixedB){char*t=argv[3];int c=1;while(*t){Bs[c++]=atoi(t);while(*t&&*t!=',')t++;if(*t==',')t++;} if(c!=k){printf("ERROR B size\n");return 2;}}
  for(int j=1;j<k;j++)idx[j]=j;
  while(1){
    if(!fixedB)for(int j=1;j<k;j++)Bs[j]=idx[j];
    /* origin: cover 0+B */
    memset(cov,0,N); sp=0; int bad=0; for(int j=0;j<k;j++){if(cov[Bs[j]])bad=1;cov[Bs[j]]=1;}
    Btried++; found=0; long long n0=nodes;
    if(!bad) rec(0);
    if(found){printf("FOUND G=%s B={",argv[1]);for(int j=0;j<k;j++)printf("%d%s",Bs[j],j<k-1?",":"");printf("} gens=");for(int i=0;i<d;i++)printf("%d%s",gen[i],i<d-1?",":"");printf(" nodes=%lld\n",nodes-n0);break;}
    printf("B {");for(int j=0;j<k;j++)printf("%d%s",Bs[j],j<k-1?",":"");printf("} none nodes=%lld\n",nodes-n0); fflush(stdout);
    if(fixedB||k==1)break;
    int j=k-1; while(j>=1&&idx[j]==N-(k-j))j--; if(j<1)break; idx[j]++; for(int q=j+1;q<k;q++)idx[q]=idx[q-1]+1;
  }
  printf("DONE found=%d Btried=%ld nodes=%lld\n",found,Btried,nodes); return 0; }
