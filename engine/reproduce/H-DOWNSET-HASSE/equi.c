/* equi.c (round 77): local (p-primary) test for lattice tilings.
   Is there a homomorphism psi: Z^d -> H (H = Z_m1 x ... given) with every fibre of psi on D of size exactly |D|/|H|?
   Backtracking over generator images, pruning by the cap |D|/|H| per element. Usage: equi m1,m2,... < shape
   Prints EQUI FOUND g's / EQUI NONE. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int d,n,P[256][16],r,m[8],N,cap,g[16],cnt[4096],*ADD,uses[256],grp_start[17],grp[256],found=0;
static int enc(int*v){int x=0;for(int j=0;j<r;j++)x=x*m[j]+v[j];return x;}
static void dec(int x,int*v){for(int j=r-1;j>=0;j--){v[j]=x%m[j];x/=m[j];}}
static int imgp(int p){int x=0;for(int i=0;i<d;i++)for(int c=0;c<P[p][i];c++)x=ADD[x*N+g[i]];return x;}
static void rec(int i){ if(found)return; if(i==d){found=1;return;}
  for(int e=0;e<N&&!found;e++){g[i]=e;int t,ok=1;int st=grp_start[i],en=grp_start[i+1];
    for(t=st;t<en;t++){int a=imgp(grp[t]);if(cnt[a]>=cap){ok=0;break;}cnt[a]++;}
    if(ok)rec(i+1); if(found)return;
    for(int u=st;u<t;u++)cnt[imgp(grp[u])]--; } }
int main(int argc,char**argv){r=0;N=1;char*s=argv[1];while(*s){m[r]=atoi(s);N*=m[r];r++;while(*s&&*s!=',')s++;if(*s==',')s++;}
  int full;if(scanf("%d %d %d",&d,&n,&full)!=3)return 1;for(int p=0;p<n;p++)for(int i=0;i<d;i++)scanf("%d",&P[p][i]);
  if(n%N){printf("EQUI BAD\n");return 1;} cap=n/N; ADD=malloc(sizeof(int)*N*N);
  for(int a=0;a<N;a++){int va[8],vb[8],vc[8];dec(a,va);for(int b=0;b<N;b++){dec(b,vb);for(int j=0;j<r;j++)vc[j]=(va[j]+vb[j])%m[j];ADD[a*N+b]=enc(vc);}}
  int c[17]={0};for(int p=0;p<n;p++){int l=-1;for(int i=0;i<d;i++)if(P[p][i])l=i;uses[p]=l;if(l>=0)c[l]++;}
  grp_start[0]=0;for(int i=0;i<d;i++)grp_start[i+1]=grp_start[i]+c[i];int pos[17];for(int i=0;i<d;i++)pos[i]=grp_start[i];
  for(int p=0;p<n;p++)if(uses[p]>=0)grp[pos[uses[p]]++]=p;
  cnt[0]=1; rec(0);
  if(found){printf("EQUI FOUND H=%s g=",argv[1]);for(int i=0;i<d;i++){int v[8];dec(g[i],v);printf("[");for(int j=0;j<r;j++)printf("%d%s",v[j],j<r-1?",":"");printf("]");}printf("\n");}
  else printf("EQUI NONE H=%s\n",argv[1]); return 0;}
