/* W1A: Whitney numbers of the second kind (index 2,3,4) of graphic matroids.
   Flats of M(G) <-> partitions of V into blocks inducing connected subgraphs; rank = |V| - #blocks (G connected).
   Mode A: all labelled graphs on n vertices (n <= 7), connected only.  Mode B: random graphs + hill climb, n <= 12.
   Prints the max of R = W2*W4/W3^2 and of U = R*4(m-2)/(3(m-3)) (m = #edges, simple graphs) and any R > 1.
   Usage: graphic A n | graphic B n iters seed */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static int n; static int adj[16]; static char conn[1<<12];
static ll cnt[16];
static void mkconn(void){ for(int S=1;S<(1<<n);S++){ int st=S&-S, seen=st, fr=st; while(fr){ int v=__builtin_ctz(fr); fr&=fr-1; int nb=adj[v]&S&~seen; seen|=nb; fr|=nb; } conn[S]=(seen==S); } }
static void rec(int rem, int blocks){ if(!rem){ cnt[blocks]++; return; } int v=rem&-rem; int rest=rem&~v;
  /* choose block containing lowest vertex v: v | subset of rest */
  for(int sub=rest;;sub=(sub-1)&rest){ int B=v|sub; if(conn[B]) rec(rem&~B, blocks+1); if(!sub)break; } }
static void whit(ll W[16]){ memset(cnt,0,sizeof cnt); mkconn(); rec((1<<n)-1,0); for(int i=0;i<=n;i++) W[i]=cnt[n-i]; }
static int edges(void){ int m=0; for(int v=0;v<n;v++) m+=__builtin_popcount(adj[v]); return m/2; }
int main(int argc,char**argv){ char mode=argv[1][0]; n=atoi(argv[2]); double bestR=0,bestU=0; 
  if(mode=='A'){ int E=n*(n-1)/2; int eu[64],ev[64],k=0; for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){eu[k]=a;ev[k]=b;k++;}
    for(long g=0; g<(1L<<E); g++){ memset(adj,0,sizeof adj); for(int e=0;e<E;e++) if(g>>e&1){adj[eu[e]]|=1<<ev[e];adj[ev[e]]|=1<<eu[e];}
      mkconn(); if(!conn[(1<<n)-1]) continue; ll W[16]; memset(cnt,0,sizeof cnt); rec((1<<n)-1,0); for(int i=0;i<=n;i++) W[i]=cnt[n-i];
      if(n-1<5) continue; double R=(double)W[2]*W[4]/((double)W[3]*W[3]); int m=edges(); double U=R*4.0*(m-2)/(3.0*(m-3));
      if(R>bestR){bestR=R; printf("A n=%d g=%ld m=%d R=%.6f W2..4=%lld %lld %lld\n",n,g,m,R,W[2],W[3],W[4]);}
      if(U>bestU){bestU=U; printf("A n=%d g=%ld m=%d U=%.6f\n",n,g,m,U);}
      if(W[2]*W[4]>W[3]*W[3]) printf("COUNTEREXAMPLE g=%ld\n",g); }
  } else { long it=atol(argv[3]); srand(atoi(argv[4])); int E=n*(n-1)/2; int eu[80],ev[80],k=0; for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){eu[k]=a;ev[k]=b;k++;}
    char x[80]; for(int e=0;e<E;e++) x[e]=rand()%2; double cur=-1;
    for(long t=0;t<it;t++){ int e=rand()%E; x[e]^=1; memset(adj,0,sizeof adj); for(int f=0;f<E;f++) if(x[f]){adj[eu[f]]|=1<<ev[f];adj[ev[f]]|=1<<eu[f];}
      mkconn(); if(!conn[(1<<n)-1]){x[e]^=1;continue;} ll W[16]; memset(cnt,0,sizeof cnt); rec((1<<n)-1,0); for(int i=0;i<=n;i++) W[i]=cnt[n-i];
      double R=(double)W[2]*W[4]/((double)W[3]*W[3]); if(W[2]*W[4]>W[3]*W[3]) printf("COUNTEREXAMPLE\n");
      if(R>=cur || rand()%100==0){cur=R; if(R>bestR){bestR=R; printf("B n=%d m=%d R=%.6f W2..4=%lld %lld %lld\n",n,edges(),R,W[2],W[3],W[4]);}} else x[e]^=1; } }
  printf("DONE n=%d bestR=%.6f bestU=%.6f\n",n,bestR,bestU); return 0; }
