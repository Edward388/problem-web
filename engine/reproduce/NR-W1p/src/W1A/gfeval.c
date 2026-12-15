/* W1A refute-side search (window 6, 2026-12-14). Rank-5 vector configurations over F_p, p prime (large p ~ generic).
   Flat counter: lines = closures of pairs, planes = closures of (line, point), solids = closures of (plane, point),
   deduplicated as 64-bit masks (n <= 64). Objective R = W2*W4/W3^2; R > 1 is a counterexample to W3^2 >= W2*W4.
   Moves: re-randomise a point; put a point on the span of 2, 3 or 4 others (random combination); add / delete a point.
   gfeval: exact counter, input blocks "tag p n" + n vectors of length 5 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#define D 5
typedef long long ll; typedef unsigned __int128 u64; /* masks up to 128 points */
static int ctz128(u64 x){ uint64_t lo=(uint64_t)x; return lo? __builtin_ctzll(lo) : 64+__builtin_ctzll((uint64_t)(x>>64)); }
static ll p; static int n; static ll V[128][D];
static ll md(ll a){a%=p;return a<0?a+p:a;}
static ll pw(ll a,ll e){ll r=1;a=md(a);while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}
static ll iv(ll a){return pw(a,p-2);}
/* null space of k vectors (rank k assumed) -> D-k normals */
static int nullsp(ll B[][D],int k,ll Nm[][D]){ ll M[128][D]; memcpy(M,B,sizeof(ll)*D*k); int piv[D],r=0; int isp[D]={0};
  for(int c=0;c<D&&r<k;c++){ int s=-1; for(int i=r;i<k;i++) if(M[i][c]){s=i;break;} if(s<0)continue;
    if(s!=r) for(int j=0;j<D;j++){ll t=M[s][j];M[s][j]=M[r][j];M[r][j]=t;}
    ll a=iv(M[r][c]); for(int j=0;j<D;j++) M[r][j]=M[r][j]*a%p;
    for(int i=0;i<k;i++) if(i!=r&&M[i][c]){ll f=M[i][c];for(int j=0;j<D;j++)M[i][j]=md(M[i][j]-f*M[r][j]);}
    piv[r]=c; isp[c]=1; r++; }
  int m=0; for(int c=0;c<D;c++) if(!isp[c]){ for(int j=0;j<D;j++)Nm[m][j]=0; Nm[m][c]=1; for(int i=0;i<r;i++) Nm[m][piv[i]]=md(-M[i][c]); m++; }
  return r; }
static u64 closure(u64 basismask,int *rk){ ll B[128][D]; int k=0; for(int i=0;i<n;i++) if(basismask>>i&1) memcpy(B[k++],V[i],sizeof(ll)*D);
  ll Nm[D][D]; int r=nullsp(B,k,Nm); *rk=r; int m=D-r; u64 c=0;
  for(int i=0;i<n;i++){ int in=1; for(int a=0;a<m&&in;a++){ ll s=0; for(int j=0;j<D;j++) s=(s+Nm[a][j]*V[i][j])%p; if(s)in=0;} if(in) c|=((u64)1)<<i; }
  return c; }
/* hash set */
#define HS (1<<22)
static u64 *H[5]; static int hc[5]; static u64 *lst[5];
static int hins(int d,u64 x){ u64 h=((((uint64_t)x)^((uint64_t)(x>>64))*0xC2B2AE3D27D4EB4FULL)*0x9E3779B97F4A7C15ULL)>>44; while(H[d][h]){ if(H[d][h]==x) return 0; h=(h+1)&(HS-1);} H[d][h]=x; lst[d][hc[d]++]=x; return 1; }
static int counts(ll W[6]){ for(int d=2;d<=4;d++){ for(int i=0;i<hc[d];i++){ u64 x=lst[d][i]; u64 h=((((uint64_t)x)^((uint64_t)(x>>64))*0xC2B2AE3D27D4EB4FULL)*0x9E3779B97F4A7C15ULL)>>44; while(H[d][h]!=x)h=(h+1)&(HS-1); H[d][h]=0; } hc[d]=0; }
  /* rank check */ int rk; u64 all=(n==64)?~0ULL:((((u64)1)<<n)-1); /* rank of all */
  for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ u64 c=closure((((u64)1)<<i)|(((u64)1)<<j),&rk); if(rk==2) hins(2,c); else return -1; /* parallel/loop: reject */ }
  for(int a=0;a<hc[2];a++){ u64 L=lst[2][a]; int i0=ctz128(L); u64 L2=L&~(((u64)1)<<i0); int i1=ctz128(L2);
    for(int x=0;x<n;x++) if(!(L>>x&1)){ u64 c=closure((((u64)1)<<i0)|(((u64)1)<<i1)|(((u64)1)<<x),&rk); hins(3,c);} }
  for(int a=0;a<hc[3];a++){ u64 P=lst[3][a]; /* need a basis of P: 3 independent pts */
    int b[3]; int bi=0; u64 cur=0; for(int i=0;i<n&&bi<3;i++) if(P>>i&1){ u64 t=cur|(((u64)1)<<i); int r2; closure(t,&r2); if(r2==bi+1){cur=t;b[bi++]=i;} }
    for(int x=0;x<n;x++) if(!(P>>x&1)){ u64 c=closure(cur|(((u64)1)<<x),&rk); hins(4,c);} }
  W[1]=n; W[2]=hc[2]; W[3]=hc[3]; W[4]=hc[4]; closure(all,&rk); return rk; }
int main(int argc,char**argv){ /* gfeval: reads blocks "p n v1..vn" from stdin, prints W per block. Stops at EOF. */
  for(int d=2;d<=4;d++){H[d]=calloc(HS,8);lst[d]=malloc(8*HS);}
  char tag[256];
  while(scanf("%255s %lld %d",tag,&p,&n)==3){ for(int i=0;i<n;i++) for(int j=0;j<D;j++){ scanf("%lld",&V[i][j]); V[i][j]=md(V[i][j]); }
    ll W[6]; int r=counts(W); if(r<0){printf("%s NONSIMPLE\n",tag);fflush(stdout);continue;}
    printf("%s rank=%d W=(1,%lld,%lld,%lld,%lld) R=%.6f%s\n",tag,r,W[1],W[2],W[3],W[4],(double)W[2]*W[4]/((double)W[3]*W[3]),(r==5&&W[2]*W[4]>W[3]*W[3])?" COUNTEREXAMPLE":""); fflush(stdout); }
  return 0; }
