/* wcheck.c (window 6, round 3, NR-W1 hardening, 2026-12-14)
 * Whitney numbers of the second kind W_i (number of rank-i flats) for every matroid read from stdin in the
 * revlex encoding of the matroid_database package / Sage AllMatroids (one character per r-subset of {0..n-1}
 * in colex order, '*' = basis, '0' = non-basis).
 * Usage: wcheck n r dual < file     (dual=1: use the dual matroid, rank n-r)
 * Only simple matroids are processed: W depends only on the lattice of flats, and a non-simple matroid has the
 * lattice of its simplification, which appears on fewer elements.
 * Output: one summary line per input file chunk:
 *   SUM n r count  fail_all fail_low  minratio_low (as num/den of the smallest W_i^2/(W_{i-1}W_{i+1}), i<=r/2, 1<=i<=r-1)
 * plus one line "FAIL ..." for every log-concavity failure (any index), "LOW ..." if the failure has i <= r/2.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static int popc(unsigned x){ return __builtin_popcount(x); }
int main(int argc, char **argv){
  if(argc<4){ fprintf(stderr,"usage: wcheck n r dual\n"); return 1; }
  int n=atoi(argv[1]), r0=atoi(argv[2]), dual=atoi(argv[3]);
  static unsigned subs[1<<12]; int nsub=0;
  for(unsigned m=0;m<(1u<<n);m++) if(popc(m)==r0) subs[nsub++]=m;
  static char line[1<<14]; static unsigned B[1<<12]; static int rk[1<<12];
  long idx=0, cnt=0, fall=0, flow=0; ll bn=-1, bd=1; /* best (min) ratio num/den over lower half */
  int r = dual? n-r0 : r0;
  while(fgets(line,sizeof line,stdin)){
    int len=strlen(line); while(len&&(line[len-1]=='\n'||line[len-1]=='\r')) line[--len]=0;
    if(len==0) continue; idx++;
    if(len!=nsub){ fprintf(stderr,"bad line length\n"); return 2; }
    int nb=0; for(int i=0;i<nsub;i++) if(line[i]=='*') B[nb++]= dual? ((~subs[i])&((1u<<n)-1)) : subs[i];
    for(unsigned S=0;S<(1u<<n);S++){ int best=0; for(int i=0;i<nb;i++){ int c=popc(S&B[i]); if(c>best) best=c; } rk[S]=best; }
    int simple=1; for(int e=0;e<n&&simple;e++){ if(rk[1u<<e]!=1) simple=0; for(int f=e+1;f<n&&simple;f++) if(rk[(1u<<e)|(1u<<f)]!=2) simple=0; }
    if(!simple) continue; cnt++;
    ll W[16]; memset(W,0,sizeof W);
    for(unsigned S=0;S<(1u<<n);S++){ int isf=1; for(int e=0;e<n;e++) if(!(S>>e&1) && rk[S|(1u<<e)]==rk[S]){ isf=0; break; } if(isf) W[rk[S]]++; }
    for(int i=1;i<r;i++){
      ll lhs=W[i]*W[i], rhs=W[i-1]*W[i+1];
      if(lhs<rhs){ fall++; printf("FAIL %d %d %ld i=%d",n,r,idx,i); for(int j=0;j<=r;j++) printf(" %lld",W[j]); printf("\n");
        if(2*i<=r){ flow++; printf("LOW %d %d %ld i=%d\n",n,r,idx,i); } }
      if(2*i<=r && i>=2){ /* track min ratio lhs/rhs */ if(bn<0 || (__int128)lhs*bd < (__int128)bn*rhs){ bn=lhs; bd=rhs; } }
    }
  }
  printf("SUM n=%d r=%d simple=%ld fail_all=%ld fail_low=%ld minratio_low=%lld/%lld\n",n,r,cnt,fall,flow,bn,bd);
  return 0;
}
