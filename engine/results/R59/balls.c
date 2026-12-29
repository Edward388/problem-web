/* balls.c: H-DOWNSET-LATTICE well, window 6 (2026-12-28). One-sided limited-magnitude error balls
   B(d,t,k,0) = {x in Z^d : 0 <= x_i <= k, at most t nonzero coordinates}.
   Usage:
     balls lat  d t k            all HNFs of det |B|: count, and how many make B a complete residue system
     balls per  d t k K          periodic tilings: all abelian G of order K|B|, homs Z^d->G (sorted images), injective on
                                 B, phi(B) (+) S = G with |S| = K; prints every group's counts and the first tiling
     balls box  d t k L1 .. Ld [nodelim]   exact cover of the box W = prod [0,L_i) by pairwise disjoint translates
                                 (dancing links; cells outside W are secondary columns). IMPOSSIBLE = certificate.   */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXD 8
#define MAXN 64
static int d, n, P[MAXN][MAXD];
static void build(int t, int k){
  n = 0; int x[MAXD]; long tot = 1; for (int i=0;i<d;i++) tot *= (k+1);
  for (long c=0;c<tot;c++){ long r=c; int w=0; for(int i=0;i<d;i++){ x[i]=r%(k+1); r/=(k+1); if(x[i]) w++; }
    if (w<=t){ for(int i=0;i<d;i++) P[n][i]=x[i]; n++; } } }
static int fdiv(int a,int b){ int q=a/b; if((a%b)&&((a<0)!=(b<0))) q--; return q; }
/* ---------------- lattice: lower-triangular HNF rows r_i (r_i[i]=h_i, 0<=r_i[j]<h_j for j<i) ---------------- */
static int H[MAXD][MAXD]; static long nhnf, nlat; static int firstH[MAXD][MAXD];
static void lat_test(void){
  nhnf++; static unsigned char seen[4096]; memset(seen,0,n);
  for(int p=0;p<n;p++){ int v[MAXD]; memcpy(v,P[p],sizeof(int)*d);
    for(int i=d-1;i>=0;i--){ int q=fdiv(v[i],H[i][i]); for(int j=0;j<=i;j++) v[j]-=q*H[i][j]; }
    int idx=0; for(int i=0;i<d;i++) idx=idx*H[i][i]+v[i];
    if(seen[idx]) return; seen[idx]=1; }
  if(!nlat) memcpy(firstH,H,sizeof H); nlat++; }
static void lat_off(int i,int j){ if(i==d){ lat_test(); return; } if(j==i){ lat_off(i+1,0); return; }
  for(int a=0;a<H[j][j];a++){ H[i][j]=a; lat_off(i,j+1); } }
static void lat_diag(int i,int rem){ if(i==d){ if(rem==1){ for(int a=0;a<d;a++) for(int b=a+1;b<d;b++) H[a][b]=0; lat_off(0,0);} return; }
  for(int h=1;h<=rem;h++) if(rem%h==0){ H[i][i]=h; lat_diag(i+1,rem/h); } }
/* ---------------- periodic: groups and homs ---------------- */
static int N, ninv, inv[8], add_[512][512], neg_[512];
static int A[MAXN], gimg[MAXD], used[512]; static long ninj, ntile; static int found, fS[64], fg[MAXD];
static int order_pts[MAXN], lastsup[MAXN];
static int cov[512];
static int cover(int left, int *S, int depth){ /* exact cover of G by translates of A */
  if(left==0) return 1; int x=0; while(cov[x]) x++;
  for(int a=0;a<n;a++){ int t=add_[x][neg_[A[a]]]; int ok=1;
    for(int b=0;b<n;b++) if(cov[add_[A[b]][t]]){ ok=0; break; }
    if(!ok) continue; for(int b=0;b<n;b++) cov[add_[A[b]][t]]=1; S[depth]=t;
    if(cover(left-n,S,depth+1)) return 1; for(int b=0;b<n;b++) cov[add_[A[b]][t]]=0; }
  return 0; }
static int mulg(int g,int m){ int y=0; for(int i=0;i<m;i++) y=add_[y][g]; return y; }
static int g1lo=1, g1hi=1<<30;
static void hom(int i,int lo){
  if(i==d){ ninj++; int S[64]; memset(cov,0,sizeof(int)*N);
    if(cover(N,S,0)){ ntile++; if(!found){ found=1; memcpy(fS,S,sizeof(int)*(N/n)); memcpy(fg,gimg,sizeof(int)*d);} }
    return; }
  for(int g=(i==0? (lo>g1lo?lo:g1lo) : lo); g<(i==0? (N<g1hi?N:g1hi) : N); g++){ gimg[i]=g; int ok=1, nw=0, newv[MAXN];
    for(int p=0;p<n && ok;p++) if(lastsup[p]==i){ int y=0; for(int j=0;j<=i;j++) y=add_[y][mulg(gimg[j],P[p][j])];
      if(used[y]) ok=0; else { used[y]=1; newv[nw++]=y; A[p]=y; } }
    if(ok) hom(i+1,g+1);
    for(int q=0;q<nw;q++) used[newv[q]]=0; } }
static void per_group(void){
  N=1; for(int i=0;i<ninv;i++) N*=inv[i];
  for(int a=0;a<N;a++) for(int b=0;b<N;b++){ int ra=a, rb=b, r=0, s=1; for(int i=ninv-1;i>=0;i--){ int c=(ra%inv[i]+rb%inv[i])%inv[i]; r+=c*s; s*=inv[i]; ra/=inv[i]; rb/=inv[i]; } add_[a][b]=r; }
  for(int a=0;a<N;a++) for(int b=0;b<N;b++) if(add_[a][b]==0) neg_[a]=b;
  memset(used,0,sizeof used); ninj=0; ntile=0; found=0;
  /* the origin point is P[0] (all zero): image 0 */
  used[0]=1; A[0]=0; hom(0,1);
  printf("GROUP Z"); for(int i=0;i<ninv;i++) printf("%s%d",i?"xZ":"",inv[i]); printf(" order=%d injective_homs=%ld tilings=%ld\n",N,ninj,ntile);
  if(found){ printf("TILING G=["); for(int i=0;i<ninv;i++) printf("%d%s",inv[i],i<ninv-1?",":""); printf("] g=");
    for(int i=0;i<d;i++){ int r=fg[i]; printf("("); int digs[8]; for(int j=ninv-1;j>=0;j--){ digs[j]=r%inv[j]; r/=inv[j]; } for(int j=0;j<ninv;j++) printf("%d%s",digs[j],j<ninv-1?",":""); printf(")"); }
    printf(" S="); for(int s=0;s<N/n;s++){ int r=fS[s]; printf("("); int digs[8]; for(int j=ninv-1;j>=0;j--){ digs[j]=r%inv[j]; r/=inv[j]; } for(int j=0;j<ninv;j++) printf("%d%s",digs[j],j<ninv-1?",":""); printf(")"); } printf("\n"); }
  fflush(stdout); }
static void inv_lists(int rem,int prev,int depth){ if(rem==1){ ninv=depth; per_group(); return; }
  for(int f=2; f<=rem; f++) if(rem%f==0 && (prev==0 || f%prev==0)){ /* need chain f | next ...: remaining rem/f must be divisible by f unless 1 */
      int r2=rem/f; if(r2!=1 && r2%f!=0) continue; inv[depth]=f; inv_lists(r2,f,depth+1); } }
/* ---------------- box: dancing links ---------------- */
typedef struct { int L,R,U,D,C,row; } Node;
static Node *nd; static int *csize, ncol, nprim, nnode; static long nodes, nodelim;
static void cover_c(int c){ nd[nd[c].R].L=nd[c].L; nd[nd[c].L].R=nd[c].R;
  for(int i=nd[c].D;i!=c;i=nd[i].D) for(int j=nd[i].R;j!=i;j=nd[j].R){ nd[nd[j].D].U=nd[j].U; nd[nd[j].U].D=nd[j].D; csize[nd[j].C]--; } }
static void uncover_c(int c){ for(int i=nd[c].U;i!=c;i=nd[i].U) for(int j=nd[i].L;j!=i;j=nd[j].L){ csize[nd[j].C]++; nd[nd[j].D].U=j; nd[nd[j].U].D=j; }
  nd[nd[c].R].L=c; nd[nd[c].L].R=c; }
static int sol[100000], depth;
static int dlx(void){ if(nd[0].R==0) return 1; if(++nodes>nodelim) return -1;
  int best=-1, bs=1<<30; for(int c=nd[0].R;c!=0;c=nd[c].R) if(csize[c]<bs){ bs=csize[c]; best=c; if(!bs) break; }
  if(bs==0) return 0; cover_c(best);
  for(int r=nd[best].D;r!=best;r=nd[r].D){ sol[depth++]=nd[r].row; for(int j=nd[r].R;j!=r;j=nd[j].R) cover_c(nd[j].C);
    int res=dlx(); for(int j=nd[r].L;j!=r;j=nd[j].L) uncover_c(nd[j].C); depth--;
    if(res!=0){ uncover_c(best); return res; } }
  uncover_c(best); return 0; }
int main(int argc,char**argv){
  if(argc<5){ fprintf(stderr,"usage\n"); return 2; }
  d=atoi(argv[2]); int t=atoi(argv[3]), k=atoi(argv[4]); build(t,k);
  for(int p=0;p<n;p++){ lastsup[p]=-1; for(int i=0;i<d;i++) if(P[p][i]) lastsup[p]=i; }
  printf("BALL B(%d,%d,%d,0) size=%d\n",d,t,k,n);
  if(!strcmp(argv[1],"lat")){ nhnf=0; nlat=0; lat_diag(0,n); printf("HNF_COUNT %ld LATTICE_TILINGS %ld\n",nhnf,nlat);
    if(nlat){ printf("FIRST_H "); for(int i=0;i<d;i++){ printf("["); for(int j=0;j<d;j++) printf("%d%s",firstH[i][j],j<d-1?",":""); printf("]"); } printf("\n"); }
    return 0; }
  if(!strcmp(argv[1],"per")){ int K=atoi(argv[5]); if(argc>7){ g1lo=atoi(argv[6]); g1hi=atoi(argv[7]); printf("SLICE g1 in [%d,%d)\n",g1lo,g1hi); } if(K*n>512){ fprintf(stderr,"too big\n"); return 2; } inv_lists(K*n,0,0); printf("PER_DONE K=%d\n",K); return 0; }
  if(!strcmp(argv[1],"box")){ int L[MAXD]; for(int i=0;i<d;i++) L[i]=atoi(argv[5+i]); nodelim = argc>5+d ? atol(argv[5+d]) : 2000000000L;
    /* grid with padding k on the low side: translates t in prod [-k, L_i) */
    int lo=-k, sz[MAXD], st[MAXD], g=1; for(int i=0;i<d;i++) sz[i]=L[i]+2*k; /* cells of translates reach L_i-1+k */ for(int i=d-1;i>=0;i--){ st[i]=g; g*=sz[i]; }
    int *colof=malloc(sizeof(int)*g); for(int c=0;c<g;c++) colof[c]=-1;
    int nW=0; for(int c=0;c<g;c++){ int r=c,in=1; for(int i=0;i<d;i++){ int x=r/st[i]+lo; r%=st[i]; if(x<0||x>=L[i]) in=0; } if(in) colof[c]=++nW; }
    nprim=nW; ncol=nW; /* secondary columns added on demand */
    int maxnodes = 1 + g + g*n + 10; nd=malloc(sizeof(Node)*maxnodes); csize=calloc(g+2,sizeof(int));
    /* rows: translates t (grid cell) whose t+B meets W */
    int *rowcells=malloc(sizeof(int)*n); int nrows=0;
    /* header for primary columns first; secondary columns assigned indices after scanning */
    for(int c=0;c<g;c++){ int x[MAXD], r=c; for(int i=0;i<d;i++){ x[i]=r/st[i]+lo; r%=st[i]; }
      int meets=0; for(int i=0;i<d;i++) if(x[i]>=L[i]) { x[0]=1<<20; } for(int p=0;p<n;p++){ int in=1; for(int i=0;i<d;i++){ int y=x[i]+P[p][i]; if(y<0||y>=L[i]) in=0; } if(in){ meets=1; break; } }
      if(!meets) continue;
      for(int p=0;p<n;p++){ int cc=0; for(int i=0;i<d;i++) cc+=(x[i]+P[p][i]-lo)*st[i]; if(colof[cc]<0) colof[cc]=++ncol; } nrows++; }
    /* build headers: 0 root, 1..ncol columns; only primary in the root list */
    nnode=ncol+1; for(int c=0;c<=ncol;c++){ nd[c].U=nd[c].D=c; nd[c].C=c; nd[c].L=nd[c].R=c; }
    nd[0].R=1; nd[0].L=nprim; for(int c=1;c<=nprim;c++){ nd[c].L=c-1; nd[c].R=(c==nprim)?0:c+1; }
    if(nprim==0) nd[0].R=nd[0].L=0;
    int row=0; for(int c=0;c<g;c++){ int x[MAXD], r=c; for(int i=0;i<d;i++){ x[i]=r/st[i]+lo; r%=st[i]; }
      int meets=0; for(int i=0;i<d;i++) if(x[i]>=L[i]) { x[0]=1<<20; } for(int p=0;p<n;p++){ int in=1; for(int i=0;i<d;i++){ int y=x[i]+P[p][i]; if(y<0||y>=L[i]) in=0; } if(in){ meets=1; break; } }
      if(!meets) continue; int first=-1;
      for(int p=0;p<n;p++){ int cc=0; for(int i=0;i<d;i++) cc+=(x[i]+P[p][i]-lo)*st[i]; int col=colof[cc]; int v=nnode++;
        nd[v].C=col; nd[v].row=c; nd[v].D=col; nd[v].U=nd[col].U; nd[nd[col].U].D=v; nd[col].U=v; csize[col]++;
        if(first<0){ first=v; nd[v].L=nd[v].R=v; } else { nd[v].R=first; nd[v].L=nd[first].L; nd[nd[first].L].R=v; nd[first].L=v; } }
      row++; }
    nodes=0; depth=0; int res=dlx();
    printf("BOX"); for(int i=0;i<d;i++) printf(" %d",L[i]); printf(" cells=%d placements=%d result=%s nodes=%ld\n",nW,nrows,res==1?"COVERED":res==0?"IMPOSSIBLE":"LIMIT",nodes);
    return 0; }
  return 2; }
