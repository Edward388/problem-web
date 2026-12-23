/* Round 16 (FROB well, the engine's notes, sec. 16.0 task 3): p-rank 0 (= supersingular) and non-ordinary primes of y^2 = F(x), deg F in {5, 6}, over Q.
   Cartier-Manin entries W_ij = coeff of x^(i p - j) in F^n, n = (p-1)/2, i, j in {1, 2}; computed by the recurrence F h' = n F' h from both ends
   (forward for indices <= p-1, on the reversed polynomial for indices 2p-1, 2p-2), so no division by p occurs. p-rank 0 iff W^2 = 0; non-ordinary iff det W = 0.
   Usage: r16_g2hw PMIN PMAX BAD F0 F1 ... Fd   (BAD: integer, primes dividing it are skipped; 0 = none)
   Output: SKIP p (bad model: F not squarefree of degree d mod p, or F_d = 0 mod p);  PR0 p;  then "DONE ngood nnonord npr0". */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static ll md(ll a, ll p) { a %= p; return a < 0 ? a + p : a; }
static ll pw(ll b, ll e, ll p) { ll r = 1; b = md(b, p); while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; } return r; }
static ll inv(ll a, ll p) { return pw(a, p - 2, p); }
/* degree of gcd(A, B) mod p, A, B of degree <= 7 */
static int gcddeg(ll *A0, int da, ll *B0, int db, ll p) {
  ll A[8], B[8]; memcpy(A, A0, sizeof(ll) * (da + 1)); memcpy(B, B0, sizeof(ll) * (db + 1));
  while (da >= 0 && A[da] == 0) da--; while (db >= 0 && B[db] == 0) db--;
  while (db >= 0) {
    while (da >= db) { ll c = A[da] * inv(B[db], p) % p; for (int i = 0; i <= db; i++) A[da - db + i] = md(A[da - db + i] - c * B[i], p); da--; while (da >= 0 && A[da] == 0) da--; }
    ll T[8]; int dt = da; memcpy(T, A, sizeof(ll) * 8); memcpy(A, B, sizeof(ll) * 8); da = db; memcpy(B, T, sizeof(ll) * 8); db = dt;
  }
  return da;
}
/* coefficients h_0..h_K of F^n mod p (F_0 != 0), K < p */
static ll *IV;
static void powser(ll *F, int d, ll n, ll p, ll *h, ll K) {
  ll i0 = inv(F[0], p); h[0] = pw(F[0], n, p);
  for (ll m1 = 1; m1 <= K; m1++) {
    ll s = 0;
    for (int j = 1; j <= d && j <= m1; j++) if (F[j]) s = (s + F[j] * md(m1 - j - n * j, p) % p * h[m1 - j]) % p;
    h[m1] = md(-s, p) * i0 % p * IV[m1] % p;
  }
}
int main(int argc, char **argv) {
  ll pmin = atoll(argv[1]), pmax = atoll(argv[2]), bad = atoll(argv[3]); int d = argc - 5; ll Fz[8];
  for (int i = 0; i <= d; i++) Fz[i] = atoll(argv[4 + i]);
  char *sv = calloc(pmax + 1, 1); ll *h = malloc(sizeof(ll) * (pmax + 2)), *g = malloc(sizeof(ll) * (pmax + 2)), *iv = malloc(sizeof(ll) * (pmax + 2));
  ll ngood = 0, nno = 0, npr = 0;
  for (ll p = 2; p <= pmax; p++) {
    if (sv[p]) continue; for (ll q = p * p; q <= pmax; q += p) sv[q] = 1;
    if (p < pmin || p < 7) continue;
    if (bad && bad % p == 0) { printf("SKIP %lld\n", p); continue; }
    ll F[8], D[8]; for (int i = 0; i <= d; i++) F[i] = md(Fz[i], p);
    if (F[d] == 0) { printf("SKIP %lld\n", p); continue; }
    for (int i = 1; i <= d; i++) D[i - 1] = F[i] * i % p;
    if (gcddeg(F, d, D, d - 1, p) > 0) { printf("SKIP %lld\n", p); continue; }
    /* shift x -> x + t until F(t) != 0 (curve isomorphic; p-rank unchanged) */
    ll G[8]; int t = 0;
    for (;;) { /* G(x) = F(x + t) by Taylor */
      ll c[8]; memcpy(c, F, sizeof(c));
      for (int i = 0; i <= d; i++) { for (int j = d - 1; j >= i; j--) c[j] = md(c[j] + t * c[j + 1], p); }
      memcpy(G, c, sizeof(G)); if (G[0]) break; t++;
    }
    ll n = (p - 1) / 2, Dg = d * n;
    IV = iv; iv[1] = 1; for (ll q = 2; q < p; q++) iv[q] = md(-(p / q) * iv[p % q], p);
    powser(G, d, n, p, h, p - 1);
    ll R[8]; for (int i = 0; i <= d; i++) R[i] = G[d - i];
    ll kb = Dg - (2 * p - 2); if (kb > p - 1) { fprintf(stderr, "index\n"); return 1; }
    powser(R, d, n, p, g, kb);
    #define CO(k) ((k) <= p - 1 ? h[(k)] : ((Dg - (k)) >= 0 && (Dg - (k)) <= kb ? g[Dg - (k)] : 0))
    ll W00 = CO(p - 1), W01 = CO(p - 2), W10 = CO(2 * p - 1), W11 = CO(2 * p - 2);
    ngood++;
    ll det = md(W00 * W11 - W01 * W10, p);
    ll a = md(W00 * W00 + W01 * W10, p), b = md(W00 * W01 + W01 * W11, p), c = md(W10 * W00 + W11 * W10, p), e = md(W10 * W01 + W11 * W11, p);
    if (det == 0) nno++;
    if (!a && !b && !c && !e) { npr++; printf("PR0 %lld\n", p); }
  }
  printf("DONE %lld %lld %lld\n", ngood, nno, npr);
  return 0;
}
