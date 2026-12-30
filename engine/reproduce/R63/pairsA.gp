\\ pairsA.gp -- code A (PARI/GP, exact over Q) for all-pairs coprimality of A_n = S_n(z; 1/2), row n = A6_N.
\\ S_n by CLL (1.5) with exact division asserted; gcd over Q of (S_j, S_n) for j = A6_J0..n-1; lines appended to A6_CK.
\\ Prints FP n = S_n(123456789) mod (2^61-1). On any failed check prints FAILED and stops before GPEND.
P = 2^61 - 1; n = eval(getenv("A6_N")); j0 = eval(getenv("A6_J0")); ck = getenv("A6_CK");
mu = 1/2; S = vector(n + 2); S[1] = 1; S[2] = 1;
ok = 1;
for (m = 0, n - 1, Sn = S[m + 2]; d1 = deriv(Sn, 'z); d2 = deriv(d1, 'z); \
  t = -'z * (Sn * d2 - d1^2) - Sn * d1 + ('z + mu) * Sn^2; q = divrem(t, S[m + 1], 'z); \
  if (q[2] != 0, ok = 0; print("FAILED inexact m=", m); break); \
  if (pollead(q[1]) != 1 || poldegree(q[1]) != (m + 1) * (m + 2) / 2, ok = 0; print("FAILED lead/deg m=", m); break); \
  S[m + 3] = q[1]);
if (ok, \
  print("FP ", n, " = ", lift(subst(S[n + 2] * Mod(1, P), 'z, 123456789))); \
  for (j = j0, n - 1, g = gcd(S[n + 2], S[j + 2]); s = Str("PAIR ", j, " ", n, " A_DEG ", poldegree(g)); write(ck, s); print(s)); \
  print("GPEND"));
quit;
