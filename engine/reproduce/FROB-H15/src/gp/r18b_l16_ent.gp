\\ FROB well, L16 entanglement step (the engine's notes, sec. 18.0, predictions P18-L1..L5 and P16-1a), rerun with the fixes of sec. 18.8 (2026-12-22).
\\ Fixes against r18_l16_ent.gp: every multi-line statement is wrapped in { } (gp -f reads a file line by line; the old forprime loop was
\\ not wrapped and failed with a syntax error); one line "PRED <name> = <value>" per committed prediction; checkpoint per prime block.
\\ E = S15 id 82: y^2 = (x-(-4-8i))(x-(4+7i))(x-i); E' = S15 id 83: y^2 = (x-(-5-3i))(x+5i)(x-(5+8i)); K = Q(i); K' = K(sqrt(1+2i)).
\\ Run: B=<bound> BLK=<block> CKPT=<file> [STOPAFTER=<blocks>] gp -q -s 512M -f r18b_l16_ent.gp < /dev/null
\\ The PRED lines are the verdicts; the engine's run also checked the gp log for errors before accepting them.
envnum(s, d) = my(v = getenv(s)); if(type(v) == "t_STR", eval(v), d);
B = envnum("B", 3000); BLK = envnum("BLK", 50000); STOPAFTER = envnum("STOPAFTER", 0);
CK = getenv("CKPT"); if(type(CK) != "t_STR", CK = "");
K = nfinit(t^2 + 1);
w = Mod(t, t^2 + 1);
mk(r) = my(s1 = r[1]+r[2]+r[3], s2 = r[1]*r[2]+r[1]*r[3]+r[2]*r[3], s3 = r[1]*r[2]*r[3]); [0, -s1, 0, s2, -s3];
E1 = ellinit(mk([-4-8*w, 4+7*w, w]), K);
E2 = ellinit(mk([-5-3*w, -5*w, 5+8*w]), K);
print("B ", B, " BLK ", BLK);
\\ ---- P18-L1: reduction types ----
dec5 = idealprimedec(K, 5);
vv = if(idealval(K, 1+2*w, dec5[1]) > 0, dec5[1], dec5[2]);
vb = if(idealval(K, 1+2*w, dec5[1]) > 0, dec5[2], dec5[1]);
print("L1 v=(1+2i): val(1+2i) at v ", idealval(K, 1+2*w, vv), ", at vbar ", idealval(K, 1+2*w, vb));
red(E, name) =
{
  my(G = ellglobalred(E), fa = G[4], L = G[5], odd = [], ok = 1, gv);
  print("L1 ", name, " conductor norm ", idealnorm(K, G[1]));
  for (k = 1, #fa~,
    my(pr = fa[k,1]);
    print("L1 ", name, " bad prime over p=", pr.p, " norm ", idealnorm(K, pr), " exponent f=", fa[k,2], " kodaira=", L[k][2]);
    if (pr.p != 2, odd = concat(odd, [pr.p]); if (fa[k,2] != 1 || L[k][2] < 5, ok = 0)));
  gv = [idealval(K, E.disc, vv), idealval(K, E.disc, vb)];
  print("L1 ", name, " val(disc) at v ", gv[1], " at vbar ", gv[2]);
  [Set(odd), ok, gv];
}
R1 = red(E1, "E");
R2 = red(E2, "E'");
\\ ---- P18-L4: ramification ----
ram(pol, name) =
{
  my(D = rnfdisc(K, pol)[1], fa = idealfactor(K, D));
  print("L4 ", name, " rel. disc. norm ", idealnorm(K, D), " val at v ", idealval(K, D, vv), " val at vbar ", idealval(K, D, vb));
  for (k = 1, #fa~, print("L4 ", name, " ramified prime over p=", fa[k,1].p, " norm ", idealnorm(K, fa[k,1]), " disc exponent ", fa[k,2]));
  [idealval(K, D, vv), idealval(K, D, vb)];
}
RK1 = ram(x^2 - (1 + 2*t), "K'=K(sqrt(1+2i))");
RK2 = ram(x^2 - 5, "K(sqrt 5)");
\\ ---- P18-L2, L3, L5 and P16-1a: loop over degree-1 primes in blocks, state saved after every block ----
Ls = select(l -> l != 5, primes([7, 199]));
inA5(u, l) = (u == 0 || u == 1 || u == 4 || (u^2 - 3*u + 1) % l == 0);
N1 = 625; N2 = 4096; N3 = 250047;
\\ state: [next p, s3a, s3b, sqa, sqb, nsa, nsb, udiff, viol, nP, nInert, fE1, fE2, C1n, C1i, C2n, C2i, C3n, C3i]
{
  if (CK != "" && #externstr(Str("ls ", CK, " 2>/dev/null")) > 0,
    S = read(CK); print("CKPT resumed at p = ", S[1]),
    S = [51, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, vector(#Ls), vector(#Ls), vector(N1), vector(N1), vector(N2), vector(N2), vector(N3), vector(N3)]);
}
blk(lo, hi) =
{
  forprime(p = lo, hi,
    if (p % 4 != 1, next);
    my(dec = idealprimedec(K, p), r0 = lift(sqrt(Mod(-1, p))));
    for (j = 1, #dec,
      my(pr = dec[j], r, a, b, inert, u5a, u5b, da, db, k1, k2, k3);
      if (idealval(K, E1.disc, pr) > 0 || idealval(K, E2.disc, pr) > 0, next);
      r = if(idealval(K, w - r0, pr) > 0, r0, p - r0);
      a = ellap(E1, pr); b = ellap(E2, pr);
      S[10]++;
      inert = (kronecker(1 + 2*r, p) == -1); if (inert, S[11]++);
      if (a % 4 != 2 || b % 4 != 2, S[9]++);
      u5a = (a^2 * lift(Mod(p, 5)^-1)) % 5; u5b = (b^2 * lift(Mod(p, 5)^-1)) % 5;
      if (u5a == 3, S[2]++); if (u5b == 3, S[3]++);
      da = (a^2 - 4*p) % 5; db = (b^2 - 4*p) % 5;
      if (da != 0, if (issquare(Mod(da, 5)), S[4]++, S[6]++));
      if (db != 0, if (issquare(Mod(db, 5)), S[5]++, S[7]++));
      if (u5a != u5b, S[8]++);
      for (i = 1, #Ls,
        my(l = Ls[i], ua, ub);
        if (p % l == 0, next);
        ua = (a^2 * lift(Mod(p, l)^-1)) % l; ub = (b^2 * lift(Mod(p, l)^-1)) % l;
        if (!S[12][i] && !inA5(ua, l), S[12][i] = p);
        if (!S[13][i] && !inA5(ub, l), S[13][i] = p));
      k1 = 1 + a % 5 + 5 * (b % 5) + 25 * (p % 25);
      k2 = 1 + a % 16 + 16 * (b % 16) + 256 * (p % 16);
      k3 = 1 + a % 9 + 9 * (b % 9) + 81 * (a % 7) + 567 * (b % 7) + 3969 * (p % 63);
      S[14][k1]++; S[16][k2]++; S[18][k3]++;
      if (inert, S[15][k1]++; S[17][k2]++; S[19][k3]++)));
}
{
  my(nb = 0, lo, hi);
  while (S[1] <= B,
    lo = S[1]; hi = min(lo + BLK - 1, B);
    blk(lo, hi);
    S[1] = hi + 1; nb++;
    if (CK != "",
      system(Str("rm -f ", CK, ".tmp")); writebin(Str(CK, ".tmp"), S); system(Str("mv -f ", CK, ".tmp ", CK)));
    if (STOPAFTER && nb >= STOPAFTER && S[1] <= B, print("STOPPED after ", nb, " block(s) at p = ", S[1]); quit));
}
print("P16-1a again: degree-1 P ", S[10], ", K'-inert ", S[11], ", violations of a = a' = 2 mod 4: ", S[9]);
print("L2 E: u=3 mod 5 at ", S[2], " P; a^2-4p nonzero square ", S[4], ", non-square ", S[6]);
print("L2 E': u=3 mod 5 at ", S[3], " P; a^2-4p nonzero square ", S[5], ", non-square ", S[7]);
print("L2 u(E) != u(E') mod 5 at ", S[8], " P");
{
  for (i = 1, #Ls, print("L3 l=", Ls[i], " witness p (non-A5 u) for E: ", S[12][i], "  for E': ", S[13][i]));
}
L3a = sum(i = 1, #Ls, !S[12][i]); L3b = sum(i = 1, #Ls, !S[13][i]);
print("L3 l without witness: E ", L3a, ", E' ", L3b);
chi(Cn, Ci, name) =
{
  my(X = 0., df = 0, n, s, mx = 0., nc = 0, z);
  for (k = 1, #Cn,
    n = Cn[k]; s = Ci[k];
    if (n > 0, nc++);
    if (n >= 20, df++; X += (s - n/2)^2 / (n/4); mx = max(mx, abs(s - n/2) / sqrt(n/4))));
  z = if(df, (X - df) / sqrt(2*df), "NA");
  print("L5 ", name, ": classes ", nc, ", with >= 20 primes ", df, ", X ", X, ", z ", z, ", max |class z| ", mx);
  [df, z];
}
Z1 = chi(S[14], S[15], "(a mod 5, a' mod 5, p mod 25)");
Z2 = chi(S[16], S[17], "(a mod 16, a' mod 16, p mod 16)");
Z3 = chi(S[18], S[19], "(a mod 9, a' mod 9, a mod 7, a' mod 7, p mod 63)");
\\ ---- one PRED line per committed prediction (sec. 18.0) ----
{
  my(okE = (R1[1] == [13, 17, 97]) && R1[2] && R1[3] == [0, 0], okF = (R2[1] == [13, 17, 29, 97]) && R2[2] && R2[3] == [0, 0]);
  print("PRED P18-L1 = ", if(okE && okF, "HELD", "FAILED"), " (E odd bad p ", R1[1], " multiplicative I_n ", R1[2], ", val disc at v, vbar ", R1[3],
        "; E' odd bad p ", R2[1], " multiplicative I_n ", R2[2], ", val disc at v, vbar ", R2[3], ")");
  print("UNDECIDED P18-L1 = 0");
}
\\ B23 three-way counting (2026-12-23): a zero count in L2 means "no such P found to B" (or no P processed), and an l without a witness in L3
\\ means "no witness found to B": both are undecided, never FAILED (a computation to a finite bound cannot show that no such P exists).
\\ P16-1a with no degree-1 P processed is undecided; only a counted violation is FAILED. One "UNDECIDED <name> = <n>" line per PRED line.
{
  my(nz = (S[2] == 0) + (S[3] == 0) + (S[4] == 0) + (S[5] == 0) + (S[6] == 0) + (S[7] == 0) + (S[8] == 0));
  print("PRED P18-L2 = ", if(nz == 0, "HELD", "UNDECIDED (some kind of P not found to B)"), " (E u=3: ", S[2], ", sq ", S[4], ", nonsq ", S[6], "; E' u=3: ", S[3], ", sq ", S[5], ", nonsq ", S[7],
        "; u(E) != u(E'): ", S[8], " of ", S[10], " P to p <= ", B, ")");
  print("UNDECIDED P18-L2 = ", nz);
}
print("PRED P18-L3 = ", if(L3a == 0 && L3b == 0, "HELD", "UNDECIDED (some l has no witness found to B)"), " (l in 7..199 without witness: E ", L3a, ", E' ", L3b, "; largest witness p ", vecmax(concat(S[12], S[13])), ")");
print("UNDECIDED P18-L3 = ", L3a + L3b);
print("PRED P18-L4 = ", if(RK1[1] >= 1 && RK1[2] == 0 && RK2[1] >= 1 && RK2[2] >= 1, "HELD", "FAILED"), " (K' val at v, vbar ", RK1, "; K(sqrt 5) ", RK2, ")");
print("UNDECIDED P18-L4 = 0");
{
  my(dfs = [Z1[1], Z2[1], Z3[1]], zs = [Z1[2], Z2[2], Z3[2]], v);
  v = if(vecmin(dfs) == 0, "UNDECIDED (a key has no class with >= 20 primes)",
         if(vecmax(apply(abs, zs)) < 4, "HELD", "FAILED"));
  print("PRED P18-L5 = ", v, " (z per key ", zs, ", df ", dfs, ", p <= ", B, ")");
  print("UNDECIDED P18-L5 = ", (dfs[1] == 0) + (dfs[2] == 0) + (dfs[3] == 0));
}
print("PRED P16-1a = ", if(S[9] > 0, "FAILED", if(S[10] > 0, "HELD", "UNDECIDED (no degree-1 P processed)")), " (", S[9], " violations of a = a' = 2 mod 4 over ", S[10], " degree-1 P, p <= ", B, ")");
print("UNDECIDED P16-1a = ", S[10] == 0);
quit;
