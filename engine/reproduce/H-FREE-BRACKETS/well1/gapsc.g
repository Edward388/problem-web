# GAP 4 script (H-FREE-BRACKETS well step 1): structure constants of the Chevalley basis of E6, E7, E8 from
# SimpleLieAlgebra("E", r, Rationals). Needs SCDIR defined before (prepended by run_gapsc.sh). Writes SCDIR/E<r>.sc:
# first line = dimension, then one line "i j k c" (0-based) per nonzero coefficient c of b_k in [b_i, b_j]; integers only.
for r in [6, 7, 8] do
  L := SimpleLieAlgebra("E", r, Rationals);
  T := StructureConstantsTable(Basis(L));
  n := Dimension(L);
  f := Concatenation(SCDIR, "/E", String(r), ".sc.part");
  out := OutputTextFile(f, false);
  SetPrintFormattingStatus(out, false);
  AppendTo(out, n, "\n");
  for i in [1 .. n] do
    for j in [1 .. n] do
      e := T[i][j];
      for k in [1 .. Length(e[1])] do
        if not IsInt(e[2][k]) then Print("NONINTEGER ", i, " ", j, "\n"); QUIT_GAP(3); fi;
        AppendTo(out, i - 1, " ", j - 1, " ", e[1][k] - 1, " ", e[2][k], "\n");
      od;
    od;
  od;
  CloseStream(out);
  Exec(Concatenation("mv ", f, " ", SCDIR, "/E", String(r), ".sc"));
  Print("GAPSC E", r, " dim=", n, "\n");
od;
QUIT_GAP(0);
