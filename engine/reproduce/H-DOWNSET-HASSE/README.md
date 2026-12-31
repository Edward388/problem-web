# H-DOWNSET-HASSE: reproduce

Question (Wildcard candidate). For every d >= 1 and every nonempty finite down-set D of N^d: D tiles Z^d by a lattice if
and only if D tiles Z^d and the local test L_p(D) holds for every prime p dividing |D|. L_p(D), for p^a exactly dividing
|D|: some abelian group H_p of order p^a and some homomorphism Z^d -> H_p give every element of H_p exactly |D| / p^a
preimages in D.

All results below are exact searches; each is reported as "no counterexample (range: ...)". None of them decides whether a
locally unobstructed shape without a lattice tiling tiles Z^d (non-periodic tilings and periodic tilings of higher index
are not excluded).

## Files

- `btile.c`: periodic tilings of index k through a given finite abelian group (k = 1: lattice test). Exhaustive.
- `equi.c`: the local test L_p through a given abelian p-group.
- `ptile.c`: a second, independently written periodic-tiling search (option SYM=1 only for shapes invariant under all
  coordinate permutations, such as the balls B(n,t,k,0)).
- `adv_verify.py`: a third independent checker (tiling certificates, lattice test, local test), pure Python.
- `hasse.py`: enumerates glued blocks (down-sets of dimension <= 2 in disjoint coordinates, glued at the origin) and
  classifies each as LOCALFAIL / LATTICE / LOCALOK_NOLATTICE (needs `btile` and `equi` compiled in the same folder).
- `tile_try.py`: index-k periodic tiling search (all abelian groups of order k|D|, all B) for LOCALOK_NOLATTICE lines.
- `balls_local.py`: local tests for the limited-magnitude balls B(n,t,k,0).
- `tn_local.py`: local tests for the exponent tiles T_n (random search for witnesses; a missing witness is not a proof).
- Inputs: `w3.in` (W3, d = 6, |D| = 10), `b10.in` (B(10,2,1,0), d = 10, |D| = 56), `fcb_wedges.txt` (the 93 glued
  shapes that pass every local test and have no lattice tiling). Shape format: "d n [full] x11 .. x1d x21 ..".

## Run (C compiler and Python 3, standard library only)

    cc -O2 -o btile btile.c && cc -O2 -o equi equi.c && cc -O2 -o ptile ptile.c

    ./btile 20 < w3.in          # FOUND G=20 B={0,5}: W3 tiles Z^6 periodically (index 2)
    ./btile 10 < w3.in          # NONE: no lattice tiling through Z_10 (also: adv_verify.py lattice, below)
    ./equi 2 < w3.in            # EQUI NONE: W3 fails L_2 (a local obstruction, as the statement allows)
    ./equi 5 < w3.in            # EQUI FOUND: W3 passes L_5

    python3 -I adv_verify.py lattice "[(0,0,0,0,0,0),(1,0,0,0,0,0),(0,1,0,0,0,0),(1,1,0,0,0,0),(0,0,1,0,0,0),(0,0,0,1,0,0),(0,0,1,1,0,0),(0,0,0,0,1,0),(0,0,0,0,0,1),(0,0,0,0,1,1)]"
                                # NONE lattice (all abelian groups of order 10)
    python3 -I adv_verify.py cert "<same W3 list>" "[20]" "[(1,),(11,),(2,),(8,),(4,),(14,)]" "[(0,),(5,)]"
                                # CERT OK: independent check of the periodic tiling of W3

    python3 -I hasse.py 3 2 6 40 0 110      # one slice of the glued-block enumeration (about 1 s)
    python3 -I tile_try.py fcb_wedges.txt 3 0 93
                                # index 2 and 3 for the 93 shapes: expected "none" on every line
                                # (some shapes take minutes; run slices with the last two arguments: start, count)

    python3 -I balls_local.py 10 2 1 2 3    # B(10,2,1,0) passes L_2 (witness in Z_8)
    python3 -I balls_local.py 10 2 1 7 1    # B(10,2,1,0) passes L_7
    SYM=1 ./ptile 56 1 < b10.in             # no lattice tiling of B(10,2,1,0) through Z_56 (likewise 2,28 and 2,2,14)
    SYM=1 ./ptile 112 2 5 < b10.in          # one index-2 unit: G = Z_112, B = {0, b} with b = 5 (minutes per b);
                                            # groups 112, 2,56, 4,28, 2,2,28, 2,2,2,14 and b = 1..111 give the full range
    python3 -I balls_local.py 5 3 1 13 1    # B(5,3,1,0) fails L_13
    python3 -I tn_local.py 195              # T_195 passes L_3, L_5, L_13 (explicit witnesses printed)

## Expected results and range checked

- W3: tiles Z^6 periodically, no lattice tiling, fails L_2 (agrees with the statement).
- 93 glued shapes (d <= 6, |D| in {10, 12, 14, 15}): pass every L_p, no lattice tiling; no periodic tiling of index 2 or 3
  through any abelian group of order 2|D| or 3|D| (two independent codes: btile/tile_try and ptile/adv_verify).
  No counterexample (range: these 93 shapes, index <= 3).
- B(10,2,1,0) (|D| = 56): passes L_2 and L_7; no lattice tiling; no periodic tiling of index 2 through any of the five
  abelian groups of order 112 with any B = {0, b} (555 pairs, ptile with SYM=1, one code). No counterexample (range:
  index 2). Its tiling status is open.
- T_195 (d = 44, |D| = 195): passes L_3, L_5, L_13. Its lattice and tiling status are not computed by these scripts.
- The exhaustive cells (every down-set with d = 3, |D| <= 16; d = 4, |D| <= 12; d = 5, |D| = 10; d = 6, |D| <= 10) come
  from an earlier computation of the engine (box certificates of non-tiling) and are not reproduced by these scripts.
