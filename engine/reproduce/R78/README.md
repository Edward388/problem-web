# R78: shortest-path oblivious routing on 3-D meshes cannot reach the optimal worst-case load

Proof: engine/results/R78.md. This folder reproduces part (f) of the theorem, the exact values gamma_min(2,3) = 4/3 and
gamma_min(2,4) = 3/2 on the 3-cube and 4-cube (the mesh with side k = 2). The rest of the theorem is proved by hand; part (f)
also has a hand proof (R78.md, Section 6).

## r78_exact.py (Python 3 standard library only; exact rationals)
- Upper bound: the routing that flips the differing coordinates in uniformly random order. For every directed channel the
  worst permutation is a maximum-weight assignment, solved by a Hungarian method over the rationals; its potentials are
  checked (u(s) + v(t) >= weight for all s, t, and sum = value), so they bound the load for every permutation.
- Lower bound, valid for every shortest-path routing: dual weights uniform on the orbit of (channel, worst permutation) under
  the cube symmetries (translations and coordinate permutations); the bound is the sum over pairs of the cheapest shortest path.
- Prints RESULT gamma_min(2,d) = value when both bounds agree.

Run:

    python3 -I r78_exact.py 3
    python3 -I r78_exact.py 4

Under a second each. Expected output: OUTPUT.txt (d = 2, 3, 4). d = 5 runs in about 10 s and prints 28/15; that value is not
part of R78 (one implementation only).

## r78_lp_optional.py (optional; needs numpy and scipy)
Floating-point LP over all shortest-path routings, the second implementation used for d = 3, 4:

    python3 r78_lp_optional.py 2 3 min     # 1.3333333333333333
    python3 r78_lp_optional.py 2 4 min     # 1.4999999999999991 (a few seconds)
    python3 r78_lp_optional.py 2 3 all     # gamma*(2,3) = 1.0 over all routings
