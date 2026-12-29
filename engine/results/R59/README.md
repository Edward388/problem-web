# R59 checkers: error balls B(6,2,1,0), B(5,3,1,0), B(4,2,2,0) do not tile

Run from this folder. Requirements: a C compiler and Python 3 (standard library only). Each command takes under 30 seconds.
Output "IMPOSSIBLE", "impossible", "NO COVER" or "INFEASIBLE" means no exact cover of the window exists, which is a
certificate of non-tiling (see ../R59.md). The certificate files CERT_B1.txt, CERT_B2.txt, CERT_B3.txt and the outputs
lattice.txt and boxes_balls_c.txt are copied unchanged from the working record. Their "Reproduce" lines and the "mac30"
timing lines refer to the working tree and a 30-second time limiter, which are not part of this folder.

## Check 1: balls.c (dancing links, box windows)
    cc -O2 -o balls balls.c
    ./balls box 6 2 1 2 2 2 2 2 2     # B(6,2,1,0), W = {0,1}^6: IMPOSSIBLE, 4076 nodes
    ./balls box 5 3 1 2 3 3 3 3       # B(5,3,1,0), W = {0,1}x{0,1,2}^4: IMPOSSIBLE, 4157 nodes
    ./balls box 4 2 2 3 3 3 3         # B(4,2,2,0), W = {0,1,2}^4: IMPOSSIBLE, 1799 nodes
    ./balls box 3 2 1 5 5 5           # control (tiles): COVERED
    ./balls box 4 2 1 3 3 3 3         # control (prime size 11, does not tile): IMPOSSIBLE
    ./balls lat 6 2 1                 # lattice: 11160828 HNFs, 0 lattice tilings (also: lat 5 3 1, lat 4 2 2)
    ./balls lat 5 2 1                 # control: 6 lattice tilings

## Check 2: verify_box.py (second writer) and check3.py (third search path)
verify_box.py takes the ball as a list of points and the box side lengths:

    python3 -I verify_box.py "$(python3 -I -c 'import itertools;print(";".join(",".join(map(str,x)) for x in itertools.product(range(2),repeat=6) if sum(x)<=2))')" 2,2,2,2,2,2
    python3 -I verify_box.py "$(python3 -I -c 'import itertools;print(";".join(",".join(map(str,x)) for x in itertools.product(range(2),repeat=5) if sum(x)<=3))')" 2,3,3,3,3
    python3 -I verify_box.py "$(python3 -I -c 'import itertools;print(";".join(",".join(map(str,x)) for x in itertools.product(range(3),repeat=4) if sum(1 for v in x if v)<=2))')" 3,3,3,3
    # prefix ORDER=rev for the fixed reverse order without MRV (B(6,2,1,0): 2892552 nodes; B(4,2,2,0): 117786 nodes)

    python3 -I check3.py 4 2 2 3,3,3,3                      # impossible, 11037 nodes
    for b in $(seq 0 21); do python3 -I check3.py 6 2 1 2,2,2,2,2,2 $b; done   # B(6,2,1,0), one run per root branch

## Check 3: tilecover.py and bitcheck.py (windows W_p = {x in {-1,0,1}^n : at most p nonzero}, S_n symmetry)
    python3 -I tilecover.py 6 2 1 supp 3 1    # B(6,2,1,0), W_3: INFEASIBLE, 8548 nodes
    python3 -I tilecover.py 5 3 1 supp 4 1    # B(5,3,1,0), W_4: INFEASIBLE, 4776 nodes
    python3 -I tilecover.py 4 2 2 supp 3 1    # B(4,2,2,0), W_3: INFEASIBLE, 812 nodes
    python3 -I tilecover.py 5 2 1 supp 4 1    # control (tiles): a cover is found and verified
    python3 -I bitcheck.py 6 2 1 3            # fixed order: infeasible, 2860455 nodes
    python3 -I bitcheck.py 4 2 2 3            # fixed order: infeasible, 37813 nodes
    python3 -I bitcheck.py 5 3 1 4 3          # B(5,3,1,0) case 3, fixed order: 28339 nodes
    python3 -I bitcheck.py 5 3 1 4 0 mrv      # cases 0, 1, 2 with MRV (replace 0 by 1, 2)
