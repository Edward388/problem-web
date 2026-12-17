# AKLT-K33: complete bipartite graphs have the smallest AKLT gap (candidate AKLT-K)

Statement: for every finite connected graph G with maximum degree at most 3 and at least two vertices, the AKLT
Hamiltonian H(G) = Σ over edges uv of the projector onto total spin s_u + s_v (spin s_v = deg(v)/2 at each vertex) has
spectral gap at least gap(H(K_{3,3})) = 0.0859148249…, with equality only for K_{3,3}; and among connected graphs on n
vertices the gap is smallest exactly at K_{⌊n/2⌋,⌈n/2⌉}.

## Files
- `src/aklt.py`: builds H(G) in each S_z sector (sparse), lowest eigenvalues (dense below 2,500 states, else Lanczos);
  gap = first positive eigenvalue in S_z = 0 (every multiplet has integer total spin, so it meets S_z = 0); spin of the
  first excited level from the S_z = M sectors.
- `src/run_aklt.py`: all connected graphs of one class from nauty's `geng`, in restartable chunks.
- `src/summarise.py`: per class: count, errors, ground-state degeneracy, the five smallest gaps with graph6 strings.
- `jobs/run_class.sbatch`: one class on a cluster node.
- `results/aklt_summary.txt`: the engine's run (2026-12-14/15).
- `src/kddsym2.py`: complete bipartite K_{a,b} in the symmetric sector (two collective modes, bosonic occupation basis,
  matrix-free Lanczos); `results/kdd_symmetric_sector.txt`: K_{d,d} to d = 6 and every K_{a,b} with a + b ≤ 11 (2026-12-16/17).

## Run
Laptop, under a second:

    cd src && python3 -c "import aklt; print(aklt.analyse(6, [(i, j) for i in range(3) for j in range(3, 6)])['gap'])"

prints 0.08591482490832603 (K_{3,3}). One class: `GENG=/path/to/geng sbatch jobs/run_class.sbatch 3 10`.
Requires numpy, scipy, nauty.

## Range checked
Degree form: all connected graphs of maximum degree ≤ 3 on n ≤ 11 vertices (8,094 graphs), all such graphs on 12
vertices with minimum degree ≥ 2 (4,566; class D3_n12_d2). Vertex form: all connected graphs on n ≤ 8 vertices
(classes D6_n7: 853, D7_n8: 11,117). Minimisers K_{3,3}, K_{3,4}, K_{4,4}. The cluster attack on cubic graphs with 14
and 16 vertices (a separate matrix-free Lanczos code in the S_z = 1 sector) is described on the candidate page (AKLT-K). Normalisation check: the 8- and 12-site
honeycomb tori give 0.092029 and 0.095345, the values of García-Sáez, Murg and Wei (arXiv:1308.3631, Fig. 10); the
n ≤ 5 values agree with arXiv:2206.15307 (Table V).
