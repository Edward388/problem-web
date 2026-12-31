# LE-35 reproduce

Literature error LE-35: Bai et al., MobiHoc 2006, Lemma 3.4 / Theorem 4.1: the step from two neighbours to Voronoi-cell area at most A_{k,2} is false (proof gap; theorems not refuted)

Run: `python3 le35_check.py` (Python 3 standard library only, well under one second).

Setting: sensing radius r_s = 1, communication radius r_c = 1/2, connection angle phi = 2 arccos(1/4), connection chord l = sqrt(15)/2. Since sin x <= x, every A_{k,2} of Lemma 3.1 is at most sin phi + (pi - phi) = 0.98948.

All geometry uses exact rational arithmetic (fractions); only the comparison with the transcendental bound sin phi + pi - phi uses floats, with a margin above 0.03.

What is checked, for two periodic deployments of separate triangles of sensors (Configuration 1: triangle {(0,0), (1/2,0), (1/4, 433/1000)}, lattice (214/100, 0), (818/1000, 1568/1000); Configuration 2: triangle {(0,0), (1/2,0), (1/4, 43/100)}, lattice (214/100, 0), (78/100, 157/100)):
- every triangle side is at most r_c, so every sensor has two connected neighbours; different triangles are more than r_c apart, so the network is not connected;
- exact Voronoi cells (half-plane clipping against two lattice layers; their areas sum exactly to the period area);
- coverage: every cell vertex is within distance 1 of its site, confirmed independently by the deepest hole (largest empty circumcircle) of all Voronoi vertices in one period;
- every cell area exceeds A_{k,2} for its own k and exceeds sup_k A_{k,2}; the covering density is below pi / A_{6,2};
- no Voronoi side reaches length l, so n_i = 0 for every cell (Section 4).

The configurations are not connected, so the theorems of the paper are not refuted; the check shows that the step used in the proofs is false.

Expected output:
```
PASS Config 1: triangle squared sides 1/4, 249989/1000000, 249989/1000000 are all <= r_c^2 = 1/4: every sensor has two connected neighbours
PASS Config 1: min squared distance to another triangle = 1610849/1000000 > 1/4: the network is NOT connected (components are triangles)
PASS Config 1: exact cell areas sum to the period area 10486/3125 (so the computed cells are the true Voronoi cells)
PASS Config 1: max squared distance from a site to a vertex of its cell = 612707848649/614656000000 = 0.996831 <= 1: the plane is covered
PASS Config 1: independent check by empty circles: 6 Voronoi vertices per period (= 2n), deepest hole R^2 = 612707848649/614656000000 <= 1
PASS Config 1: A_{k,2} <= sin(phi) + pi - phi = 0.98948 for k = 3..199 (Lemma 3.1, r_s = 1, r_c = 1/2)
PASS Config 1: mean cell area = 10486/9375 = 1.118507 > sup_k A_{k,2} (some cell exceeds A_{k,2} for its own k)
PASS Config 1: cell of site (0, 0): 5 sides, exact area 1.074812 > A_{5,2} = 0.979977 and > 0.98948
PASS Config 1: cell of site (1/2, 0): 8 sides, exact area 1.256253 > A_{8,2} = 0.987097 and > 0.98948
PASS Config 1: cell of site (1/4, 433/1000): 5 sides, exact area 1.024455 > A_{5,2} = 0.979977 and > 0.98948
PASS Config 1: longest Voronoi edge = 1.196507 < l = sqrt(15)/2 = 1.936492: n_i = 0 for every cell
PASS Config 1: covering density 2.80874 < pi / A_{6,2} = 3.19228 (the density the step would force)
PASS Config 2: triangle squared sides 1/4, 1237/5000, 1237/5000 are all <= r_c^2 = 1/4: every sensor has two connected neighbours
PASS Config 2: min squared distance to another triangle = 3161/2000 > 1/4: the network is NOT connected (components are triangles)
PASS Config 2: exact cell areas sum to the period area 16799/5000 (so the computed cells are the true Voronoi cells)
PASS Config 2: max squared distance from a site to a vertex of its cell = 196967797/197192000 = 0.998863 <= 1: the plane is covered
PASS Config 2: independent check by empty circles: 6 Voronoi vertices per period (= 2n), deepest hole R^2 = 196967797/197192000 <= 1
PASS Config 2: A_{k,2} <= sin(phi) + pi - phi = 0.98948 for k = 3..199 (Lemma 3.1, r_s = 1, r_c = 1/2)
PASS Config 2: mean cell area = 16799/15000 = 1.119933 > sup_k A_{k,2} (some cell exceeds A_{k,2} for its own k)
PASS Config 2: cell of site (0, 0): 5 sides, exact area 1.068557 > A_{5,2} = 0.979977 and > 0.98948
PASS Config 2: cell of site (1/2, 0): 8 sides, exact area 1.267344 > A_{8,2} = 0.987097 and > 0.98948
PASS Config 2: cell of site (1/4, 43/100): 5 sides, exact area 1.023900 > A_{5,2} = 0.979977 and > 0.98948
PASS Config 2: longest Voronoi edge = 1.179984 < l = sqrt(15)/2 = 1.936492: n_i = 0 for every cell
PASS Config 2: covering density 2.80516 < pi / A_{6,2} = 3.19228 (the density the step would force)
ALL PASS
```
