# Sign error in the bow-tie (b) bond-percolation polynomial (Ziff–Scullard 2006)

**Source.** R. M. Ziff and C. R. Scullard, "Exact bond percolation thresholds in two dimensions", J. Phys. A 39 (2006) 15083–15090,
arXiv:cond-mat/0610813. Read in the arXiv TeX source (arXiv does not build a PDF of this paper). Table of bow-tie lattices, row (b).

**Printed.** p_c = 0.533213, with 1 − p − 2p³ − 4p⁴ − 4p⁵ + 15p⁶ + 13p⁷ − 36p⁸ + 19p⁹ **+ p¹⁰ + p¹¹** = 0.
This polynomial has f(0) = 1 and f(1) = 3. Its roots in [0,1] are 0.535030 and 0.868906. Neither is the printed threshold.

**Derived.** 1 − p − 2p³ − 4p⁴ − 4p⁵ + 15p⁶ + 13p⁷ − 36p⁸ + 19p⁹ **− p¹⁰ − p¹¹** = 0.
This has f(1) = −1 and exactly one root in [0,1], 0.533213, the printed threshold. So the printed value is right and the printed
polynomial has the signs of p¹⁰ and p¹¹ reversed.

**Method.** The paper's own criterion: on one generator cell, P(all three terminals connected) = P(no two connected).
- [`bowtie_b_derive.py`](bowtie_b_derive.py) computes both sides by enumerating every bond state of the cell.
- It works in exact integer arithmetic, in Z[p][s] with s = √(1−p).
- The cell is the paper's "A" generator plus an extra bond on the bottom.
- That bond is doubled and combined with Wierman's trick, as the paper describes for (b): each half is occupied with probability 1 − √(1−p).

**Controls.** The same code reproduces rows (a) and (d) of the paper's table exactly:
- (a), Wierman's bow-tie: 1 − p − 6p² + 6p³ − p⁵, root 0.404518.
- (d), martini-A: 1 − 2p² − 3p³ + 4p⁴ − p⁵, root 0.625457.

**Run.** `python3 bowtie_b_derive.py` (standard library only, a few seconds). Output: [`output.txt`](output.txt).

**Not checked.** We could not open the journal version. The follow-ups arXiv:0805.2985 and arXiv:0911.2686 do not restate row (b).

**Also in Wikipedia.** The same polynomial, signs included, appears in the Wikipedia article
["Percolation threshold"](https://en.wikipedia.org/wiki/Percolation_threshold) (bow-tie lattices table), cited to this paper.

**Why we did not raise it on Wikipedia.**
- Wikipedia's [No original research](https://en.wikipedia.org/wiki/Wikipedia:No_original_research) policy says that article
  content must be attributable to a reliable, published source.
- It also says not to "analyze, evaluate, interpret, or synthesize material found in a primary source yourself".
- Our correction rests on our own derivation. No published source states it. Under that policy it cannot go into the article
  until a published source says it.
- The policy does allow routine calculations, and it does not apply to talk pages. A note on the article's talk page is therefore
  not forbidden, but we have chosen not to post one for now.
- We publish the finding here, in our own repository, with the code, so anyone can check it.

Found by the conjecture engine's independence rule: values that our work relies on are recomputed by our own code rather than taken
from the literature. Discussion: see the GitHub issue labelled `literature-error`.
