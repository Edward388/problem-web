# Lean files (Conjecture Engine)

Short Lean 4 files that verify pieces of the engine's proved Results. Only statements that Mathlib can express
directly are formalized here; a Result whose objects are not in Mathlib keeps the status "No Lean" as a whole.

Toolchain `leanprover/lean4:v4.36.0`; Mathlib pinned in `lakefile.toml` to rev
`fc4f59e577feb1a4956671bc04ac18aaaf8cd842` (tag v4.36.0).

Check: `lake exe cache get && lake env lean KappaQK3.lean` (likewise `Sym2SO3.lean`). Each file ends with
`#print axioms` for its theorems; the output of our check is saved next to it as `<File>.axioms.txt`
(compiler warnings included; the directory prefix of the file paths was removed).

| File | Piece of | What it proves | Status |
|---|---|---|---|
| [KappaQK3.lean](KappaQK3.lean) | Result R4 (iii) (squeezing function of the l1-ball in C^2) | (a) `kappa_axis_ineq`: (1 + r)(1 - t r)^4 >= 1 - r for real 0 <= t <= 0.477 and 0 <= r <= 1 (the outer-radius condition; Bernstein certificates on four intervals). (b) `mobius_normSq`: \|1 - t w\|^2 - \|w - t\|^2 = (1 - t^2)(1 - \|w\|^2) for real t and complex w; `inner_radius_bound` and `inner_radius_equality`: the inner-radius bound (1 + t^2)/2 and its equality case. | Lean verified (this piece only) |
| [Sym2SO3.lean](Sym2SO3.lean) | Result R1 (SO_3-fixed vectors in cuspidal representations of SL_3(F_p)) | Over any commutative ring: the symmetric square sym2 of 2 x 2 matrices (action on binary quadratic forms) is multiplicative (`sym2_mul`), scales the discriminant b^2 - 4ac by det^2 (`disc_sym2`, `sym2_transpose_mul_disc`), has determinant det^3 (`sym2_det`), and maps SL_2 into the special orthogonal group of the discriminant form (`sym2_SL_mem_SO`). | Lean verified (this piece only) |

"Lean verified" means: the file compiles with no error and no `sorry`, and `#print axioms` lists only
`propext`, `Classical.choice` and `Quot.sound`.

The Results as wholes are not formalized:

- R4: No Lean: Mathlib lacks the squeezing function of a domain in C^n.
- R1: No Lean: Mathlib lacks the cuspidal characters of the finite groups GL_3(F_q).

Full statements and proofs: [engine/results/R1.md](../engine/results/R1.md), [engine/results/R4.md](../engine/results/R4.md).
