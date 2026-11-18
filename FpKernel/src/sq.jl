#=
Steenrod squares Sq^k (p = 2), via the cup-i products of Medina-Mardones,
arXiv:2105.08025, Def. 7. Stage 3 fills this in; Stage 2 leaves it empty.

Pinned reading (see the working contract): for the standard N-simplex [0..N]
and U = {u_1 < ... < u_{N-i}} ⊆ {0..N} (j 1-based), U^0 = {u_j : u_j ≡ j mod 2},
U^1 = U \ U^0, and Δ_i[0..N] = Σ_U d_{U^0}[0..N] ⊗ d_{U^1}[0..N], d_V deleting
the vertices at positions V. Then (α ∪_i β)(σ) = Σ_U α(d_{U^0}σ)·β(d_{U^1}σ) and
Sq^k x = x ∪_{n−k} x for |x| = n, evaluated on (n+k)-faces. At i = 0 this is the
Alexander–Whitney diagonal of cup.jl, so Sq^n x = x².

Build on: `StoredCohomology` (basis.jl) for the record's basis and `coords`;
`faces`/`face_index` (complex.jl) to evaluate on faces; `SparseVec` (linalg.jl).
=#
