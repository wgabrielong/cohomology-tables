#=
Wu and Stiefel–Whitney classes (p = 2, closed manifolds only). Stage 3 fills this
in; Stage 2 leaves it empty.

v_k is defined by ⟨v_k ∪ y, [M]⟩ = ⟨Sq^k y, [M]⟩ for all y ∈ H^{n−k}, and
w = Sq(v). Requires a non-degenerate pairing H^k × H^{n−k} → H^n = F_2; whether
a complex is a closed manifold is decided combinatorially (see the contract).

Build on: `cup` on a `StoredCohomology` (cup.jl) for the pairing; sq.jl.
=#
