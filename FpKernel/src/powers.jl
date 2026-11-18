#=
Reduced powers P^k (odd p). Stage 3 fills this in; Stage 2 leaves it empty.

Design (contract, Amendment 1, which supersedes the plan's table-reading design):
the chain-level operation is built natively by maysteenrod.jl (the
Kaufmann–Medina-Mardones May–Steenrod construction) and evaluated here. No
precomputed table is read at run time. The ComCH reference tables in
data/steenrod_chains/p{p}_k{k}_n{n}.json are a test-only cross-check of
maysteenrod.jl's chains; this file never loads them.

Evaluation (plan and contract): (P^k α)(σ) = Σ_t c_t · ε · ∏_j α(σ|F_j), where
σ = [v_0 < ... < v_N], N = n + 2k(p−1), σ|F = (v_i)_{i ∈ F}, and (c_t, F_1..F_p)
are the terms of maysteenrod.jl's chain for (p, k, n). A factor with
|F_j| ≠ n + 1 contributes 0: compare the length before calling `face_index`,
which throws on a face of the wrong length. The Koszul sign
ε = (−1)^(n·p(p−1)/2) or 1 is to be decided by the suspension tests, so it must
stay a switch.

Build on: maysteenrod.jl (the chains); `faces`, `face_index` (complex.jl);
`sparse_mod` (linalg.jl: accumulate (face, value) pairs in any order, then
canonicalise); `coords` on a `StoredCohomology` (basis.jl), never mutating it.
=#
