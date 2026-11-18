#=
The Bockstein β (every p), via the integral lift. Stage 3 fills this in; Stage 2
leaves it empty.

Recipe (plan, Stage 3): lift the stored representative to Z with coefficients in
0..p−1, apply the integral coboundary, assert that p divides every entry, divide
by p, reduce mod p, then take coordinates in the stored basis.

Build on: `coboundary(K, d, α, 0)` (complex.jl) is the integral coboundary (the
modulus 0 means Z throughout linalg.jl); `reduce_mod`, `sparse_mod`
(linalg.jl); `coords` on a `StoredCohomology` (basis.jl).
=#
