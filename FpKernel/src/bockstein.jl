#=
The Bockstein β : H^n(K; F_p) → H^{n+1}(K; F_p) (every prime p, 2 included), via
the integral lift.

Recipe (plan, Stage 3): lift the stored representative to Z with coefficients in
0..p−1, apply the integral coboundary, assert that p divides every entry, divide
by p, reduce mod p, then take coordinates in the stored basis.

Why this is β. β is the connecting map of 0 → Z/p → Z/p² → Z/p → 0. Let z be a
mod-p n-cocycle and A an integer cochain with A ≡ z (mod p). Then δA ≡ δz ≡ 0
(mod p), so δA/p is an integer (n+1)-cochain; it is an integral cocycle, since
δ(δA/p) = δδA/p = 0, and βz is its reduction mod p. No sign is attached:
β = (1/p)·δ∘lift with the coboundary of complex.jl, (δα)(σ) = Σ_i (−1)^i α(d_i σ).
(A convention that writes (−1)^n β instead would negate the matrices of β on
H^n for odd n at odd p; at p = 2 there is no difference.)

β is well defined on classes, and the tests check each of the following on
cochains, exactly. ⌊·/p⌋ below is the entrywise floor division.

* Another lift of z is A + pγ with γ integral, and δ(A + pγ)/p = δA/p + δγ, so
  the result changes by the coboundary δγ. [`bockstein_of_lift`](@ref) takes
  any lift; [`bockstein_cochain`](@ref) takes the residue lift (values in 0..p−1).
* β of a coboundary is a coboundary. If z = δw (mod p) and W is the residue lift
  of w, the residue lift of z is δW − pE with E = ⌊δW/p⌋, so βz = −δE.
* β∘β = 0. With B = δA/p and C = ⌊B/p⌋, the residue lift of βz is B − pC, so
  β(βz) = −δC.
* β is a derivation. With the Alexander–Whitney product of cup.jl (no sign),
  δ(A ∪ B) = δA ∪ B + (−1)^|a| A ∪ δB over Z, so for mod-p cocycles a, b and
  the lift A ∪ B of a ∪ b, β(a ∪ b) = βa ∪ b + (−1)^|a| a ∪ βb.

What β detects. By the universal coefficient theorem (and the Bockstein spectral
sequence), the rank of β on H^n(K; F_p) is the number of invariant factors of
H_n(K; Z) whose p-adic valuation is exactly 1. A Z/p summand of H_n gives a class
of H^n (from Hom) and one of H^{n+1} (from Ext), and β connects them; Z/p^r with
r ≥ 2 is seen only by the higher Bocksteins, and Z by none. So β ≠ 0 on L(3,1)
at p = 3, but β = 0 on L(9,1) and M(Z/9,2). [`expected_bockstein_rank`](@ref)
reads that number from an integral homology record. The tests require it to
equal the rank of [`bockstein_matrix`](@ref) for every n and on all 990
(space, p) pairs of the catalogue.

API (an operation H^n → H^m is a `Matrix{Int}` of size
`(n_classes(S, m), n_classes(S, n))`; column j holds the stored-basis coordinates
of the image of class j, residues in 0..p−1):

* `bockstein_cochain(K, n, α, p)`: the (n+1)-cochain βα, for a mod-p n-cocycle α
* `bockstein_of_lift(K, n, A, p)`: the same for an explicit integer lift A
* `bockstein(S, (n, i))`: coordinates of β of the i-th stored class of degree n
* `bockstein_matrix(S, n)`: the matrix of β : H^n → H^{n+1}
* `expected_bockstein_rank(H, n, p)`: the rank of β : H^n → H^{n+1} that the
  integral homology record `H` predicts

Fast path. When H^n or H^{n+1} has no stored classes (in particular whenever
n + 1 > dim), the matrix is zero by its shape, and no cochain is built.

Failure (fail closed: no best-effort value is ever returned).
* `ArgumentError` for bad input: p not a prime, or above `MAX_PRIME` (refused
  before primality is tested); a degree outside 0:dim (or a
  negative one); a cochain index outside 1:f_n; a cochain that is not a cocycle
  mod p; stored classes of degree n or n + 1 that are not a basis of cocycles
  (independent modulo the coboundaries, dim H^d of them, each a cocycle); an explicit
  lift that is not a canonical integer vector; a lift (an explicit one, or the
  residue lift when p is absurdly large) whose entries are too large for the
  integral coboundary to be summed without overflow; a homology record that is
  not over Z, or an invariant factor that is neither "0" nor a canonical decimal
  integer ≥ 2.
* `ErrorException` for a broken invariant: p not dividing the integral
  coboundary of a lift that was checked to be a cocycle mod p; a Bockstein image
  that is not a cocycle; an image with no coordinates in a stored basis that
  was checked to be a basis.

Build on: `coboundary(K, d, α, 0)` (complex.jl) is the integral coboundary (the
modulus 0 means Z throughout linalg.jl); `reduce_mod`, `sparse_mod`
(linalg.jl); `coords` on a `StoredCohomology` (basis.jl).
=#

### -------------------------------------------------------------------------
### Cochains
### -------------------------------------------------------------------------

"""
    bockstein_cochain(K, n, α, p) -> SparseVec

The Bockstein of the mod-p n-cocycle `α` on `K`, as an (n+1)-cochain over F_p
(canonical: indices strictly increasing, values in `1:p-1`). The residues of `α`
in `0:p-1` are its lift to Z. The integral coboundary `coboundary(K, n, ·, 0)`
of the lift is taken, every entry is checked to be divisible by `p`, divided by
`p`, and reduced mod `p`. In the top degree (`n == dimension(K)`) there are no
(n+1)-faces and the result is the zero vector.

`α` is read as a cochain mod `p`: a non-canonical vector (unsorted, repeated
indices, integer values) stands for its residues, canonicalised as
[`sparse_mod`](@ref) would, as in [`coords`](@ref). For an explicit integer
lift, use [`bockstein_of_lift`](@ref).

Throws an `ArgumentError` if `n` is outside `0:dim`, `p` is so large that the
integral coboundary of a residue lift could overflow (`(n + 2)(p − 1) >
typemax(Int)`, checked before anything else about `p`), `p` exceeds
`MAX_PRIME` or is not a prime, an index of `α` is outside `1:f_n`, or `α` is
not a cocycle mod `p`. Throws an `ErrorException` if `p` does not divide the
integral coboundary of the lift, which cannot happen for a cocycle (an
internal error).
"""
function bockstein_cochain(K::SimplicialComplex, n::Integer, α::SparseVec, p::Integer)
  n = _bockstein_degree(K, n)
  # Each entry of the integral coboundary sums at most n + 2 residues < p.
  p - 1 <= typemax(Int) ÷ (n + 2) ||
    throw(ArgumentError("p = $p: the integral coboundary of a degree-$n residue lift could overflow"))
  p = _check_prime(p)
  a = _as_residues(α, p)                 # the residues; their values are the lift
  isempty(a.idx) || a.idx[end] <= n_faces(K, n) ||
    throw(ArgumentError("cochain index $(a.idx[end]) exceeds f_$n = $(n_faces(K, n))"))
  is_cocycle(K, n, a, p) ||
    throw(ArgumentError("the degree-$n cochain is not a cocycle mod $p, so it has no Bockstein"))
  return _bockstein_divide(K, n, a, p)
end

"""
    bockstein_of_lift(K, n, A, p) -> SparseVec

`(δA)/p` reduced mod `p`, for an explicit integer lift `A` of a mod-p n-cocycle.
`A` is an integer n-cochain in the `p == 0` representation (indices strictly
increasing in `1:f_n`, values any non-zero integers) whose reduction mod `p` is
a cocycle. [`bockstein_cochain`](@ref) is this for the residue lift (values in
`0:p-1`); the lift `A + p·γ` gives the result plus `δγ` mod `p`, the same class.

Throws an `ArgumentError` if `p` exceeds `MAX_PRIME` or is not a prime, `n` is
outside `0:dim`, `A` is not a canonical integer vector on the n-faces (see
[`check_sparse`](@ref)), an
entry exceeds `typemax(Int) ÷ (n + 2)` in absolute value (so that no entry of
the integral coboundary, a sum of at most n + 2 of them, can overflow), or `A`
mod `p` is not a cocycle. Throws an `ErrorException` as `bockstein_cochain` does.
"""
function bockstein_of_lift(K::SimplicialComplex, n::Integer, A::SparseVec, p::Integer)
  p = _check_prime(p)
  n = _bockstein_degree(K, n)
  check_sparse(A, 0; n = n_faces(K, n))
  bound = typemax(Int) ÷ (n + 2)
  for (i, v) in zip(A.idx, A.val)
    -bound <= v <= bound ||
      throw(ArgumentError("lift value $v at index $i exceeds $bound in absolute value; the " *
                          "integral coboundary of a degree-$n cochain could overflow"))
  end
  is_cocycle(K, n, reduce_mod(A, p), p) ||
    throw(ArgumentError("the lift is not a cocycle mod $p, so it has no Bockstein"))
  return _bockstein_divide(K, n, A, p)
end

function _bockstein_degree(K::SimplicialComplex, n::Integer)
  0 <= n <= dimension(K) ||
    throw(ArgumentError("degree $n outside 0:$(dimension(K))"))
  return Int(n)
end

# δA/p reduced mod p, for a canonical integer n-cochain A small enough that its
# integral coboundary cannot overflow: the integral coboundary, the check that p
# divides every entry, the exact division. Every caller has checked that A is a
# cocycle mod p, so a remainder here is a broken invariant (an internal error),
# never bad input.
function _bockstein_divide(K::SimplicialComplex, n::Int, A::SparseVec, p::Int)
  dA = coboundary(K, n, A, 0)
  q = similar(dA.val)
  for k in eachindex(dA.val)
    v = dA.val[k]
    rem(v, p) == 0 ||
      error("internal error: the integral coboundary of the lift is $v on the $(n + 1)-face " *
            "[$(join(face(K, n + 1, dA.idx[k]), ","))], which p = $p does not divide, although " *
            "the lift was checked to be a cocycle mod $p")
    q[k] = div(v, p)
  end
  return sparse_mod(dA.idx, q, p)
end

### -------------------------------------------------------------------------
### Classes, in the stored basis
### -------------------------------------------------------------------------

"""
    bockstein(S, (n, i)) -> Vector{Int}

Coordinates of β x_i in the stored basis of H^{n+1}, x_i being the i-th stored
class of degree n (1-based, as `structure_constants` numbers them): residues in
`0:p-1`, `n_classes(S, n + 1)` of them. Empty when n + 1 > dim, and whenever
H^{n+1} = 0; then no cochain is built. The same as column i of
[`bockstein_matrix(S, n)`](@ref bockstein_matrix).

Throws an `ArgumentError` for a negative degree, a class that does not exist, a
stored representative that is not a cocycle, or stored classes of degree n or
n + 1 that are not a basis; an `ErrorException` for a broken invariant (see the
header of bockstein.jl).
"""
function bockstein(S::StoredCohomology, x::Tuple{Integer,Integer})
  n, i = Int(x[1]), Int(x[2])
  n >= 0 || throw(ArgumentError("negative degree $n"))
  1 <= i <= n_classes(S, n) || throw(ArgumentError("no class $i in degree $n"))
  _require_basis(S, n)
  _require_basis(S, n + 1)
  n_classes(S, n + 1) == 0 && return Int[]
  _require_cocycles(S, n + 1)
  return _bockstein_coords(S, n, i)
end

"""
    bockstein_matrix(S, n) -> Matrix{Int}

The matrix of β : H^n(K; F_p) → H^{n+1}(K; F_p) in the stored bases, of size
`(n_classes(S, n + 1), n_classes(S, n))`: column j holds the coordinates of β of
the j-th stored class of degree n, residues in `0:p-1`. It has no rows when
n + 1 > dim, and is empty in a direction where the group is 0; when either group
is 0, no cochain is built. For `n > dim` it is 0 × 0.

Throws an `ArgumentError` for a negative degree, a stored representative that
is not a cocycle, or stored classes of degree n or n + 1 that are not a basis;
an `ErrorException` for a broken invariant (see the header of bockstein.jl).
"""
function bockstein_matrix(S::StoredCohomology, n::Integer)
  n = Int(n)
  n >= 0 || throw(ArgumentError("negative degree $n"))
  _require_basis(S, n)
  _require_basis(S, n + 1)
  src, tgt = n_classes(S, n), n_classes(S, n + 1)
  M = zeros(Int, tgt, src)
  (src == 0 || tgt == 0) && return M     # fast path: zero by its shape, nothing built
  _require_cocycles(S, n + 1)          # (the source classes are checked one by one below)
  for j in 1:src
    M[:, j] = _bockstein_coords(S, n, j)
  end
  return M
end

# (`_require_basis` and `_require_cocycles`, the checks above, are in basis.jl:
# Sq^k and P^k make the same ones.)

# Coordinates of β of stored class i of degree n (n + 1 <= dim, H^{n+1} != 0,
# the stored classes of degree n + 1 checked to be a basis of cocycles).
function _bockstein_coords(S::StoredCohomology, n::Int, i::Int)
  K, p = S.K, S.p
  name() = "stored class $i ($(S.labels[n + 1][i])) of degree $n"   # for messages only
  b = bockstein_cochain(K, n, S.reps[n + 1][i], p)
  is_cocycle(K, n + 1, b, p) ||
    error("internal error: β of $(name()) is not a cocycle mod $p")
  c = try
    coords(S, n + 1, b)
  catch err
    err isa ArgumentError || rethrow()
    error("internal error: β of $(name()) is a cocycle mod $p but has no coordinates in the " *
          "stored basis of H^$(n + 1), which was checked to be a basis: " * err.msg)
  end
  length(c) == n_classes(S, n + 1) ||
    error("internal error: $(length(c)) coordinates for $(n_classes(S, n + 1)) classes in degree $(n + 1)")
  return c
end

### -------------------------------------------------------------------------
### What the integral homology predicts
### -------------------------------------------------------------------------

"""
    expected_bockstein_rank(H, n, p) -> Int

The rank of β : H^n(K; F_p) → H^{n+1}(K; F_p) that the integral homology
predicts (see the header of bockstein.jl): the number of invariant factors of
H_n(K; Z) whose p-adic valuation is exactly 1. `H` is the integral homology
record of the same complex (`records/<stem>.homology.Z.json`, read with
[`read_homology_record`](@ref)); its invariant factors are decimal strings, and
"0", a free summand Z, never counts. For example "2" and "6" count at p = 2 and
"4" does not; "6" also counts at p = 3, and "9" does not.

Throws an `ArgumentError` if `p` exceeds `MAX_PRIME` or is not a prime, `H` is
not over Z, `n` is outside `0:dim`, or an invariant factor of H_n is neither
"0" nor a canonical decimal integer ≥ 2. Whether `H` is the record of the complex at hand (its
`facets_sha256`) is the caller's to check.
"""
function expected_bockstein_rank(H::HomologyRecord, n::Integer, p::Integer)
  p = _check_prime(p)
  H.coefficients == "Z" ||
    throw(ArgumentError("homology record over \"$(H.coefficients)\"; the Bockstein rank is read " *
                        "from the integral homology (coefficients \"Z\")"))
  0 <= n <= H.dimension || throw(ArgumentError("degree $n outside 0:$(H.dimension)"))
  n + 1 <= length(H.invariant_factors) ||
    throw(ArgumentError("the homology record has invariant factors for $(length(H.invariant_factors)) " *
                        "degrees but dimension $(H.dimension)"))
  return count(s -> _bockstein_valuation(s, p) == 1, H.invariant_factors[n + 1])
end

# The p-adic valuation of an invariant factor written as a decimal string:
# typemax(Int) for "0" (a free summand, divisible by every power of p, so never
# a Z/p summand), else v_p of the integer, which must be at least 2.
function _bockstein_valuation(s::AbstractString, p::Int)
  (!isempty(s) && all(c -> '0' <= c <= '9', s) && (length(s) == 1 || s[1] != '0')) ||
    throw(ArgumentError("invariant factor \"$s\" is not a canonical decimal integer"))
  s == "0" && return typemax(Int)
  m = parse(BigInt, s)
  m >= 2 || throw(ArgumentError("invariant factor \"$s\": a torsion invariant factor is at least 2"))
  v = 0
  while rem(m, p) == 0
    m = div(m, p)
    v += 1
  end
  return v
end
