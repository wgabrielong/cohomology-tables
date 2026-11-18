#=
Bases of H^d(K; F_p): the record's (stored-basis mode) or our own (own-basis mode).

Both start from one reduction. For d = 0, 1, ..., dim − 1 the columns of δ^d
(one per d-face, entries on its cofaces) are reduced left to right, a column's
pivot being its largest row index, each against the reduced columns before it.
The non-zero reduced columns of δ^{d−1} have distinct pivots and span its
image, so they are an echelon basis of the coboundaries B^d, and their number is
rank δ^{d−1}. Then

    dim H^d = f_d − rank δ^d − rank δ^{d−1}.

Clearing (Chen–Kerber; Bauer–Kerber–Reininghaus, "Clear and compress"): if a
reduced column of δ^{d−1} has pivot the d-face σ, the column of δ^d for σ would
reduce to zero, because that reduced column is a cocycle whose largest index is
σ, so it can be used as σ's reduction coefficients. Those columns are skipped
outright. This changes no rank and no span, only the work.

**Stored-basis mode** is how the records are read. Given the stored
representatives z_1..z_m of one degree, each is reduced against B^d and then
against the reduced representatives before it, carrying a coefficient vector
over the *stored* z_j (it starts as the unit vector e_j and undergoes the same
row operations). A representative that reduces to zero is dependent on the
earlier ones modulo B^d. Otherwise its reduced form joins a second echelon set,
with pivots disjoint from those of B^d. `coords(z)` then reduces a cocycle
against both sets, sums the coefficient vectors of the reduced representatives
it used, and so returns coordinates in the stored basis, not the reduced one.
It throws if z does not reduce to zero, i.e. z is not in B^d + span(z_j).

**Own-basis mode** is for complexes with no record (the tests). The reduction
also tracks, for each column, the combination of original columns it now is
(the matrix V with R = δV). A column that reduces to zero and was not cleared
is essential: its V-column is a cocycle whose pivot is unowned by B^d, and the
essential cocycles of degree d are a basis of H^d.
=#

"""
    is_prime(p) -> Bool

Whether `p` is a prime, by trial division up to √p: at most about 23,000
divisions for `p ≤ MAX_PRIME`, about 1.5·10^9 (about a second) for a prime
near `typemax(Int)`. The loop compares `q ≤ p ÷ q`, never forms `q^2`: with
`q * q ≤ p` the square overflowed past q = 3,037,000,499, so a prime above
3,037,000,499^2 (such as 9223372036854775783, the largest `Int` prime) made it
loop forever. The entry points refuse a `p` above [`MAX_PRIME`](@ref) before
calling it.
"""
function is_prime(p::Integer)
  p < 2 && return false
  p < 4 && return true
  iseven(p) && return false
  q = 3
  while q <= p ÷ q                     # q^2 <= p, without forming q^2
    p % q == 0 && return false
    q += 2
  end
  return true
end

"""
    MAX_PRIME

The largest prime FpKernel computes over: 2^31 − 1 = 2147483647 (itself a
prime). For `p ≤ MAX_PRIME` a product of two residues plus a residue,
(p − 1)^2 + (p − 1) < 2^62, fits in an `Int`, which the reductions (linalg.jl),
the cup products, the Bockstein and the May–Steenrod evaluator rely on; above
about 3.04·10^9 those products overflow (at p = 4294967311, `betti_numbers` of
RP^2 broke an internal invariant of the reduction). And [`is_prime`](@ref)
decides such a `p` in microseconds. The functions that validate a prime refuse
a larger `p` with an `ArgumentError` before testing it for primality: those
that check it with `_check_prime` (`reduce_coboundaries`, hence
`own_cohomology`, `betti_numbers` and the gate; the Bockstein functions;
`expected_bockstein_rank`; the manifold decision's prime), the May–Steenrod
chain functions (`steenrod_chain`, `power_cochain`, `power_matrix`, `power`),
`heavy_stub_record` and `coefficient_prime`. The arithmetic primitives that
take a modulus (`modp`, `axpy`, `cup`, `coboundary`, ...) validate nothing and
assume it. The catalogue uses p ≤ 11.
"""
const MAX_PRIME = 2^31 - 1

# A prime of an entry point, as an Int: an ArgumentError unless p ≤ MAX_PRIME
# (checked first, so that an absurd p is refused at once instead of being tested
# by trial division) and p is prime.
function _check_prime(p::Integer)
  p <= MAX_PRIME ||
    throw(ArgumentError("p = $p exceeds MAX_PRIME = $MAX_PRIME, the largest prime FpKernel computes over"))
  is_prime(p) || throw(ArgumentError("p = $p is not a prime"))
  return Int(p)
end

"""
    CoboundaryReduction

The reduction of every coboundary map of a complex over F_p (see the header of
basis.jl). Build one with [`reduce_coboundaries`](@ref).

* `K`, `p`          -- the complex and the prime
* `B[d+1]`          -- an [`Echelon`](@ref) basis of the coboundaries B^d ⊂ C^d
                       (`B[1]` is empty: B^0 = 0)
* `ranks[d+1]`      -- rank of δ^d : C^d → C^{d+1} (`ranks[dim+1] == 0`)
* `betti[d+1]`      -- dim H^d(K; F_p)
* `essential[d+1]`  -- own-basis mode only: cocycles forming a basis of H^d;
                       `nothing` otherwise
* `seconds`         -- wall time of the reduction

Shared, never mutated: every [`StoredBasis`](@ref) and [`StoredCohomology`](@ref)
built from this reduction holds `B[d+1]` itself, not a copy, so calling
[`add_reduced!`](@ref) on it (or pushing into its `cols`) would silently change
the span every later `coords` reduces against. Extend `deepcopy(R.B[d+1])`.
"""
struct CoboundaryReduction
  K::SimplicialComplex
  p::Int
  B::Vector{Echelon}
  ranks::Vector{Int}
  betti::Vector{Int}
  essential::Union{Nothing,Vector{Vector{SparseVec}}}
  seconds::Float64
end

"""
    reduce_coboundaries(K, p; own_basis = false) -> CoboundaryReduction

Reduce δ^0, ..., δ^{dim−1} over F_p with clearing. With `own_basis = true`,
also track reduction coefficients and return a cocycle basis of every H^d in
`essential` (this costs more; the gate does not need it).
"""
function reduce_coboundaries(K::SimplicialComplex, p::Integer; own_basis::Bool = false)
  p = _check_prime(p)
  t0 = time()
  D = dimension(K)
  B = Vector{Echelon}(undef, D + 1)
  B[1] = Echelon(n_faces(K, 0), p)
  ranks = zeros(Int, D + 1)
  essential = own_basis ? [SparseVec[] for _ in 0:D] : nothing
  cleared = falses(n_faces(K, 0))
  si, sv = Int[], Int[]
  for d in 0:(D - 1)
    E = Echelon(n_faces(K, d + 1), p)
    V = SparseVec[]                  # own basis: δ(V[k]) == E.cols[k]
    next = falses(n_faces(K, d + 1))
    for j in 1:n_faces(K, d)
      cleared[j] && continue
      col = coboundary_column(K, d, j, p)
      if !own_basis
        wi, wv, si, sv = _reduce_buffers!(col.idx, col.val, si, sv, E)
        isempty(wi) && continue
        r = wi[end]
        inv = inv_mod(wv[end], p)
        inv == 1 || (wv .= mod.(inv .* wv, p))
        push!(E.cols, SparseVec(wi, wv))
        E.owner[r] = length(E.cols)
        next[r] = true
      else
        res, v = col, SparseVec([j], [1])
        while !iszero(res)
          r = pivot(res)
          k = E.owner[r]
          k == 0 && break
          λ = modp(-res.val[end], p)
          res = axpy(λ, E.cols[k], res, p)
          v = axpy(λ, V[k], v, p)
          iszero(res) || pivot(res) < r || _pivot_did_not_drop(r, pivot(res))
        end
        if iszero(res)
          push!(essential[d + 1], v)
        else
          inv = inv_mod(res.val[end], p)
          add_reduced!(E, res)
          push!(V, scale(inv, v, p))
          next[pivot(res)] = true
        end
      end
    end
    B[d + 2] = E
    ranks[d + 1] = rank(E)
    cleared = next
  end
  if own_basis
    for j in 1:n_faces(K, D)
      cleared[j] || push!(essential[D + 1], SparseVec([j], [1]))
    end
  end
  betti = [n_faces(K, d) - ranks[d + 1] - (d >= 1 ? ranks[d] : 0) for d in 0:D]
  any(<(0), betti) && error("internal error: negative Betti number $betti")
  if own_basis
    for d in 0:D
      length(essential[d + 1]) == betti[d + 1] ||
        error("internal error: $(length(essential[d + 1])) essential classes in " *
              "degree $d but dim H^$d = $(betti[d + 1])")
    end
  end
  return CoboundaryReduction(K, p, B, ranks, betti, essential, time() - t0)
end

"""
    betti_numbers(K, p) -> Vector{Int}

`[dim H^0(K; F_p), ..., dim H^dim(K; F_p)]`.
"""
betti_numbers(K::SimplicialComplex, p::Integer) = reduce_coboundaries(K, p).betti

"""
    is_coboundary(R, d, z) -> Bool

Whether the d-cochain `z` lies in B^d (over `R.p`).
"""
is_coboundary(R::CoboundaryReduction, d::Integer, z::SparseVec) = in_span(R.B[d + 1], z)

### -------------------------------------------------------------------------
### Stored-basis mode
### -------------------------------------------------------------------------

"""
    StoredBasis

The stored representatives of one degree, reduced for taking coordinates (see
the header of basis.jl). Built by [`StoredBasis(B, d, reps)`](@ref StoredBasis(::Echelon, ::Integer, ::AbstractVector{SparseVec})).

* `d`, `p`, `m`  -- degree, prime, number of stored representatives
* `B`            -- the echelon basis of B^d it reduces against
* `cols`         -- the reduced representatives that are independent modulo B^d,
                    pivot entry 1, pivots disjoint from `B`'s
* `coef`         -- `coef[k]` expresses `cols[k]` over the stored basis, modulo B^d
* `owner`        -- pivot face index → position in `cols`
* `dependent`    -- the stored classes (1-based) that reduced to zero, i.e. lie
                    in B^d + the span of the earlier ones; empty when the
                    representatives are independent modulo B^d

`B` is the reduction's own `Echelon`, shared with every other holder; neither it
nor `cols`, `coef` and `owner` may be mutated by a caller.
"""
struct StoredBasis
  d::Int
  p::Int
  m::Int
  B::Echelon
  cols::Vector{SparseVec}
  coef::Vector{Vector{Int}}
  owner::Dict{Int,Int}
  dependent::Vector{Int}
end

"""
    StoredBasis(B, d, reps) -> StoredBasis

Reduce the stored degree-d representatives `reps` against the coboundary basis
`B` (= `R.B[d+1]` of a [`CoboundaryReduction`](@ref)) and against each other.
A non-canonical representative is canonicalised mod p first (see
[`SparseVec`](@ref)). `B` is used, never modified.
"""
function StoredBasis(B::Echelon, d::Integer, reps::AbstractVector{SparseVec})
  p, m = B.p, length(reps)
  cols, coef = SparseVec[], Vector{Int}[]
  owner, dependent = Dict{Int,Int}(), Int[]
  si, sv = Int[], Int[]
  for j in 1:m
    z = _as_residues(reps[j], p)
    (isempty(z.idx) || z.idx[end] <= B.n) ||
      throw(ArgumentError("degree $d representative $j has index $(z.idx[end]) > f_$d = $(B.n)"))
    c = zeros(Int, m)
    c[j] = 1
    wi, wv = copy(z.idx), copy(z.val)
    while !isempty(wi)
      r = wi[end]
      k = B.owner[r]
      if k != 0
        _axpy_into!(si, sv, wi, wv, modp(-wv[end], p), B.cols[k].idx, B.cols[k].val, p)
        wi, si, wv, sv = si, wi, sv, wv
      else
        k = get(owner, r, 0)
        k == 0 && break
        λ = wv[end]
        _axpy_into!(si, sv, wi, wv, modp(-λ, p), cols[k].idx, cols[k].val, p)
        wi, si, wv, sv = si, wi, sv, wv
        c .= mod.(c .- λ .* coef[k], p)
      end
      isempty(wi) || wi[end] < r || _pivot_did_not_drop(r, wi[end])
    end
    if isempty(wi)
      push!(dependent, j)
      continue
    end
    inv = inv_mod(wv[end], p)
    push!(cols, SparseVec(copy(wi), mod.(inv .* wv, p)))
    push!(coef, mod.(inv .* c, p))
    owner[wi[end]] = length(cols)
  end
  return StoredBasis(Int(d), p, m, B, cols, coef, owner, dependent)
end

"Whether the stored representatives of this degree are independent modulo B^d."
is_independent(S::StoredBasis) = isempty(S.dependent)

"""
    coords(S::StoredBasis, z) -> Vector{Int}

Coordinates of the cocycle `z` in the stored basis: the residues `c` with
`z ≡ Σ_j c[j]·z_j` modulo B^d. Throws an `ArgumentError` if `z` does not reduce
to zero against B^d and the stored representatives, which (when they are a
basis of H^d) means `z` is not a cocycle. A non-canonical `z` (unsorted,
repeated indices, integer values) is canonicalised mod p first.
"""
function coords(S::StoredBasis, z::SparseVec)
  p = S.p
  z = _as_residues(z, p)
  (isempty(z.idx) || z.idx[end] <= S.B.n) ||
    throw(ArgumentError("index $(z.idx[end]) exceeds f_$(S.d) = $(S.B.n)"))
  c = zeros(Int, S.m)
  wi, wv = copy(z.idx), copy(z.val)
  si, sv = Int[], Int[]
  while !isempty(wi)
    r = wi[end]
    k = S.B.owner[r]
    if k != 0
      _axpy_into!(si, sv, wi, wv, modp(-wv[end], p), S.B.cols[k].idx, S.B.cols[k].val, p)
      wi, si, wv, sv = si, wi, sv, wv
    else
      k = get(S.owner, r, 0)
      k == 0 && throw(ArgumentError(
        "the degree-$(S.d) cochain does not reduce to zero modulo the coboundaries " *
        "and the stored representatives (left with pivot face #$r): it is not a " *
        "cocycle, or the representatives do not span H^$(S.d)"))
      λ = wv[end]
      _axpy_into!(si, sv, wi, wv, modp(-λ, p), S.cols[k].idx, S.cols[k].val, p)
      wi, si, wv, sv = si, wi, sv, wv
      c .= mod.(c .+ λ .* S.coef[k], p)
    end
    isempty(wi) || wi[end] < r || _pivot_did_not_drop(r, wi[end])
  end
  return c
end

"""
    StoredCohomology

A ring record's basis of H^*(K; F_p), ready for coordinates: the reduction, the
stored representatives as cochains, their labels, and a [`StoredBasis`](@ref)
per degree. Build one with [`stored_cohomology`](@ref) (from a record, after the
gate's checks) or [`own_cohomology`](@ref) (own-basis mode).

* `reps[d+1][i]`   -- the i-th stored degree-d representative (a `SparseVec`
                      over `faces(K, d)`)
* `labels[d+1][i]` -- its label (`basis_labels` in the record)
* `bases[d+1]`     -- the `StoredBasis` of degree d

Everything in it is shared by reference (the reduction's echelon bases above
all): read it, never mutate it, or work on a `deepcopy`.
"""
struct StoredCohomology
  K::SimplicialComplex
  p::Int
  reduction::CoboundaryReduction
  reps::Vector{Vector{SparseVec}}
  labels::Vector{Vector{String}}
  bases::Vector{StoredBasis}
end

"""
    stored_cohomology(R, reps, labels) -> StoredCohomology

Wrap a [`CoboundaryReduction`](@ref) and representatives `reps[d+1][i]` (with
labels) for every degree `0:dim`. This only reduces; it does not check that the
representatives are cocycles or a basis. Use [`is_basis`](@ref) (or the gate).
"""
function stored_cohomology(R::CoboundaryReduction, reps::AbstractVector,
                           labels::AbstractVector)
  K, p, D = R.K, R.p, dimension(R.K)
  length(reps) == D + 1 ||
    throw(ArgumentError("representatives for $(length(reps)) degrees, complex has dimension $D"))
  length(labels) == D + 1 ||
    throw(ArgumentError("labels for $(length(labels)) degrees, complex has dimension $D"))
  reps = [SparseVec[check_sparse(z, p; n = n_faces(K, d)) for z in reps[d + 1]] for d in 0:D]
  labels = [String[string(l) for l in labels[d + 1]] for d in 0:D]
  for d in 0:D
    length(labels[d + 1]) == length(reps[d + 1]) ||
      throw(ArgumentError("degree $d: $(length(labels[d + 1])) labels for " *
                          "$(length(reps[d + 1])) representatives"))
  end
  bases = [StoredBasis(R.B[d + 1], d, reps[d + 1]) for d in 0:D]
  return StoredCohomology(K, p, R, reps, labels, bases)
end

"""
    own_cohomology(K, p) -> StoredCohomology

Own-basis mode: a cocycle basis computed here (the essential columns of the
reduction), wrapped as a `StoredCohomology` so coordinates and products work the
same way as for a record. Labels are `"e<d>_<i>"`.
"""
function own_cohomology(K::SimplicialComplex, p::Integer)
  R = reduce_coboundaries(K, p; own_basis = true)
  labels = [["e$(d)_$(i)" for i in eachindex(R.essential[d + 1])] for d in 0:dimension(K)]
  return stored_cohomology(R, R.essential, labels)
end

"Number of stored classes in degree `d` (0 outside `0:dim`)."
n_classes(S::StoredCohomology, d::Integer) =
  0 <= d <= dimension(S.K) ? length(S.reps[d + 1]) : 0

"`dim H^d(K; F_p)` from our own ranks (0 outside `0:dim`)."
betti(S::StoredCohomology, d::Integer) =
  0 <= d <= dimension(S.K) ? S.reduction.betti[d + 1] : 0

"""
    is_basis(S) -> Bool

Whether, in every degree, the stored representatives are independent modulo the
coboundaries and as many as `dim H^d`. (Whether they are cocycles is a separate
question: see [`is_cocycle`](@ref).)
"""
is_basis(S::StoredCohomology) =
  all(d -> is_independent(S.bases[d + 1]) && S.bases[d + 1].m == betti(S, d),
      0:dimension(S.K))

# The fail-closed preconditions of every operation in stored coordinates (β in
# bockstein.jl, Sq^k in sq.jl, P^k in powers.jl), for its source and target
# degrees: the gate's checks 2 and 3 guarantee both for a record, and these keep
# a StoredCohomology built by hand (`stored_cohomology` checks neither) from
# yielding a "matrix in the stored basis" of something that is not a basis.

# The stored classes of degree d (if 0 <= d <= dim) must be independent modulo
# the coboundaries, and dim H^d of them. Cheap: StoredBasis has recorded both, so
# nothing is built; the operations call it before their zero-group fast paths.
function _require_basis(S::StoredCohomology, d::Int)
  0 <= d <= dimension(S.K) || return nothing
  b = S.bases[d + 1]
  (isempty(b.dependent) && b.m == betti(S, d)) ||
    throw(ArgumentError("the stored classes of degree $d are not a basis of H^$d(K; F_$(S.p)): " *
                        "$(b.m) classes for dim H^$d = $(betti(S, d))" *
                        (isempty(b.dependent) ? "" :
                         "; class(es) $(join(b.dependent, ", ")) depend on the earlier ones")))
  return nothing
end

# The stored representatives of degree d (if 0 <= d <= dim) must be cocycles:
# with _require_basis, they and B^d then span the cocycles, so `coords` of a
# cocycle succeeds and is unique. Without it, `coords` against a non-cocycle
# "basis" could fail, or succeed in a meaningless basis. One coboundary per
# class, so the operations call it for the target degree after their fast paths
# (and check the source classes they use one by one).
function _require_cocycles(S::StoredCohomology, d::Int)
  0 <= d <= dimension(S.K) || return nothing
  for (j, z) in enumerate(S.reps[d + 1])
    is_cocycle(S.K, d, z, S.p) ||
      throw(ArgumentError("stored class $j ($(S.labels[d + 1][j])) of degree $d is not a " *
                          "cocycle mod $(S.p)"))
  end
  return nothing
end

"""
    coords(S::StoredCohomology, d, z) -> Vector{Int}

Coordinates of the degree-d cocycle `z` in the stored basis. Above the dimension
H^d = 0 and the result is empty. Throws as [`coords(::StoredBasis, ::SparseVec)`](@ref).
"""
function coords(S::StoredCohomology, d::Integer, z::SparseVec)
  d > dimension(S.K) && return Int[]
  d < 0 && throw(ArgumentError("negative degree $d"))
  return coords(S.bases[d + 1], z)
end

"""
    cochain(S, d, x) -> SparseVec

The cochain `Σ_i x[i]·z_i` built from the stored degree-d representatives.
"""
function cochain(S::StoredCohomology, d::Integer, x::AbstractVector{<:Integer})
  length(x) == n_classes(S, d) ||
    throw(ArgumentError("$(length(x)) coordinates for $(n_classes(S, d)) classes in degree $d"))
  d > dimension(S.K) && return SparseVec()
  return linear_combination(x, S.reps[d + 1], S.p)
end
