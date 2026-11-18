#=
Sparse linear algebra over Z/p, and over Z for the integral coboundary.

Every cochain the kernel handles is a `SparseVec`: strictly increasing face
indices with non-zero values. Over F_p (`p` prime) the values are residues in
`1:p-1`; over Z, written `p == 0` throughout, they are any non-zero `Int`. The
modulus is passed to every operation rather than stored, so one type serves both
the mod-p work and the Bockstein's integral lift.

The **pivot** of a vector is its largest index. An `Echelon` holds vectors with
distinct pivots, each scaled so its pivot entry is 1, and reduces a vector
against them by clearing its pivot until the pivot is one nobody owns or the
vector is zero. That decides membership in the span exactly: a non-zero
combination of vectors with distinct pivots has as its pivot the largest pivot
involved, so it can never be reduced to a vector whose pivot is unowned.

F_2 gets no special path. The plan allows a `BitVector` there, but the largest
catalogue input has 33,296 faces and the generic merge is fast enough (see the
Stage 2 report), and one code path for every p is one thing less to get wrong.
=#

"""
    modp(x, p) -> Int

`x` reduced into `0:p-1`, or `x` unchanged when `p == 0` (integer arithmetic).
"""
@inline modp(x::Integer, p::Integer) = p == 0 ? Int(x) : Int(mod(x, p))

"""
    inv_mod(a, p) -> Int

The inverse of `a` modulo the prime `p`, in `1:p-1`. Throws a `DomainError` when
`a ≡ 0 (mod p)`.
"""
function inv_mod(a::Integer, p::Integer)
  p >= 2 || throw(DomainError(p, "inv_mod needs a prime modulus"))
  r = mod(a, p)
  r == 0 && throw(DomainError(a, "$a is not invertible mod $p"))
  return Int(invmod(r, p))
end

"""
    SparseVec(idx, val)

A sparse vector: `idx` strictly increasing, `val` non-zero (residues in `1:p-1`
over F_p, any non-zero integer over Z). This two-argument constructor trusts its
input; use [`sparse_mod`](@ref) to build one from arbitrary index/value pairs and
[`check_sparse`](@ref) to validate one.

The reduction entry points ([`reduce_vec`](@ref), [`in_span`](@ref),
[`add_reduced!`](@ref), `StoredBasis`, `coords`) accept a vector that breaks
the invariants (unsorted, repeated indices, values outside `1:p-1`) and use the
vector its (index, value) pairs denote, canonicalised as `sparse_mod` would.
Everything else (`pivot`, `v[i]`, `iszero`, `==`, `axpy`) assumes them.
"""
struct SparseVec
  idx::Vector{Int}
  val::Vector{Int}
  function SparseVec(idx::Vector{Int}, val::Vector{Int})
    length(idx) == length(val) ||
      throw(ArgumentError("SparseVec: $(length(idx)) indices but $(length(val)) values"))
    return new(idx, val)
  end
end

"The zero vector."
SparseVec() = SparseVec(Int[], Int[])

Base.iszero(v::SparseVec) = isempty(v.idx)
Base.:(==)(a::SparseVec, b::SparseVec) = a.idx == b.idx && a.val == b.val
Base.hash(v::SparseVec, h::UInt) = hash(v.val, hash(v.idx, hash(:SparseVec, h)))
Base.copy(v::SparseVec) = SparseVec(copy(v.idx), copy(v.val))
Base.show(io::IO, v::SparseVec) =
  print(io, "SparseVec(", join(("$i=>$x" for (i, x) in zip(v.idx, v.val)), ", "), ")")

"Number of stored (non-zero) entries."
nnz(v::SparseVec) = length(v.idx)

"The pivot of `v`: its largest index, or 0 for the zero vector."
pivot(v::SparseVec) = isempty(v.idx) ? 0 : v.idx[end]

"`v[i]`: the entry at index `i` (0 if not stored), by binary search."
function Base.getindex(v::SparseVec, i::Integer)
  k = searchsortedfirst(v.idx, i)
  return k <= length(v.idx) && v.idx[k] == i ? v.val[k] : 0
end

"""
    sparse_mod(idx, val, p) -> SparseVec

The vector with the given (index, value) pairs, in any order: values at equal
indices are summed, reduced mod `p` (not at all for `p == 0`), and zeros dropped.
Indices must be positive.
"""
function sparse_mod(idx::AbstractVector{<:Integer}, val::AbstractVector{<:Integer}, p::Integer)
  length(idx) == length(val) ||
    throw(ArgumentError("sparse_mod: $(length(idx)) indices but $(length(val)) values"))
  perm = sortperm(idx)
  oi, ov = Int[], Int[]
  for k in perm
    i = Int(idx[k])
    i >= 1 || throw(ArgumentError("sparse_mod: index $i is not positive"))
    if !isempty(oi) && oi[end] == i
      ov[end] = modp(ov[end] + val[k], p)
    else
      push!(oi, i)
      push!(ov, modp(val[k], p))
    end
  end
  keep = ov .!= 0
  return SparseVec(oi[keep], ov[keep])
end

"""
    sparse_from_dense(x, p) -> SparseVec

The sparse form of a dense vector, reduced mod `p` (not for `p == 0`).
"""
function sparse_from_dense(x::AbstractVector{<:Integer}, p::Integer)
  oi, ov = Int[], Int[]
  for (i, a) in enumerate(x)
    r = modp(a, p)
    r == 0 && continue
    push!(oi, i)
    push!(ov, r)
  end
  return SparseVec(oi, ov)
end

"The dense form of `v` with length `n`."
function dense(v::SparseVec, n::Integer)
  (isempty(v.idx) || v.idx[end] <= n) ||
    throw(ArgumentError("index $(v.idx[end]) exceeds length $n"))
  x = zeros(Int, n)
  x[v.idx] = v.val
  return x
end

"""
    check_sparse(v, p; n = nothing) -> SparseVec

Return `v` if it satisfies the `SparseVec` invariants for modulus `p` (and has
indices in `1:n` when `n` is given); throw an `ArgumentError` otherwise.
"""
function check_sparse(v::SparseVec, p::Integer; n::Union{Nothing,Integer} = nothing)
  for k in eachindex(v.idx)
    v.idx[k] >= 1 || throw(ArgumentError("index $(v.idx[k]) is not positive"))
    k > 1 && v.idx[k] <= v.idx[k - 1] &&
      throw(ArgumentError("indices are not strictly increasing at position $k"))
    x = v.val[k]
    x == 0 && throw(ArgumentError("explicit zero at index $(v.idx[k])"))
    p == 0 || 1 <= x < p || throw(ArgumentError("value $x at index $(v.idx[k]) is not a residue mod $p"))
  end
  isnothing(n) || isempty(v.idx) || v.idx[end] <= n ||
    throw(ArgumentError("index $(v.idx[end]) exceeds $n"))
  return v
end

### -------------------------------------------------------------------------
### Arithmetic
### -------------------------------------------------------------------------

# y + λ·x into the buffers (oi, ov), which are resized to fit. The inputs must
# satisfy the SparseVec invariants for p; λ should already be reduced. A sum that
# vanishes mod p is dropped, so the output satisfies them too.
function _axpy_into!(oi::Vector{Int}, ov::Vector{Int},
                     yi::Vector{Int}, yv::Vector{Int}, λ::Int,
                     xi::Vector{Int}, xv::Vector{Int}, p::Int)
  ny, nx = length(yi), length(xi)
  resize!(oi, ny + nx)
  resize!(ov, ny + nx)
  i, j, k = 1, 1, 0
  @inbounds while i <= ny && j <= nx
    a, b = yi[i], xi[j]
    if a < b
      k += 1; oi[k] = a; ov[k] = yv[i]; i += 1
    elseif b < a
      s = modp(λ * xv[j], p)
      if s != 0
        k += 1; oi[k] = b; ov[k] = s
      end
      j += 1
    else
      s = modp(yv[i] + λ * xv[j], p)
      if s != 0
        k += 1; oi[k] = a; ov[k] = s
      end
      i += 1; j += 1
    end
  end
  @inbounds while i <= ny
    k += 1; oi[k] = yi[i]; ov[k] = yv[i]; i += 1
  end
  @inbounds while j <= nx
    s = modp(λ * xv[j], p)
    if s != 0
      k += 1; oi[k] = xi[j]; ov[k] = s
    end
    j += 1
  end
  resize!(oi, k)
  resize!(ov, k)
  return nothing
end

"""
    axpy(λ, x, y, p) -> SparseVec

`y + λ·x` over F_p, or over Z when `p == 0`.
"""
function axpy(λ::Integer, x::SparseVec, y::SparseVec, p::Integer)
  l = modp(λ, p)
  l == 0 && return copy(y)
  oi, ov = Int[], Int[]
  _axpy_into!(oi, ov, y.idx, y.val, l, x.idx, x.val, Int(p))
  return SparseVec(oi, ov)
end

"`x + y` over F_p, or over Z when `p == 0`."
add(x::SparseVec, y::SparseVec, p::Integer) = axpy(1, x, y, p)

"`x − y` over F_p, or over Z when `p == 0`."
sub(x::SparseVec, y::SparseVec, p::Integer) = axpy(-1, y, x, p)

"""
    scale(λ, x, p) -> SparseVec

`λ·x` over F_p, or over Z when `p == 0`.
"""
function scale(λ::Integer, x::SparseVec, p::Integer)
  l = modp(λ, p)
  l == 0 && return SparseVec()
  return sparse_mod(x.idx, l .* x.val, p)
end

"""
    linear_combination(coeffs, vectors, p) -> SparseVec

`Σ_i coeffs[i]·vectors[i]` over F_p, or over Z when `p == 0`.
"""
function linear_combination(coeffs::AbstractVector{<:Integer},
                            vectors::AbstractVector{SparseVec}, p::Integer)
  length(coeffs) == length(vectors) ||
    throw(ArgumentError("$(length(coeffs)) coefficients for $(length(vectors)) vectors"))
  acc = SparseVec()
  for (c, v) in zip(coeffs, vectors)
    modp(c, p) == 0 && continue
    acc = axpy(c, v, acc, p)
  end
  return acc
end

"""
    reduce_mod(v, p) -> SparseVec

An integer vector (`p == 0` representation) reduced to F_p.
"""
reduce_mod(v::SparseVec, p::Integer) = sparse_mod(v.idx, v.val, p)

# `z` itself when it already satisfies the SparseVec invariants for the prime p
# (indices positive and strictly increasing, values residues in 1:p-1); else the
# vector its (index, value) pairs denote, canonicalised by `sparse_mod`: equal
# indices summed, values reduced mod p, zeros dropped, indices sorted. An integer
# cochain handed to an F_p routine is reduced this way, and so is an unsorted one
# (e.g. (face, value) pairs accumulated in arbitrary order). This is the single
# entry point of every reduction (`reduce_vec`, `in_span`, `add_reduced!`,
# `StoredBasis`, `coords`): their loops take the pivot to be the last index, so
# on an unsorted vector they would clear the wrong entry and never finish.
function _as_residues(z::SparseVec, p::Int)
  _is_canonical(z, p) && return z
  return sparse_mod(z.idx, z.val, p)
end

# Whether `z` satisfies the SparseVec invariants for the prime `p`. O(nnz).
function _is_canonical(z::SparseVec, p::Int)
  idx, val = z.idx, z.val
  @inbounds for k in eachindex(idx, val)
    1 <= val[k] < p || return false
    (k == 1 ? idx[k] >= 1 : idx[k] > idx[k - 1]) || return false
  end
  return true
end

# Every reduction loop clears the pivot (the largest index) of a vector against
# an echelon vector with the same pivot and pivot entry 1, so the pivot strictly
# drops at each step, and that is what makes the loops terminate. They check it
# rather than assume it: a vector that is not canonical (which `_as_residues`
# rules out on the way in) would otherwise make them loop forever.
@noinline _pivot_did_not_drop(before::Int, after::Int) =
  error("internal error: an echelon reduction step left the pivot at $after (it was $before); " *
        "a vector in the reduction is not a canonical SparseVec (indices strictly increasing)")

### -------------------------------------------------------------------------
### Echelon bases
### -------------------------------------------------------------------------

"""
    Echelon(n, p)

A set of vectors in F_p^n with distinct pivots, each scaled to have pivot entry
1: an echelon basis of the subspace they span. `owner[r]` is the position in
`cols` of the vector with pivot `r`, or 0. Grow it with [`add_reduced!`](@ref);
test membership with [`reduce_vec`](@ref). `p` must be prime.
"""
mutable struct Echelon
  p::Int
  n::Int
  cols::Vector{SparseVec}
  owner::Vector{Int}
end

function Echelon(n::Integer, p::Integer)
  p >= 2 || throw(ArgumentError("an Echelon basis needs a prime p, got $p"))
  return Echelon(Int(p), Int(n), SparseVec[], zeros(Int, n))
end

"The dimension of the span: the number of vectors held."
rank(E::Echelon) = length(E.cols)

"The pivots held, ascending."
pivots(E::Echelon) = sort!([pivot(c) for c in E.cols])

# Reduce the vector in (wi, wv) against E in place, using (si, sv) as scratch.
# Returns the four buffers, swapped as needed: the result is in the first pair.
# (wi, wv) must be canonical; the pivot is checked to drop at every step.
function _reduce_buffers!(wi::Vector{Int}, wv::Vector{Int},
                          si::Vector{Int}, sv::Vector{Int}, E::Echelon)
  p = E.p
  while !isempty(wi)
    r = wi[end]
    k = E.owner[r]
    k == 0 && break
    c = E.cols[k]
    _axpy_into!(si, sv, wi, wv, modp(-wv[end], p), c.idx, c.val, p)
    wi, si = si, wi
    wv, sv = sv, wv
    isempty(wi) || wi[end] < r || _pivot_did_not_drop(r, wi[end])
  end
  return wi, wv, si, sv
end

"""
    reduce_vec(E, v) -> SparseVec

`v` minus a combination of `E`'s vectors, chosen so the result is zero or has a
pivot no vector of `E` owns. The result is zero exactly when `v` is in the span.
An integer, unsorted or otherwise non-canonical vector is canonicalised mod p
first (see [`SparseVec`](@ref)).
"""
function reduce_vec(E::Echelon, v::SparseVec)
  v = _as_residues(v, E.p)
  (isempty(v.idx) || v.idx[end] <= E.n) ||
    throw(ArgumentError("index $(v.idx[end]) exceeds the ambient dimension $(E.n)"))
  wi, wv, _, _ = _reduce_buffers!(copy(v.idx), copy(v.val), Int[], Int[], E)
  return SparseVec(wi, wv)
end

"Whether `v` lies in the span of `E`."
in_span(E::Echelon, v::SparseVec) = iszero(reduce_vec(E, v))

"""
    add_reduced!(E, v) -> Int

Add the vector `v`, which must be non-zero with a pivot no vector of `E` owns
(as [`reduce_vec`](@ref) returns it), scaled to pivot entry 1. Returns its
position in `E.cols`. A non-canonical `v` is canonicalised mod p first.

Never call this on an `Echelon` you did not create: a `CoboundaryReduction`'s
`B[d+1]` is shared by every `StoredBasis` and `StoredCohomology` built from it
(see the FpKernel module docstring); extend a `deepcopy` instead.
"""
function add_reduced!(E::Echelon, v::SparseVec)
  v = _as_residues(v, E.p)
  r = pivot(v)
  r == 0 && throw(ArgumentError("cannot add the zero vector to an echelon basis"))
  r <= E.n || throw(ArgumentError("index $r exceeds the ambient dimension $(E.n)"))
  E.owner[r] == 0 || throw(ArgumentError("pivot $r is already owned"))
  c = v.val[end] == 1 ? v : scale(inv_mod(v.val[end], E.p), v, E.p)
  push!(E.cols, c)
  E.owner[r] = length(E.cols)
  return length(E.cols)
end
