#=
Steenrod squares Sq^k (p = 2), via the cup-i products of Medina-Mardones,
arXiv:2105.08025, Def. 7.

Pinned reading (see the working contract): for the standard N-simplex [0..N]
and U = {u_1 < ... < u_{N-i}} ⊆ {0..N} (j 1-based), U^0 = {u_j : u_j ≡ j mod 2},
U^1 = U \ U^0, and Δ_i[0..N] = Σ_U d_{U^0}[0..N] ⊗ d_{U^1}[0..N], d_V deleting
the vertices at positions V. Then (α ∪_i β)(σ) = Σ_U α(d_{U^0}σ)·β(d_{U^1}σ) and
Sq^k x = x ∪_{n−k} x for |x| = n, evaluated on (n+k)-faces. At i = 0 this is the
Alexander–Whitney diagonal of cup.jl, so Sq^n x = x².

Build on: `StoredCohomology` (basis.jl) for the record's basis and `coords`;
`faces`/`face_index` (complex.jl) to evaluate on faces; `SparseVec` (linalg.jl).

Which terms survive. On an (n+k)-face σ (N = n + k, i = n − k) both factors
must be n-faces, so only the U with |U| = 2k and |U^0| = |U^1| = k contribute.
Such a term is the ordered pair (t, t') = (d_{U^0}σ, d_{U^1}σ) of n-faces of σ;
since U^0 and U^1 are disjoint, t ∪ t' = σ and |t ∩ t'| = n + 1 − k.
Conversely an ordered pair (t, t') of n-faces with |t ∪ t'| = n + k + 1 fixes
σ = t ∪ t' and the disjoint position sets A = positions(σ∖t) and
B = positions(σ∖t') (0-based within σ), and it is a term exactly when, for
U = A ∪ B, A = U^0 and B = U^1. Over F_2 every value of α on its support is 1, so

    (Sq^k α)(σ) = #{(t, t') ∈ supp(α)² : t ∪ t' = σ, (A, B) = (U^0, U^1)} mod 2.

(A restatement that makes the shape visible, not used by the code: the n+1−k
shared vertices t ∩ t' cut the other 2k vertices of σ into runs 0, 1, ...,
n+1−k, run r lying between the r-th and (r+1)-th shared vertex; then t takes
the even runs and t' the odd ones. For k = n there is one shared vertex, t is
the front face and t' the back face: the Alexander–Whitney term.)

Evaluation is pairwise over the support, as the plan designs it. The oracle in
oracle/ goes simplex by simplex instead, so the two routes share no code path.
A pair that can contribute meets in exactly n + 1 − k vertices, an
(n−k)-subface of both, so the support is bucketed by its (n−k)-subfaces (found
by walking `K.facet_idx`, no hashing) and only pairs within a bucket are tried.
A pair with |t ∩ t'| = n + 1 − k lies in exactly one bucket, the one of t ∩ t';
a pair sharing more lies in several and is rejected by the count in each, and a
pair sharing less lies in none and could not contribute. For k ≥ 1, t ≠ t' and
at most one of (t, t'), (t', t) is a term (U is the same for both orders, and
an element of A must lie in U^0 for (t, t') but in U^1 for (t', t), so both
would need A = B = ∅), so each unordered pair in a bucket is
walked once, both orders tested in the same walk, and σ is looked up in the
(n+k)-face index only when one order is a term. The work is
Σ_buckets b² plus |supp|·C(n+1, k) subface lookups, against
|supp|² for all pairs. `_sq_cochain_allpairs` keeps the straightforward
O(|supp|²) evaluation of the same formula, read literally, for the tests.

Degenerate cases: k = 0 gives U = ∅ and t = t', so Sq^0 = id; k > n means
i = n − k < 0, where Δ_i = 0 (instability: Sq^k x = 0 for k > |x|); and an
(n+k)-cochain with n + k > dim is zero.

Classes. `sq(S, k, (n, i))` and `sq_matrix(S, k, n)` take Sq^k of the stored
representatives and their coordinates in the stored basis of H^{n+k} (`coords`,
basis.jl, never mutating `S`). They build no cochain when the source or target
group is 0. They fail closed, as bockstein.jl does: the stored classes of
degrees n and n + k must be bases (independent modulo the coboundaries, dim H^d
of them; checked before the fast path, `_require_basis`, basis.jl), and those of
degree n + k cocycles (checked after it, `_require_cocycles`), else an
ArgumentError; a stored representative that is not a cocycle is bad input
(ArgumentError); Sq^k of a cocycle that is not a cocycle is a broken invariant
(ErrorException, since δ(x ∪_i x) = 2·(x ∪_{i−1} x) = 0 over F_2 for a cocycle
x); and `coords` throws an ArgumentError if the image does not reduce.
=#

"""
    sq_cochain(K, n, k, α) -> SparseVec

The cochain-level square `Sq^k α = α ∪_{n−k} α` of the F_2 n-cochain `α` (a
`SparseVec` over the n-faces of `K`, canonicalised mod 2 on the way in, so any
integer values and any index order are accepted), an (n+k)-cochain over F_2,
evaluated pairwise over the support of `α` (see the header of sq.jl).

`k == 0` returns `α` (canonicalised, a new vector); `k > n` and `n + k > dim K`
give the zero cochain. Throws an `ArgumentError` if `n < 0` or `k < 0`, or if an
index of `α` is not an n-face of `K`.
"""
function sq_cochain(K::SimplicialComplex, n::Integer, k::Integer, α::SparseVec)
  n, k = Int(n), Int(k)
  n >= 0 || throw(ArgumentError("Sq^k on degree n needs n >= 0, got n = $n"))
  k >= 0 || throw(ArgumentError("Sq^k needs k >= 0, got k = $k"))
  a = sparse_mod(α.idx, α.val, 2)
  iszero(a) || a.idx[end] <= n_faces(K, n) ||
    throw(ArgumentError("cochain index $(a.idx[end]) is not a $n-face of K " *
                        "(f_$n = $(n_faces(K, n)))"))
  k == 0 && return a
  # k > n: Δ_{n−k} = 0. Written so that a huge k cannot overflow n + k.
  (k > n || k > dimension(K) - n || iszero(a)) && return SparseVec()
  return _sq_cochain_buckets(K, n, k, a.idx)
end

"""
    sq(S::StoredCohomology, k, (n, i)) -> Vector{Int}

`Sq^k` of the i-th stored degree-n class, in stored-basis coordinates of degree
`n + k` (residues 0/1; empty when `n + k > dim`, or when H^{n+k} = 0). `S` must be
over F_2. Throws an `ArgumentError` if `S.p != 2`, `k < 0`, `n < 0`, there is
no class `i` in degree `n`, or the stored classes of degree `n` or `n + k` are
not a basis (or, when H^{n+k} ≠ 0, those of degree `n + k` not cocycles), and
fails closed as described in the header of sq.jl.
"""
function sq(S::StoredCohomology, k::Integer, x::Tuple{Integer,Integer})
  n, i = Int(x[1]), Int(x[2])
  k = Int(k)
  _sq_check_args(S, k, n)
  1 <= i <= n_classes(S, n) ||
    throw(ArgumentError("no class $i in degree $n (there are $(n_classes(S, n)))"))
  _sq_require_bases(S, k, n)
  _sq_target_classes(S, k, n) == 0 && return Int[]
  _require_cocycles(S, n + k)
  return _sq_class(S, k, n, i)
end

"""
    sq_matrix(S::StoredCohomology, k, n) -> Matrix{Int}

The matrix of `Sq^k : H^n → H^{n+k}` in the stored bases: size
`(n_classes(S, n + k), n_classes(S, n))`, column j the coordinates of `Sq^k x_j`,
entries residues 0/1. It has 0 rows when `n + k > dim`; no cochain is built when
either group is 0. Throws as [`sq`](@ref).
"""
function sq_matrix(S::StoredCohomology, k::Integer, n::Integer)
  k, n = Int(k), Int(n)
  _sq_check_args(S, k, n)
  _sq_require_bases(S, k, n)
  rows, cols = _sq_target_classes(S, k, n), n_classes(S, n)
  M = zeros(Int, rows, cols)
  (rows == 0 || cols == 0) && return M
  _require_cocycles(S, n + k)
  for j in 1:cols
    c = _sq_class(S, k, n, j)
    length(c) == rows ||
      error("internal error: Sq^$k of degree-$n class $j has $(length(c)) coordinates, " *
            "expected $rows")
    M[:, j] = c
  end
  return M
end

### -------------------------------------------------------------------------
### Classes
### -------------------------------------------------------------------------

function _sq_check_args(S::StoredCohomology, k::Int, n::Int)
  S.p == 2 || throw(ArgumentError("Steenrod squares need coefficients F_2; S is over F_$(S.p)"))
  k >= 0 || throw(ArgumentError("Sq^k needs k >= 0, got k = $k"))
  n >= 0 || throw(ArgumentError("Sq^k on degree n needs n >= 0, got n = $n"))
  return nothing
end

# n_classes(S, n + k), or 0 when n + k > dim (without forming n + k, which could
# overflow for an absurd k).
_sq_target_classes(S::StoredCohomology, k::Int, n::Int) =
  k > dimension(S.K) - n ? 0 : n_classes(S, n + k)

# The stored classes of the source degree n and of the target degree n + k (when
# it is at most dim; n + k is not formed otherwise) must be bases, checked before
# the fast path as bockstein.jl checks its degrees (`_require_basis`, basis.jl):
# a matrix "in the stored basis" of a degree whose stored classes are dependent,
# or too few or too many, names no basis.
function _sq_require_bases(S::StoredCohomology, k::Int, n::Int)
  _require_basis(S, n)
  k <= dimension(S.K) - n && _require_basis(S, n + k)
  return nothing
end

# Sq^k of the i-th stored degree-n representative, in stored coordinates of
# degree n + k. The caller has checked the arguments and that H^{n+k} ≠ 0.
function _sq_class(S::StoredCohomology, k::Int, n::Int, i::Int)
  K = S.K
  z = S.reps[n + 1][i]
  is_cocycle(K, n, z, 2) ||
    throw(ArgumentError("the stored degree-$n representative $i is not a cocycle over F_2, " *
                        "so Sq^$k of it names no class (use the cohomology of a passed gate)"))
  w = sq_cochain(K, n, k, z)
  is_cocycle(K, n + k, w, 2) ||
    error("internal error: Sq^$k of the degree-$n cocycle $i is not a cocycle " *
          "(δ(x ∪_i x) = 0 over F_2 for a cocycle x); the cup-i evaluation is wrong")
  return coords(S, n + k, w)
end

### -------------------------------------------------------------------------
### Cochains: the pairwise evaluation
### -------------------------------------------------------------------------

# Whether the ordered pairs (t, u) and (u, t) of n-faces are terms of Sq^k with
# k = n + 1 − nshared: returns 1 if (t, u) is, 2 if (u, t) is, 0 if neither, or
# if t and u do not share exactly `nshared` vertices. t and u are sorted vertex
# vectors of the same length. One merge walk over σ = t ∪ u: `pos` is the 0-based
# position in σ of the current vertex and `r` its 1-based rank j in U = A ∪ B, so
# it is in U^0 iff pos ≡ r (mod 2). For the order (t, u), A = positions(σ∖t) (the
# vertices only in u) must be U^0 and B = positions(σ∖u) (only in t) must be U^1;
# for (u, t) the two swap.
function _sq_pair_order(t::Vector{Int}, u::Vector{Int}, nshared::Int)
  m = length(t)
  length(u) == m || error("internal error: faces of different lengths $t, $u")
  i, j, pos, r, shared = 1, 1, 0, 0, 0
  ok_tu, ok_ut = true, true
  @inbounds while i <= m || j <= m
    if i <= m && j <= m && t[i] == u[j]
      shared += 1
      i += 1
      j += 1
    elseif j > m || (i <= m && t[i] < u[j])
      r += 1                          # only in t: in σ∖u
      in_U0 = iseven(pos - r)
      ok_tu &= !in_U0                 # (t, u): σ∖u = B must be U^1
      ok_ut &= in_U0                  # (u, t): σ∖u is σ∖(first factor), must be U^0
      i += 1
    else
      r += 1                          # only in u: in σ∖t
      in_U0 = iseven(pos - r)
      ok_tu &= in_U0                  # (t, u): σ∖t = A must be U^0
      ok_ut &= !in_U0
      j += 1
    end
    pos += 1
  end
  shared == nshared || return 0
  ok_tu && return 1
  ok_ut && return 2
  return 0
end

# The k-subsets of the positions 0:m-1, each listed in descending order (the
# order in which `facet_idx` deletes them: removing a position leaves every
# smaller position where it was).
function _s_k_subsets_desc(m::Int, k::Int)
  0 <= k <= m <= MAX_FACET_VERTICES ||
    error("internal error: $k-subsets of $m positions")
  out = Vector{Int}[]
  for mask in 0:((1 << m) - 1)
    count_ones(mask) == k || continue
    push!(out, [p for p in (m - 1):-1:0 if (mask >> p) & 1 == 1])
  end
  return out
end

# σ = t ∪ u, both sorted, written into σ (whose length must be |t ∪ u|).
function _s_sorted_union!(σ::Vector{Int}, t::Vector{Int}, u::Vector{Int})
  i, j, w, mt, mu = 1, 1, 0, length(t), length(u)
  @inbounds while i <= mt || j <= mu
    w += 1
    w <= length(σ) || error("internal error: |t ∪ u| exceeds $(length(σ))")
    if j > mu || (i <= mt && t[i] < u[j])
      σ[w] = t[i]
      i += 1
    elseif i > mt || u[j] < t[i]
      σ[w] = u[j]
      j += 1
    else
      σ[w] = t[i]
      i += 1
      j += 1
    end
  end
  w == length(σ) || error("internal error: |t ∪ u| = $w, expected $(length(σ))")
  return σ
end

# Sq^k of the F_2 n-cochain with support `supp` (n-face indices, strictly
# increasing), for 1 <= k <= n and n + k <= dim: the bucketed pairwise evaluation
# described in the header.
function _sq_cochain_buckets(K::SimplicialComplex, n::Int, k::Int, supp::Vector{Int})
  (1 <= k <= n && n + k <= dimension(K)) ||
    error("internal error: _sq_cochain_buckets called with n = $n, k = $k, dim = $(dimension(K))")
  F = K.faces[n + 1]
  dels = _s_k_subsets_desc(n + 1, k)
  m, nd = length(supp), length(dels)
  # (bucket, owner): the (n−k)-subface's index and the position in supp of the
  # face it was cut from, one entry per (face, k positions deleted).
  bucket = Vector{Int}(undef, m * nd)
  owner = Vector{Int}(undef, m * nd)
  e = 0
  for a in 1:m
    for P in dels
      g, d = supp[a], n
      for q in P
        g = K.facet_idx[d + 1][q + 1, g]
        d -= 1
      end
      e += 1
      bucket[e], owner[e] = g, a
    end
  end
  perm = sortperm(bucket)
  In = K.index[n + k + 1]
  σ = Vector{Int}(undef, n + k + 1)
  nshared = n + 1 - k
  hit = Int[]
  lo, total = 1, length(perm)
  while lo <= total
    key, hi = bucket[perm[lo]], lo
    while hi < total && bucket[perm[hi + 1]] == key
      hi += 1
    end
    for x in lo:(hi - 1)
      t = F[supp[owner[perm[x]]]]
      for y in (x + 1):hi
        u = F[supp[owner[perm[y]]]]
        _sq_pair_order(t, u, nshared) == 0 && continue
        s = get(In, _s_sorted_union!(σ, t, u), 0)
        s == 0 || push!(hit, s)
      end
    end
    lo = hi + 1
  end
  return sparse_mod(hit, ones(Int, length(hit)), 2)
end

# The straightforward evaluation of the same formula, kept for the tests: every
# ordered pair (t, t') of the support, σ = t ∪ t', and U, U^0, U^1 computed
# literally from the definition. O(|supp|²); no bucketing, no shortcut.
# Same contract as `sq_cochain` for 0 <= k, 0 <= n; `α` must be canonical mod 2.
function _sq_cochain_allpairs(K::SimplicialComplex, n::Int, k::Int, α::SparseVec)
  (n >= 0 && k >= 0) || throw(ArgumentError("n = $n, k = $k"))
  check_sparse(α, 2; n = n_faces(K, n))
  (k > n || n + k > dimension(K)) && return SparseVec()
  F, In = K.faces[n + 1], K.index[n + k + 1]
  hit = Int[]
  for a in α.idx, b in α.idx
    t, u = F[a], F[b]
    σ = sort!(union(t, u))
    length(σ) == n + k + 1 || continue
    s = get(In, σ, 0)
    s == 0 && continue
    A = [pos for pos in 0:(n + k) if !(σ[pos + 1] in t)]    # positions(σ∖t)
    B = [pos for pos in 0:(n + k) if !(σ[pos + 1] in u)]    # positions(σ∖t')
    U = sort!(vcat(A, B))
    U0 = [U[j] for j in eachindex(U) if mod(U[j], 2) == mod(j, 2)]
    U1 = setdiff(U, U0)
    (A == U0 && B == U1) && push!(hit, s)
  end
  return sparse_mod(hit, ones(Int, length(hit)), 2)
end
