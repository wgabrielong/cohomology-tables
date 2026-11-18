#=
Wu and Stiefel–Whitney classes (p = 2, closed manifolds only), and the
combinatorial decision of which complexes they apply to.

v_k is defined by ⟨v_k ∪ y, [M]⟩ = ⟨Sq^k y, [M]⟩ for all y ∈ H^{n−k}, and
w = Sq(v). Requires a non-degenerate pairing H^k × H^{n−k} → H^n = F_2; whether
a complex is a closed manifold is decided combinatorially (see the contract).

Build on: `cup` on a `StoredCohomology` (cup.jl) for the pairing; sq.jl.

**Which complexes.** `closed_manifold(K)` decides, from the facets alone and
never from a type label, whether K is a connected closed F_2-homology manifold
of dimension n = dim K. The conditions are checked in this order, and the first
that fails is reported with a witness (`ManifoldDecision.failed`):

  1. pure: every facet has dimension n;
  2. connected: the 1-skeleton is connected (in dimension 0: one vertex);
  3. every (n−1)-face lies in exactly two facets;
  4. for every face τ of dimension ≤ n−2, the link lk(τ) has the reduced
     F_2-homology of S^{n−1−dim τ}: `betti_numbers` over F_2 of the link built
     as a complex (`complex_from_facets(link_facets(K, τ))`, complex.jl).

Faces are visited by dimension, then in lexicographic order, so the witness does
not depend on the face numbering. In dimension 0, conditions 3 and 4 concern no
non-empty face, so the test is "exactly one vertex": the point is a connected
closed 0-manifold (H^0 = F_2 pairs with itself, v = w = 1), two points are not
connected. Conditions 1–4 make K an F_2-homology manifold, not necessarily a
topological one (the suspension of a lens space L(3,1) passes; at p = 3 its two
suspension points fail); F_2 is all that Wu's formula and Poincaré duality over
F_2 need. The decision's cost is dominated by building and reducing the links
(best of 3, net of compilation, Julia 1.12, one thread): 0.31 s for
S^2 × Poincaré sphere (33,296 faces, 18,896 links), 0.97 s for HP^2 (the slowest
input: its 15 vertex links are 7-spheres of about 300 facets), 1.7 s for all 198
catalogue complexes together. That cost is exponential in the dimension: the
links enumerate `Σ_{j=1}^{n−1} f_n·C(n+1, j)·(2^(n+1−j) − 1)` facet subsets
(`_w_link_work`, about f_n·3^(n+1); 9,138,990 for HP^2), against
`Σ_F (2^|F| − 1)` to build K, so the boundary of the 15-simplex took 30 s and of
the 16-simplex 104 s although each builds in a fraction of a second. Condition
(4) is therefore bounded: it charges each link's facet subsets before building
it, and once the running total would pass `_W_MAX_LINK_WORK` (2^25: a few
seconds, 4 to 7 s measured, since the count measures the links built, not the
work of their homology) the decision throws an ArgumentError (fail closed). A
complex that fails at a face before that is decided not closed, whatever its
size.

**Wu classes.** `wu_classes(S, sqm)` takes a `StoredCohomology` over F_2 and a
callable `sqm(k, m)` returning the matrix of Sq^k : H^m → H^{m+k} in S's stored
bases (the Stage-3 integration passes `(k, m) -> sq_matrix(S, k, m)`; the tests
pass an independent per-simplex cup-i evaluation). It checks the contract's
condition, all of it fail-closed: the algebraic half first (cheap), H^n = F_2,
the stored H^0 basis element is the unit (the constant cochain 1), and every cup
pairing P_k : H^k × H^{n−k} → H^n is non-degenerate (and P_{n−k} = P_k^T,
graded commutativity over F_2); then the combinatorial half, `closed_manifold(K)`
(the keyword `decision` passes a decision already made, as the record builder
does, so that it is not paid for twice; it is accepted only for the complex it
names, by its `facets_sha256`). Then, with ⟨z, [M]⟩ the one coordinate of z ∈ H^n, it
solves P_k^T c = b_k, where b_k[j] = ⟨Sq^k y_j, [M]⟩ over the stored basis y_j of
H^{n−k}, so v_k = Σ c_i x_i in the stored basis x_i of H^k; each solution is
re-checked by cup products of the solved class itself. Sq^0 = id and Sq^k = 0 on
H^m for k > m (instability) are used without calling `sqm`, which is therefore
called only for 1 ≤ k ≤ n−k, i.e. k ≤ n/2, and only when H^k and H^{n−k} are
non-zero. Hence v_k = 0 for k > n/2 by construction (the pairing being
non-degenerate).

**Stiefel–Whitney classes.** `stiefel_whitney(S, sqm, v)` is Wu's formula
w = Sq(v): w_m = Σ_{i+j=m} Sq^j v_i, summed over j ≤ i (instability), Sq^0 = id.
It makes the same checks as `wu_classes` except the pairings (the algebraic
preconditions, then the decision), so it too refuses a non-manifold on its own.

Every failure throws: an `ArgumentError` for bad input (p ≠ 2, a cohomology that
is not that of a connected closed F_2-homology manifold, an `sqm` matrix of the
wrong size or with entries outside 0:1), an `ErrorException` for a broken
invariant (a theorem failing on the computed classes). Nothing here mutates S,
its reduction or K (see "Sharing and mutation" in the module docstring).
=#

"""
    MANIFOLD_CRITERION

The fixed text describing the test [`closed_manifold`](@ref) applies; it is the
`criterion` of every [`ManifoldDecision`](@ref).
"""
const MANIFOLD_CRITERION =
  "connected closed F_2-homology manifold, decided combinatorially from the facets " *
  "(the topological type label is not consulted). With n = dim K, the conditions are " *
  "checked in this order and the first that fails is reported with a witness: " *
  "(1) pure: every facet has dimension n; " *
  "(2) connected: the 1-skeleton is connected (in dimension 0: exactly one vertex); " *
  "(3) every (n-1)-face lies in exactly two facets; " *
  "(4) for every face of dimension d <= n-2, its link has the reduced F_2-homology of " *
  "the sphere S^(n-1-d) (Betti numbers over F_2 of the link built as a simplicial " *
  "complex). Faces are visited by dimension, then in lexicographic order. In dimension 0 " *
  "conditions (3) and (4) concern no non-empty face, so the one-point space is the only " *
  "connected closed 0-manifold."

"""
    ManifoldDecision

The outcome of [`closed_manifold`](@ref):

* `closed`        -- whether K is a connected closed F_2-homology manifold
* `dimension`     -- dim K (the largest facet dimension, whether or not K is pure)
* `failed`        -- `""` when `closed`; otherwise the first condition that failed,
                     with a witness, e.g. `"the link of face [0] has reduced
                     F_2-Betti numbers [1, 2], not those of S^1"` (a pinched torus)
* `criterion`     -- [`MANIFOLD_CRITERION`](@ref), the fixed text of the test
* `facets_sha256` -- which complex was decided: the SHA-256 of
                     [`canonical_text`](@ref)`(K)` (a record's
                     `complex.facets_sha256`). [`wu_classes`](@ref) and
                     [`stiefel_whitney`](@ref) accept a decision passed in only
                     for the complex it names. It is not part of a Steenrod
                     record's `manifold` field.
"""
struct ManifoldDecision
  closed::Bool
  dimension::Int
  failed::String
  criterion::String
  facets_sha256::String
end

Base.show(io::IO, d::ManifoldDecision) =
  print(io, "ManifoldDecision(", d.closed ? "closed" : "not closed", ", dimension ", d.dimension,
        isempty(d.failed) ? "" : ": " * d.failed, ")")

"""
    closed_manifold(K) -> ManifoldDecision

Decide whether `K` is a connected closed F_2-homology manifold, combinatorially
(see [`MANIFOLD_CRITERION`](@ref) and the header of wu.jl): pure, connected,
every (n−1)-face in exactly two facets, and the link of every face of dimension
d ≤ n−2 with the reduced F_2-homology of S^{n−1−d}. In dimension 0 the test is
"one vertex".

Condition (4) builds the link of every face of dimension ≤ n−2 as a complex,
which enumerates `Σ_{j=1}^{n−1} f_n·C(n+1, j)·(2^(n+1−j) − 1)` facet subsets in
all, about `f_n·3^(n+1)`: exponential in n, and up to ~400 times the cost of
building K itself at dimension 15. So each link is charged its subsets before it
is built, and once the running total would exceed `FpKernel._W_MAX_LINK_WORK`
(2^25, a few seconds: 4 to 7 s measured; the catalogue needs at most 9,138,990
in all, for HP^2) the decision is refused with an `ArgumentError` (fail closed:
a record of it is not written, rather than an export stalled for minutes). A
`K` that fails at a face before that is decided not closed, whatever its total;
a `K` whose total is within the bound is always decided. Nothing else throws
for a valid complex.
"""
function closed_manifold(K::SimplicialComplex)
  failed = _w_manifold_failure(K, 2)
  return ManifoldDecision(isempty(failed), dimension(K), failed, MANIFOLD_CRITERION, _w_fingerprint(K))
end

# The complex a decision is about: the SHA-256 of its canonical facet text, as
# in a record's complex.facets_sha256 (independent of the face order). Hashed as
# a byte vector: SHA.jl hashes a String (or its codeunits) about 1000 times more
# slowly, 3.2 s for the 1.1 MB text of a complex with 56,000 facets, 3.5 ms so.
_w_fingerprint(K::SimplicialComplex) = sha256_hex(Vector{UInt8}(canonical_text(K)))

"""
    FpKernel._W_MAX_LINK_WORK

The most facet subsets that condition (4) of [`closed_manifold`](@ref) may
build links from, charged link by link before each is built (their total is
[`FpKernel._w_link_work`](@ref)): 2^25 = 33,554,432, a few seconds. The time also
depends on the homology of the links, which the count does not measure (4 to
7 s measured): ∂Δ^3 joined with a 2-sphere of 14,000 triangles, 33,376,000
subsets, is decided in 6.6 to 7 s. The catalogue needs at most 9,138,990 (HP^2,
decided in about 1 s); the boundary of the 13-simplex, S^12, needs 22,090,978
(about 2.7 s). S^13 (71,252,820 in all, 9 s to decide with no bound) and every
larger sphere boundary is refused once its links built would pass the bound
(4.4 to 5.9 s measured), while a complex failing early is decided whatever its total:
Σ(S^12 ⊔ S^12), 266,010,528 in all, fails at its first suspension point in 1.1 s.
"""
const _W_MAX_LINK_WORK = 1 << 25

"""
    FpKernel._w_link_work(K) -> Int

The facet subsets that condition (4) of [`closed_manifold`](@ref) enumerates on
the pure n-complex K when it builds the link of every face τ of dimension
d ≤ n−2 as a complex: τ lies in `f_n·C(n+1, d+1)` (facet, τ) pairs over the
d-faces, each link facet has `n − d` vertices and `2^(n−d) − 1` non-empty
subsets, so the count is `Σ_{j=1}^{n−1} f_n·C(n+1, j)·(2^(n+1−j) − 1)`. Exact
for a pure K (conditions (1)–(3) hold whenever it is consulted); computed from
the f-vector, in `BigInt`, and returned as an `Int`: it is below
f_n·3^(n+1) ≤ `MAX_FACE_ENUMERATION`·(3/2)^16, about 2.8·10^9, for every
complex FpKernel builds.
"""
function _w_link_work(K::SimplicialComplex)
  n = dimension(K)
  fn = big(n_faces(K, n))
  work = sum((fn * binomial(big(n + 1), big(j)) * (big(2)^(n + 1 - j) - 1) for j in 1:(n - 1)); init = big(0))
  return Int(work)
end

# The first condition of MANIFOLD_CRITERION that K fails, with a witness, or ""
# when it passes them all; condition (4) over F_p. `closed_manifold` uses p = 2;
# other primes are for diagnostics only (all links F_p-homology spheres for every
# p is what makes K a Z-homology manifold). Condition (4) charges each link's
# facet subsets before it builds the link, and throws an ArgumentError when the
# running total would pass _W_MAX_LINK_WORK: so a K that fails at a face before
# that is decided (not closed), whatever its total, and the work stays bounded.
# (The bound used to be applied to the total up front, which refused, among
# others, a large K failing at its first vertices: stage-3 review V4.)
# `on_link`, for the tests only, is called with every face whose link condition
# (4) builds and checks, in the order they are checked: the tests pin that the
# faces of every dimension 0..n−2 are visited, which no catalogue complex
# exercises (every one fails earlier, or at a vertex, or passes), and, from the
# faces seen, that the subsets built never pass the bound.
function _w_manifold_failure(K::SimplicialComplex, p::Integer; on_link = nothing)
  p = _check_prime(p)
  n = dimension(K)
  # (1) pure
  for f in K.facets
    length(f) == n + 1 ||
      return "not pure: the facet $f has dimension $(length(f) - 1), but K has dimension $n"
  end
  # (2) connected
  ncomp, other = _w_components(K)
  ncomp == 1 ||
    return "not connected: K has $ncomp connected components " *
           "(vertices 0 and $other lie in different ones)"
  n == 0 && return ""
  # (3) every (n−1)-face in exactly two facets (K is pure: its n-faces are its facets)
  ptr = K.coface_ptr[n]
  for f in sort(faces(K, n - 1))
    j = face_index(K, n - 1, f)
    c = ptr[j + 1] - ptr[j]
    c == 2 || return "the $(n - 1)-face $f lies in $c facet$(c == 1 ? "" : "s"), not in exactly two"
  end
  # (4) the link of every face of dimension d <= n−2 is an F_p-homology (n−1−d)-sphere;
  # its cost is exponential in n, so each link is charged before it is built (fail
  # closed once the running total would pass the bound)
  spent = 0
  for d in 0:(n - 2)
    m = n - 1 - d
    sphere = [zeros(Int, m); 1]                 # reduced Betti numbers of S^m, degrees 0..m
    for f in sort(faces(K, d))
      lk = link_facets(K, f)                    # a walk over the star: cheap
      cost = length(lk) * ((1 << (m + 1)) - 1)  # each link facet has n − d = m + 1 vertices
      spent + cost <= _W_MAX_LINK_WORK ||
        throw(ArgumentError("deciding whether K is a closed manifold would build the links of its faces " *
                            "of dimension <= $(n - 2) from $(_w_link_work(K)) facet subsets in all, more " *
                            "than FpKernel._W_MAX_LINK_WORK = $_W_MAX_LINK_WORK (dimension $n, " *
                            "$(n_faces(K, n)) facets); refused after building $spent of them, at the " *
                            "link of face $f, every link so far an F_$p-homology sphere, rather than run " *
                            "for minutes"))
      spent += cost
      isnothing(on_link) || on_link(f)
      b = copy(betti_numbers(complex_from_facets(lk), p))
      b[1] -= 1
      b == sphere || return "the link of face $f has reduced F_$p-Betti numbers $b, not those of S^$m"
    end
  end
  return ""
end

# Connected components of K's 1-skeleton by union-find: their number, and the
# smallest vertex not in vertex 0's component (-1 if there is none).
function _w_components(K::SimplicialComplex)
  nv = K.n_vertices
  parent = collect(1:nv)
  function root(x)
    while parent[x] != x
      parent[x] = parent[parent[x]]
      x = parent[x]
    end
    return x
  end
  if dimension(K) >= 1
    for e in faces(K, 1)
      a, b = root(e[1] + 1), root(e[2] + 1)
      a == b || (parent[max(a, b)] = min(a, b))
    end
  end
  roots = [root(x) for x in 1:nv]
  other = findfirst(!=(roots[1]), roots)
  return length(unique(roots)), isnothing(other) ? -1 : other - 1
end

"""
    wu_classes(S, sqm; decision = nothing) -> Vector{Vector{Int}}

The Wu classes of a connected closed F_2-homology manifold of dimension
n = dim S.K, in the stored basis: entry d+1 is the coordinate vector of v_d in
H^d (residues 0/1; empty where H^d = 0), for d = 0..n. The class v_k is the one
with ⟨v_k ∪ y, [M]⟩ = ⟨Sq^k y, [M]⟩ for all y ∈ H^{n−k}, where ⟨z, [M]⟩ is the
coordinate of z ∈ H^n = F_2.

`S` is a [`StoredCohomology`](@ref) over F_2 (else `ArgumentError`). `sqm(k, m)`
returns the matrix of Sq^k : H^m → H^{m+k} in S's stored bases, of size
`(n_classes(S, m + k), n_classes(S, m))`, column j the image of the j-th stored
class. It is called only for 1 ≤ k ≤ m = n − k with H^k, H^m ≠ 0; Sq^0 = id and
instability (Sq^k = 0 on H^m for k > m) are applied without it.

It fails closed on its own: `S.K` must be decided a connected closed
F_2-homology manifold. `decision` is [`closed_manifold`](@ref)`(S.K)`'s
[`ManifoldDecision`](@ref), computed here when it is not given; a caller that
has decided already (the record builder, which also stores the decision) passes
it. It must be that decision: made by `closed_manifold` (`MANIFOLD_CRITERION`
as its criterion), of `S.K` itself (its `facets_sha256` is compared with the
SHA-256 of `canonical_text(S.K)`, before its verdict is read), of dimension
`dim S.K`, and closed.

Throws an `ArgumentError` unless H^n has exactly one class, H^0 has exactly one
class and it is the unit (the constant cochain 1), every cup pairing
H^k × H^{n−k} → H^n is non-degenerate (these algebraic conditions are checked
first, as they are cheap), `S.K` is decided a closed manifold as above (or
`closed_manifold` refuses to decide it, or a decision passed in is another
complex's), and `sqm` returns integer matrices of the right size with entries
in 0:1. Throws an `ErrorException` if graded
commutativity fails on the pairings or a solved class fails its defining
equations when re-checked by cup products.
"""
function wu_classes(S::StoredCohomology, sqm; decision::Union{Nothing,ManifoldDecision} = nothing)
  _w_require_manifold_algebra(S, "wu_classes")
  n = dimension(S.K)
  P = [_w_pairing(S, k, n) for k in 0:n]            # P[k+1][i, j] = ⟨x_i ∪ y_j, [M]⟩
  for k in 0:n
    P[n - k + 1] == permutedims(P[k + 1]) ||
      error("internal error: the cup pairing H^$(n - k) × H^$k → H^$n is not the transpose of " *
            "H^$k × H^$(n - k) → H^$n, but cup products of classes commute over F_2")
  end
  _w_require_closed(S, decision, "wu_classes")
  v = Vector{Vector{Int}}(undef, n + 1)
  for k in 0:n
    m = n - k
    if n_classes(S, k) == 0                          # then H^m = 0 too (P is square)
      v[k + 1] = Int[]
      continue
    end
    b = if k == 0
      [1]                                            # Sq^0 = id; H^n = F_2
    elseif k > m
      zeros(Int, n_classes(S, m))                    # instability: Sq^k = 0 on H^m, k > m
    else
      _w_sq_matrix(S, sqm, k, m)[1, :]
    end
    A = _w_inverse_mod(permutedims(P[k + 1]), 2)
    isnothing(A) &&
      error("internal error: the pairing H^$k × H^$m → H^$n passed the rank check but is singular")
    c = mod.(A * b, 2)
    for j in 1:n_classes(S, m)                       # ⟨v_k ∪ y_j, [M]⟩ == ⟨Sq^k y_j, [M]⟩
      e = zeros(Int, n_classes(S, m))
      e[j] = 1
      cup(S, k, c, m, e) == [b[j]] ||
        error("internal error: the solved Wu class v_$k = $c fails ⟨v_$k ∪ y_$j, [M]⟩ = " *
              "⟨Sq^$k y_$j, [M]⟩ = $(b[j]) when re-checked by a cup product")
    end
    v[k + 1] = c
  end
  v[1] == [1] || error("internal error: v_0 = $(v[1]), not the unit class [1]")
  return v
end

"""
    stiefel_whitney(S, sqm, v; decision = nothing) -> Vector{Vector{Int}}

The Stiefel–Whitney classes w = Sq(v) from the Wu classes `v` (as
[`wu_classes`](@ref) returns them): entry m+1 is w_m = Σ_{i+j=m} Sq^j v_i in the
stored basis of H^m, for m = 0..n, where Sq^0 = id and the terms with j > i
vanish by instability. `sqm` is as for `wu_classes`, called only for a term with
j ≥ 1, v_i ≠ 0 and H^m ≠ 0. Like `wu_classes`, it fails closed on its own: `S`
must pass the same algebraic preconditions (over F_2, a basis in every degree,
H^n = F_2, H^0 spanned by the unit) and `S.K` must be decided a connected closed
F_2-homology manifold (`decision` as for `wu_classes`: computed here when not
given). Throws an `ArgumentError` if any of that fails, or `v` does not have one
vector of residues 0/1 per degree 0..n with `n_classes(S, d)` entries, or `sqm`
returns a matrix of the wrong size or with entries outside 0:1.
"""
function stiefel_whitney(S::StoredCohomology, sqm, v::AbstractVector;
                         decision::Union{Nothing,ManifoldDecision} = nothing)
  _w_require_manifold_algebra(S, "stiefel_whitney")          # (p = 2 first)
  _w_require_closed(S, decision, "stiefel_whitney")
  n = dimension(S.K)
  length(v) == n + 1 ||
    throw(ArgumentError("$(length(v)) Wu classes given; dimension $n needs v_0..v_$n"))
  vs = map(0:n) do d
    x = v[d + 1]
    x isa AbstractVector{<:Integer} ||
      throw(ArgumentError("v_$d is a $(typeof(x)), not a vector of residues"))
    length(x) == n_classes(S, d) ||
      throw(ArgumentError("v_$d has $(length(x)) coordinates; H^$d has $(n_classes(S, d)) classes"))
    all(t -> 0 <= t <= 1, x) || throw(ArgumentError("v_$d = $x has an entry outside 0:1"))
    Vector{Int}(x)
  end
  w = [zeros(Int, n_classes(S, m)) for m in 0:n]
  for m in 0:n, j in 0:(m ÷ 2)                       # i = m − j ≥ j
    i = m - j
    (n_classes(S, m) == 0 || all(iszero, vs[i + 1])) && continue
    w[m + 1] .+= j == 0 ? vs[i + 1] : _w_sq_matrix(S, sqm, j, i) * vs[i + 1]
  end
  return [mod.(x, 2) for x in w]
end

# The algebraic preconditions shared by the entry points: S over F_2 and a basis
# in every degree, H^n = F_2, and H^0 = F_2 spanned by the unit class.
function _w_require_manifold_algebra(S::StoredCohomology, who::AbstractString)
  S.p == 2 || throw(ArgumentError("$who works over F_2; S is over F_$(S.p)"))
  is_basis(S) ||
    throw(ArgumentError("$who: the stored classes of S are not a basis of H^*(K; F_2) in every degree"))
  K = S.K
  n = dimension(K)
  c = n_classes(S, n)
  c == 1 || throw(ArgumentError("$who: H^$n has $c classes, but a connected closed F_2-homology " *
                                "$n-manifold has H^$n = F_2"))
  c0 = n_classes(S, 0)
  c0 == 1 || throw(ArgumentError("$who: H^0 has $c0 classes, so K is not connected"))
  nv = n_faces(K, 0)
  one = SparseVec(collect(1:nv), ones(Int, nv))
  x = try
    coords(S, 0, one)
  catch err
    err isa ArgumentError || rethrow()
    throw(ArgumentError("$who: the unit class (the constant cochain 1) has no coordinates in " *
                        "the stored basis of H^0: " * err.msg))
  end
  x == [1] || throw(ArgumentError("$who: the stored H^0 basis element is not the unit class " *
                                  "(the constant cochain 1 has coordinates $x)"))
  return nothing
end

# The combinatorial precondition shared by the entry points: S.K decided a
# connected closed F_2-homology manifold of dimension dim S.K. `decision` is
# closed_manifold(S.K)'s, computed here when it is `nothing` (so that a direct
# call fails closed on its own, as a flap glued to a sphere showed it did not).
# One passed in must name S.K (its facets_sha256), checked before its verdict is
# read: a closed decision of another complex of the same dimension used to be
# accepted, and gave a flap glued to S^2 the classes of S^2 (stage-3 review V3).
function _w_require_closed(S::StoredCohomology, decision::Union{Nothing,ManifoldDecision},
                           who::AbstractString)
  dec = isnothing(decision) ? closed_manifold(S.K) : decision
  dec.criterion == MANIFOLD_CRITERION ||
    throw(ArgumentError("$who: the manifold decision was not made by closed_manifold (its criterion " *
                        "is not MANIFOLD_CRITERION)"))
  sha = _w_fingerprint(S.K)
  dec.facets_sha256 == sha ||
    throw(ArgumentError("$who: the manifold decision is for another complex (facets_sha256 " *
                        "\"$(dec.facets_sha256)\"), not for K (facets_sha256 \"$sha\")"))
  dec.dimension == dimension(S.K) ||
    throw(ArgumentError("$who: the manifold decision is for dimension $(dec.dimension), but K has " *
                        "dimension $(dimension(S.K))"))
  dec.closed && isempty(dec.failed) ||
    throw(ArgumentError("$who: K is not a connected closed F_2-homology manifold " *
                        "($(isempty(dec.failed) ? "decided not closed" : dec.failed)), so Wu's formula " *
                        "does not apply"))
  return nothing
end

# The matrix of the cup pairing H^k × H^{n−k} → H^n = F_2 on stored classes,
# P[i, j] = ⟨x_i ∪ y_j, [M]⟩; an ArgumentError unless it is square and invertible.
function _w_pairing(S::StoredCohomology, k::Int, n::Int)
  m = n - k
  nk, nm = n_classes(S, k), n_classes(S, m)
  nk == nm || throw(ArgumentError("the cup pairing H^$k × H^$m → H^$n is degenerate: dim H^$k = " *
                                  "$nk but dim H^$m = $nm (Poincaré duality over F_2 fails)"))
  P = zeros(Int, nk, nm)
  for i in 1:nk, j in 1:nm
    P[i, j] = only(cup(S, (k, i), (m, j)))
  end
  r = _w_rank_mod(P, 2)
  r == nk || throw(ArgumentError("the cup pairing H^$k × H^$m → H^$n is degenerate: its " *
                                 "$nk×$nm matrix has rank $r (Poincaré duality over F_2 fails)"))
  return P
end

# sqm(k, m) checked: an integer matrix of size (n_classes(S, m+k), n_classes(S, m))
# with entries in 0:1, returned as a Matrix{Int}.
function _w_sq_matrix(S::StoredCohomology, sqm, k::Int, m::Int)
  M = sqm(k, m)
  rows, cols = n_classes(S, m + k), n_classes(S, m)
  M isa AbstractMatrix{<:Integer} ||
    throw(ArgumentError("sqm($k, $m) returned a $(typeof(M)), not an integer matrix"))
  size(M) == (rows, cols) ||
    throw(ArgumentError("sqm($k, $m) returned a $(size(M, 1))×$(size(M, 2)) matrix; " *
                        "Sq^$k : H^$m → H^$(m + k) needs $rows×$cols"))
  all(x -> 0 <= x <= 1, M) ||
    throw(ArgumentError("sqm($k, $m) has an entry outside 0:1 (entries are residues mod 2)"))
  return Matrix{Int}(M)
end

# Rank of an integer matrix over F_p, by row reduction of a copy.
function _w_rank_mod(A::AbstractMatrix{<:Integer}, p::Int)
  M = mod.(Matrix{Int}(A), p)
  rows, cols = size(M)
  r = 0
  for c in 1:cols
    r == rows && break
    piv = findfirst(i -> M[i, c] != 0, (r + 1):rows)
    isnothing(piv) && continue
    piv += r
    r += 1
    M[[r, piv], :] = M[[piv, r], :]
    M[r, :] = mod.(inv_mod(M[r, c], p) .* M[r, :], p)
    for i in (r + 1):rows
      M[i, c] == 0 || (M[i, :] = mod.(M[i, :] .- M[i, c] .* M[r, :], p))
    end
  end
  return r
end

# The inverse of a square integer matrix over F_p (Gauss–Jordan), or `nothing`
# when it is singular.
function _w_inverse_mod(A::AbstractMatrix{<:Integer}, p::Int)
  m = size(A, 1)
  size(A, 2) == m || throw(ArgumentError("a $(size(A, 1))×$(size(A, 2)) matrix has no inverse"))
  M = hcat(mod.(Matrix{Int}(A), p), [Int(i == j) for i in 1:m, j in 1:m])
  for c in 1:m
    piv = findfirst(i -> M[i, c] != 0, c:m)
    isnothing(piv) && return nothing
    piv += c - 1
    M[[c, piv], :] = M[[piv, c], :]
    M[c, :] = mod.(inv_mod(M[c, c], p) .* M[c, :], p)
    for i in 1:m
      i != c && M[i, c] != 0 && (M[i, :] = mod.(M[i, :] .- M[i, c] .* M[c, :], p))
    end
  end
  return M[:, (m + 1):end]
end
