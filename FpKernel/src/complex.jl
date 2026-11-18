#=
The simplicial complex the kernel computes with.

Input is the canonical facet text that the ring records hash (docs/
CANONICALIZATION.md, `canonical_form` in src/records.jl): one facet per line,
0-based vertex labels ascending within a line and comma-separated, lines in
lexicographic order, no trailing newline. `parse_facets` accepts exactly that
and rejects anything else with a message naming the offending line, so a facet
file that is not a canonical form never reaches the linear algebra.

From the facets this builds every face of every degree as a sorted vertex list,
a `Dict` from face to index per degree, the facets of each face (`d_i σ`, the
face with the vertex at 0-based position `i` deleted) and the transposed coface
incidence, which is what the coboundary walks:

    (δα)(σ) = Σ_{i=0}^{d+1} (−1)^i α(d_i σ),   σ a (d+1)-face,

over F_p, or over Z when `p == 0` (the Bockstein lifts to Z). Vertices are
ordered by their canonical labels, so "position" here is the same thing as in
the ring records' `vertex_order_convention`.

Face *indices* (1..f_d within each degree) are internal: no record contains one,
and every result is the same under any numbering, which the tests check. The
numbering matters only for speed. basis.jl reduces coboundary matrices taking
the pivot at the largest index, and how much fill-in that suffers depends on
the order. Wall time of the full reduction (every degree, with clearing), best
of 5, over F_2 (F_3 gives the same picture), Julia 1.12, one thread (Stage 2
scratch benchmark):

    complex                                faces    lex     revlex   colex   revcolex
    genus-2000 surface, code-built labels  68,008  0.332   0.0033   0.337   0.0032
    genus-2000 surface, random labels      68,008  0.0087  0.0053   0.0053  0.0089
    12^3 Freudenthal 3-torus, random       44,928  0.0080  0.0041   0.0043  0.0078
    S^2 x Poincare sphere (largest input)  33,296  0.0013  0.0015   0.0016  0.0013
    HMT_32 (catalogue)                      6,709  0.0022  0.0009   0.0036  0.0008

(seconds; the genus surface is a chain of 7-vertex tori glued along triangles.)
On a labelling with structure, lexicographic order costs a factor of 100;
reverse lexicographic order is never measurably worse than the best. So the
default is reverse lexicographic: faces sorted lexicographically as vertex
tuples, then numbered from the end. The plan reports the same choice taking a
genus-2000 surface from 7.3 s to 0.1 s in the Python prototype.
=#

"""
    DEFAULT_ORDER

The face numbering used unless a caller asks for another: `:revlex`. See the
header of complex.jl for the measurements behind it, and [`SimplicialComplex`](@ref)
for the alternatives (`:lex`, `:colex`, `:revcolex`). Every catalogue input
reduces in milliseconds under any of them; the choice protects against the
factor-of-100 blow-up lexicographic order shows on structured labellings.
"""
const DEFAULT_ORDER = :revlex

const FACE_ORDERS = (:lex, :revlex, :colex, :revcolex)

"""
    MAX_FACET_VERTICES

The most vertices a facet may have: 16, i.e. dimension at most 15. Building a
complex lists every non-empty subset of every facet, 2^k − 1 of them for a facet
of k vertices, so one absurd facet in a corrupted file would otherwise exhaust
memory before any check could fail. The catalogue's largest facets have 9
vertices (HP^2, dimension 8).
"""
const MAX_FACET_VERTICES = 16

"""
    MAX_FACE_ENUMERATION

The most facet subsets, `Σ_facets (2^k − 1)`, that building one complex may
enumerate: 2^22 = 4,194,304, checked before any face is built. The catalogue
needs at most 250,390 (HP^2: 490 facets of 9 vertices); the suspension ΣHP^2
built in code needs about 1.0 million.
"""
const MAX_FACE_ENUMERATION = 1 << 22

"""
    SimplicialComplex

A finite simplicial complex on the vertices `0:n_vertices-1`, with every face
enumerated. Build one with [`parse_complex`](@ref) (from canonical facet text) or
[`complex_from_facets`](@ref) (from facet lists, e.g. a construction in code).

Fields (read-only by convention; use the accessors):

* `n_vertices`  -- number of vertices; the labels are exactly `0:n_vertices-1`
* `facets`      -- the canonical facets: each sorted ascending, the list in
                   lexicographic order
* `faces[d+1]`  -- the d-faces, each a sorted vertex vector, numbered in `order`
* `index[d+1]`  -- `Dict` from a d-face (sorted vertex vector) to its number
* `facet_idx[d+1]` -- for `d >= 1`, a `(d+1) × f_d` matrix whose entry
                   `[i+1, j]` is the number of `d_i σ_j`, the (d−1)-face of the
                   j-th d-face with the vertex at 0-based position `i` deleted
* `coface_ptr[d+1]`, `coface_idx[d+1]`, `coface_pos[d+1]` -- for `d < dim`, the
                   cofaces in compressed form: the (d+1)-faces σ containing the
                   j-th d-face τ are `coface_idx[d+1][k]` for `k` in
                   `coface_ptr[d+1][j]:coface_ptr[d+1][j+1]-1`, ascending, and
                   `coface_pos[d+1][k]` is the `i` with `d_i σ = τ`
* `order`       -- the face numbering, one of `:lex`, `:revlex` (the default),
                   `:colex`, `:revcolex`
"""
struct SimplicialComplex
  n_vertices::Int
  facets::Vector{Vector{Int}}
  faces::Vector{Vector{Vector{Int}}}
  index::Vector{Dict{Vector{Int},Int}}
  facet_idx::Vector{Matrix{Int}}
  coface_ptr::Vector{Vector{Int}}
  coface_idx::Vector{Vector{Int}}
  coface_pos::Vector{Vector{Int}}
  order::Symbol
end

"The dimension of `K`: the largest `d` with a d-face."
dimension(K::SimplicialComplex) = length(K.faces) - 1

"The f-vector `[f_0, ..., f_dim]`, as in a ring record's `complex.f_vector`."
f_vector(K::SimplicialComplex) = [length(F) for F in K.faces]

"Number of d-faces (0 outside `0:dim`)."
n_faces(K::SimplicialComplex, d::Integer) =
  0 <= d <= dimension(K) ? length(K.faces[d + 1]) : 0

"The d-faces of `K` in index order, each a sorted vertex vector. Do not mutate."
faces(K::SimplicialComplex, d::Integer) = K.faces[d + 1]

"The `i`-th d-face of `K`, a sorted vertex vector. Do not mutate."
face(K::SimplicialComplex, d::Integer, i::Integer) = K.faces[d + 1][i]

"""
    face_index(K, d, f) -> Int

The number of the d-face `f` (a sorted vertex vector), or 0 if `f` is not a face
of `K`. Throws an `ArgumentError` if `f` has the wrong length for degree `d`
(`length(f) != d + 1`): a caller holding vertex tuples of mixed lengths, such
as the factors of a Steenrod chain, must compare the length first and treat a
wrong-length factor as contributing 0 itself.
"""
function face_index(K::SimplicialComplex, d::Integer, f::AbstractVector{<:Integer})
  length(f) == d + 1 ||
    throw(ArgumentError("a $d-face has $(d + 1) vertices, got $(length(f)): $f"))
  0 <= d <= dimension(K) || return 0
  return get(K.index[d + 1], f, 0)
end

Base.show(io::IO, K::SimplicialComplex) =
  print(io, "SimplicialComplex(", K.n_vertices, " vertices, f = ", f_vector(K),
        ", order = :", K.order, ")")

### -------------------------------------------------------------------------
### Parsing the canonical facet text
### -------------------------------------------------------------------------

"""
    parse_facets(text) -> Vector{Vector{Int}}

Parse canonical facet text (see the file header) into 0-based facets. Strict:
throws an `ArgumentError` naming the line for an empty file, an empty line, a
trailing newline or carriage return, a token that is not a plain decimal
integer (no sign, spaces or leading zeros), vertices not strictly ascending
within a line, lines not strictly ascending in lexicographic order (which also
rejects duplicates), or labels that are not exactly `0:n-1`. Maximality of the
facets is checked when the complex is built.
"""
function parse_facets(text::AbstractString)
  isempty(text) && throw(ArgumentError("facet text is empty"))
  occursin('\r', text) &&
    throw(ArgumentError("facet text contains a carriage return; the canonical form uses \\n only"))
  endswith(text, '\n') &&
    throw(ArgumentError("facet text ends with a newline; the canonical form has none"))
  lines = split(text, '\n')
  facets = Vector{Vector{Int}}(undef, length(lines))
  for (ln, line) in enumerate(lines)
    isempty(line) && throw(ArgumentError("line $ln is empty"))
    toks = split(line, ',')
    vs = Vector{Int}(undef, length(toks))
    for (k, t) in enumerate(toks)
      ok = !isempty(t) && all(c -> '0' <= c <= '9', t) && (length(t) == 1 || t[1] != '0')
      ok || throw(ArgumentError("line $ln: \"$t\" is not a canonical vertex label " *
                                "(decimal digits, no sign, no leading zeros)"))
      v = tryparse(Int, t)
      isnothing(v) && throw(ArgumentError("line $ln: vertex label \"$t\" does not fit in an Int"))
      vs[k] = v
    end
    for k in 2:length(vs)
      vs[k] > vs[k - 1] ||
        throw(ArgumentError("line $ln: vertices are not strictly ascending: $line"))
    end
    facets[ln] = vs
  end
  for ln in 2:length(facets)
    isless(facets[ln - 1], facets[ln]) ||
      throw(ArgumentError("lines $(ln - 1) and $ln are not in strictly ascending " *
                          "lexicographic order: \"$(lines[ln - 1])\" then \"$(lines[ln])\""))
  end
  # Labels exactly 0:top need at least top + 1 vertex occurrences; checking that
  # first (without computing top + 1, which overflows at typemax) keeps one huge
  # label from allocating a huge bit vector below.
  top = maximum(last, facets)
  m = sum(length, facets)
  top < m || throw(ArgumentError("vertex labels are not exactly 0:$top: the largest label is " *
                                 "$top but the facets list only $m vertices in all"))
  n = top + 1
  seen = falses(n)
  for f in facets, v in f
    seen[v + 1] = true
  end
  all(seen) || throw(ArgumentError("vertex labels are not exactly 0:$(n - 1); " *
                                   "first missing label is $(findfirst(!, seen) - 1)"))
  return facets
end

"""
    parse_complex(text; order = DEFAULT_ORDER) -> SimplicialComplex

Parse canonical facet text with [`parse_facets`](@ref) and build the complex.
"""
parse_complex(text::AbstractString; order::Symbol = DEFAULT_ORDER) =
  _build_complex(parse_facets(text); order = order)

"""
    read_complex(path; order = DEFAULT_ORDER) -> SimplicialComplex

[`parse_complex`](@ref) on the contents of a file, read as bytes so that nothing
is normalised on the way.
"""
read_complex(path::AbstractString; order::Symbol = DEFAULT_ORDER) =
  parse_complex(String(read(path)); order = order)

"""
    complex_from_facets(facets; order = DEFAULT_ORDER) -> SimplicialComplex

Build a complex from facet lists given in code (constructions in the tests and
benchmarks). Labels may be any distinct integers; they are relabelled to `0:n-1`
in ascending order, which is the canonical rule for complexes built here (so 0-
and 1-based input give the same complex), and the facets are sorted and
deduplicated. Every listed facet must be maximal: one contained in another is
rejected, exactly as in canonical text.
"""
function complex_from_facets(facets; order::Symbol = DEFAULT_ORDER)
  isempty(facets) && throw(ArgumentError("no facets"))
  labels = sort!(unique!(reduce(vcat, [collect(Int, f) for f in facets])))
  relabel = Dict(v => i - 1 for (i, v) in enumerate(labels))
  fs = [sort!(unique!([relabel[Int(v)] for v in f])) for f in facets]
  any(isempty, fs) && throw(ArgumentError("empty facet"))
  for (f, g) in zip(fs, facets)
    length(f) == length(g) || throw(ArgumentError("facet $g repeats a vertex"))
  end
  return _build_complex(sort!(unique!(fs)); order = order)
end

"""
    canonical_text(K) -> String

The canonical form of `K`'s facets (the text `facets_sha256` hashes). For a
complex parsed from canonical text this returns that text unchanged.
"""
canonical_text(K::SimplicialComplex) = join((join(f, ",") for f in K.facets), "\n")

### -------------------------------------------------------------------------
### Building the face lattice
### -------------------------------------------------------------------------

_colex_less(a::Vector{Int}, b::Vector{Int}) = isless(reverse(a), reverse(b))

function _order_faces!(F::Vector{Vector{Int}}, order::Symbol)
  if order === :lex
    sort!(F)
  elseif order === :revlex
    sort!(F; rev = true)
  elseif order === :colex
    sort!(F; lt = _colex_less)
  elseif order === :revcolex
    sort!(F; lt = _colex_less, rev = true)
  else
    throw(ArgumentError("unknown face order :$order; use one of $(FACE_ORDERS)"))
  end
  return F
end

_facet_preview(f) = length(f) <= 12 ? join(f, ",") : join(f[1:6], ",") * ",...," * string(f[end])

# Refuse, before enumerating anything, a facet list whose expansion into faces
# would be absurd: a facet of more than MAX_FACET_VERTICES vertices, or more than
# MAX_FACE_ENUMERATION subsets in all (see their docstrings).
function _check_expansion_size(facets::Vector{Vector{Int}})
  total = 0
  for (i, f) in enumerate(facets)
    k = length(f)
    k <= MAX_FACET_VERTICES ||
      throw(ArgumentError("facet $i in canonical order ($(_facet_preview(f))) has $k vertices, " *
                          "dimension $(k - 1); FpKernel builds complexes whose facets have at most " *
                          "$MAX_FACET_VERTICES vertices (the catalogue's largest have 9), since a " *
                          "facet of k vertices expands into 2^k - 1 faces"))
    total += (1 << k) - 1
  end
  total <= MAX_FACE_ENUMERATION ||
    throw(ArgumentError("the $(length(facets)) facets expand into $total facet subsets, more than " *
                        "MAX_FACE_ENUMERATION = $MAX_FACE_ENUMERATION (the catalogue needs at most " *
                        "250390); refusing to build the complex"))
  return total
end

# `facets` must already be canonical: sorted ascending within, strictly
# ascending lexicographically, labels exactly 0:n-1.
function _build_complex(facets::Vector{Vector{Int}}; order::Symbol = DEFAULT_ORDER)
  order in FACE_ORDERS ||
    throw(ArgumentError("unknown face order :$order; use one of $(FACE_ORDERS)"))
  _check_expansion_size(facets)
  D = maximum(length, facets) - 1
  n = maximum(last, facets) + 1
  sets = [Set{Vector{Int}}() for _ in 0:D]
  for f in facets
    k = length(f)
    for mask in 1:((1 << k) - 1)
      s = Vector{Int}(undef, count_ones(mask))
      m = 0
      for i in 1:k
        if (mask >> (i - 1)) & 1 == 1
          m += 1
          s[m] = f[i]
        end
      end
      push!(sets[m], s)
    end
  end
  faces = [_order_faces!(collect(S), order) for S in sets]
  index = [Dict{Vector{Int},Int}(f => i for (i, f) in enumerate(F)) for F in faces]

  facet_idx = Vector{Matrix{Int}}(undef, D + 1)
  facet_idx[1] = zeros(Int, 0, length(faces[1]))
  for d in 1:D
    F, I = faces[d + 1], index[d]
    M = Matrix{Int}(undef, d + 1, length(F))
    τ = Vector{Int}(undef, d)
    for (j, σ) in enumerate(F)
      for i in 0:d
        m = 0
        for k in 1:(d + 1)
          k == i + 1 && continue
          m += 1
          τ[m] = σ[k]
        end
        t = get(I, τ, 0)
        t == 0 && error("internal error: facet $τ of face $σ missing")
        M[i + 1, j] = t
      end
    end
    facet_idx[d + 1] = M
  end

  # Cofaces, by transposing facet_idx. Walking σ in index order leaves every
  # coface list ascending, which is what makes a coboundary column a sorted
  # sparse vector with no further work.
  coface_ptr = Vector{Vector{Int}}(undef, D)
  coface_idx = Vector{Vector{Int}}(undef, D)
  coface_pos = Vector{Vector{Int}}(undef, D)
  for d in 0:(D - 1)
    M = facet_idx[d + 2]
    nd = length(faces[d + 1])
    cnt = zeros(Int, nd + 1)
    for t in M
      cnt[t + 1] += 1
    end
    ptr = cumsum(vcat(1, cnt[2:end]))
    fill_at = copy(ptr)
    cidx = Vector{Int}(undef, length(M))
    cpos = Vector{Int}(undef, length(M))
    for s in 1:size(M, 2), i in 0:(d + 1)
      t = M[i + 1, s]
      cidx[fill_at[t]] = s
      cpos[fill_at[t]] = i
      fill_at[t] += 1
    end
    coface_ptr[d + 1], coface_idx[d + 1], coface_pos[d + 1] = ptr, cidx, cpos
  end

  K = SimplicialComplex(n, facets, faces, index, facet_idx, coface_ptr,
                        coface_idx, coface_pos, order)
  # A listed facet with a coface is not maximal: the text is not a canonical
  # form (canonical_facets lists the facets of the complex, nothing else).
  for f in facets
    d = length(f) - 1
    d < D || continue
    j = index[d + 1][f]
    ptr = coface_ptr[d + 1]
    ptr[j + 1] > ptr[j] &&
      throw(ArgumentError("listed facet $(join(f, ",")) is a face of the " *
                          "$(d + 1)-face $(join(faces[d + 2][coface_idx[d + 1][ptr[j]]], ",")); " *
                          "a canonical facet list holds maximal faces only"))
  end
  return K
end

### -------------------------------------------------------------------------
### Coboundary
### -------------------------------------------------------------------------

"""
    coboundary_column(K, d, j, p) -> SparseVec

`δ` of the indicator cochain of the j-th d-face, as a sparse (d+1)-cochain: the
cofaces σ of that face with coefficient `(−1)^i` where it is `d_i σ`. Over
F_p (`p` prime) the coefficient is a residue; over Z (`p == 0`) it is `±1`.
This is the j-th column of the matrix of `δ^d`.
"""
function coboundary_column(K::SimplicialComplex, d::Integer, j::Integer, p::Integer)
  d < dimension(K) || return SparseVec()
  ptr = K.coface_ptr[d + 1]
  r = ptr[j]:(ptr[j + 1] - 1)
  idx = K.coface_idx[d + 1][r]
  val = [modp(isodd(i) ? -1 : 1, p) for i in K.coface_pos[d + 1][r]]
  return SparseVec(idx, val)
end

"""
    coboundary(K, d, α, p) -> SparseVec

The coboundary of the d-cochain `α`: `(δα)(σ) = Σ_i (−1)^i α(d_i σ)` for every
(d+1)-face σ. Over F_p for a prime `p` (the result is reduced mod p, whatever
integers `α` holds), or over Z when `p == 0`, which is what the Bockstein's
integral lift uses. In the top degree the result is zero.
"""
function coboundary(K::SimplicialComplex, d::Integer, α::SparseVec, p::Integer)
  d, p = Int(d), Int(p)
  0 <= d <= dimension(K) || throw(ArgumentError("degree $d outside 0:$(dimension(K))"))
  isempty(α.idx) && return SparseVec()
  α.idx[end] <= n_faces(K, d) ||
    throw(ArgumentError("cochain index $(α.idx[end]) exceeds f_$d = $(n_faces(K, d))"))
  d == dimension(K) && return SparseVec()
  ptr, cidx, cpos = K.coface_ptr[d + 1], K.coface_idx[d + 1], K.coface_pos[d + 1]
  acc = zeros(Int, n_faces(K, d + 1))
  seen = falses(n_faces(K, d + 1))
  touched = Int[]
  for (t, a) in zip(α.idx, α.val)
    for k in ptr[t]:(ptr[t + 1] - 1)
      s = cidx[k]
      seen[s] || (seen[s] = true; push!(touched, s))
      acc[s] += isodd(cpos[k]) ? -a : a
      p == 0 || (acc[s] = mod(acc[s], p))
    end
  end
  sort!(touched)
  idx = Int[]
  val = Int[]
  for s in touched
    v = modp(acc[s], p)
    v == 0 && continue
    push!(idx, s)
    push!(val, v)
  end
  return SparseVec(idx, val)
end

"""
    is_cocycle(K, d, α, p) -> Bool

Whether `δα = 0` over F_p (or over Z when `p == 0`).
"""
is_cocycle(K::SimplicialComplex, d::Integer, α::SparseVec, p::Integer) =
  iszero(coboundary(K, d, α, p))

### -------------------------------------------------------------------------
### Links (Stage 3: the closed-manifold decision in wu.jl builds on these)
### -------------------------------------------------------------------------

"""
    link_facets(K, face) -> Vector{Vector{Int}}

The facets of the link lk_K(τ) = {σ ∈ K : σ ∩ τ = ∅, σ ∪ τ ∈ K} of the face
τ = `face`, in K's own vertex labels: the sets F ∖ τ for the facets F of K that
contain τ, each ascending, the list in lexicographic order. These sets are the
facets of the link even when K is not pure (F ∖ τ ⊆ F′ ∖ τ would give F ⊆ F′).
The result is empty exactly when τ is a facet of K, whose link {∅} has no
non-empty face.

`face` must be a non-empty, strictly ascending vertex vector that is a face of
K; anything else throws an `ArgumentError`. The cost is proportional to the
star of τ, which is walked upwards through the cofaces (`K.coface_ptr`), so
taking the link of every face of a complex costs about Σ_σ 2^(dim σ + 1) steps.
Build the link as a complex with `complex_from_facets(link_facets(K, τ))`
(which relabels its vertices 0:m-1).
"""
function link_facets(K::SimplicialComplex, face::AbstractVector)
  τ, j = _link_face_arg(K, face)
  out = Vector{Int}[]
  for σ in _link_star_facets(K, length(τ) - 1, j)
    length(σ) == length(τ) && continue          # τ is itself a facet: its link is {∅}
    push!(out, [v for v in σ if !insorted(v, τ)])
  end
  return sort!(out)
end

# `face` as a Vector{Int}, and its number in K, after checking that it names a
# face of K; throws an ArgumentError saying what is wrong otherwise.
function _link_face_arg(K::SimplicialComplex, face::AbstractVector)
  isempty(face) && throw(ArgumentError("link_facets needs a non-empty face"))
  all(v -> v isa Integer && typemin(Int) <= v <= typemax(Int), face) ||
    throw(ArgumentError("face $face is not a vector of integer vertex labels"))
  τ = Vector{Int}(face)
  for k in 2:length(τ)
    τ[k] > τ[k - 1] ||
      throw(ArgumentError("face $τ is not strictly ascending; a face is a sorted vertex vector"))
  end
  d = length(τ) - 1
  d <= dimension(K) ||
    throw(ArgumentError("face $τ has $(d + 1) vertices but K has dimension $(dimension(K)), " *
                        "so it is not a face of K"))
  j = face_index(K, d, τ)
  j == 0 && throw(ArgumentError("$τ is not a face of K"))
  return τ, j
end

# The facets of K that contain the j-th d-face (the maximal faces of its star),
# each a vertex vector held by K (do not mutate), ascending by (dimension, index).
# Walks the cofaces level by level; a face with no coface is a facet.
function _link_star_facets(K::SimplicialComplex, d::Int, j::Int)
  D = dimension(K)
  1 <= j <= n_faces(K, d) || throw(ArgumentError("no $d-face number $j in K"))
  out = Vector{Int}[]
  level = [j]
  for e in d:D
    isempty(level) && break
    if e == D
      append!(out, (face(K, D, t) for t in level))
      break
    end
    ptr, cidx = K.coface_ptr[e + 1], K.coface_idx[e + 1]
    next = Int[]
    for t in level
      lo, hi = ptr[t], ptr[t + 1] - 1
      if hi < lo
        push!(out, face(K, e, t))
      else
        append!(next, view(cidx, lo:hi))
      end
    end
    level = unique!(sort!(next))
  end
  return out
end
