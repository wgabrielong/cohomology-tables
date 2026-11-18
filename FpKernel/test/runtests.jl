#=
FpKernel's tests: theorems about complexes built here, fixed vectors, and the
gate run against the committed ring records.

    julia --project=FpKernel FpKernel/test/runtests.jl
    julia --project=FpKernel -e 'using Pkg; Pkg.test()'

Everything up to "the gate on catalogue complexes" needs nothing outside this
repository: complexes are built in code (boundaries of simplices, Kühnel's RP^n,
tori, a genus-3 surface, a 3-torus), and the records-based tests read only the
committed records/ (spheres and the point have code-built facet lists whose
hashes match their records). The last two testsets read cache/canonical/, which
scripts/export_facets.jl writes and git ignores; without it they are skipped
with a warning, never silently passed. With it, the last one gates all 990
(space, p) pairs and pins the 22 on which check 4 is vacuous.
=#

using Test
using FpKernel
const JSON3 = FpKernel.JSON3

const REPO = normpath(joinpath(@__DIR__, "..", ".."))
const RECORDS = joinpath(REPO, "records")
# FPKERNEL_CACHE points the catalogue testset elsewhere (e.g. at a missing
# directory, to see it skip).
const CACHE = get(ENV, "FPKERNEL_CACHE", joinpath(REPO, "cache", "canonical"))
const PRIMES = (2, 3, 5, 7, 11)

# The (stem, p) whose ring records have structure_constants_complete == false:
# more than 40 basis classes over F_p (src/records.jl ring_record, max_basis =
# 40), so no structure constants are stored and gate check 4 is vacuous. Pinned
# here, in a test, as a regression check on the gate's derived rule; the gate
# itself consults no list.
const EXPECTED_VACUOUS = Set{Tuple{String,Int}}([
  ("HMT_32_4ef09bd5", 2),
  ("S_2twistS_1_20_556037d8", 2),
  [(stem, p) for stem in ("Hom_C6_compl_K5_small_b6ea929e", "S_2xS_1_20_2ca34d01",
                          "Sigma_26_ceefbb33", "rand2_n25_940a06f7") for p in PRIMES]...,
])

### -------------------------------------------------------------------------
### A deterministic generator, so results do not depend on Random's streams
### -------------------------------------------------------------------------

mutable struct SplitMix64
  s::UInt64
end
function next!(r::SplitMix64)
  r.s += 0x9e3779b97f4a7c15
  z = r.s
  z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
  z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
  return z ⊻ (z >> 31)
end
"A uniform integer in 0:n-1."
randint(r::SplitMix64, n::Integer) = Int(next!(r) % UInt64(n))

### -------------------------------------------------------------------------
### Complexes built in code
### -------------------------------------------------------------------------

"Boundary of the (n+1)-simplex on 0..n+1: S^n."
sphere_facets(n) = [[j for j in 0:(n + 1) if j != i] for i in 0:(n + 1)]

"The canonical text of `sphere(n)` from src/spaces.jl (its hash is in the records)."
sphere_text(n) = canonical_text(complex_from_facets(sphere_facets(n)))

# Ported from `kuehnel_real_projective_space` and `_permutations` in
# src/spaces.jl, which are plain Julia apart from the final
# `simplicial_complex` call; this returns the facet list instead.
function kuehnel_rp_facets(n::Int)
  n >= 1 || throw(ArgumentError("kuehnel_real_projective_space(n) needs n >= 1"))
  V = 1:(n + 2)
  rep(F::Vector{Int}) = 1 in F ? sort!(setdiff(collect(V), F)) : F
  ids = Dict{Vector{Int},Int}()
  label(F) = get!(ids, rep(F), length(ids) + 1)
  facets = Set{Vector{Int}}()
  # A flag F_1 < ... < F_{n+1} of proper faces is an ordering of V: F_k is the
  # set of the first k elements.
  for order in _permutations(collect(V))
    push!(facets, sort!([label(sort(order[1:k])) for k in 1:(n + 1)]))
  end
  return collect(facets)
end

function _permutations(v::Vector{Int})
  length(v) <= 1 && return [copy(v)]
  out = Vector{Int}[]
  for i in eachindex(v)
    rest = deleteat!(copy(v), i)
    for p in _permutations(rest)
      pushfirst!(p, v[i])
      push!(out, p)
    end
  end
  return out
end

"Möbius' 7-vertex torus: triangles {i, i+1, i+3} and {i, i+2, i+3} mod 7."
torus7_facets() = vcat([[[i, mod(i + 1, 7), mod(i + 3, 7)], [i, mod(i + 2, 7), mod(i + 3, 7)]]
                        for i in 0:6]...)

"The m×n grid torus (m, n >= 3)."
function grid_torus_facets(m, n)
  v(i, j) = mod(i, m) * n + mod(j, n)
  return vcat([[[v(i, j), v(i + 1, j), v(i + 1, j + 1)], [v(i, j), v(i, j + 1), v(i + 1, j + 1)]]
                for i in 0:(m - 1) for j in 0:(n - 1)]...)
end

"Orientable genus-g surface: g copies of the 7-vertex torus, each glued to the next along a triangle."
function genus_surface_facets(g)
  T = [sort(f) for f in torus7_facets()]
  in_tri, out_tri = [0, 1, 3], [2, 4, 5]
  facets, prev, next_label = Vector{Int}[], Dict(v => v for v in 0:6), 7
  for k in 1:g
    m = k == 1 ? prev : Dict{Int,Int}(a => prev[b] for (a, b) in zip(in_tri, out_tri))
    for v in 0:6
      haskey(m, v) || (m[v] = next_label; next_label += 1)
    end
    for f in T
      (k > 1 && f == in_tri) && continue
      (k < g && f == out_tri) && continue
      push!(facets, [m[v] for v in f])
    end
    prev = m
  end
  return facets
end

"Freudenthal triangulation of the 3-torus on an m×m×m grid: 6 tetrahedra per cube."
function freudenthal_t3_facets(m)
  v(x) = mod(x[1], m) * m * m + mod(x[2], m) * m + mod(x[3], m)
  F = Vector{Int}[]
  for i in 0:(m - 1), j in 0:(m - 1), k in 0:(m - 1),
      π in ([1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1])
    x = [i, j, k]
    s = [v(x)]
    for a in π
      x[a] += 1
      push!(s, v(x))
    end
    push!(F, s)
  end
  return F
end

# name => (facets, expected Betti numbers over F_2, over odd p)
const BUILTINS = [
  ["S^$n" => (sphere_facets(n), n == 0 ? [2] : [1; zeros(Int, n - 1); 1],
              n == 0 ? [2] : [1; zeros(Int, n - 1); 1]) for n in 0:4]...,
  "RP^2 (Kuehnel)" => (kuehnel_rp_facets(2), [1, 1, 1], [1, 0, 0]),
  "RP^3 (Kuehnel)" => (kuehnel_rp_facets(3), [1, 1, 1, 1], [1, 0, 0, 1]),
  "T^2 (7 vertices)" => (torus7_facets(), [1, 2, 1], [1, 2, 1]),
  "T^2 (4x5 grid)" => (grid_torus_facets(4, 5), [1, 2, 1], [1, 2, 1]),
  "genus-3 surface" => (genus_surface_facets(3), [1, 6, 1], [1, 6, 1]),
  "T^3 (3x3x3 Freudenthal)" => (freudenthal_t3_facets(3), [1, 3, 3, 1], [1, 3, 3, 1]),
]

builtin(name; order = DEFAULT_ORDER) =
  complex_from_facets(first(only(b for b in BUILTINS if b.first == name).second); order = order)

### -------------------------------------------------------------------------
### Small helpers: matrices mod p, random cochains
### -------------------------------------------------------------------------

matmul(A, B, p) = mod.(A * B, p)

"Inverse of a square matrix mod p by Gauss–Jordan, or `nothing` if singular."
function matinv(A::Matrix{Int}, p::Int)
  m = size(A, 1)
  M = hcat(mod.(A, p), Matrix{Int}(I_(m)))
  for c in 1:m
    r = findfirst(i -> M[i, c] != 0, c:m)
    isnothing(r) && return nothing
    r += c - 1
    M[[c, r], :] = M[[r, c], :]
    M[c, :] = mod.(inv_mod(M[c, c], p) .* M[c, :], p)
    for i in 1:m
      i != c && M[i, c] != 0 && (M[i, :] = mod.(M[i, :] .- M[i, c] .* M[c, :], p))
    end
  end
  return M[:, (m + 1):end]
end
I_(m) = [Int(i == j) for i in 1:m, j in 1:m]

function random_invertible(rng, m, p)
  while true
    A = [randint(rng, p) for _ in 1:m, _ in 1:m]
    isnothing(matinv(A, p)) || return A
  end
end

"A random d-cochain over F_p supported on about a third of the d-faces."
function random_cochain(rng, K, d, p)
  idx = [i for i in 1:n_faces(K, d) if randint(rng, 3) == 0]
  return sparse_mod(idx, [randint(rng, p) for _ in idx], p)
end

### -------------------------------------------------------------------------
### Synthetic ring records (the gate, end to end, with no cache)
### -------------------------------------------------------------------------

_cls(d, i) = Dict{String,Any}("degree" => d, "index" => i, "label" => "c$(d)_$(i)")

# What src/records.jl `ring_record` writes, spelled out here independently of
# the gate's copies (VERTEX_ORDER_CONVENTION, MAX_BASIS, omitted_because_text),
# so the tests pin the writer's text rather than the gate's.
const WRITER_CONVENTION = "Alexander-Whitney cup product with respect to the ascending order " *
                          "of the canonical 0-based vertex labels; see docs/CANONICALIZATION.md"
# CANONICAL_FORM_ID in src/records.jl, written into every record's complex block
const WRITER_CANONICALIZATION = "cohomology-tables/canonical-facets/1"
# the keys src/records.jl `_complex_block` writes
const WRITER_COMPLEX_KEYS = ["canonicalization", "dimension", "f_vector", "facets_sha256",
                             "n_facets", "n_vertices"]
const WRITER_MAX_BASIS = 40
writer_omitted_text(n) = "$n basis classes exceeds max_basis = 40; the full list would have " *
                         "$(n^2) entries. Compute individual products with cup(X, (p,i), (q,j))."

"""
A ring-record-shaped Dict for `K` over F_p whose stored basis is our own basis
mixed by random invertible matrices plus random coboundaries, and whose
structure constants are transformed algebraically from the own-basis products
(not recomputed on the mixed representatives), so the gate's check 4 is a
genuine comparison. Like the ring-record writer, it lists the structure
constants only when there are at most 40 basis classes in all; above that it
writes `structure_constants_complete = false`, an empty list and the writer's
`structure_constants_omitted_because`.
"""
function synthetic_record(K, p; seed = 1)
  rng = SplitMix64(seed)
  O = own_cohomology(K, p)
  D = dimension(K)
  mats = [n_classes(O, d) == 0 ? zeros(Int, 0, 0) : random_invertible(rng, n_classes(O, d), p) for d in 0:D]
  stored = map(0:D) do d
    map(1:n_classes(O, d)) do j
      z = linear_combination(mats[d + 1][:, j], O.reps[d + 1], p)
      d == 0 ? z : FpKernel.add(z, coboundary(K, d - 1, random_cochain(rng, K, d - 1, p), p), p)
    end
  end
  coh = map(0:D) do d
    Dict{String,Any}("degree" => d, "group" => "F_$p^$(n_classes(O, d))",
      "basis_labels" => ["c$(d)_$(i)" for i in 1:n_classes(O, d)],
      "invariant_factors" => fill("0", n_classes(O, d)),
      "cocycle_representatives" => [[Dict{String,Any}("face" => face(K, d, i), "coefficient" => string(x))
                                     for (i, x) in zip(z.idx, z.val)] for z in stored[d + 1]])
  end
  # s = r·M in each degree, so s_a ∪ s_b = Σ M[i,a] M[j,b] (r_i ∪ r_j), and an
  # own-basis coordinate vector c becomes M^{-1} c in the stored basis.
  n_basis = sum(d -> n_classes(O, d), 0:D)
  sc = Any[]
  for a in 0:D, i in 1:n_classes(O, a), b in 0:(D - a), j in 1:n_classes(O, b)
    n_basis <= WRITER_MAX_BASIS || break
    n = a + b
    acc = zeros(Int, n_classes(O, n))
    for k in 1:n_classes(O, a), l in 1:n_classes(O, b)
      acc .+= mats[a + 1][k, i] * mats[b + 1][l, j] .* cup(O, (a, k), (b, l))
    end
    c = isempty(acc) ? Int[] : matmul(matinv(mats[n + 1], p), mod.(acc, p), p)
    all(iszero, c) && continue
    push!(sc, Dict{String,Any}("a" => _cls(a, i), "b" => _cls(b, j), "product_degree" => n,
                               "coefficients" => string.(c)))
  end
  rec = Dict{String,Any}(
    "schema" => RING_RECORD_SCHEMA, "space" => "synthetic", "topological_type" => "test",
    "coefficients" => "F_$p",
    "complex" => Dict{String,Any}("dimension" => D, "n_vertices" => K.n_vertices,
                                  "n_facets" => length(K.facets), "f_vector" => f_vector(K),
                                  "canonicalization" => WRITER_CANONICALIZATION,
                                  "facets_sha256" => sha256_hex(canonical_text(K))),
    "vertex_order_convention" => WRITER_CONVENTION,
    "cohomology" => coh, "structure_constants" => sc,
    "structure_constants_complete" => n_basis <= WRITER_MAX_BASIS)
  n_basis <= WRITER_MAX_BASIS || (rec["structure_constants_omitted_because"] = writer_omitted_text(n_basis))
  return rec
end

"The complete graph on n vertices: a 1-complex with H^1 of rank (n-1)(n-2)/2."
complete_graph_facets(n) = [[i, j] for i in 0:(n - 1) for j in (i + 1):(n - 1)]

# scripts/export_steenrod.jl, loaded without running it, to call its `main` and
# `read_index` in-process (the marker constant keeps it from calling exit).
module DriverUnderTest
const FPKERNEL_DRIVER_INCLUDED = true
include(joinpath(@__DIR__, "..", "..", "scripts", "export_steenrod.jl"))
end

"Run the driver's `main(args)` in-process; return its exit code and everything it printed."
function run_driver(args::Vector{String})
  out = tempname()
  code = open(out, "w") do io
    redirect_stdout(io) do
      redirect_stderr(io) do
        DriverUnderTest.main(args)
      end
    end
  end
  return code, read(out, String)
end

"A path-like 0-argument string that throws InterruptException when used, as Ctrl-C would mid-read."
struct InterruptingPath <: AbstractString end
Base.ncodeunits(::InterruptingPath) = throw(InterruptException())
Base.codeunit(::InterruptingPath) = UInt8
Base.codeunit(::InterruptingPath, ::Integer) = throw(InterruptException())
Base.isvalid(::InterruptingPath, ::Integer) = throw(InterruptException())
Base.iterate(::InterruptingPath, ::Integer = 1) = throw(InterruptException())

function gate_dict(K, rec::Dict, p; text = canonical_text(K), dir = mktempdir())
  path = joinpath(dir, "synthetic.F$p.json")
  write(path, json_string(rec))
  return gate(prepare_text(text; label = "synthetic.txt"), path, p)
end

statuses(r) = [c.status for c in r.checks]

# JSON3 -> plain Dict/Vector, for re-serialising a parsed record
plain(x::JSON3.Object) = Dict{String,Any}(String(k) => plain(v) for (k, v) in x)
plain(x::JSON3.Array) = Any[plain(v) for v in x]
plain(x) = x

### -------------------------------------------------------------------------

@testset "FpKernel" begin

  @testset "parsing canonical facet text" begin
    K = parse_complex("0,1\n0,2\n1,2")
    @test f_vector(K) == [3, 3]
    @test dimension(K) == 1 && K.n_vertices == 3
    @test canonical_text(K) == "0,1\n0,2\n1,2"
    @test f_vector(parse_complex("0")) == [1]
    @test f_vector(parse_complex("0\n1")) == [2]
    for bad in ["", "0,1\n", "0,1\r\n0,2", "0,1\n\n1,2", "0,01\n1,2", "0,+1", "-1,0", "0, 1",
                "1,0", "0,1\n0,1", "0,2\n0,1", "0,2", "0\n0,1", "0,1\n0,1,2", "0,1,x", "0,,1",
                "0,1;2", "0,1 "]
      @test_throws ArgumentError parse_complex(bad)
    end
    # code-built input is relabelled to 0:n-1 and canonicalised
    @test canonical_text(complex_from_facets([[3, 2, 1], [1, 2, 4]])) == "0,1,2\n0,1,3"
    @test_throws ArgumentError complex_from_facets([[1, 2, 3], [1, 2]])   # not maximal
    @test_throws ArgumentError complex_from_facets([[1, 1, 2]])
    # every order gives the same faces, numbered differently
    for o in FACE_ORDERS
      K2 = builtin("T^2 (7 vertices)"; order = o)
      @test f_vector(K2) == [7, 21, 14]
      @test all(face_index(K2, d, face(K2, d, i)) == i for d in 0:2 for i in 1:n_faces(K2, d))
    end
    @test_throws ArgumentError complex_from_facets(torus7_facets(); order = :bogus)
    @test face_index(builtin("S^2"), 1, [0, 3]) > 0
    @test face_index(builtin("T^2 (4x5 grid)"), 2, [0, 1, 2]) == 0
    @test_throws ArgumentError face_index(builtin("S^2"), 1, [0, 1, 2])
  end

  @testset "absurd facets are refused before they are expanded" begin
    # a facet of MAX_FACET_VERTICES vertices still builds (2^16 - 1 faces) ...
    @test MAX_FACET_VERTICES == 16 && MAX_FACE_ENUMERATION == 2^22
    @test sum(f_vector(complex_from_facets([collect(0:15)]))) == 2^16 - 1
    # ... one more vertex is refused at once, from code or from text, and the
    # message says why (expanding a 30-vertex facet would take ~10^9 faces)
    for k in (17, 30, 62, 63, 200)
      big = collect(0:(k - 1))
      err = try complex_from_facets([big]); nothing catch e; e end
      @test err isa ArgumentError && occursin("has $k vertices", err.msg) &&
            occursin("at most 16 vertices", err.msg)
      @test_throws ArgumentError parse_complex(join(big, ","))
      @test_throws ArgumentError parse_complex("0,1,2\n" * join(vcat(0, 1, 3:(k + 1)), ","))
    end
    # many facets within the size cap but over the total budget: 65 disjoint
    # 16-vertex facets need 65·(2^16 - 1) > 2^22 subsets
    many = [collect((16i):(16i + 15)) for i in 0:64]
    err = try complex_from_facets(many); nothing catch e; e end
    @test err isa ArgumentError && occursin("MAX_FACE_ENUMERATION", err.msg)
    # a huge vertex label cannot make the label check allocate a huge bit vector
    @test_throws ArgumentError parse_complex("0,99999999999999")
    @test_throws ArgumentError parse_complex("0,1\n0,9223372036854775806")
    @test_throws ArgumentError parse_complex("0,1\n0,9223372036854775807")   # typemax(Int)
    # the catalogue's largest facets (9 vertices) are far inside both limits
    @test f_vector(complex_from_facets([collect(0:8)])) == [binomial(9, k) for k in 1:9]
  end

  @testset "δ∘δ = 0 over Z and F_p: $(b.first)" for b in BUILTINS
    K = complex_from_facets(b.second[1])
    rng = SplitMix64(hash(b.first))
    for p in (0, PRIMES...), d in 0:(dimension(K) - 2)
      @test all(iszero(coboundary(K, d + 1, coboundary(K, d, SparseVec([j], [1]), p), p))
                for j in 1:n_faces(K, d))
      q = p == 0 ? 7 : p
      α = sparse_mod([i for i in 1:n_faces(K, d)], [randint(rng, q) - (p == 0 ? 3 : 0) for _ in 1:n_faces(K, d)], p)
      @test iszero(coboundary(K, d + 1, coboundary(K, d, α, p), p))
    end
    # the column helper is the coboundary of an indicator
    for p in (0, 3), d in 0:(dimension(K) - 1), j in 1:min(n_faces(K, d), 20)
      @test coboundary_column(K, d, j, p) == coboundary(K, d, SparseVec([j], [1]), p)
    end
  end

  @testset "own-basis Betti numbers: $(b.first)" for b in BUILTINS
    facets, b2, bodd = b.second
    for p in PRIMES, o in (:revlex, :lex)
      K = complex_from_facets(facets; order = o)
      O = own_cohomology(K, p)
      @test O.reduction.betti == (p == 2 ? b2 : bodd)
      @test is_basis(O)
      @test all(is_cocycle(K, d, z, p) for d in 0:dimension(K) for z in O.reps[d + 1])
      # rank-nullity: f_d = rank δ^{d-1} + dim H^d + rank δ^d
      r = O.reduction.ranks
      @test all(n_faces(K, d) == (d > 0 ? r[d] : 0) + O.reduction.betti[d + 1] + r[d + 1]
                for d in 0:dimension(K))
    end
    @test length(kuehnel_rp_facets(2)) == 12 &&
          complex_from_facets(kuehnel_rp_facets(3)).n_vertices == 2^4 - 1
  end

  @testset "face order does not change any result" begin
    for (name, p) in (("T^2 (7 vertices)", 3), ("RP^3 (Kuehnel)", 2), ("genus-3 surface", 5),
                      ("T^3 (3x3x3 Freudenthal)", 7))
      Kr = builtin(name; order = :revlex)
      Or = own_cohomology(Kr, p)
      Pr = product_table(Or)
      for o in (:lex, :colex, :revcolex)
        Ko = builtin(name; order = o)
        # the same cochains, renumbered for Ko
        reps = [[sparse_mod([face_index(Ko, d, face(Kr, d, i)) for i in z.idx], z.val, p)
                 for z in Or.reps[d + 1]] for d in 0:dimension(Kr)]
        So = stored_cohomology(reduce_coboundaries(Ko, p), reps, Or.labels)
        @test So.reduction.betti == Or.reduction.betti
        @test is_basis(So)
        @test product_table(So) == Pr
      end
    end
  end

  @testset "cup products" begin
    # RP^2 over F_2: x² ≠ 0
    K = builtin("RP^2 (Kuehnel)")
    O = own_cohomology(K, 2)
    @test cup(O, (1, 1), (1, 1)) == [1]
    # RP^3 over F_2: x³ ≠ 0, on cochains and on classes
    K = builtin("RP^3 (Kuehnel)")
    O = own_cohomology(K, 2)
    x = O.reps[2][1]
    x2 = cup(K, 2, 1, x, 1, x)
    x3 = cup(K, 2, 2, x2, 1, x)
    @test coords(O, 2, x2) == [1]
    @test coords(O, 3, x3) == [1]
    @test cup(O, 2, cup(O, (1, 1), (1, 1)), 1, [1]) == [1]
    # associativity in cohomology (it holds on cochains for AW)
    @test cup(K, 2, 1, x, 2, x2) == x3
    # the unit
    for (name, p) in (("RP^3 (Kuehnel)", 2), ("T^2 (7 vertices)", 3), ("genus-3 surface", 5))
      K = builtin(name)
      O = own_cohomology(K, p)
      one_class = coords(O, 0, sparse_mod(collect(1:n_faces(K, 0)), ones(Int, n_faces(K, 0)), p))
      @test one_class == [1]
      for d in 0:dimension(K), i in 1:n_classes(O, d)
        e = [Int(k == i) for k in 1:n_classes(O, d)]
        @test cup(O, (0, 1), (d, i)) == e
        @test cup(O, (d, i), (0, 1)) == e
      end
    end
    # the torus over F_3: a ∪ b ≠ 0, graded commutative, squares vanish
    for (name, p) in (("T^2 (7 vertices)", 3), ("T^2 (4x5 grid)", 3), ("T^2 (7 vertices)", 5))
      K = builtin(name)
      O = own_cohomology(K, p)
      ab, ba = cup(O, (1, 1), (1, 2)), cup(O, (1, 2), (1, 1))
      @test ab != [0]
      @test mod.(ab .+ ba, p) == [0]
      @test cup(O, (1, 1), (1, 1)) == [0] && cup(O, (1, 2), (1, 2)) == [0]
    end
    # genus 3 over F_7: the pairing H^1 × H^1 → H^2 is antisymmetric and non-degenerate
    K = builtin("genus-3 surface")
    O = own_cohomology(K, 7)
    G = [only(cup(O, (1, i), (1, j))) for i in 1:6, j in 1:6]
    @test mod.(G .+ permutedims(G), 7) == zeros(Int, 6, 6)
    @test !isnothing(matinv(G, 7))
    # T^3 over F_3: a ∪ b ∪ c generates H^3
    K = builtin("T^3 (3x3x3 Freudenthal)")
    O = own_cohomology(K, 3)
    @test cup(O, 2, cup(O, (1, 1), (1, 2)), 1, [0, 0, 1]) != [0]
    # above the dimension the product is zero
    @test cup(K, 3, 2, O.reps[3][1], 2, O.reps[3][1]) == SparseVec()
    @test cup(O, (2, 1), (2, 1)) == Int[]
  end

  @testset "stored-basis mode recovers the mixing matrix" begin
    rng = SplitMix64(2026)
    for (name, p) in (("T^2 (7 vertices)", 3), ("T^2 (7 vertices)", 5), ("RP^3 (Kuehnel)", 2),
                      ("genus-3 surface", 7), ("T^3 (3x3x3 Freudenthal)", 3), ("S^3", 11))
      K = builtin(name)
      O = own_cohomology(K, p)
      R = O.reduction
      for d in 0:dimension(K)
        m = n_classes(O, d)
        m == 0 && continue
        M = random_invertible(rng, m, p)
        stored = [d == 0 ? linear_combination(M[:, j], O.reps[d + 1], p) :
                  FpKernel.add(linear_combination(M[:, j], O.reps[d + 1], p),
                               coboundary(K, d - 1, random_cochain(rng, K, d - 1, p), p), p)
                  for j in 1:m]
        reps = [dd == d ? stored : O.reps[dd + 1] for dd in 0:dimension(K)]
        S = stored_cohomology(R, reps, O.labels)
        @test is_basis(S)
        # coordinates of the stored classes in our basis are the columns of M ...
        @test hcat([coords(O, d, s) for s in stored]...) == M
        # ... and of our classes in the stored basis, the columns of M^{-1}
        C = hcat([coords(S, d, r) for r in O.reps[d + 1]]...)
        @test matmul(M, C, p) == I_(m)
        # unit vectors, also after adding coboundaries
        for j in 1:m
          e = [Int(k == j) for k in 1:m]
          @test coords(S, d, stored[j]) == e
          d > 0 && @test coords(S, d, FpKernel.add(stored[j],
                       coboundary(K, d - 1, random_cochain(rng, K, d - 1, p), p), p)) == e
        end
        # an integer cochain is reduced mod p on the way in
        @test coords(S, d, SparseVec(stored[1].idx, stored[1].val .+ p)) == [Int(k == 1) for k in 1:m]
        # a coboundary has coordinates 0
        d > 0 && @test coords(S, d, coboundary(K, d - 1, random_cochain(rng, K, d - 1, p), p)) == zeros(Int, m)
      end
    end
  end

  @testset "coords throws on a non-cocycle; dependence is detected" begin
    K = builtin("T^2 (7 vertices)")
    O = own_cohomology(K, 3)
    j = findfirst(j -> !is_cocycle(K, 1, SparseVec([j], [1]), 3), 1:n_faces(K, 1))
    @test !isnothing(j)
    @test_throws ArgumentError coords(O, 1, SparseVec([j], [1]))
    @test_throws ArgumentError coords(O, 1, FpKernel.add(O.reps[2][1], SparseVec([j], [2]), 3))
    @test_throws ArgumentError coords(O, 2, SparseVec([n_faces(K, 2) + 1], [1]))
    # a stored basis with a repeated class (modulo a coboundary)
    rng = SplitMix64(7)
    dup = FpKernel.add(O.reps[2][1], coboundary(K, 0, random_cochain(rng, K, 0, 3), 3), 3)
    S = stored_cohomology(O.reduction, [O.reps[1], [O.reps[2][1], dup], O.reps[3]], O.labels)
    @test !is_basis(S)
    @test S.bases[2].dependent == [2]
    # too few classes is not a basis either
    S1 = stored_cohomology(O.reduction, [O.reps[1], [O.reps[2][1]], O.reps[3]],
                           [O.labels[1], [O.labels[2][1]], O.labels[3]])
    @test !is_basis(S1) && isempty(S1.bases[2].dependent)
  end

  @testset "integral coboundary: the Bockstein's lift" begin
    # RP^2 over F_2: x lifts to Z with δx̃ ≡ 0 mod 2, and (δx̃)/2 is x² ≠ 0 (β x = x²)
    K = builtin("RP^2 (Kuehnel)")
    O = own_cohomology(K, 2)
    x = O.reps[2][1]
    δx = coboundary(K, 1, x, 0)
    @test !iszero(δx) && all(iseven, δx.val)
    @test coords(O, 2, reduce_mod(SparseVec(δx.idx, δx.val .÷ 2), 2)) == [1]
    # T^2 over F_2: H^*(T^2; Z) has no torsion, so the same recipe gives 0
    K = builtin("T^2 (7 vertices)")
    O = own_cohomology(K, 2)
    for z in O.reps[2]
      δz = coboundary(K, 1, z, 0)
      @test all(iseven, δz.val)
      @test coords(O, 2, reduce_mod(SparseVec(δz.idx, δz.val .÷ 2), 2)) == [0]
    end
  end

  @testset "sparse vectors and echelon bases" begin
    @test sparse_mod([3, 1, 3, 2], [1, 2, 2, 3], 3) == SparseVec([1], [2])
    @test sparse_mod([2, 1], [-1, 5], 0) == SparseVec([1, 2], [5, -1])
    v = SparseVec([2, 5, 9], [1, 2, 1])
    @test v[5] == 2 && v[4] == 0 && pivot(v) == 9 && pivot(SparseVec()) == 0
    @test axpy(2, v, v, 3) == SparseVec()
    @test dense(axpy(1, SparseVec([1], [1]), v, 3), 9) == [1, 1, 0, 0, 2, 0, 0, 0, 1]
    @test sparse_from_dense([0, 4, 3], 3) == SparseVec([2], [1])
    @test FpKernel.scale(2, v, 3) == SparseVec([2, 5, 9], [2, 1, 2])
    @test inv_mod(3, 7) == 5 && inv_mod(-1, 11) == 10
    @test_throws DomainError inv_mod(7, 7)
    @test_throws ArgumentError check_sparse(SparseVec([2, 1], [1, 1]), 3)
    @test_throws ArgumentError check_sparse(SparseVec([1], [3]), 3)
    E = Echelon(9, 3)
    @test add_reduced!(E, v) == 1 && E.cols[1].val[end] == 1
    w = SparseVec([1, 9], [1, 2])
    rw = reduce_vec(E, w)
    @test pivot(rw) == 5 && !in_span(E, w)
    add_reduced!(E, rw)
    @test in_span(E, axpy(2, v, w, 3)) && FpKernel.rank(E) == 2
    @test_throws ArgumentError add_reduced!(E, SparseVec())
    # integer input is reduced mod p before membership is decided
    E2 = Echelon(5, 3)
    add_reduced!(E2, SparseVec([1, 4], [1, 2]))
    @test in_span(E2, SparseVec([1, 4], [4, 5])) && in_span(E2, SparseVec([1, 2, 4], [1, 3, 2]))
    @test !in_span(E2, SparseVec([2], [1]))
    @test is_prime(11) && !is_prime(9) && !is_prime(1)
    @test_throws ArgumentError reduce_coboundaries(builtin("S^1"), 4)
  end

  @testset "non-canonical vectors are canonicalised; reductions throw rather than hang" begin
    rng = SplitMix64(4242)
    shuffled(v) = (perm = sortperm([next!(rng) for _ in v.idx]); SparseVec(v.idx[perm], v.val[perm]))
    # each entry x at i becomes (i, a) and (i, x - a + p): repeated indices,
    # values that are not residues, zeros among them
    function split_entries(v, p)
      idx, val = Int[], Int[]
      for (i, x) in zip(v.idx, v.val)
        a = randint(rng, p)
        push!(idx, i, i)
        push!(val, a, x - a + p)
      end
      return SparseVec(idx, val)
    end
    for (name, p) in (("T^2 (7 vertices)", 3), ("RP^3 (Kuehnel)", 2), ("genus-3 surface", 5),
                      ("T^3 (3x3x3 Freudenthal)", 7))
      K = builtin(name)
      O = own_cohomology(K, p)
      R = O.reduction
      for d in 0:dimension(K)
        m = n_classes(O, d)
        for _ in 1:6
          x = [randint(rng, p) for _ in 1:m]
          z = cochain(O, d, x)
          d > 0 && (z = FpKernel.add(z, coboundary(K, d - 1, random_cochain(rng, K, d - 1, p), p), p))
          for w in (shuffled(z), split_entries(z, p), shuffled(split_entries(z, p)))
            @test coords(O, d, w) == x
            @test reduce_vec(R.B[d + 1], w) == reduce_vec(R.B[d + 1], z)
            @test in_span(R.B[d + 1], w) == in_span(R.B[d + 1], z)
          end
          # a non-cocycle still throws ArgumentError when shuffled, never hangs
          if d < dimension(K)
            j = findfirst(j -> !is_cocycle(K, d, SparseVec([j], [1]), p), 1:n_faces(K, d))
            if !isnothing(j)
              bad = shuffled(FpKernel.add(z, SparseVec([j], [1]), p))
              @test_throws ArgumentError coords(O, d, bad)
            end
          end
        end
        # shuffled representatives give the same stored basis
        m == 0 && continue
        SBs = StoredBasis(R.B[d + 1], d, [shuffled(split_entries(z, p)) for z in O.reps[d + 1]])
        SB = O.bases[d + 1]
        @test SBs.cols == SB.cols && SBs.coef == SB.coef && SBs.dependent == SB.dependent
      end
    end
    # add_reduced! adds the canonical form, scaled to pivot entry 1
    E = Echelon(9, 3)
    @test add_reduced!(E, SparseVec([9, 2, 5, 9], [1, 1, 2, 1])) == 1
    @test E.cols[1] == SparseVec([2, 5, 9], [2, 1, 1]) && E.owner[9] == 1
    @test_throws ArgumentError add_reduced!(Echelon(9, 3), SparseVec([4, 4], [1, 2]))   # zero mod 3
    @test_throws ArgumentError coords(own_cohomology(builtin("S^1"), 3), 1, SparseVec([0], [1]))
    # Every reduction loop checks that its pivot drops. Feed one a vector that is
    # not canonical behind the entry points' backs (an unsorted echelon column,
    # or unsorted buffers): it throws at once instead of cycling forever.
    E2 = Echelon(9, 3)
    add_reduced!(E2, SparseVec([2], [1]))
    @test_throws ErrorException FpKernel._reduce_buffers!([5, 2], [1, 1], Int[], Int[], E2)
    Ebad = Echelon(9, 3)
    push!(Ebad.cols, SparseVec([5, 2], [1, 1]))
    Ebad.owner[2] = 1
    @test_throws ErrorException reduce_vec(Ebad, SparseVec([2], [1]))
    @test_throws ErrorException StoredBasis(Ebad, 1, [SparseVec([2], [1])])
    @test_throws ErrorException coords(StoredBasis(Ebad, 1, SparseVec[]), SparseVec([2], [1]))
  end

  @testset "record names and the JSON writer" begin
    @test record_stem("RP^2") == "RP_2_28dc0cdb"
    @test record_stem("S^2 x Poincare sphere") == "S_2_x_Poincare_sphere_66a0ff9f"
    @test record_stem("(S^2xS^1)#20") == "S_2xS_1_20_2ca34d01"
    @test record_prefix("RP^2"; kind = "homology") == "RP_2_28dc0cdb.homology."
    @test !startswith(record_prefix("Sigma_4 x S^1"), record_prefix("Sigma_4"))
    # Expected text produced by the main package's writer (src/records.jl,
    # `json_string`) on this sample: keys sorted, objects indented by two, arrays
    # inline, escapes, `nothing` as null, a trailing newline.
    sample = Dict{String,Any}(
      "schema" => "cohomology-tables/steenrod-record/1",
      "space" => "S^2 x Poincaré sphere",
      "status" => "computed",
      "ring_record" => Dict{String,Any}("file" => "RP_2_28dc0cdb.F2.json", "sha256" => "00ff"),
      "operations" => Any[
        Dict{String,Any}("op" => "Sq", "k" => 1,
                         "a" => Dict{String,Any}("degree" => 1, "index" => 1, "label" => "x1"),
                         "image_degree" => 2, "coefficients" => ["1"]),
        Dict{String,Any}("op" => "beta", "k" => nothing,
                         "a" => Dict{String,Any}("degree" => 2, "index" => 2, "label" => "y"),
                         "image_degree" => 3, "coefficients" => ["0", "2"])],
      "zero_by_degree" => Any[],
      "checks" => Dict{String,Any}(),
      "flags" => Any[true, false, nothing, -3, 0],
      "nested" => Any[Any[1, 2], Any[], Any["a\"b", "back\\slash", "line\nbreak\ttab", "ctl\u01"]],
      "f_vector" => [6, 15, 10],
    )
    expected = "{\n  \"checks\": {},\n  \"f_vector\": [6, 15, 10],\n  \"flags\": [true, false, null, -3, 0],\n  \"nested\": [[1, 2], [], [\"a\\\"b\", \"back\\\\slash\", \"line\\nbreak\\ttab\", \"ctl\\u0001\"]],\n  \"operations\": [{\n    \"a\": {\n      \"degree\": 1,\n      \"index\": 1,\n      \"label\": \"x1\"\n    },\n    \"coefficients\": [\"1\"],\n    \"image_degree\": 2,\n    \"k\": 1,\n    \"op\": \"Sq\"\n  }, {\n    \"a\": {\n      \"degree\": 2,\n      \"index\": 2,\n      \"label\": \"y\"\n    },\n    \"coefficients\": [\"0\", \"2\"],\n    \"image_degree\": 3,\n    \"k\": null,\n    \"op\": \"beta\"\n  }],\n  \"ring_record\": {\n    \"file\": \"RP_2_28dc0cdb.F2.json\",\n    \"sha256\": \"00ff\"\n  },\n  \"schema\": \"cohomology-tables/steenrod-record/1\",\n  \"space\": \"S^2 x Poincaré sphere\",\n  \"status\": \"computed\",\n  \"zero_by_degree\": []\n}\n"
    @test json_string(sample) == expected
    # atomic write: complete file, no temp file left behind
    dir = mktempdir()
    path = FpKernel._write_atomic(joinpath(dir, "x.json"), expected)
    @test read(path, String) == expected && readdir(dir) == ["x.json"]
    # re-serialising committed records reproduces their bytes
    if isdir(RECORDS)
      for f in ("RP_2_28dc0cdb.F2.json", "K3_54c41e04.F7.json", "S_3_1e95f725.F11.json",
                "RP_2_28dc0cdb.homology.Z.json")
        src = read(joinpath(RECORDS, f), String)
        @test json_string(plain(JSON3.read(src))) == src
      end
    else
      @warn "records/ not found: skipping the round trip of committed records"
      @test_skip false
    end
  end

  @testset "reading records" begin
    rec = read_ring_record(joinpath(RECORDS, "RP_2_28dc0cdb.F2.json"))
    @test rec.space == "RP^2" && rec.coefficients == "F_2" && coefficient_prime(rec) == 2
    @test rec.dimension == 2 && rec.f_vector == [6, 15, 10] && rec.labels == [["1"], ["x1"], ["x2"]]
    @test rec.structure_constants_complete && length(rec.structure_constants) == 6
    @test rec.sha256 == file_sha256(rec.path)
    @test rec.n_facets == 10 && rec.vertex_order_convention == WRITER_CONVENTION
    @test rec.canonicalization == WRITER_CANONICALIZATION && rec.topological_type == "real projective plane"
    # a committed record over the cap carries exactly the writer's note
    big = read_ring_record(joinpath(RECORDS, "HMT_32_4ef09bd5.F2.json"))
    @test !big.structure_constants_complete && isempty(big.structure_constants)
    @test sum(length, big.labels) == 63
    @test big.raw[:structure_constants_omitted_because] == writer_omitted_text(63) ==
          FpKernel.omitted_because_text(63)
    h = read_homology_record(joinpath(RECORDS, "RP_2_28dc0cdb.homology.Z.json"))
    @test h.groups == ["Z", "Z/2", "0"] && h.torsion == [String[], ["2"], String[]]
    @test parse_residue("10", 11) == 10
    for bad in ("11", "-1", "01", "", "1.0", " 1")
      @test_throws ArgumentError parse_residue(bad, 11)
    end
    @test_throws ArgumentError coefficient_prime("Z")
    @test_throws ArgumentError coefficient_prime("F_4")
  end

  @testset "the gate on synthetic records" begin
    for (name, p) in (("T^2 (7 vertices)", 3), ("T^2 (7 vertices)", 5), ("RP^3 (Kuehnel)", 2),
                      ("genus-3 surface", 11), ("T^3 (3x3x3 Freudenthal)", 3))
      K = builtin(name)
      rec = synthetic_record(K, p)
      r = gate_dict(K, rec, p)
      @test statuses(r) == [:pass, :pass, :pass, :pass]
      @test passed(r) && !isnothing(r.cohomology) && r.betti == own_cohomology(K, p).reduction.betti
    end
    K = builtin("T^2 (7 vertices)")
    p = 3
    base = synthetic_record(K, p)
    # 1: different facet bytes
    r = gate_dict(K, base, p; text = canonical_text(K) * "\n")
    @test statuses(r) == [:fail, :skipped, :skipped, :skipped] && isnothing(r.cohomology)
    r = gate_dict(K, base, p; text = canonical_text(builtin("T^2 (4x5 grid)")))
    @test statuses(r)[1] == :fail
    rec = deepcopy(base); rec["coefficients"] = "F_5"
    @test statuses(gate_dict(K, rec, p))[1] == :fail
    # 2: a representative that is not a cocycle (add the indicator of an edge)
    rec = deepcopy(base)
    terms = rec["cohomology"][2]["cocycle_representatives"][1]
    e = first(t for t in faces(K, 1) if !any(x -> x["face"] == t, terms))
    push!(terms, Dict{String,Any}("face" => e, "coefficient" => "1"))
    r = gate_dict(K, rec, p)
    @test statuses(r) == [:pass, :fail, :skipped, :skipped]
    @test occursin("not cocycles", r.checks[2].reason)
    rec = deepcopy(base); rec["cohomology"][2]["cocycle_representatives"][1][1]["face"] = [0, 99]
    @test statuses(gate_dict(K, rec, p))[2] == :fail
    # 3: a repeated class, and a missing one
    rec = deepcopy(base)
    reps = rec["cohomology"][2]["cocycle_representatives"]
    reps[2] = deepcopy(reps[1])
    r = gate_dict(K, rec, p)
    @test statuses(r) == [:pass, :pass, :fail, :skipped]
    @test occursin("depend", r.checks[3].reason)
    rec = deepcopy(base)
    blk = rec["cohomology"][2]
    pop!(blk["cocycle_representatives"]); pop!(blk["basis_labels"]); pop!(blk["invariant_factors"])
    rec["structure_constants"] = filter(x -> !((x["a"]["degree"] == 1 && x["a"]["index"] == 2) ||
                                               (x["b"]["degree"] == 1 && x["b"]["index"] == 2)),
                                        rec["structure_constants"])
    r = gate_dict(K, rec, p)
    @test statuses(r) == [:pass, :pass, :fail, :skipped] && occursin("dim H^1 = 2", r.checks[3].reason)
    # 4: a changed constant, an omitted non-zero one, a sign flip
    deg11(x) = x["a"]["degree"] == 1 && x["b"]["degree"] == 1
    rec = deepcopy(base)
    x = first(filter(deg11, rec["structure_constants"]))
    x["coefficients"] = [string(mod(parse(Int, x["coefficients"][1]) + 1, p))]
    @test statuses(gate_dict(K, rec, p)) == [:pass, :pass, :pass, :fail]
    rec = deepcopy(base)
    deleteat!(rec["structure_constants"], findfirst(deg11, rec["structure_constants"]))
    @test statuses(gate_dict(K, rec, p))[4] == :fail
    rec = deepcopy(base)
    for x in filter(deg11, rec["structure_constants"])
      x["coefficients"] = [string(mod(-parse(Int, c), p)) for c in x["coefficients"]]
    end
    r = gate_dict(K, rec, p)
    @test statuses(r)[4] == :fail
    @test occursin("stored = (-1)^(|a||b|) * ours", r.checks[4].reason)
    @test occursin("stored(a, b) = ours(b, a)", r.checks[4].reason)
    rec = deepcopy(base); rec["structure_constants"][1]["a"]["label"] = "nope"
    @test statuses(gate_dict(K, rec, p))[4] == :fail

    # 4, completeness: the flag is derived from the record (n_basis <= 40, as the
    # writer sets it), never trusted. T^2 has 1 + 2 + 1 = 4 basis classes, so
    # every way of calling its record incomplete is a forgery and fails.
    @test VERTEX_ORDER_CONVENTION == WRITER_CONVENTION && MAX_BASIS == WRITER_MAX_BASIS
    @test FpKernel.omitted_because_text(63) == writer_omitted_text(63)
    @test base["structure_constants_complete"] && !haskey(base, "structure_constants_omitted_because")
    forgeries = [
      "flag false, entries kept" => rec -> (rec["structure_constants_complete"] = false),
      "flag false, a non-zero entry dropped" =>
        rec -> (rec["structure_constants_complete"] = false;
                deleteat!(rec["structure_constants"], findfirst(deg11, rec["structure_constants"]))),
      "flag false, every entry dropped" =>
        rec -> (rec["structure_constants_complete"] = false; empty!(rec["structure_constants"])),
      "flag false, every entry dropped, the writer's note added" =>
        rec -> (rec["structure_constants_complete"] = false; empty!(rec["structure_constants"]);
                rec["structure_constants_omitted_because"] = writer_omitted_text(4)),
      "flag true, the writer's note added" =>
        rec -> (rec["structure_constants_omitted_because"] = writer_omitted_text(4)),
      "flag given as a string" => rec -> (rec["structure_constants_complete"] = "false"),
    ]
    for (what, forge!) in forgeries
      rec = deepcopy(base)
      forge!(rec)
      r = gate_dict(K, rec, p)
      @test !passed(r) && isnothing(r.cohomology)
      if what == "flag given as a string"            # a shape error: the reader refuses it
        @test statuses(r) == [:fail, :skipped, :skipped, :skipped]
      else
        @test statuses(r) == [:pass, :pass, :pass, :fail]
        @test occursin("4 basis classes", r.checks[4].reason) || occursin("<= max_basis = 40", r.checks[4].reason)
      end
    end
    rec = deepcopy(base); rec["structure_constants_complete"] = false
    @test occursin("structure_constants_complete is false, but the record has 4 basis classes",
                   gate_dict(K, rec, p).checks[4].reason)
    # A record over the cap: the complete graph K_11 has 1 + 45 = 46 classes, so
    # the writer (and synthetic_record) omits its products. Check 4 is vacuous
    # there, and only there; every inconsistency with the writer's rule fails.
    G = complex_from_facets(complete_graph_facets(11))
    @test own_cohomology(G, 3).reduction.betti == [1, 45]
    inc = synthetic_record(G, 3)
    @test !inc["structure_constants_complete"] && isempty(inc["structure_constants"])
    r = gate_dict(G, inc, 3)
    @test statuses(r) == [:pass, :pass, :pass, :vacuous] && passed(r) && !isnothing(r.cohomology)
    @test occursin("46 basis classes", r.checks[4].reason) && r.n_products == 0
    @test occursin("check 4 vacuous", gate_message(r))
    unit_entry = Dict{String,Any}("a" => _cls(0, 1), "b" => _cls(0, 1), "product_degree" => 0,
                                  "coefficients" => ["1"])
    for (what, forge!) in [
        "flag true" => rec -> (rec["structure_constants_complete"] = true),
        "flag true, note removed" =>
          rec -> (rec["structure_constants_complete"] = true; delete!(rec, "structure_constants_omitted_because")),
        "an entry stored" => rec -> push!(rec["structure_constants"], unit_entry),
        "note missing" => rec -> delete!(rec, "structure_constants_omitted_because"),
        "note with another count" => rec -> (rec["structure_constants_omitted_because"] = writer_omitted_text(45)),
        "note null" => rec -> (rec["structure_constants_omitted_because"] = nothing)]
      rec = deepcopy(inc)
      forge!(rec)
      r = gate_dict(G, rec, 3)
      @test statuses(r) == [:pass, :pass, :pass, :fail] && !passed(r)
    end

    # 1: the convention text is pinned verbatim, and n_facets is checked
    rec = deepcopy(base); rec["vertex_order_convention"] = replace(WRITER_CONVENTION, "ascending" => "DESCENDING")
    r = gate_dict(K, rec, p)
    @test statuses(r) == [:fail, :skipped, :skipped, :skipped]
    @test occursin("vertex_order_convention is", r.checks[1].reason)
    rec = deepcopy(base); delete!(rec, "vertex_order_convention")
    r = gate_dict(K, rec, p)
    @test statuses(r)[1] == :fail && startswith(r.checks[1].reason, "ring record unreadable: ")
    rec = deepcopy(base); rec["complex"]["n_facets"] += 1
    r = gate_dict(K, rec, p)
    @test statuses(r) == [:fail, :skipped, :skipped, :skipped]
    @test occursin("has 14 facets; the record's complex.n_facets says 15", r.checks[1].reason)

    # 1: complex.canonicalization is pinned verbatim, and complex has exactly the
    # writer's keys, each once: Stage 3 copies complex into every Steenrod
    # record, so nothing in it may go unverified
    @test CANONICALIZATION == WRITER_CANONICALIZATION
    @test collect(FpKernel.COMPLEX_KEYS) == WRITER_COMPLEX_KEYS == sort(collect(keys(base["complex"])))
    for v in ("cohomology-tables/canonical-facets/999", WRITER_CANONICALIZATION * " ", "")
      rec = deepcopy(base); rec["complex"]["canonicalization"] = v
      r = gate_dict(K, rec, p)
      @test statuses(r) == [:fail, :skipped, :skipped, :skipped] && isnothing(r.cohomology)
      @test occursin("complex.canonicalization is $(repr(v)), expected exactly", r.checks[1].reason)
    end
    for (forge!, why) in ((rec -> delete!(rec["complex"], "canonicalization"), "complex has no \"canonicalization\""),
                          (rec -> (rec["complex"]["canonicalization"] = nothing),
                           "complex.canonicalization is not a string: nothing"),
                          (rec -> (rec["complex"]["canonicalization"] = 1), "complex.canonicalization is not a string: 1"))
      rec = deepcopy(base); forge!(rec)
      r = gate_dict(K, rec, p)
      @test statuses(r) == [:fail, :skipped, :skipped, :skipped]
      @test startswith(r.checks[1].reason, "ring record unreadable: ") && occursin(why, r.checks[1].reason)
    end
    # an extra key, such as a facet list, would ride into every Steenrod record
    for (k, v) in ("facets" => [collect(f) for f in K.facets], "note" => "x", "n_faces" => sum(f_vector(K)))
      rec = deepcopy(base); rec["complex"][k] = v
      r = gate_dict(K, rec, p)
      @test statuses(r) == [:fail, :skipped, :skipped, :skipped]
      @test occursin("complex has the keys [$(join(sort(vcat(WRITER_COMPLEX_KEYS, k)), ", "))]",
                     r.checks[1].reason)
    end
    # a repeated key, anywhere in the record, is refused: JSON3 keeps both
    # occurrences and reads the last (the writer's text here), so the other would
    # be bytes no check reads, under the SHA-256 a Steenrod record binds
    good = "\"canonicalization\": \"$WRITER_CANONICALIZATION\""
    btext = json_string(base)
    text = replace(btext, good => "\"canonicalization\": \"cohomology-tables/canonical-facets/999\",\n    " * good;
                   count = 1)
    @test count(good, text) == 1 && count("canonical-facets/999", text) == 1
    dup = joinpath(mktempdir(), "dup.F3.json")
    write(dup, text)
    @test_throws ArgumentError read_ring_record(dup)
    r = gate(prepare_text(canonical_text(K)), dup, p)
    @test statuses(r) == [:fail, :skipped, :skipped, :skipped]
    @test startswith(r.checks[1].reason, "ring record unreadable: ") &&
          occursin("dup.F3.json.complex repeats the key \"canonicalization\"", r.checks[1].reason)
    for (key, where) in (("topological_type", "dup.F3.json repeats"),
                         ("label", "dup.F3.json.structure_constants[0].a repeats"),
                         ("dimension", "dup.F3.json.complex repeats"))
      @test occursin("\"$key\":", btext)
      write(dup, replace(btext, "\"$key\":" => "\"$key\": \"x\", \"$key\":"; count = 1))
      r = gate(prepare_text(canonical_text(K)), dup, p)
      @test statuses(r) == [:fail, :skipped, :skipped, :skipped]
      @test startswith(r.checks[1].reason, "ring record unreadable: ") &&
            occursin("$where the key \"$key\"", r.checks[1].reason)
    end
    write(dup, btext)                     # the same record, each key once, passes
    @test passed(gate(prepare_text(canonical_text(K)), dup, p))
    # topological_type, which Stage 3 copies too, must be a string
    for (forge!, why) in ((rec -> delete!(rec, "topological_type"), "has no \"topological_type\""),
                          (rec -> (rec["topological_type"] = nothing), "topological_type is not a string: nothing"))
      rec = deepcopy(base); forge!(rec)
      r = gate_dict(K, rec, p)
      @test statuses(r) == [:fail, :skipped, :skipped, :skipped]
      @test startswith(r.checks[1].reason, "ring record unreadable: ") && occursin(why, r.checks[1].reason)
    end

    # 1: the facet bytes are hashed and compared, with the record's hash and the
    # index's, before they are parsed. A single 30-vertex facet would expand into
    # 2^30 faces; it is never parsed unless a record vouches for its hash, and
    # then the expansion guard refuses it at once.
    absurd = join(0:29, ",")
    path3 = joinpath(mktempdir(), "synthetic.F3.json")
    write(path3, json_string(base))
    P = prepare_text(absurd; label = "absurd.txt")
    r = gate(P, path3, 3)
    @test statuses(r) == [:fail, :skipped, :skipped, :skipped] && occursin("the ring record says", r.checks[1].reason)
    @test !P.parsed && isnothing(P.complex) && isempty(P.error)
    forged = deepcopy(base); forged["complex"]["facets_sha256"] = sha256_hex(absurd)
    r = gate_dict(K, forged, p; text = absurd)
    @test statuses(r)[1] == :fail
    @test occursin("hash matches but facet file", r.checks[1].reason) && occursin("has 30 vertices", r.checks[1].reason)
    P = prepare_text(canonical_text(K); label = "T2.txt")
    r = gate(P, path3, 3; expected_sha = "0"^64)        # the index disagrees: not parsed either
    @test statuses(r)[1] == :fail && occursin("the index says", r.checks[1].reason) && !P.parsed
    r = gate(P, path3, 3; expected_sha = sha256_hex(canonical_text(K)))
    @test passed(r) && P.parsed && P.complex isa SimplicialComplex
    K1 = P.complex
    path5 = joinpath(mktempdir(), "synthetic.F5.json")
    write(path5, json_string(synthetic_record(K, 5)))
    @test passed(gate(P, path5, 5)) && P.complex === K1   # parsed once, shared by the primes
    @test parsed_complex(P) === K1

    # messages: a bad residue names its entry; no doubled exception prefixes;
    # an unreadable record says so
    rec = deepcopy(base)
    first(filter(deg11, rec["structure_constants"]))["coefficients"] = ["7"]
    r = gate_dict(K, rec, p)
    @test statuses(r) == [:pass, :pass, :pass, :fail]
    @test occursin(r"structure_constants\[\d+\] \(c1_\d·c1_\d\)\.coefficients\[1\]: \"7\" is not a residue in 0:2",
                   r.checks[4].reason)
    rec = deepcopy(base); rec["cohomology"][2]["cocycle_representatives"][1][1]["coefficient"] = "5"
    r = gate_dict(K, rec, p)
    @test statuses(r) == [:pass, :fail, :skipped, :skipped]
    @test occursin("\"5\" is not a residue in 0:2", r.checks[2].reason)
    @test count("ArgumentError", r.checks[2].reason) == 1
    broken = joinpath(mktempdir(), "broken.F3.json")
    write(broken, json_string(base)[1:200])
    r = gate(prepare_text(canonical_text(K)), broken, 3)
    @test statuses(r) == [:fail, :skipped, :skipped, :skipped]
    @test startswith(r.checks[1].reason, "ring record unreadable: ")
    rec = deepcopy(base)
    blk = rec["cohomology"][2]
    blk["cocycle_representatives"] = Any["not a list", blk["cocycle_representatives"][2:end]...]
    r = gate_dict(K, rec, p)
    @test statuses(r)[1] == :fail && startswith(r.checks[1].reason, "ring record unreadable: ")

    # Ctrl-C is never turned into a failed check: not by the record reader's
    # handler, the facet reader's, a check's, or a residue's
    @test_throws InterruptException gate(prepare_text(canonical_text(K)), InterruptingPath(), 3)
    @test_throws InterruptException prepare_complex(InterruptingPath())
    @test_throws InterruptException (try throw(InterruptException()) catch err; FpKernel._exception(err) end)
    @test FpKernel._exception(ErrorException("boom")).status === :fail
    @test_throws InterruptException FpKernel._named_residue(InterruptingPath(), 3, "x")
    @test_throws InterruptException parse_residue(InterruptingPath(), 3)

    # timing: seconds are net of JIT compilation where Julia reports it (1.11+).
    # The first call of a freshly defined, long function is mostly compilation.
    v, s = FpKernel.timed_net(() -> 1 + 1)
    @test v == 2 && s >= 0
    if hasproperty(@timed(nothing), :compile_time)
      h = Core.eval(Module(), :(function (x) $(Expr(:block, [:(x = x * 3 + $i) for i in 1:6000]...)); x end))
      t0 = time()
      _, s = FpKernel.timed_net(() -> Base.invokelatest(h, 1))
      wall = time() - t0
      @test s <= wall && (wall < 0.05 || s < wall / 4)
    end
    @test r.seconds >= 0

    # a missing record, and an unreadable facet file, fail check 1 without throwing
    r = gate(prepare_text(canonical_text(K)), joinpath(mktempdir(), "missing.F3.json"), 3)
    @test statuses(r) == [:fail, :skipped, :skipped, :skipped]
    @test startswith(r.checks[1].reason, "ring record unreadable: ")
    P = prepare_complex(joinpath(mktempdir(), "missing.txt"))
    @test !isempty(P.error) && isnothing(P.complex) && isempty(P.sha256)
    r = gate(P, path3, 3)
    @test statuses(r) == [:fail, :skipped, :skipped, :skipped] && occursin("cannot read facet file", r.checks[1].reason)
    # the report row
    row = gate_report_row(r)
    @test length(row) == length(GATE_REPORT_HEADER) && row[4:7] == ["fail", "skipped", "skipped", "skipped"]
    @test !any(c -> occursin('\t', c) || occursin('\n', c), row)
  end

  @testset "a facet file is hashed as a stream and loaded only to be parsed" begin
    K = builtin("T^2 (7 vertices)")
    p = 3
    text = canonical_text(K)
    dir = mktempdir()
    rpath = joinpath(dir, "synthetic.F3.json")
    write(rpath, json_string(synthetic_record(K, p)))
    fpath = joinpath(dir, "T2.txt")
    write(fpath, text)
    P = prepare_complex(fpath)
    @test P.sha256 == file_sha256(fpath) == sha256_hex(text) && P.nbytes == ncodeunits(text)
    @test isnothing(P.bytes) && !P.parsed && isempty(P.error)      # hashed, not held
    r = gate(P, rpath, p)
    @test passed(r) && P.parsed && canonical_text(P.complex) == text && isnothing(P.bytes)
    # the streamed hash is the hash of the bytes, across chunk boundaries
    for n in (0, 1, 2^16 - 1, 2^16, 2^16 + 1, 3 * 2^16 + 7)
      b = [UInt8('0' + mod(i, 10)) for i in 1:n]
      f = joinpath(dir, "chunks$n.txt")
      write(f, b)
      @test FpKernel._stream_sha256(f) == (sha256_hex(b), n)
    end
    # bytes that changed after they were hashed are refused, never parsed: the
    # same length (a broken line, or another valid triangulation of T^2 with the
    # same f-vector, which would pass every other part of check 1), longer,
    # shorter; and a file that is gone
    swapped = canonical_text(complex_from_facets([[v == 0 ? 1 : v == 1 ? 0 : v for v in f]
                                                  for f in torus7_facets()]))
    @test swapped != text && ncodeunits(swapped) == ncodeunits(text)
    @test f_vector(parse_complex(swapped)) == f_vector(K)
    for (change, why) in ((f -> write(f, "1" * text[2:end]), "changed after it was hashed"),
                          (f -> write(f, swapped), "changed after it was hashed"),
                          (f -> write(f, text * "\n7"), "changed after it was hashed"),
                          (f -> write(f, text[1:(end - 1)]), "changed after it was hashed"),
                          (f -> rm(f), "cannot read facet file"))
      write(fpath, text)
      P = prepare_complex(fpath)
      change(fpath)
      r = gate(P, rpath, p)
      @test statuses(r) == [:fail, :skipped, :skipped, :skipped] && isnothing(P.complex) && P.parsed
      @test startswith(r.checks[1].reason, "hash matches but ") && occursin(why, r.checks[1].reason)
    end
    # only a regular file is read (a directory would read as an empty file)
    for (path, why) in ((dir, "not a regular file"), (joinpath(dir, "absent.txt"), "no such file"))
      Pd = prepare_complex(path)
      @test isempty(Pd.sha256) && startswith(Pd.error, "cannot read facet file") && occursin(why, Pd.error)
      @test statuses(gate(Pd, rpath, p)) == [:fail, :skipped, :skipped, :skipped]
    end
    # a FIFO is refused without blocking, also when it replaces the file after
    # hashing (the opened file itself must be regular). In a child process, so
    # that a regression blocks the child, killed after two minutes, not the suite.
    if Sys.isunix()
      fifo_case = """
      using FpKernel
      f, g = ARGS
      mkfifo(path) = ccall(:mkfifo, Cint, (Cstring, Base.Cmode_t), path, 0o600) == 0 || error("mkfifo failed")
      mkfifo(g)
      Pg = prepare_complex(g)
      P = prepare_complex(f)
      rm(f)
      mkfifo(f)
      K = FpKernel.parsed_complex(P)
      print(Pg.error, "\\n", isnothing(K) ? P.error : "PARSED")
      """
      write(fpath, text)
      gpath = joinpath(dir, "fifo.txt")
      out = Pipe()
      cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(joinpath(REPO, "FpKernel")) -e $fifo_case $fpath $gpath`
      proc = run(pipeline(cmd; stdout = out, stderr = devnull); wait = false)
      close(out.in)
      done = timedwait(() -> process_exited(proc), 120.0) === :ok
      done || kill(proc)
      lines = done ? split(read(out, String), '\n') : String[]
      @test done && success(proc) && length(lines) == 2
      if length(lines) == 2
        @test startswith(lines[1], "cannot read facet file") && occursin("not a regular file", lines[1])
        @test startswith(lines[2], "cannot read facet file") && occursin("again to parse it: not a regular file", lines[2])
      end
      rm(fpath; force = true)
      rm(gpath; force = true)
    end
    # a large file that no record vouches for is streamed, never held in
    # memory: hashing 10 MB allocates the 64 KiB chunk buffer, not the file
    big = joinpath(dir, "big.txt")
    write(big, repeat("0,1,2,3,4,5,6,7,8,9\n", 2^19))
    a = @allocated prepare_complex(big)
    Pbig = prepare_complex(big)
    @test a < 2^20 && Pbig.nbytes == filesize(big) == 20 * 2^19 && Pbig.sha256 == file_sha256(big)
    r = gate(Pbig, rpath, p)
    @test statuses(r) == [:fail, :skipped, :skipped, :skipped] && occursin("the ring record says", r.checks[1].reason)
    @test !Pbig.parsed && isnothing(Pbig.bytes) && isnothing(Pbig.complex)
  end

  @testset "the gate on committed records: S^0..S^6 and the point" begin
    if isdir(RECORDS)
      for (name, text) in vcat(["S^$n" => sphere_text(n) for n in 0:6], ["point" => "0"])
        stem = record_stem(name)
        P = prepare_text(text; label = "$stem.txt")
        for p in PRIMES
          r = gate(P, ring_record_path(RECORDS, stem, p), p; stem = stem, space = name)
          @test passed(r)
          passed(r) || @info "gate failed" name p gate_message(r)
        end
      end
    else
      @warn "records/ not found: SKIPPING the gate on committed sphere records"
      @test_skip false
    end
  end

  @testset "the driver: index hashes, the summary line, exit codes" begin
    if isdir(RECORDS)
      dir = mktempdir()
      cache = joinpath(dir, "cache")
      mkpath(cache)
      report = joinpath(dir, "report.tsv")
      hdr = "space\tstem\theavy\thas_ring_records\tfacets_sha256\n"
      args(only, records) = ["--gate-only", "--only", only, "--cache", cache, "--records", records,
                             "--report", report]
      # S^2 built in code: its canonical text hashes to the committed records'
      stem, text = record_stem("S^2"), sphere_text(2)
      write(joinpath(cache, "$stem.txt"), text)
      sha = sha256_hex(text)
      # (a row without ring records may leave its hash blank)
      write(joinpath(cache, "index.tsv"), hdr * "S^2\t$stem\tfalse\ttrue\t$sha\nPG64\tPG64_0\ttrue\tfalse\t\n")
      code, out = run_driver(args("S^2", RECORDS))
      @test code == 0
      @test occursin("gate: 5 (space, p) pairs, 5 passed (0 with check 4 vacuous), 0 failed", out)
      @test countlines(report) == 6
      # every row with ring records needs a 64-digit lowercase hex facets_sha256
      for bad in ("", uppercase(sha), sha[1:63], sha * "0", "g" * sha[2:end], " " * sha[2:end])
        write(joinpath(cache, "index.tsv"), hdr * "S^2\t$stem\tfalse\ttrue\t$bad\n")
        code, out = run_driver(args("S^2", RECORDS))
        @test code == 2 && occursin("is not 64 lowercase hex digits", out)
      end
      @test_throws ArgumentError DriverUnderTest.read_index(joinpath(cache, "index.tsv"))
      # the headline counts vacuous pairs separately: K_11 (46 classes) is over
      # the cap at every prime, and a forged flag at one prime fails that pair
      G = complex_from_facets(complete_graph_facets(11))
      gtext = canonical_text(G)
      recdir = joinpath(dir, "records")
      mkpath(recdir)
      write(joinpath(cache, "K11_00000000.txt"), gtext)
      # the untimed warm-up pair is the selected row with the largest facet file
      # (K_11's 55 edges here, not S^2's 4 triangles), whatever the row order
      IR = DriverUnderTest.IndexRow
      wrows = [IR("S^2", stem, false, true, sha), IR("synthetic", "K11_00000000", false, true, sha256_hex(gtext))]
      @test filesize(joinpath(cache, "K11_00000000.txt")) > filesize(joinpath(cache, "$stem.txt"))
      @test DriverUnderTest.warmup_row(cache, wrows).stem == DriverUnderTest.warmup_row(cache, reverse(wrows)).stem ==
            "K11_00000000"
      # ... among the files whose bytes the index vouches for: a larger file that
      # fails check 1 would compile almost nothing
      write(joinpath(cache, "BIG_00000000.txt"), gtext * gtext)
      brow = IR("bogus", "BIG_00000000", false, true, sha256_hex(gtext))
      @test DriverUnderTest.warmup_row(cache, vcat(wrows, [brow])).stem ==
            DriverUnderTest.warmup_row(cache, vcat([brow], wrows)).stem == "K11_00000000"
      rm(joinpath(cache, "BIG_00000000.txt"))
      for p in PRIMES
        write(joinpath(recdir, "K11_00000000.F$p.json"), json_string(synthetic_record(G, p)))
      end
      write(joinpath(cache, "index.tsv"), hdr * "synthetic\tK11_00000000\tfalse\ttrue\t$(sha256_hex(gtext))\n")
      code, out = run_driver(args("synthetic", recdir))
      @test code == 0 && occursin("gate: 5 (space, p) pairs, 5 passed (5 with check 4 vacuous), 0 failed", out)
      forged = synthetic_record(G, 3)
      forged["structure_constants_complete"] = true
      write(joinpath(recdir, "K11_00000000.F3.json"), json_string(forged))
      code, out = run_driver(args("synthetic", recdir))
      @test code == 1 && occursin("gate: 5 (space, p) pairs, 4 passed (4 with check 4 vacuous), 1 failed", out)
      @test occursin("46 basis classes", out)
    else
      @warn "records/ not found: SKIPPING the driver tests"
      @test_skip false
    end
  end

  @testset "the gate on catalogue complexes (cache/canonical)" begin
    index = joinpath(CACHE, "index.tsv")
    if isfile(index)
      rows = [split(l, '\t') for l in readlines(index)[2:end] if !isempty(l)]
      hdr = split(readline(index), '\t')
      col(n) = findfirst(==(n), hdr)
      for space in ("RP^2", "T^2", "Klein bottle", "CP^2", "RP^3", "K3", "L(3,1)", "HP^2")
        row = findfirst(r -> r[col("space")] == space, rows)
        # an index that exists must cover these spaces: a missing one is a
        # failure, not silently less coverage
        @test !isnothing(row)
        isnothing(row) && continue
        stem = rows[row][col("stem")]
        P = prepare_complex(joinpath(CACHE, "$stem.txt"))
        for p in PRIMES
          r = gate(P, ring_record_path(RECORDS, stem, p), p; stem = stem, space = space)
          @test passed(r)
          passed(r) || @info "gate failed" space p gate_message(r)
        end
      end
    else
      @warn "cache/canonical/index.tsv not found: SKIPPING the gate on catalogue complexes " *
            "(run scripts/export_facets.jl in the main environment to create it)"
      @test_skip false
    end
  end

  @testset "the gate on all 990 catalogue pairs: check 4 is vacuous on exactly the 22 known ones" begin
    index = joinpath(CACHE, "index.tsv")
    if isfile(index)
      hdr = split(readline(index), '\t')
      col(n) = findfirst(==(n), hdr)
      rows = [split(l, '\t') for l in readlines(index)[2:end] if !isempty(l)]
      rows = filter(r -> r[col("has_ring_records")] == "true", rows)
      @test length(rows) == 198
      @test issubset(Set(first.(EXPECTED_VACUOUS)), Set(r[col("stem")] for r in rows))
      vacuous, failed, npairs = Set{Tuple{String,Int}}(), String[], 0
      for row in rows
        stem, space = String(row[col("stem")]), String(row[col("space")])
        P = prepare_complex(joinpath(CACHE, "$stem.txt"))
        for p in PRIMES
          r = gate(P, ring_record_path(RECORDS, stem, p), p; stem = stem, space = space,
                   expected_sha = row[col("facets_sha256")])
          npairs += 1
          passed(r) || push!(failed, "$stem p=$p: $(gate_message(r))")
          r.checks[4].status === :vacuous && push!(vacuous, (stem, p))
        end
      end
      @test npairs == 990
      @test isempty(failed)
      isempty(failed) || @info "gate failures" failed
      # the derived rule (n_basis > 40) reproduces the known incomplete set exactly
      @test vacuous == EXPECTED_VACUOUS
      @test length(vacuous) == 22
    else
      @warn "cache/canonical/index.tsv not found: SKIPPING the gate on all catalogue pairs " *
            "(run scripts/export_facets.jl in the main environment to create it)"
      @test_skip false
    end
  end
end
