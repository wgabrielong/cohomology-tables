#=
Shared setup and helpers for FpKernel's tests: paths, built-in complexes, small
matrix helpers mod p, synthetic ring records, and the driver loaded in-process.
runtests.jl includes this once; a test file run on its own includes it with

    isdefined(Main, :FPKERNEL_TEST_HELPERS) || include(joinpath(@__DIR__, "helpers.jl"))
=#

const FPKERNEL_TEST_HELPERS = true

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

# scripts/steenrod_manifest.jl (MANIFEST.tsv's Steenrod columns), loaded the same
# way: its functions and `main` in-process, without the call to exit.
module ManifestUnderTest
const FPKERNEL_MANIFEST_INCLUDED = true
include(joinpath(@__DIR__, "..", "..", "scripts", "steenrod_manifest.jl"))
end

"Run steenrod_manifest.jl's `main(args)` in-process; return its exit code and everything it printed."
function run_manifest(args::Vector{String})
  out = tempname()
  code = open(out, "w") do io
    redirect_stdout(io) do
      redirect_stderr(io) do
        ManifestUnderTest.main(args)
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
