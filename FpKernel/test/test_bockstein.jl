#=
Tests of bockstein.jl: the Bockstein β by the integral lift, every p.

    julia --project=FpKernel FpKernel/test/test_bockstein.jl     # on its own
    (or included by runtests.jl, inside its top-level testset)

Everything up to the catalogue testsets uses complexes built in code: Kühnel's
RP^2 and RP^3, the 7-vertex torus, Moore spaces M(Z/m,1) (a disk whose boundary
wraps m times around a triangle), a suspension, products (the staircase
triangulation) and disjoint unions. The cochain identities of the header of
bockstein.jl are checked exactly, as equalities of sparse vectors. The last
three testsets read cache/canonical/ (scripts/export_facets.jl writes it, git
ignores it) and the committed records; without the cache they are skipped with
a warning, never silently passed.
=#

isdefined(Main, :FPKERNEL_TEST_HELPERS) || include(joinpath(@__DIR__, "helpers.jl"))

### -------------------------------------------------------------------------
### Complexes built in code (b_ prefix: shared namespace with the other tests)
### -------------------------------------------------------------------------

"""
The Moore space M(Z/m, 1): a disk whose boundary, m·k edges long, wraps m times
around the k-gon c_0..c_{k-1}. Centre o, a ring a_0..a_{mk−1}, and the annulus
between the ring and the boundary (b_j = c_{j mod k}). H_1 = Z/m, H_2 = 0.
"""
function b_moore_facets(m::Int; k::Int = 3)
  c(i) = mod(i, k)
  a(j) = k + mod(j, m * k)
  o = k + m * k
  F = Vector{Int}[]
  for j in 0:(m * k - 1)
    push!(F, [o, a(j), a(j + 1)])
    push!(F, [a(j), a(j + 1), c(j)])
    push!(F, [a(j + 1), c(j), c(j + 1)])
  end
  return F
end

"ΣK = K ∪ K*a ∪ K*b, the cone points a < b after every vertex of K."
function b_suspension_facets(F)
  nv = maximum(maximum, F) + 1
  return vcat([[f; nv] for f in F], [[f; nv + 1] for f in F])
end

"""
K × L for ordered complexes (vertices ordered by label): for every pair of facets
(f, g), the maximal chains of f × g in the product order (the staircase
triangulation, C(a+b, a) simplices for an a-face times a b-face).
"""
function b_product_facets(F, G)
  nG = maximum(maximum, G) + 1
  out = Vector{Vector{Int}}()
  for f0 in F, g0 in G
    f, g = sort(f0), sort(g0)
    a, b = length(f) - 1, length(g) - 1
    for mask in 0:((1 << (a + b)) - 1)
      count_ones(mask) == a || continue
      i, j = 1, 1
      σ = [f[1] * nG + g[1]]
      for s in 0:(a + b - 1)
        (mask >> s) & 1 == 1 ? (i += 1) : (j += 1)
        push!(σ, f[i] * nG + g[j])
      end
      push!(out, σ)
    end
  end
  return out
end

"The disjoint union of facet lists, relabelled apart."
function b_disjoint_facets(Fs...)
  out, off = Vector{Vector{Int}}(), 0
  for F in Fs
    lo, hi = minimum(minimum, F), maximum(maximum, F)
    append!(out, [[v - lo + off for v in f] for f in F])
    off += hi - lo + 1
  end
  return out
end

"""
(name, facets, torsion of H_*(K; Z) as (degree, m) for each summand Z/m), for
the built complexes; Künneth gives the products' torsion: for X = Y = M(Z/m,1),
H_1 = (Z/m)^2, H_2 = Z/m ⊗ Z/m, H_3 = Tor(Z/m, Z/m).
"""
function b_built_complexes()
  rp2, rp3, m3 = kuehnel_rp_facets(2), kuehnel_rp_facets(3), b_moore_facets(3)
  return [
    ("RP^2 (Kuehnel)", rp2, [(1, 2)]),
    ("RP^3 (Kuehnel)", rp3, [(1, 2)]),
    ("T^2 (7 vertices)", torus7_facets(), Tuple{Int,Int}[]),
    ("M(Z/3,1)", m3, [(1, 3)]),
    ("M(Z/4,1)", b_moore_facets(4), [(1, 4)]),
    ("M(Z/6,1)", b_moore_facets(6), [(1, 6)]),
    ("M(Z/9,1)", b_moore_facets(9), [(1, 9)]),
    ("ΣM(Z/5,1) = M(Z/5,2)", b_suspension_facets(b_moore_facets(5)), [(2, 5)]),
    ("RP^2 x RP^2", b_product_facets(rp2, rp2), [(1, 2), (1, 2), (2, 2), (3, 2)]),
    ("M(Z/3,1) x M(Z/3,1)", b_product_facets(m3, m3), [(1, 3), (1, 3), (2, 3), (3, 3)]),
  ]
end

### -------------------------------------------------------------------------
### Small helpers
### -------------------------------------------------------------------------

"v_p(m) for an integer m ≥ 1."
function b_vp(m::Integer, p::Integer)
  v = 0
  while m % p == 0
    m ÷= p
    v += 1
  end
  return v
end

"The rank of an integer matrix mod p, by FpKernel's echelon bases (Stage 2 API)."
function b_rank(M::AbstractMatrix{<:Integer}, p::Integer)
  E = Echelon(size(M, 1), p)
  for j in axes(M, 2)
    v = reduce_vec(E, sparse_from_dense(M[:, j], p))
    iszero(v) || add_reduced!(E, v)
  end
  return FpKernel.rank(E)
end

"A random degree-n cocycle: a random combination c of the stored classes plus a random coboundary."
function b_random_cocycle(rng, S, n)
  K, p = S.K, S.p
  c = [randint(rng, p) for _ in 1:n_classes(S, n)]
  z = cochain(S, n, c)
  n >= 1 && (z = FpKernel.add(z, coboundary(K, n - 1, random_cochain(rng, K, n - 1, p), p), p))
  return z, c
end

"A random integer d-cochain with values in -r:r, on about a third of the d-faces."
function b_random_integer_cochain(rng, K, d, r)
  idx = Int[i for i in 1:n_faces(K, d) if randint(rng, 3) == 0]
  return sparse_mod(idx, Int[randint(rng, 2r + 1) - r for _ in idx], 0)
end

"β(βz) on cochains, from the header's formula: A = residue lift of z, B = δA/p, C = ⌊B/p⌋; −δC mod p."
function b_double_bockstein_formula(K, n, z, p)
  dA = coboundary(K, n, z, 0)
  all(v -> rem(v, p) == 0, dA.val) || error("δA is not divisible by p: z is not a cocycle")
  C = sparse_mod(dA.idx, fld.(div.(dA.val, p), p), 0)
  dC = coboundary(K, n + 1, C, 0)
  return sparse_mod(dC.idx, -dC.val, p)
end

"β(δw) on cochains (w of degree n − 1), from the header's formula: W = residue lift of w, E = ⌊δW/p⌋; −δE mod p."
function b_coboundary_bockstein_formula(K, n, w, p)
  dW = coboundary(K, n - 1, w, 0)
  E = sparse_mod(dW.idx, fld.(dW.val, p), 0)
  dE = coboundary(K, n, E, 0)
  return sparse_mod(dE.idx, -dE.val, p)
end

"The suspension of a d-cochain z of K: σz(τ ∪ {a}) = z(τ), a the first cone point of ΣK."
function b_suspend(K, ΣK, d, z, a, p)
  idx = Int[]
  for j in z.idx
    s = face_index(ΣK, d + 1, [face(K, d, j); a])
    s > 0 || error("$(face(K, d, j)) * a is not a face of the suspension")
    push!(idx, s)
  end
  return sparse_mod(idx, z.val, p)
end

"The basis change T with T[:, j] = coordinates of S's j-th degree-d class in O's basis."
function b_basis_change(O, S, d)
  T = zeros(Int, n_classes(O, d), n_classes(S, d))
  for j in 1:n_classes(S, d)
    T[:, j] = coords(O, d, S.reps[d + 1][j])
  end
  return T
end

"The rows of cache/canonical/index.tsv, or `nothing` without the cache."
function b_index_rows()
  index = joinpath(CACHE, "index.tsv")
  isfile(index) || return nothing
  lines = readlines(index)
  hdr = split(lines[1], '\t')
  function col(name)
    c = findfirst(==(name), hdr)
    c === nothing && error("$index has no column \"$name\"")
    return c
  end
  rows = NamedTuple{(:space, :stem, :has, :sha),Tuple{String,String,Bool,String}}[]
  for l in lines[2:end]
    isempty(l) && continue
    r = split(l, '\t')
    push!(rows, (space = String(r[col("space")]), stem = String(r[col("stem")]),
                 has = r[col("has_ring_records")] == "true", sha = String(r[col("facets_sha256")])))
  end
  return rows
end

b_gate(P, row, p) = gate(P, ring_record_path(RECORDS, row.stem, p), p; stem = row.stem,
                         space = row.space, expected_sha = row.sha)

### -------------------------------------------------------------------------

@testset "Bockstein β (integral lift)" begin

  @testset "the test helpers: rank mod p, built Moore spaces" begin
    @test b_rank([1 1; 1 1], 2) == 1
    @test b_rank([1 2; 2 1], 3) == 1 && b_rank([1 2; 2 1], 5) == 2
    @test b_rank(zeros(Int, 0, 3), 7) == 0 && b_rank(zeros(Int, 2, 0), 7) == 0
    for m in (2, 3, 4, 6, 9), p in (2, 3, 5)
      @test betti_numbers(complex_from_facets(b_moore_facets(m)), p) == (m % p == 0 ? [1, 1, 1] : [1, 0, 0])
    end
    @test betti_numbers(complex_from_facets(b_moore_facets(1)), 2) == [1, 0, 0]   # m = 1: a disk
  end

  @testset "API shape, fast paths and failures" begin
    K = builtin("RP^3 (Kuehnel)")
    D = dimension(K)
    for p in (2, 3)
      S = own_cohomology(K, p)
      for n in 0:(D + 2)
        M = FpKernel.bockstein_matrix(S, n)
        @test M isa Matrix{Int}
        @test size(M) == (n_classes(S, n + 1), n_classes(S, n))
        @test all(x -> 0 <= x < p, M)
        for j in 1:n_classes(S, n)
          @test FpKernel.bockstein(S, (n, j)) == M[:, j]
        end
      end
      @test size(FpKernel.bockstein_matrix(S, D)) == (0, 1)        # n + 1 > dim: no rows
      @test size(FpKernel.bockstein_matrix(S, D + 1)) == (0, 0)
      @test FpKernel.bockstein(S, (D, 1)) == Int[]
      @test_throws ArgumentError FpKernel.bockstein_matrix(S, -1)
      @test_throws ArgumentError FpKernel.bockstein(S, (-1, 1))
      @test_throws ArgumentError FpKernel.bockstein(S, (1, 0))
      @test_throws ArgumentError FpKernel.bockstein(S, (0, n_classes(S, 0) + 1))
      @test_throws ArgumentError FpKernel.bockstein(S, (D + 1, 1))
    end

    # bockstein_cochain: arguments
    K = builtin("RP^2 (Kuehnel)")
    S = own_cohomology(K, 2)
    x = S.reps[2][1]
    βx = FpKernel.bockstein_cochain(K, 1, x, 2)
    @test check_sparse(βx, 2; n = n_faces(K, 2)) === βx
    for p in (4, 1, 0, -2)
      @test_throws ArgumentError FpKernel.bockstein_cochain(K, 1, x, p)
    end
    # a p whose residue lift could overflow the integral coboundary is refused
    # before anything else (here before the slow primality test of a huge p)
    err = try
      FpKernel.bockstein_cochain(K, 1, x, typemax(Int))
    catch e
      e
    end
    @test err isa ArgumentError && occursin("overflow", err.msg)
    @test_throws ArgumentError FpKernel.bockstein_cochain(K, -1, SparseVec(), 2)
    @test_throws ArgumentError FpKernel.bockstein_cochain(K, 3, SparseVec(), 2)
    @test_throws ArgumentError FpKernel.bockstein_cochain(K, 1, SparseVec([n_faces(K, 1) + 1], [1]), 2)
    @test_throws ArgumentError FpKernel.bockstein_cochain(K, 1, SparseVec([0], [1]), 2)
    @test_throws ArgumentError FpKernel.bockstein_cochain(K, 1, SparseVec([1], [1]), 2)  # not a cocycle
    # a non-canonical α stands for its residues (unsorted, integer values, a repeated index)
    xs = SparseVec([reverse(x.idx); x.idx[1]], [reverse(x.val) .+ 4; 2])
    @test FpKernel.bockstein_cochain(K, 1, xs, 2) == βx
    @test iszero(FpKernel.bockstein_cochain(K, 2, SparseVec([1], [1]), 2))  # top degree
    @test iszero(FpKernel.bockstein_cochain(K, 1, SparseVec(), 2))

    # bockstein_of_lift: an explicit lift must be a canonical integer vector of moderate size
    @test FpKernel.bockstein_of_lift(K, 1, x, 2) == βx
    @test length(x.idx) >= 2
    @test_throws ArgumentError FpKernel.bockstein_of_lift(K, 1, SparseVec(reverse(x.idx), reverse(x.val)), 2)
    @test_throws ArgumentError FpKernel.bockstein_of_lift(K, 1, SparseVec(x.idx, 0 .* x.val), 2)
    @test_throws ArgumentError FpKernel.bockstein_of_lift(K, 1, SparseVec([x.idx; n_faces(K, 1) + 1], [x.val; 2]), 2)
    @test_throws ArgumentError FpKernel.bockstein_of_lift(K, 1, SparseVec(x.idx, fill(typemax(Int), length(x.idx))), 2)
    @test_throws ArgumentError FpKernel.bockstein_of_lift(K, 1, SparseVec(x.idx, fill(typemin(Int), length(x.idx))), 2)
    @test_throws ArgumentError FpKernel.bockstein_of_lift(K, 1, SparseVec([1], [1]), 2)  # not a cocycle mod 2
    @test_throws ArgumentError FpKernel.bockstein_of_lift(K, 1, x, 6)
    # entries just under the bound: x + 2γ, γ = bound ÷ 2 − 1 on x's support (so
    # the entries are bound − 1), sums without overflow
    bound = typemax(Int) ÷ 3
    γ = SparseVec(x.idx, fill(bound ÷ 2 - 1, length(x.idx)))
    A = FpKernel.axpy(2, γ, x, 0)
    @test maximum(abs, A.val) == bound - 1
    @test FpKernel.bockstein_of_lift(K, 1, A, 2) == FpKernel.add(βx, coboundary(K, 1, γ, 2), 2)
    # a remainder after the cocycle check would be a broken invariant: ErrorException
    @test_throws ErrorException FpKernel._bockstein_divide(K, 1, SparseVec([1], [1]), 2)

    # the stored classes of the source and target degrees must be a basis
    Smiss = stored_cohomology(S.reduction, [S.reps[1], SparseVec[], S.reps[3]],
                              [S.labels[1], String[], S.labels[3]])
    @test_throws ArgumentError FpKernel.bockstein_matrix(Smiss, 1)
    @test_throws ArgumentError FpKernel.bockstein_matrix(Smiss, 0)
    Sdup = stored_cohomology(S.reduction, [S.reps[1], [x, x], S.reps[3]],
                             [S.labels[1], ["a", "b"], S.labels[3]])
    @test_throws ArgumentError FpKernel.bockstein_matrix(Sdup, 1)
    @test_throws ArgumentError FpKernel.bockstein(Sdup, (1, 1))
    # a stored representative that is not a cocycle (but independent, so S is a
    # "basis") is refused where it is used ...
    bad = FpKernel.add(x, SparseVec([1], [1]), 2)
    Sbad = stored_cohomology(S.reduction, [S.reps[1], [bad], S.reps[3]], S.labels)
    @test is_basis(Sbad) && !is_cocycle(K, 1, bad, 2)
    @test_throws ArgumentError FpKernel.bockstein_matrix(Sbad, 1)
    @test_throws ArgumentError FpKernel.bockstein(Sbad, (1, 1))
    # ... and so is one of the target degree, which coords would otherwise
    # reduce against (RP^3: the degree-2 class plus a 2-face, not a cocycle)
    Krp3 = builtin("RP^3 (Kuehnel)")
    Srp3 = own_cohomology(Krp3, 2)
    badt = FpKernel.add(Srp3.reps[3][1], SparseVec([1], [1]), 2)
    Sbadt = stored_cohomology(Srp3.reduction, [Srp3.reps[1], Srp3.reps[2], [badt], Srp3.reps[4]], Srp3.labels)
    @test is_basis(Sbadt) && !is_cocycle(Krp3, 2, badt, 2)
    @test_throws ArgumentError FpKernel.bockstein_matrix(Sbadt, 1)
    @test_throws ArgumentError FpKernel.bockstein(Sbadt, (1, 1))
    @test_throws ArgumentError FpKernel.bockstein_matrix(Sbadt, 2)   # as a source class
    # ... and never touched when the target group is 0 (the fast path builds
    # nothing): a circle beside a filled triangle has H^1 = F_p, H^2 = 0
    K2 = complex_from_facets([[0, 1], [0, 2], [1, 2], [3, 4, 5]])
    S2 = own_cohomology(K2, 3)
    @test [n_classes(S2, d) for d in 0:2] == [2, 1, 0]
    bad2 = FpKernel.add(S2.reps[2][1], SparseVec([face_index(K2, 1, [3, 4])], [1]), 3)
    Sbad2 = stored_cohomology(S2.reduction, [S2.reps[1], [bad2], S2.reps[3]], S2.labels)
    @test is_basis(Sbad2) && !is_cocycle(K2, 1, bad2, 3)
    @test FpKernel.bockstein_matrix(Sbad2, 1) == zeros(Int, 0, 1)
    @test FpKernel.bockstein(Sbad2, (1, 1)) == Int[]
    @test_throws ArgumentError FpKernel.bockstein_cochain(K2, 1, bad2, 3)
    # and when the source group is 0
    S3 = own_cohomology(builtin("S^2"), 5)
    @test size(FpKernel.bockstein_matrix(S3, 1)) == (1, 0)
    @test size(FpKernel.bockstein_matrix(S3, 0)) == (0, 1)
    @test FpKernel.bockstein_matrix(S3, 0) == zeros(Int, 0, 1)
  end

  @testset "(c) Kühnel RP^2 and RP^3 at p = 2: β x = x², and β(x²) = 0 on RP^3" begin
    for name in ("RP^2 (Kuehnel)", "RP^3 (Kuehnel)")
      K = builtin(name)
      D = dimension(K)
      S = own_cohomology(K, 2)
      @test [n_classes(S, d) for d in 0:D] == ones(Int, D + 1)
      x = S.reps[2][1]
      x2 = cup(S, (1, 1), (1, 1))
      @test x2 == [1]                                       # x² generates H^2
      @test FpKernel.bockstein(S, (1, 1)) == x2             # β x = x²
      @test FpKernel.bockstein_matrix(S, 1) == reshape(x2, 1, 1)
      βx = FpKernel.bockstein_cochain(K, 1, x, 2)
      @test !iszero(βx)
      @test is_coboundary(S.reduction, 2, FpKernel.add(βx, cup(K, 2, 1, x, 1, x), 2))
      @test FpKernel.bockstein(S, (0, 1)) == [0]            # β = 0 on H^0
      if D == 3
        @test FpKernel.bockstein(S, (2, 1)) == [0]          # β(x²) = 0
        @test FpKernel.bockstein_matrix(S, 2) == zeros(Int, 1, 1)
        # and for the cochain x ∪ x itself, not only the stored class of degree 2
        @test is_coboundary(S.reduction, 3, FpKernel.bockstein_cochain(K, 2, cup(K, 2, 1, x, 1, x), 2))
        @test FpKernel.bockstein(S, (3, 1)) == Int[]
      else
        @test FpKernel.bockstein(S, (2, 1)) == Int[]
        @test size(FpKernel.bockstein_matrix(S, 2)) == (0, 1)
      end
    end
  end

  @testset "(a) β∘β = 0 and rank β = #{Z/p summands with v_p = 1}: $(c[1])" for c in b_built_complexes()
    name, F, torsion = c
    K = complex_from_facets(F)
    D = dimension(K)
    for p in (2, 3, 5, 7)
      rng = SplitMix64(hash((name, p)))
      S = own_cohomology(K, p)
      B = [FpKernel.bockstein_matrix(S, n) for n in 0:D]
      # the ranks the integral homology predicts
      for n in 0:D
        @test b_rank(B[n + 1], p) == count(t -> t[1] == n && b_vp(t[2], p) == 1, torsion)
      end
      @test all(iszero, B[1])                               # β = 0 on H^0
      # β∘β = 0 on the bases
      for n in 0:(D - 2)
        @test all(iszero, mod.(B[n + 2] * B[n + 1], p))
      end
      # random cocycles: β is linear on classes and does not see the coboundary
      # added, and β(βz) is −δ⌊(δA/p)/p⌋ exactly, a coboundary
      for n in 0:(D - 1), _ in 1:3
        z, cz = b_random_cocycle(rng, S, n)
        βz = FpKernel.bockstein_cochain(K, n, z, p)
        @test coords(S, n + 1, βz) == mod.(B[n + 1] * cz, p)
        ββz = FpKernel.bockstein_cochain(K, n + 1, βz, p)
        @test ββz == b_double_bockstein_formula(K, n, z, p)
        n + 2 <= D && @test is_coboundary(S.reduction, n + 2, ββz)
      end
    end
  end

  @testset "(b) β of a coboundary is a coboundary; β does not depend on the lift: $(c[1])" for c in b_built_complexes()
    name, F, _ = c
    K = complex_from_facets(F)
    D = dimension(K)
    for p in (2, 3, 5, 7)
      rng = SplitMix64(hash((name, p, :b)))
      S = own_cohomology(K, p)
      for n in 0:D, _ in 1:3
        if n >= 1
          w = random_cochain(rng, K, n - 1, p)
          z = coboundary(K, n - 1, w, p)
          βz = FpKernel.bockstein_cochain(K, n, z, p)
          @test βz == b_coboundary_bockstein_formula(K, n, w, p)     # −δ⌊δW/p⌋ exactly
          n + 1 <= D && @test is_coboundary(S.reduction, n + 1, βz)
          n + 1 <= D && @test iszero(coords(S, n + 1, βz))
        end
        # the lift A + pγ gives β z + δγ, for random integral γ
        z, _ = b_random_cocycle(rng, S, n)
        βz = FpKernel.bockstein_cochain(K, n, z, p)
        @test FpKernel.bockstein_of_lift(K, n, z, p) == βz         # the residue lift itself
        γ = b_random_integer_cochain(rng, K, n, 2p)
        A = FpKernel.axpy(p, γ, z, 0)
        @test FpKernel.bockstein_of_lift(K, n, A, p) == FpKernel.add(βz, coboundary(K, n, γ, p), p)
        # the balanced lift (values in -(p-1)/2..(p-1)/2 for odd p): γ = -1 where z > p/2
        Ab = SparseVec(copy(z.idx), Int[v > p ÷ 2 ? v - p : v for v in z.val])
        γb = sparse_mod(z.idx, Int[v > p ÷ 2 ? -1 : 0 for v in z.val], 0)
        @test FpKernel.bockstein_of_lift(K, n, Ab, p) == FpKernel.add(βz, coboundary(K, n, γb, p), p)
      end
    end
  end

  @testset "β is a derivation: β(a ∪ b) = βa ∪ b + (−1)^|a| a ∪ βb ($name, p = $p)" for (name, F, p) in
      (("RP^2 x RP^2", b_product_facets(kuehnel_rp_facets(2), kuehnel_rp_facets(2)), 2),
       ("M(Z/3,1) x M(Z/3,1)", b_product_facets(b_moore_facets(3), b_moore_facets(3)), 3),
       ("M(Z/5,1) x S^1", b_product_facets(b_moore_facets(5), sphere_facets(1)), 5),
       ("RP^3 (Kuehnel)", kuehnel_rp_facets(3), 2))
    K = complex_from_facets(F)
    D = dimension(K)
    S = own_cohomology(K, p)
    rng = SplitMix64(hash((name, p, :leibniz)))
    B = [FpKernel.bockstein_matrix(S, n) for n in 0:D]
    @test any(M -> !all(iszero, M), B)                      # not vacuous
    sgn(a) = isodd(a) ? -1 : 1
    # on cochains, exactly, with the lift A ∪ B of a ∪ b (A, B the residue lifts)
    for a in 0:(D - 1), b in 0:(D - 1 - a), _ in 1:2
      x, _ = b_random_cocycle(rng, S, a)
      y, _ = b_random_cocycle(rng, S, b)
      lhs = FpKernel.bockstein_of_lift(K, a + b, cup(K, 0, a, x, b, y), p)
      rhs = FpKernel.add(cup(K, p, a + 1, FpKernel.bockstein_cochain(K, a, x, p), b, y),
                         FpKernel.scale(sgn(a), cup(K, p, a, x, b + 1, FpKernel.bockstein_cochain(K, b, y, p)), p), p)
      @test lhs == rhs
    end
    # on classes, for every pair of basis classes
    unit(d, i) = [Int(k == i) for k in 1:n_classes(S, d)]
    for a in 0:(D - 1), i in 1:n_classes(S, a), b in 0:(D - 1 - a), j in 1:n_classes(S, b)
      lhs = mod.(B[a + b + 1] * cup(S, (a, i), (b, j)), p)
      rhs = mod.(cup(S, a + 1, B[a + 1][:, i], b, unit(b, j)) .+
                 sgn(a) .* cup(S, a, unit(a, i), b + 1, B[b + 1][:, j]), p)
      @test lhs == rhs
    end
  end

  @testset "β commutes with the suspension on cochains ($name, p = $p)" for (name, F, p) in
      (("M(Z/3,1)", b_moore_facets(3), 3), ("RP^2 (Kuehnel)", kuehnel_rp_facets(2), 2),
       ("M(Z/10,1)", b_moore_facets(10), 5), ("RP^3 (Kuehnel)", kuehnel_rp_facets(3), 2))
    K = complex_from_facets(F)
    ΣK = complex_from_facets(b_suspension_facets(F))
    a = K.n_vertices                                         # the first cone point of ΣK
    @test sort!([filter(!=(a), f) for f in ΣK.facets if a in f]) == K.facets   # K keeps its labels
    S, ΣS = own_cohomology(K, p), own_cohomology(ΣK, p)
    rng = SplitMix64(hash((name, p, :suspension)))
    for n in 0:(dimension(K) - 1), _ in 1:3
      z, _ = b_random_cocycle(rng, S, n)
      σz = b_suspend(K, ΣK, n, z, a, p)
      @test is_cocycle(ΣK, n + 1, σz, p)
      @test FpKernel.bockstein_cochain(ΣK, n + 1, σz, p) ==
            b_suspend(K, ΣK, n + 1, FpKernel.bockstein_cochain(K, n, z, p), a, p)
    end
    for n in 1:(dimension(K) - 1)                            # H^{n+1}(ΣK) = H^n(K) for n >= 1
      @test b_rank(FpKernel.bockstein_matrix(ΣS, n + 1), p) == b_rank(FpKernel.bockstein_matrix(S, n), p)
    end
  end

  @testset "β in a mixed stored basis: synthetic ring records through the gate (p = $p)" for (F, p, seed) in
      ((b_disjoint_facets(b_moore_facets(3), b_moore_facets(3), torus7_facets()), 3, 11),
       (b_disjoint_facets(kuehnel_rp_facets(3), kuehnel_rp_facets(2), torus7_facets()), 2, 12),
       (b_disjoint_facets(b_moore_facets(5), b_moore_facets(10), b_moore_facets(25)), 5, 13))
    K = complex_from_facets(F)
    g = gate_dict(K, synthetic_record(K, p; seed = seed), p)
    @test passed(g)
    S = g.cohomology
    O = own_cohomology(S.K, p)
    D = dimension(S.K)
    T = [b_basis_change(O, S, d) for d in 0:D]
    @test any(d -> T[d + 1] != I_(n_classes(S, d)), 0:D)    # the basis is mixed somewhere
    nonzero = false
    for n in 0:(D - 1)
      BS, BO = FpKernel.bockstein_matrix(S, n), FpKernel.bockstein_matrix(O, n)
      @test mod.(T[n + 2] * BS, p) == mod.(BO * T[n + 1], p)
      @test b_rank(BS, p) == b_rank(BO, p)
      nonzero |= !all(iszero, BS)
    end
    @test nonzero
    @test b_rank(FpKernel.bockstein_matrix(S, 1), p) == 2   # two summands Z/p with v_p = 1 in H_1
  end

  @testset "expected_bockstein_rank reads v_p = 1 off the invariant factors" begin
    hr(invf; coeff = "Z") = FpKernel.HomologyRecord("synthetic", "synthetic", coeff, length(invf) - 1, "",
                                                    fill("?", length(invf)), invf,
                                                    [String[] for _ in invf], zeros(Int, length(invf)),
                                                    JSON3.read("{}"))
    H = hr([["0"], ["2", "4", "6", "0"], ["9", "3", "18", "12"], String[]])
    @test [FpKernel.expected_bockstein_rank(H, 1, p) for p in (2, 3, 5)] == [2, 1, 0]
    @test [FpKernel.expected_bockstein_rank(H, 2, p) for p in (2, 3, 5)] == [1, 2, 0]
    @test FpKernel.expected_bockstein_rank(H, 0, 2) == 0
    @test FpKernel.expected_bockstein_rank(H, 3, 7) == 0
    huge = string(2 * big(3)^40)                             # beyond Int64
    @test FpKernel.expected_bockstein_rank(hr([[huge]]), 0, 2) == 1
    @test FpKernel.expected_bockstein_rank(hr([[huge]]), 0, 3) == 0
    for s in ("1", "04", "-2", "+2", "x", "", " 2", "2.0")
      @test_throws ArgumentError FpKernel.expected_bockstein_rank(hr([[s]]), 0, 2)
    end
    @test_throws ArgumentError FpKernel.expected_bockstein_rank(hr([["2"]]; coeff = "Q"), 0, 2)
    @test_throws ArgumentError FpKernel.expected_bockstein_rank(H, 4, 2)
    @test_throws ArgumentError FpKernel.expected_bockstein_rank(H, -1, 2)
    @test_throws ArgumentError FpKernel.expected_bockstein_rank(H, 1, 4)
    # a record whose dimension claims more degrees than it lists
    Hshort = FpKernel.HomologyRecord("synthetic", "synthetic", "Z", 2, "", ["Z"], [["0"]], [String[]], [1],
                                     JSON3.read("{}"))
    @test_throws ArgumentError FpKernel.expected_bockstein_rank(Hshort, 2, 2)
  end

  @testset "(d) catalogue Moore and lens spaces: β ≠ 0 exactly at Z/p summands with v_p = 1" begin
    rows = b_index_rows()
    if isnothing(rows)
      @warn "cache/canonical/index.tsv not found: SKIPPING the Bockstein on catalogue Moore and " *
            "lens spaces (run scripts/export_facets.jl in the main environment to create it)"
      @test_skip false
    else
      # name => (m, k): H_k(Z) = Z/m, the only torsion
      spaces = ["M(Z/3,1)" => (3, 1), "M(Z/4,1)" => (4, 1), "M(Z/5,2)" => (5, 2), "M(Z/7,3)" => (7, 3),
                "M(Z/8,4)" => (8, 4), "M(Z/9,2)" => (9, 2), "M(Z/11,2)" => (11, 2),
                "L(3,1)" => (3, 1), "L(4,1)" => (4, 1), "L(5,1)" => (5, 1), "L(5,2)" => (5, 1),
                "L(6,1)" => (6, 1), "L(7,1)" => (7, 1), "L(7,2)" => (7, 1), "L(8,1)" => (8, 1),
                "L(8,3)" => (8, 1), "L(9,1)" => (9, 1), "L(9,2)" => (9, 1), "L(10,1)" => (10, 1),
                "L(10,3)" => (10, 1)]
      # (space, p, n) with β : H^n → H^{n+1} non-zero, written out by hand
      expected = Set([("M(Z/3,1)", 3, 1), ("M(Z/5,2)", 5, 2), ("M(Z/7,3)", 7, 3), ("M(Z/11,2)", 11, 2),
                      ("L(3,1)", 3, 1), ("L(5,1)", 5, 1), ("L(5,2)", 5, 1), ("L(6,1)", 2, 1),
                      ("L(6,1)", 3, 1), ("L(7,1)", 7, 1), ("L(7,2)", 7, 1), ("L(10,1)", 2, 1),
                      ("L(10,1)", 5, 1), ("L(10,3)", 2, 1), ("L(10,3)", 5, 1)])
      nonzero = Set{Tuple{String,Int,Int}}()
      for (space, (m, k)) in spaces
        i = findfirst(r -> r.space == space, rows)
        # an index that exists must cover these spaces: a missing one is a failure
        @test !isnothing(i)
        isnothing(i) && continue
        row = rows[i]
        @test row.has
        P = prepare_complex(joinpath(CACHE, "$(row.stem).txt"))
        H = read_homology_record(homology_record_path(RECORDS, row.stem, "Z"))
        @test H.facets_sha256 == row.sha && H.space == space
        for p in PRIMES
          g = b_gate(P, row, p)
          @test passed(g)
          passed(g) || (@info "gate failed" space p gate_message(g); continue)
          S = g.cohomology
          D = dimension(S.K)
          @test H.dimension == D
          if m % p == 0       # the groups β connects are non-zero, so a zero β is not vacuous
            @test n_classes(S, k) >= 1 && n_classes(S, k + 1) >= 1
          end
          for n in 0:(D - 1)
            rk = b_rank(FpKernel.bockstein_matrix(S, n), p)
            @test rk == (n == k && b_vp(m, p) == 1 ? 1 : 0)
            @test rk == FpKernel.expected_bockstein_rank(H, n, p)
            rk > 0 && push!(nonzero, (space, p, n))
          end
        end
      end
      @test nonzero == expected
      # Z/9-type torsion is invisible to β at p = 3
      @test !any(t -> t[1] in ("L(9,1)", "L(9,2)", "M(Z/9,2)"), nonzero)
    end
  end

  @testset "the face numbering changes no β matrix (catalogue L(3,1) at p = 3, M(Z/5,2) at p = 5)" begin
    rows = b_index_rows()
    if isnothing(rows)
      @warn "cache/canonical/index.tsv not found: SKIPPING the face-order independence of β on " *
            "catalogue spaces (run scripts/export_facets.jl in the main environment to create it)"
      @test_skip false
    else
      for (space, p) in (("L(3,1)", 3), ("M(Z/5,2)", 5))
        i = findfirst(r -> r.space == space, rows)
        @test !isnothing(i)
        isnothing(i) && continue
        row = rows[i]
        # the same stored basis (the ring record's), its faces numbered four ways
        Ms = map(FACE_ORDERS) do o
          g = b_gate(prepare_complex(joinpath(CACHE, "$(row.stem).txt"); order = o), row, p)
          @test passed(g) && g.cohomology.K.order == o
          S = g.cohomology
          [FpKernel.bockstein_matrix(S, n) for n in 0:dimension(S.K)]
        end
        @test allequal(Ms)
        @test any(M -> any(!iszero, M), first(Ms))      # β ≠ 0 there: not a comparison of zeros
      end
    end
  end

  @testset "catalogue RP^2..RP^5 at p = 2: β(x^k) = k·x^(k+1) in the stored basis" begin
    rows = b_index_rows()
    if isnothing(rows)
      @warn "cache/canonical/index.tsv not found: SKIPPING the Bockstein on the catalogue RP^n"
      @test_skip false
    else
      for space in ("RP^2", "RP^3", "RP^4", "RP^5")
        i = findfirst(r -> r.space == space, rows)
        @test !isnothing(i)
        isnothing(i) && continue
        row = rows[i]
        g = b_gate(prepare_complex(joinpath(CACHE, "$(row.stem).txt")), row, 2)
        @test passed(g)
        passed(g) || continue
        S = g.cohomology
        D = dimension(S.K)
        @test [n_classes(S, d) for d in 0:D] == ones(Int, D + 1)
        xk = [1]                                             # x^k, k = 1
        for k in 1:(D - 1)
          xk1 = cup(S, k, xk, 1, [1])                        # x^(k+1) = x^k ∪ x
          @test xk1 == [1]                                   # it generates H^(k+1)
          @test mod.(FpKernel.bockstein_matrix(S, k) * xk, 2) == mod.(k .* xk1, 2)
          xk = xk1
        end
      end
    end
  end

  @testset "all 990 catalogue pairs: rank β = #{invariant factors of H_n(Z) with v_p = 1}, β∘β = 0" begin
    rows = b_index_rows()
    if isnothing(rows)
      @warn "cache/canonical/index.tsv not found: SKIPPING the Bockstein on all catalogue pairs " *
            "(run scripts/export_facets.jl in the main environment to create it)"
      @test_skip false
    else
      rows = filter(r -> r.has, rows)
      @test length(rows) == 198
      failures, npairs, nnonzero = String[], 0, 0
      for row in rows
        P = prepare_complex(joinpath(CACHE, "$(row.stem).txt"))
        H = read_homology_record(homology_record_path(RECORDS, row.stem, "Z"))
        H.facets_sha256 == row.sha ||
          push!(failures, "$(row.stem): the homology record is of another complex ($(H.facets_sha256))")
        for p in PRIMES
          npairs += 1
          g = b_gate(P, row, p)
          if !passed(g)
            push!(failures, "$(row.stem) p=$p: gate failed: $(gate_message(g))")
            continue
          end
          S = g.cohomology
          D = dimension(S.K)
          H.dimension == D || push!(failures, "$(row.stem): homology record of dimension $(H.dimension), complex $D")
          B = [FpKernel.bockstein_matrix(S, n) for n in 0:D]
          for n in 0:D
            M = B[n + 1]
            size(M) == (n_classes(S, n + 1), n_classes(S, n)) && all(x -> 0 <= x < p, M) ||
              push!(failures, "$(row.stem) p=$p n=$n: matrix of size $(size(M)) or entries outside 0:$(p - 1)")
            rk, want = b_rank(M, p), FpKernel.expected_bockstein_rank(H, n, p)
            rk == want || push!(failures, "$(row.stem) p=$p n=$n: rank β = $rk, but H_$n(Z) has " *
                                          "$want invariant factors with v_p = 1 ($(H.invariant_factors[n + 1]))")
            nnonzero += rk > 0
            n <= D - 2 && !all(iszero, mod.(B[n + 2] * M, p)) &&
              push!(failures, "$(row.stem) p=$p n=$n: β∘β ≠ 0")
          end
        end
      end
      @test npairs == 990
      @test isempty(failures)
      isempty(failures) || @info "Bockstein failures on the catalogue" failures
      @test nnonzero > 0                                     # not vacuous
    end
  end
end
