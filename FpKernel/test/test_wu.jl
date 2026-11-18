#=
Tests for wu.jl (the closed-manifold decision, Wu and Stiefel–Whitney classes at
p = 2) and `link_facets` (complex.jl).

    julia --project=FpKernel FpKernel/test/test_wu.jl

The Steenrod squares these tests feed to `wu_classes` come from a small reference
written here, independent of sq.jl: the contract's cup-i formula (Medina-Mardones,
arXiv:2105.08025, Def. 7) evaluated one (n+k)-simplex at a time, pinned below by
ComCH's docstring vector and by Sq^n x = x ∪ x. Everything up to "catalogue
complexes" is built in code; that last testset reads cache/canonical/ and the
committed F_2 ring records (gated before use), and is skipped loudly without them.
=#

isdefined(Main, :FPKERNEL_TEST_HELPERS) || include(joinpath(@__DIR__, "helpers.jl"))

### -------------------------------------------------------------------------
### A per-simplex reference for Sq^k (p = 2), and complexes built in code
### -------------------------------------------------------------------------

"All r-element subsets of 0:N, each ascending, in lexicographic order."
function w_subsets(N::Int, r::Int)
  r == 0 && return [Int[]]
  r > N + 1 && return Vector{Int}[]
  out = Vector{Int}[]
  for first in 0:N, rest in w_subsets(N - first - 1, r - 1)
    push!(out, [first; rest .+ (first + 1)])
  end
  return out
end

"""
The terms of Sq^k on degree-m cochains, N = m + k: the pairs (U^0, U^1) of
positions to delete, over the U ⊆ 0:N with |U| = 2k (= N − i, i = m − k) and
|U^0| = |U^1| = k, where U^0 = {u_j : u_j ≡ j mod 2} with j counted from 1.
"""
function w_sq_terms(N::Int, k::Int)
  out = Tuple{Vector{Int},Vector{Int}}[]
  for U in w_subsets(N, 2k)
    U0 = [u for (j, u) in enumerate(U) if iseven(u - j)]
    U1 = [u for (j, u) in enumerate(U) if isodd(u - j)]
    length(U0) == length(U1) == k && push!(out, (U0, U1))
  end
  return out
end

"σ with the vertices at the 0-based positions in V deleted."
w_delete(σ, V) = [σ[t + 1] for t in 0:(length(σ) - 1) if !(t in V)]

"Sq^k z = z ∪_{m−k} z for an m-cochain z over F_2, evaluated on every (m+k)-face."
function w_sq_cochain(K, m::Int, k::Int, z::SparseVec)
  N = m + k
  (k > m || N > dimension(K)) && return SparseVec()
  terms = w_sq_terms(N, k)
  val = Dict(face(K, m, i) => x for (i, x) in zip(z.idx, z.val))
  idx = Int[]
  for (s, σ) in enumerate(faces(K, N))
    acc = 0
    for (U0, U1) in terms
      a = get(val, w_delete(σ, U0), 0)
      a == 0 || (acc += a * get(val, w_delete(σ, U1), 0))
    end
    isodd(acc) && push!(idx, s)
  end
  return sparse_mod(idx, ones(Int, length(idx)), 2)
end

"The matrix of Sq^k : H^m → H^{m+k} in S's stored basis, from `w_sq_cochain`."
function w_sq_matrix(S, k::Int, m::Int)
  rows, cols = n_classes(S, m + k), n_classes(S, m)
  M = zeros(Int, rows, cols)
  (rows == 0 || cols == 0) && return M
  for j in 1:cols
    M[:, j] = coords(S, m + k, w_sq_cochain(S.K, m, k, S.reps[m + 1][j]))
  end
  return M
end

"An `sqm` for wu_classes that also logs every (k, m) it is called with."
function w_logged_sqm(S)
  log = Tuple{Int,Int}[]
  return (k, m) -> (push!(log, (k, m)); w_sq_matrix(S, k, m)), log
end

"""
Wu and SW classes of S with the reference squares; also the (k, m) sqm was called
with. `decision` is passed on (`nothing`: wu_classes and stiefel_whitney decide
closed_manifold(S.K) themselves).
"""
function w_wu_sw(S; decision = nothing)
  sqm, log = w_logged_sqm(S)
  v = FpKernel.wu_classes(S, sqm; decision = decision)
  w = FpKernel.stiefel_whitney(S, sqm, v; decision = decision)
  return v, w, log
end

"""
Complexes that are not closed manifolds although their F_2-cohomology is a
Poincaré duality algebra: a flap (a new simplex) glued along a codimension-1
face, which then lies in three facets. wu_classes and stiefel_whitney used to
return classes for them.
"""
function w_flap_complexes()
  RP2, RP4 = kuehnel_rp_facets(2), kuehnel_rp_facets(4)
  return ["S^2 + a flap triangle" => vcat(sphere_facets(2), [[0, 1, 4]]),
          "RP^2 + a flap triangle" => vcat(RP2, [[minimum(RP2[1]), RP2[1][2], maximum(maximum, RP2) + 1]]),
          "RP^4 + a flap 4-simplex" => vcat(RP4, [sort([RP4[1][1:4]; maximum(maximum, RP4) + 1])]),
          "S^3 + a flap tetrahedron" => vcat(sphere_facets(3), [[0, 1, 2, 5]])]
end

"ΣK = K ∪ K*a ∪ K*b, the cone points a < b labelled after every vertex of K."
function w_suspension_facets(facets)
  top = maximum(maximum, facets)
  return vcat([[f; top + 1] for f in facets], [[f; top + 2] for f in facets])
end

"The cone over a circle (the boundary of the triangle 0,1,2, apex 3): a disk."
w_cone_over_circle() = [[0, 1, 3], [1, 2, 3], [0, 2, 3]]

"Two triangle boundaries sharing the vertex 0."
w_wedge_of_circles() = [[0, 1], [1, 2], [0, 2], [0, 3], [3, 4], [0, 4]]

"""
A pinched torus (S^2 with two points identified): an annulus between the rings
a = 1,2,3 and b = 4,5,6, both rings coned off to the one vertex 0. Every edge
lies in exactly two triangles; the link of 0 is two disjoint triangles.
"""
function w_pinched_torus()
  a(i) = 1 + mod(i, 3)
  b(i) = 4 + mod(i, 3)
  annulus = vcat([[[a(i), a(i + 1), b(i)], [a(i + 1), b(i), b(i + 1)]] for i in 0:2]...)
  cones = vcat([[0, a(i), a(i + 1)] for i in 0:2], [[0, b(i), b(i + 1)] for i in 0:2])
  return vcat(annulus, cones)
end

"Two disjoint tetrahedron boundaries."
w_two_spheres() = vcat(sphere_facets(2), [f .+ 4 for f in sphere_facets(2)])

"Two tetrahedron boundaries glued at the vertex 0."
w_glued_spheres() = vcat(sphere_facets(2), [[0, 4, 5, 6][f .+ 1] for f in sphere_facets(2)])

"A tetrahedron boundary with an extra edge [3, 4]: not pure."
w_nonpure() = vcat(sphere_facets(2), [[3, 4]])

"The F_2 cohomology of a catalogue space in its ring record's basis, gated; or nothing."
function w_gated_f2(rows, col, space)
  row = findfirst(r -> r[col("space")] == space, rows)
  isnothing(row) && return nothing
  stem = String(rows[row][col("stem")])
  P = prepare_complex(joinpath(CACHE, "$stem.txt"))
  r = gate(P, ring_record_path(RECORDS, stem, 2), 2; stem = stem, space = space,
           expected_sha = rows[row][col("facets_sha256")])
  passed(r) || (@info "gate failed" space gate_message(r); return nothing)
  return stem, r.cohomology
end

### -------------------------------------------------------------------------

@testset "Wu and Stiefel–Whitney classes (wu.jl)" begin

  @testset "the cup-i reference: ComCH's vector, Sq^0 = id, Sq^n x = x ∪ x" begin
    # Sq^1 on degree-2 cochains of the standard 3-simplex is
    # ((0,2,3),(0,1,2)) + ((0,1,3),(1,2,3))   (ComCH, Surjection.steenrod_chain(2, -1, -2))
    σ = [0, 1, 2, 3]
    @test Set((w_delete(σ, U0), w_delete(σ, U1)) for (U0, U1) in w_sq_terms(3, 1)) ==
          Set([([0, 2, 3], [0, 1, 2]), ([0, 1, 3], [1, 2, 3])])
    @test w_sq_terms(5, 0) == [(Int[], Int[])]
    @test length(w_subsets(6, 3)) == binomial(7, 3) && w_subsets(2, 4) == Vector{Int}[]
    for name in ("RP^2 (Kuehnel)", "RP^3 (Kuehnel)", "T^2 (7 vertices)", "T^3 (3x3x3 Freudenthal)")
      K = builtin(name)
      O = own_cohomology(K, 2)
      for m in 1:dimension(K), z in O.reps[m + 1]
        @test w_sq_cochain(K, m, 0, z) == z
        2m <= dimension(K) && @test w_sq_cochain(K, m, m, z) == cup(K, 2, m, z, m, z)
      end
    end
    # Sq^j x^i = C(i, j) x^(i+j) on Kühnel's RP^4 (x^i spans H^i); Sq^j = 0 on H^i for j > i
    O = own_cohomology(complex_from_facets(kuehnel_rp_facets(4)), 2)
    for i in 1:3, j in 1:(4 - i)
      @test w_sq_matrix(O, j, i) == fill(j <= i ? mod(binomial(i, j), 2) : 0, 1, 1)
    end
  end

  @testset "link_facets" begin
    K = builtin("S^2")
    @test FpKernel.link_facets(K, [0]) == [[1, 2], [1, 3], [2, 3]]
    @test FpKernel.link_facets(K, [1, 3]) == [[0], [2]]
    @test FpKernel.link_facets(K, [0, 1, 2]) == Vector{Int}[]      # a facet: empty
    # every vertex link of the 7-vertex torus and of Kühnel's RP^2 is a cycle
    for name in ("T^2 (7 vertices)", "RP^2 (Kuehnel)")
      T = builtin(name)
      for v in 0:(T.n_vertices - 1)
        L = complex_from_facets(FpKernel.link_facets(T, [v]))
        @test dimension(L) == 1 && all(==(2), [length(FpKernel.link_facets(L, [u])) for u in 0:(L.n_vertices - 1)])
        @test betti_numbers(L, 2) == [1, 1]
      end
    end
    # not pure: the facets of the link may differ in dimension
    N = complex_from_facets([[0, 1, 2], [2, 3]])
    @test FpKernel.link_facets(N, [2]) == [[0, 1], [3]]
    @test FpKernel.link_facets(N, [2, 3]) == Vector{Int}[]
    @test FpKernel.link_facets(N, [0]) == [[1, 2]]
    # the link does not depend on the face numbering
    for o in FACE_ORDERS
      T = builtin("T^3 (3x3x3 Freudenthal)"; order = o)
      @test FpKernel.link_facets(T, [0]) == FpKernel.link_facets(builtin("T^3 (3x3x3 Freudenthal)"), [0])
    end
    # a link has the vertex labels of K, and the faces of the star
    T = builtin("T^3 (3x3x3 Freudenthal)")
    for d in 0:2, f in faces(T, d)[1:min(end, 5)]
      lk = FpKernel.link_facets(T, f)
      @test all(g -> isempty(intersect(g, f)) && face_index(T, length(f) + length(g) - 1, sort([f; g])) > 0, lk)
    end
    # anything that is not a face of K throws an ArgumentError
    for bad in (Int[], Any[], [0.5], ["0"], [big(2)^70], [typemax(UInt64)], [1, 0], [0, 0],
                [0, 1, 2, 3], [0, 9], [7], [-1])
      @test_throws ArgumentError FpKernel.link_facets(K, bad)
    end
  end

  @testset "closed_manifold: manifolds" begin
    for b in BUILTINS
      b.first == "S^0" && continue
      d = FpKernel.closed_manifold(complex_from_facets(b.second[1]))
      @test d.closed && d.failed == "" && d.dimension == length(b.second[2]) - 1
      @test d.criterion == FpKernel.MANIFOLD_CRITERION
    end
    # dimension 0: the point is a connected closed 0-manifold; two points are not connected
    d = FpKernel.closed_manifold(complex_from_facets([[0]]))
    @test d.closed && d.dimension == 0
    d = FpKernel.closed_manifold(builtin("S^0"))
    @test !d.closed && d.dimension == 0 &&
          d.failed == "not connected: K has 2 connected components (vertices 0 and 1 lie in different ones)"
    # the suspension of a sphere is a sphere; Kühnel's RP^4 (31 vertices)
    @test FpKernel.closed_manifold(complex_from_facets(w_suspension_facets(sphere_facets(2)))).closed
    @test FpKernel.closed_manifold(complex_from_facets(kuehnel_rp_facets(4))).closed
  end

  @testset "closed_manifold: non-examples fail at the condition they should" begin
    a = complex_from_facets(kuehnel_rp_facets(2)).n_vertices      # first cone point of Σ RP^2: 7
    @test a == 7
    cases = [
      # name => (facets, the decision's exact `failed` text)
      "cone over a circle (a disk)" => (w_cone_over_circle(),
        "the 1-face [0, 1] lies in 1 facet, not in exactly two"),
      "wedge of two circles" => (w_wedge_of_circles(),
        "the 0-face [0] lies in 4 facets, not in exactly two"),
      "pinched torus" => (w_pinched_torus(),
        "the link of face [0] has reduced F_2-Betti numbers [1, 2], not those of S^1"),
      "suspension of RP^2" => (w_suspension_facets(kuehnel_rp_facets(2)),
        "the link of face [$a] has reduced F_2-Betti numbers [0, 1, 1], not those of S^2"),
      "two disjoint 2-spheres" => (w_two_spheres(),
        "not connected: K has 2 connected components (vertices 0 and 4 lie in different ones)"),
      "not pure (S^2 plus an edge)" => (w_nonpure(),
        "not pure: the facet [3, 4] has dimension 1, but K has dimension 2"),
      # every edge lies in two triangles: a pseudomanifold; it fails at a vertex link
      "two 2-spheres glued at a vertex" => (w_glued_spheres(),
        "the link of face [0] has reduced F_2-Betti numbers [1, 2], not those of S^1"),
    ]
    for (name, (facets, failed)) in cases
      for o in FACE_ORDERS                      # the witness does not depend on the numbering
        d = FpKernel.closed_manifold(complex_from_facets(facets; order = o))
        @test !d.closed
        @test d.failed == failed
        d.failed == failed || @info "unexpected decision" name d.failed
        @test d.dimension == maximum(length, facets) - 1
      end
    end
    # the glued spheres and the pinched torus do satisfy conditions (1)-(3): every
    # edge lies in exactly two triangles, so it is the link condition that catches them
    for facets in (w_glued_spheres(), w_pinched_torus(), w_suspension_facets(kuehnel_rp_facets(2)))
      K = complex_from_facets(facets)
      n = dimension(K)
      @test all(length(FpKernel.link_facets(K, f)) == 2 for f in faces(K, n - 1))
    end
    # the F_p variant (diagnostics only): Σ RP^2 still fails at p = 3, at the same vertex
    # but with the F_3-homology of RP^2, that of a point
    @test FpKernel._w_manifold_failure(complex_from_facets(w_suspension_facets(kuehnel_rp_facets(2))), 3) ==
          "the link of face [$a] has reduced F_3-Betti numbers [0, 0, 0], not those of S^2"
  end

  @testset "closed_manifold: condition (4) checks the link of every face of dimension <= n-2" begin
    # No complex here or in the catalogue fails condition (4) first at a face of dimension
    # >= 1 (a mutant checking vertex links only passed every test), so the loop itself is
    # pinned: on manifolds, where nothing stops it early, the faces whose links are
    # checked are exactly those of dimensions 0..n-2, by dimension, then lexicographically.
    for K in (builtin("T^3 (3x3x3 Freudenthal)"), complex_from_facets(kuehnel_rp_facets(4)),
              complex_from_facets(sphere_facets(5)))
      n = dimension(K)
      seen = Vector{Int}[]
      @test FpKernel._w_manifold_failure(K, 2; on_link = f -> push!(seen, copy(f))) == ""
      @test seen == [f for d in 0:(n - 2) for f in sort(faces(K, d))]
      @test length(seen) == sum(d -> n_faces(K, d), 0:(n - 2)) && n >= 3
    end
  end

  @testset "closed_manifold: the link checks are bounded, and refused above the bound" begin
    @test FpKernel._W_MAX_LINK_WORK == 2^25
    # the count, against a direct enumeration: Σ over the faces τ of dimension <= n-2 of
    # Σ over the facets G of lk(τ) of (2^|G| − 1)
    for K in (builtin("T^3 (3x3x3 Freudenthal)"), complex_from_facets(kuehnel_rp_facets(4)),
              complex_from_facets(sphere_facets(6)))
      n = dimension(K)
      direct = sum(sum(g -> 2^length(g) - 1, FpKernel.link_facets(K, f))
                   for d in 0:(n - 2) for f in faces(K, d))
      @test FpKernel._w_link_work(K) == direct
    end
    @test FpKernel._w_link_work(complex_from_facets(sphere_facets(12))) == 22_090_978   # under the bound
    # the boundaries of the 14- and 16-simplex (S^13, S^15) build in a fraction of a
    # second, but their link checks took 9 s and about 2 min: now refused once the
    # links built would pass the bound (each link is charged before it is built), so
    # the work done stays within it: the subsets charged (from the message) are those
    # of the links built (from the faces seen), and the next link would pass the bound
    cost(K, f) = length(FpKernel.link_facets(K, f)) * (2^(dimension(K) - (length(f) - 1)) - 1)
    for n in (13, 15)                         # S^13 by closed_manifold, S^15 seen face by face
      K = complex_from_facets(sphere_facets(n))
      @test FpKernel._w_link_work(K) > FpKernel._W_MAX_LINK_WORK
      seen = Vector{Int}[]
      err = try
        n == 13 ? FpKernel.closed_manifold(K) :
                  FpKernel._w_manifold_failure(K, 2; on_link = f -> push!(seen, copy(f)))
        nothing
      catch e
        e
      end
      @test err isa ArgumentError && occursin("more than FpKernel._W_MAX_LINK_WORK", err.msg)
      m = err isa ArgumentError ?
          match(r"refused after building (\d+) of them, at the link of face \[([0-9, ]*)\]", err.msg) : nothing
      @test !isnothing(m)
      isnothing(m) && continue
      spent, next = parse(Int, m[1]), parse.(Int, split(m[2], ", "))
      @test spent <= FpKernel._W_MAX_LINK_WORK < spent + cost(K, next)
      if n == 15
        @test spent == sum(f -> cost(K, f), seen)
        @test !isempty(seen) && issorted(seen; by = f -> (length(f), f)) && !(next in seen)
      end
    end
    # above the bound, a complex that fails at a face before its links built pass the
    # bound is decided, not refused (stage-3 review V4: the bound was applied to the
    # total up front, and refused it): Σ(S^12 ⊔ S^12), whose first suspension point
    # (vertex 28) has the link S^12 ⊔ S^12, is decided not closed there
    A = sphere_facets(12)
    M = vcat(A, [f .+ 14 for f in A])
    K = complex_from_facets(vcat([[f; 28] for f in M], [[f; 29] for f in M]))
    @test dimension(K) == 13 && FpKernel._w_link_work(K) == 266_010_528 > FpKernel._W_MAX_LINK_WORK
    witness = "the link of face [28] has reduced F_2-Betti numbers $([1; zeros(Int, 11); 2]), not those of S^12"
    seen = Vector{Int}[]
    @test FpKernel._w_manifold_failure(K, 2; on_link = f -> push!(seen, copy(f))) == witness
    @test seen == [[v] for v in 0:28] && sum(f -> cost(K, f), seen) <= FpKernel._W_MAX_LINK_WORK
    d = FpKernel.closed_manifold(K)
    @test !d.closed && d.failed == witness
    # the bound is consulted only once conditions (1)-(3) hold: S^15 with a flap is
    # decided (not closed) at condition (3), whatever its size
    K = complex_from_facets(vcat(sphere_facets(15), [[collect(0:14); 17]]))
    d = FpKernel.closed_manifold(K)
    @test !d.closed && d.failed == "the 14-face $(collect(0:14)) lies in 3 facets, not in exactly two"
  end

  @testset "Wu and Stiefel–Whitney classes of complexes built in code" begin
    expected = [
      # name => (v, w); coordinates in the own basis (x^i spans H^i on RP^n)
      "S^1" => ([[1], [0]], [[1], [0]]),
      "S^2" => ([[1], Int[], [0]], [[1], Int[], [0]]),
      "S^3" => ([[1], Int[], Int[], [0]], [[1], Int[], Int[], [0]]),
      "S^4" => ([[1], Int[], Int[], Int[], [0]], [[1], Int[], Int[], Int[], [0]]),
      "T^2 (7 vertices)" => ([[1], [0, 0], [0]], [[1], [0, 0], [0]]),
      "T^2 (4x5 grid)" => ([[1], [0, 0], [0]], [[1], [0, 0], [0]]),
      "genus-3 surface" => ([[1], zeros(Int, 6), [0]], [[1], zeros(Int, 6), [0]]),
      "RP^2 (Kuehnel)" => ([[1], [1], [0]], [[1], [1], [1]]),          # w = 1 + x + x^2
      "RP^3 (Kuehnel)" => ([[1], [0], [0], [0]], [[1], [0], [0], [0]]), # w = (1+x)^4 = 1
      "T^3 (3x3x3 Freudenthal)" => ([[1], [0, 0, 0], [0, 0, 0], [0]], [[1], [0, 0, 0], [0, 0, 0], [0]]),
      # v = 1 + x + x^2 (v_k = C(4-k, k) x^k), w = (1+x)^5 = 1 + x + x^4
      "RP^4 (Kuehnel)" => ([[1], [1], [1], [0], [0]], [[1], [1], [0], [0], [1]]),
    ]
    for (name, (ve, we)) in expected
      K = name == "RP^4 (Kuehnel)" ? complex_from_facets(kuehnel_rp_facets(4)) : builtin(name)
      S = own_cohomology(K, 2)
      v, w, log = w_wu_sw(S)
      @test v == ve
      @test w == we
      (v == ve && w == we) || @info "unexpected classes" name v w
      n = dimension(K)
      # sqm is called only for 1 <= k <= n-k with H^k, H^(n-k) non-zero (wu), or
      # 1 <= j <= i with v_i != 0 and H^(i+j) != 0 (SW)
      @test all(((k, m),) -> 1 <= k <= m && m + k <= n && n_classes(S, m) > 0 &&
                             n_classes(S, m + k) > 0, log)
      # <w_n, [M]> = χ mod 2
      @test w[n + 1] == [mod(sum((-1)^d * n_faces(K, d) for d in 0:n), 2)]
    end
    # spheres call sqm never; RP^2 only for Sq^1 on H^1
    S = own_cohomology(builtin("S^4"), 2)
    @test w_wu_sw(S)[3] == Tuple{Int,Int}[]
    S = own_cohomology(builtin("RP^2 (Kuehnel)"), 2)
    @test unique(w_wu_sw(S)[3]) == [(1, 1)]
    # the point
    S = own_cohomology(complex_from_facets([[0]]), 2)
    @test w_wu_sw(S)[1:2] == ([[1]], [[1]])
    # the order of the faces changes no class (the own basis is a basis of the same
    # one-dimensional groups on RP^3)
    for o in FACE_ORDERS
      S = own_cohomology(builtin("RP^3 (Kuehnel)"; order = o), 2)
      @test w_wu_sw(S)[1:2] == ([[1], [0], [0], [0]], [[1], [0], [0], [0]])
    end
  end

  @testset "wu_classes and stiefel_whitney fail closed" begin
    RP2 = own_cohomology(builtin("RP^2 (Kuehnel)"), 2)
    sqm = (k, m) -> w_sq_matrix(RP2, k, m)
    # not over F_2
    @test_throws ArgumentError FpKernel.wu_classes(own_cohomology(builtin("RP^2 (Kuehnel)"), 3), sqm)
    @test_throws ArgumentError FpKernel.stiefel_whitney(own_cohomology(builtin("S^2"), 3), sqm, [[1], Int[], [0]])
    # not the cohomology of a connected closed F_2-homology manifold
    for (facets, why) in ((w_wedge_of_circles(), "H^1 has 2 classes"),
                          (w_pinched_torus(), "degenerate"),
                          (w_suspension_facets(kuehnel_rp_facets(2)), "degenerate"),
                          (w_glued_spheres(), "H^2 has 2 classes"),
                          (w_two_spheres(), "H^2 has 2 classes"),
                          (sphere_facets(0), "H^0 has 2 classes"),
                          (w_cone_over_circle(), "H^2 has 0 classes"))
      S = own_cohomology(complex_from_facets(facets), 2)
      err = try FpKernel.wu_classes(S, (k, m) -> w_sq_matrix(S, k, m)); nothing catch e; e end
      @test err isa ArgumentError && occursin(why, err.msg)
      err isa ArgumentError && occursin(why, err.msg) || @info "unexpected" facets err
    end
    # sqm must return an integer matrix of the right size with entries 0:1
    for bad in ((k, m) -> zeros(Int, 2, 1), (k, m) -> fill(2, 1, 1), (k, m) -> fill(1.0, 1, 1),
                (k, m) -> [1], (k, m) -> fill(-1, 1, 1))
      @test_throws ArgumentError FpKernel.wu_classes(RP2, bad)
      @test_throws ArgumentError FpKernel.stiefel_whitney(RP2, bad, [[1], [1], [0]])
    end
    # a stored H^0 class that is not the unit (an indicator, not a cocycle)
    K = builtin("RP^2 (Kuehnel)")
    R = RP2.reduction
    bad0 = stored_cohomology(R, [[SparseVec([1], [1])], RP2.reps[2], RP2.reps[3]], RP2.labels)
    err = try FpKernel.wu_classes(bad0, sqm); nothing catch e; e end
    @test err isa ArgumentError && occursin("unit class", err.msg)
    # stored classes that are not a basis
    dup = stored_cohomology(R, [RP2.reps[1], [RP2.reps[2][1], RP2.reps[2][1]], RP2.reps[3]],
                            [RP2.labels[1], ["x", "y"], RP2.labels[3]])
    @test_throws ArgumentError FpKernel.wu_classes(dup, sqm)
    # malformed Wu classes
    for v in ([[1], [1]], [[1], [1], [0], [0]], [[1], [1, 0], [0]], [[1], [2], [0]], [[1], [1.0], [0]],
              [[1], [-1], [0]])
      @test_throws ArgumentError FpKernel.stiefel_whitney(RP2, sqm, v)
    end
    # complexes that are not closed manifolds, though their F_2-cohomology is a Poincaré
    # duality algebra: refused on their own (they used to get classes), with the decision's
    # witness, whether the decision is made inside or passed in
    for (name, facets) in w_flap_complexes()
      K = complex_from_facets(facets)
      S = own_cohomology(K, 2)
      sqmK = (k, m) -> w_sq_matrix(S, k, m)
      dec = FpKernel.closed_manifold(K)
      @test !dec.closed && occursin("lies in 3 facets", dec.failed)
      v1 = [d == 0 ? [1] : zeros(Int, n_classes(S, d)) for d in 0:dimension(K)]
      for f in (() -> FpKernel.wu_classes(S, sqmK), () -> FpKernel.wu_classes(S, sqmK; decision = dec),
                () -> FpKernel.stiefel_whitney(S, sqmK, v1), () -> FpKernel.stiefel_whitney(S, sqmK, v1; decision = dec))
        err = try f(); nothing catch e; e end
        @test err isa ArgumentError &&
              occursin("is not a connected closed F_2-homology manifold ($(dec.failed))", err.msg)
        err isa ArgumentError || @info "a flap complex got classes" name err
      end
    end
    # stiefel_whitney checks the algebra and the decision itself: a pinched torus (an
    # F_2-cohomology ring with H^2 = F_2, not a manifold) and a disk (H^2 = 0)
    Sp = own_cohomology(complex_from_facets(w_pinched_torus()), 2)
    err = try FpKernel.stiefel_whitney(Sp, (k, m) -> w_sq_matrix(Sp, k, m), [[1], [1], [0]]); nothing catch e; e end
    @test err isa ArgumentError && occursin("the link of face [0]", err.msg)
    Sd = own_cohomology(complex_from_facets(w_cone_over_circle()), 2)
    err = try FpKernel.stiefel_whitney(Sd, (k, m) -> w_sq_matrix(Sd, k, m), [[1], Int[], Int[]]); nothing catch e; e end
    @test err isa ArgumentError && occursin("H^2 has 0 classes", err.msg)
    # a closed decision of another complex of the same dimension (stage-3 review V3):
    # it was accepted, checked for its shape only, and a flap glued to S^2 got the Wu
    # and Stiefel–Whitney classes of S^2. Each flap complex, with its manifold's decision:
    bases = Dict("S^2 + a flap triangle" => sphere_facets(2), "RP^2 + a flap triangle" => kuehnel_rp_facets(2),
                 "RP^4 + a flap 4-simplex" => kuehnel_rp_facets(4), "S^3 + a flap tetrahedron" => sphere_facets(3))
    for (name, facets) in w_flap_complexes()
      K = complex_from_facets(facets)
      S = own_cohomology(K, 2)
      sqmK = (k, m) -> w_sq_matrix(S, k, m)
      dM = FpKernel.closed_manifold(complex_from_facets(bases[name]))
      @test dM.closed && dM.dimension == dimension(K) && dM.facets_sha256 != sha256_hex(canonical_text(K))
      v1 = [d == 0 ? [1] : zeros(Int, n_classes(S, d)) for d in 0:dimension(K)]
      for f in (() -> FpKernel.wu_classes(S, sqmK; decision = dM),
                () -> FpKernel.stiefel_whitney(S, sqmK, v1; decision = dM))
        err = try f(); nothing catch e; e end
        @test err isa ArgumentError && occursin("the manifold decision is for another complex", err.msg)
        err isa ArgumentError || @info "a flap complex got classes from another complex's decision" name err
      end
    end
    # a decision passed in must be closed_manifold's, of K itself (its facets_sha256,
    # compared before its verdict is read), of K's dimension, and closed
    d2 = FpKernel.closed_manifold(builtin("RP^2 (Kuehnel)"))
    @test d2.facets_sha256 == sha256_hex(canonical_text(RP2.K))
    @test FpKernel.wu_classes(RP2, sqm; decision = d2) == [[1], [1], [0]]
    @test FpKernel.stiefel_whitney(RP2, sqm, [[1], [1], [0]]; decision = d2) == [[1], [1], [1]]
    fp = d2.facets_sha256
    for (bad, why) in ((FpKernel.closed_manifold(builtin("S^3")), "is for another complex"),
                       (FpKernel.closed_manifold(complex_from_facets(w_cone_over_circle())), "is for another complex"),
                       (FpKernel.ManifoldDecision(true, 3, "", FpKernel.MANIFOLD_CRITERION, fp), "for dimension 3"),
                       (FpKernel.ManifoldDecision(true, 2, "", "my own criterion", fp), "not made by closed_manifold"),
                       (FpKernel.ManifoldDecision(true, 2, "a witness", FpKernel.MANIFOLD_CRITERION, fp), "a witness"),
                       (FpKernel.ManifoldDecision(false, 2, "", FpKernel.MANIFOLD_CRITERION, fp), "decided not closed"))
      for f in (() -> FpKernel.wu_classes(RP2, sqm; decision = bad),
                () -> FpKernel.stiefel_whitney(RP2, sqm, [[1], [1], [0]]; decision = bad))
        err = try f(); nothing catch e; e end
        @test err isa ArgumentError && occursin(why, err.msg)
      end
    end
    # the decision names the facets, not the face numbering: K built in every face
    # order accepts it
    for o in FACE_ORDERS
      So = own_cohomology(builtin("RP^2 (Kuehnel)"; order = o), 2)
      sqmo = (k, m) -> w_sq_matrix(So, k, m)
      @test FpKernel.closed_manifold(So.K) == d2
      @test FpKernel.wu_classes(So, sqmo; decision = d2) == FpKernel.wu_classes(So, sqmo) == [[1], [1], [0]]
    end
    # nothing here mutated the shared reduction or the representatives
    @test RP2.reps == own_cohomology(builtin("RP^2 (Kuehnel)"), 2).reps
    @test FpKernel.wu_classes(RP2, sqm) == [[1], [1], [0]]
  end

  @testset "catalogue complexes (cache/canonical, F_2 ring records gated)" begin
    index = joinpath(CACHE, "index.tsv")
    if isfile(index) && isdir(RECORDS)
      hdr = split(readline(index), '\t')
      col(n) = findfirst(==(n), hdr)
      rows = [split(l, '\t') for l in readlines(index)[2:end] if !isempty(l)]
      expected = [
        # space => (v, w) in the record's stored basis. Each group where a 1 appears is
        # one-dimensional, so its coordinate is [1] whatever the stored representative.
        "CP^2" => ([[1], Int[], [1], Int[], [0]], [[1], Int[], [1], Int[], [1]]),    # w = 1 + x + x^2
        "K3" => ([[1], Int[], zeros(Int, 22), Int[], [0]],
                 [[1], Int[], zeros(Int, 22), Int[], [0]]),                         # w = 1 (spin, χ = 24)
        "HP^2" => ([[1], Int[], Int[], Int[], [1], Int[], Int[], Int[], [0]],
                   [[1], Int[], Int[], Int[], [1], Int[], Int[], Int[], [1]]),      # w = 1 + u + u^2
        "RP^4" => ([[1], [1], [1], [0], [0]], [[1], [1], [0], [0], [1]]),          # w = 1 + x + x^4
      ]
      for (space, (ve, we)) in expected
        g = w_gated_f2(rows, col, space)
        @test !isnothing(g)
        isnothing(g) && continue
        stem, S = g
        d = FpKernel.closed_manifold(S.K)
        @test d.closed
        @test FpKernel._w_link_work(S.K) <= FpKernel._W_MAX_LINK_WORK      # decided, not refused
        v, w, _ = w_wu_sw(S; decision = d)
        @test v == ve
        @test w == we
        (v == ve && w == we) || @info "unexpected Wu or Stiefel–Whitney classes" space v w
      end
      # the Klein bottle: w_1 = v_1 != 0, w_2 = v_1^2 = 0
      g = w_gated_f2(rows, col, "Klein bottle")
      @test !isnothing(g)
      if !isnothing(g)
        stem, S = g
        dk = FpKernel.closed_manifold(S.K)
        @test dk.closed
        v, w, _ = w_wu_sw(S; decision = dk)
        @test any(!iszero, w[2]) && w[2] == v[2] && w[3] == [0]
        @test cup(S, 1, w[2], 1, w[2]) == [0]
        hz = read_homology_record(homology_record_path(RECORDS, stem, "Z"))
        @test hz.groups[3] == "0"                                    # non-orientable
      end
      # an F_2-homology manifold that is not a manifold: Σ L(3,1) passes over F_2,
      # but the link of a suspension point is L(3,1), with H_1 = Z/3
      g = w_gated_f2(rows, col, "L(3,1)")
      @test !isnothing(g)
      if !isnothing(g)
        _, S = g
        Σ = complex_from_facets(w_suspension_facets(S.K.facets))
        top = Σ.n_vertices - 2
        @test FpKernel.closed_manifold(Σ).closed
        @test FpKernel._w_manifold_failure(Σ, 3) ==
              "the link of face [$top] has reduced F_3-Betti numbers [0, 1, 1, 1], not those of S^3"
        @test FpKernel._w_manifold_failure(Σ, 5) == ""
        # its F_2-cohomology is that of S^4, a Poincaré duality algebra: v = w = 1
        @test w_wu_sw(own_cohomology(Σ, 2))[1:2] == ([[1], Int[], Int[], Int[], [0]], [[1], Int[], Int[], Int[], [0]])
      end
      # the largest input decides closed (timed in the lane report)
      row = findfirst(r -> r[col("space")] == "S^2 x Poincare sphere", rows)
      @test !isnothing(row)
      isnothing(row) || @test FpKernel.closed_manifold(read_complex(joinpath(CACHE, "$(rows[row][col("stem")]).txt"))).closed
    else
      @warn "cache/canonical/index.tsv or records/ not found: SKIPPING the Wu/SW tests on catalogue " *
            "complexes (run scripts/export_facets.jl in the main environment to create the cache)"
      @test_skip false
    end
  end
end
