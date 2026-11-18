#=
Tests for sq.jl: the Steenrod squares Sq^k over F_2, by the cup-i products of
Medina-Mardones (arXiv:2105.08025, Def. 7), evaluated pairwise over the support.

    julia --project=FpKernel FpKernel/test/test_sq.jl

runs this file on its own; runtests.jl includes it inside its top-level testset.
The cochain-level tests use complexes built in code. The closed forms on
catalogue spaces (RP^2..RP^5, CP^2, CP^3, HP^2, K3) and the stored-basis checks
on all 198 spaces (Sq^n x = x², and rank Sq^1 against the 2-torsion of the
homology.Z records) read cache/canonical/ and records/, and are skipped with a
warning, never silently passed, when the cache is absent.

The reference `s_sq_reference` below is written from the formula alone and
evaluates one simplex at a time (every U for every (n+k)-face), which is not how
sq.jl evaluates (pairs of support faces), so agreement is a real check.
=#

isdefined(Main, :FPKERNEL_TEST_HELPERS) || include(joinpath(@__DIR__, "helpers.jl"))

"All r-subsets of 0:N, each ascending, in lexicographic order."
function s_subsets(N::Int, r::Int)
  out = Vector{Int}[]
  0 <= r <= N + 1 || return out
  for mask in 0:((1 << (N + 1)) - 1)
    count_ones(mask) == r && push!(out, [v for v in 0:N if (mask >> v) & 1 == 1])
  end
  return sort!(out)
end

"""
The terms of Sq^k on degree n, read off Def. 7 directly: i = n − k, N = n + k;
for every U = {u_1 < ... < u_{N−i}} ⊆ {0..N}, U^0 = {u_j : u_j ≡ j (mod 2)} (j
1-based), U^1 = U ∖ U^0; keep the U with |U^0| = |U^1| = k (both factors n-faces)
and return (d_{U^0}[0..N], d_{U^1}[0..N]) as position tuples. Empty for k > n,
where i < 0 and Δ_i = 0.
"""
function s_sq_terms(n::Int, k::Int)
  terms = Tuple{Vector{Int},Vector{Int}}[]
  k > n && return terms
  N, i = n + k, n - k
  for U in s_subsets(N, N - i)
    U0 = [U[j] for j in eachindex(U) if mod(U[j], 2) == mod(j, 2)]
    U1 = [u for u in U if !(u in U0)]
    (length(U0) == k && length(U1) == k) || continue
    push!(terms, ([v for v in 0:N if !(v in U0)], [v for v in 0:N if !(v in U1)]))
  end
  return terms
end

"Sq^k α simplex by simplex: (Sq^k α)(σ) = Σ_U α(d_{U^0}σ)·α(d_{U^1}σ) on every (n+k)-face σ."
function s_sq_reference(K, n::Int, k::Int, α::SparseVec)
  (k > n || n + k > dimension(K)) && return SparseVec()
  a = sparse_mod(α.idx, α.val, 2)
  terms = s_sq_terms(n, k)
  hit = Int[]
  for (s, σ) in enumerate(faces(K, n + k))
    c = 0
    for (P0, P1) in terms
      c += a[face_index(K, n, σ[P0 .+ 1])] * a[face_index(K, n, σ[P1 .+ 1])]
    end
    isodd(c) && push!(hit, s)
  end
  return SparseVec(hit, ones(Int, length(hit)))
end

"A random F_2 d-cochain: each d-face in the support with probability 1/2."
s_random_f2(rng, K, d) = (idx = [i for i in 1:n_faces(K, d) if randint(rng, 2) == 1];
                          SparseVec(idx, ones(Int, length(idx))))

"A cochain as the set of its faces (vertex tuples), to compare across face orders."
s_face_set(K, d, z::SparseVec) = Set(face(K, d, i) for i in z.idx)

"The full simplex [0..N] as a complex: every term of Δ_i is present on it."
s_simplex(N) = complex_from_facets([collect(0:N)])

"Disjoint union of facet lists (labels shifted apart)."
function s_disjoint_union(fs...)
  out, shift = Vector{Int}[], 0
  for F in fs
    lo = minimum(minimum, F)
    append!(out, [[v - lo + shift for v in f] for f in F])
    shift += maximum(maximum, F) - lo + 1
  end
  return out
end

"""
The catalogue complex named `space` in cache/canonical/index.tsv, after checking
that its facet file hashes to the index's facets_sha256; `nothing` (the caller
skips loudly) if the index or the file is absent.
"""
function s_catalogue(space::AbstractString)
  index = joinpath(CACHE, "index.tsv")
  isfile(index) || return nothing
  lines = readlines(index)
  hdr = split(lines[1], '\t')
  col(n) = findfirst(==(n), hdr)
  rows = [split(l, '\t') for l in lines[2:end] if !isempty(l)]
  i = findfirst(r -> r[col("space")] == space, rows)
  isnothing(i) && return nothing
  path = joinpath(CACHE, rows[i][col("stem")] * ".txt")
  isfile(path) || return nothing
  file_sha256(path) == rows[i][col("facets_sha256")] ||
    error("$path does not hash to the facets_sha256 that index.tsv gives for $space")
  return read_complex(path)
end

"The rank over F_2 of an integer matrix (Gaussian elimination on a copy)."
function s_rank_mod2(A::AbstractMatrix{<:Integer})
  M = mod.(Matrix{Int}(A), 2)
  r = 0
  for c in 1:size(M, 2)
    piv = findfirst(i -> M[i, c] == 1, (r + 1):size(M, 1))
    isnothing(piv) && continue
    piv += r
    r += 1
    M[[r, piv], :] = M[[piv, r], :]
    for i in 1:size(M, 1)
      i != r && M[i, c] == 1 && (M[i, :] = mod.(M[i, :] .+ M[r, :], 2))
    end
  end
  return r
end

"The 2-adic valuation of a positive integer given as a decimal string (0 for \"0\", a free summand)."
s_v2(f::AbstractString) = (x = parse(Int, f); x == 0 ? 0 : trailing_zeros(x))

s_skip(what) = (@warn "cache/canonical: $what not found: SKIPPING (run scripts/export_facets.jl " *
                      "in the main environment to create the cache)"; @test_skip false)

@testset "Steenrod squares (sq.jl)" begin

  # every complex built in code that the cochain-level tests run on
  s_complexes = [[b.first => b.second[1] for b in BUILTINS];
                 ["Δ^$N" => [collect(0:N)] for N in 1:7];
                 "RP^4 (Kuehnel)" => kuehnel_rp_facets(4)]

  @testset "the terms of Δ_i on the standard simplex, read off Def. 7" begin
    # the fixed vector from ComCH's docstring: Sq^1 on degree 2, [0..3]
    @test Set(s_sq_terms(2, 1)) == Set([([0, 2, 3], [0, 1, 2]), ([0, 1, 3], [1, 2, 3])])
    # i = 0 is the Alexander–Whitney diagonal: one term, front face ⊗ back face
    for n in 0:5
      @test s_sq_terms(n, n) == [(collect(0:n), collect(n:(2n)))]
    end
    # Sq^0 = id: the one term U = ∅
    @test s_sq_terms(3, 0) == [([0, 1, 2, 3], [0, 1, 2, 3])]
    # instability: Δ_i = 0 for i < 0
    @test isempty(s_sq_terms(2, 3))
    # the pairwise predicate of sq.jl finds exactly these ordered terms on [0..n+k]
    for n in 1:5, k in 1:n
      F = s_subsets(n + k, n + 1)
      pairs = Set((t, u) for t in F for u in F if t != u && FpKernel._sq_pair_order(t, u, n + 1 - k) == 1)
      @test pairs == Set(s_sq_terms(n, k))
      # and never both orders of one pair
      @test all(FpKernel._sq_pair_order(u, t, n + 1 - k) == 2 for (t, u) in pairs)
    end
  end

  @testset "(d) the fixed vector: Sq^1 on degree 2 of the 3-simplex" begin
    K = s_simplex(3)
    top = face_index(K, 3, [0, 1, 2, 3])
    for mask in 0:15                       # every F_2 cochain on the four 2-faces
      tri = [f for (b, f) in enumerate(([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3])) if (mask >> (b - 1)) & 1 == 1]
      α = sparse_mod([face_index(K, 2, f) for f in tri], ones(Int, length(tri)), 2)
      a(f) = Int(f in tri)
      # (Sq^1 α)([0,1,2,3]) = α(023)·α(012) + α(013)·α(123)
      expect = isodd(a([0, 2, 3]) * a([0, 1, 2]) + a([0, 1, 3]) * a([1, 2, 3]))
      @test FpKernel.sq_cochain(K, 2, 1, α) == (expect ? SparseVec([top], [1]) : SparseVec())
    end
    # the ordered term set: ((0,2,3),(0,1,2)) + ((0,1,3),(1,2,3)), and nothing else
    F = faces(K, 2)
    @test Set((t, u) for t in F for u in F if FpKernel._sq_pair_order(t, u, 2) == 1) ==
          Set([([0, 2, 3], [0, 1, 2]), ([0, 1, 3], [1, 2, 3])])
  end

  @testset "(a) sq_cochain = the per-simplex formula on random cochains: $(c.first)" for c in s_complexes
    K = complex_from_facets(c.second)
    D = dimension(K)
    rng = SplitMix64(UInt64(sum(codeunits(c.first))))
    for n in 0:D, k in 0:(n + 1)
      trials = [s_random_f2(rng, K, n) for _ in 1:3]
      push!(trials, random_cochain(rng, K, n, 2))                                  # sparser
      push!(trials, sparse_mod(collect(1:n_faces(K, n)), ones(Int, n_faces(K, n)), 2))   # all ones
      ok = all(trials) do α
        w = FpKernel.sq_cochain(K, n, k, α)
        check_sparse(w, 2; n = n_faces(K, n + k))
        w == s_sq_reference(K, n, k, α) && w == FpKernel._sq_cochain_allpairs(K, n, k, α)
      end
      @test ok
      ok || @info "sq_cochain disagrees with the reference" c.first n k
      # above the dimension, and for k > n, the zero cochain
      n + k > D && @test all(α -> iszero(FpKernel.sq_cochain(K, n, k, α)), trials)
      k > n && @test all(α -> iszero(FpKernel.sq_cochain(K, n, k, α)), trials)
    end
  end

  @testset "the face numbering does not change Sq^k" begin
    for name in ("RP^3 (Kuehnel)", "T^3 (3x3x3 Freudenthal)", "genus-3 surface")
      Ks = [builtin(name; order = o) for o in FACE_ORDERS]
      K1 = Ks[1]
      rng = SplitMix64(17)
      for n in 1:dimension(K1), k in 1:n
        n + k <= dimension(K1) || continue
        α1 = s_random_f2(rng, K1, n)
        tuples = [face(K1, n, i) for i in α1.idx]
        sets = map(Ks) do K
          α = sparse_mod([face_index(K, n, f) for f in tuples], ones(Int, length(tuples)), 2)
          s_face_set(K, n + k, FpKernel.sq_cochain(K, n, k, α))
        end
        @test all(==(sets[1]), sets)
      end
    end
  end

  @testset "(b) Sq^n α = α ∪ α (Alexander–Whitney) and Sq^0 = id, on cochains" begin
    for c in s_complexes
      K = complex_from_facets(c.second)
      rng = SplitMix64(99)
      for n in 0:dimension(K)
        for _ in 1:3
          α = s_random_f2(rng, K, n)
          @test FpKernel.sq_cochain(K, n, 0, α) == α
          2n <= dimension(K) && @test FpKernel.sq_cochain(K, n, n, α) == cup(K, 2, n, α, n, α)
          # a non-canonical input (unsorted, repeated, integer values) is read mod 2
          isempty(α.idx) && continue
          β = SparseVec([reverse(α.idx); α.idx[1]], [fill(3, length(α.idx)); 2])
          @test FpKernel.sq_cochain(K, n, 0, β) == α
          2n <= dimension(K) && @test FpKernel.sq_cochain(K, n, n, β) == cup(K, 2, n, α, n, α)
        end
      end
    end
  end

  @testset "(c) cocycles to cocycles, coboundaries to coboundaries: Sq^k is defined on classes" begin
    for c in [s_complexes; "RP^2 ⊔ RP^3 ⊔ RP^4" => s_disjoint_union(kuehnel_rp_facets(2),
                                                                   kuehnel_rp_facets(3), kuehnel_rp_facets(4))]
      K = complex_from_facets(c.second)
      O = own_cohomology(K, 2)
      R = O.reduction
      rng = SplitMix64(UInt64(7 + sum(codeunits(c.first))))
      D = dimension(K)
      for n in 0:D, k in 0:n
        n + k <= D || continue
        δr(d) = d == 0 ? SparseVec() : coboundary(K, d - 1, s_random_f2(rng, K, d - 1), 2)
        cyc() = FpKernel.add(linear_combination([randint(rng, 2) for _ in 1:n_classes(O, n)],
                                                O.reps[n + 1], 2), δr(n), 2)
        for _ in 1:3
          z, z2, b = cyc(), cyc(), δr(n)
          @test is_cocycle(K, n, z, 2) && is_cocycle(K, n, b, 2)
          sz = FpKernel.sq_cochain(K, n, k, z)
          @test is_cocycle(K, n + k, sz, 2)
          # Sq^k of a coboundary is a coboundary
          @test is_coboundary(R, n + k, FpKernel.sq_cochain(K, n, k, b))
          # changing the representative changes Sq^k by a coboundary ...
          @test is_coboundary(R, n + k, FpKernel.add(FpKernel.sq_cochain(K, n, k, FpKernel.add(z, b, 2)), sz, 2))
          # ... and Sq^k is additive on classes
          sum3 = FpKernel.add(FpKernel.add(FpKernel.sq_cochain(K, n, k, FpKernel.add(z, z2, 2)), sz, 2),
                              FpKernel.sq_cochain(K, n, k, z2), 2)
          @test is_coboundary(R, n + k, sum3)
        end
      end
    end
  end

  @testset "a change of stored basis conjugates the matrix: sq_matrix(S) = M⁻¹ A M" begin
    rng = SplitMix64(2027)
    for (name, facets) in ("RP^2 ⊔ RP^3 ⊔ RP^4" => s_disjoint_union(kuehnel_rp_facets(2), kuehnel_rp_facets(3),
                                                                  kuehnel_rp_facets(4)),
                           "RP^3 ⊔ T^3" => s_disjoint_union(kuehnel_rp_facets(3), freudenthal_t3_facets(3)))
      K = complex_from_facets(facets)
      O = own_cohomology(K, 2)
      D = dimension(K)
      Ms = [n_classes(O, d) == 0 ? zeros(Int, 0, 0) : random_invertible(rng, n_classes(O, d), 2) for d in 0:D]
      reps = map(0:D) do d
        map(1:n_classes(O, d)) do j
          z = linear_combination(Ms[d + 1][:, j], O.reps[d + 1], 2)
          d == 0 ? z : FpKernel.add(z, coboundary(K, d - 1, s_random_f2(rng, K, d - 1), 2), 2)
        end
      end
      S = stored_cohomology(O.reduction, reps, [["s$(d)_$(i)" for i in 1:n_classes(O, d)] for d in 0:D])
      @test is_basis(S)
      nonzero = 0
      for n in 0:D, k in 0:(D - n)
        A, B = FpKernel.sq_matrix(O, k, n), FpKernel.sq_matrix(S, k, n)
        @test size(B) == (n_classes(O, n + k), n_classes(O, n))
        isempty(B) && continue
        @test B == matmul(matinv(Ms[n + k + 1], 2), matmul(A, Ms[n + 1], 2), 2)
        k == 0 && @test B == I_(n_classes(O, n))
        k >= 1 && (nonzero += count(!iszero, B))
        # sq(S, k, (n, i)) is column i
        @test all(i -> FpKernel.sq(S, k, (n, i)) == B[:, i], 1:n_classes(S, n))
      end
      @test nonzero > 0      # the comparison is not between zero matrices
    end
  end

  @testset "(e) Sq^j x^k = C(k, j) x^(k+j) on RP^n (own basis): $name" for (name, facets) in
      [["RP^$n (Kuehnel)" => kuehnel_rp_facets(n) for n in 2:5];
       ["RP^$n (catalogue)" => n for n in 2:5]]
    K = facets isa Int ? s_catalogue("RP^$facets") : complex_from_facets(facets)
    if isnothing(K)
      s_skip(name)
    else
      n = dimension(K)
      S = own_cohomology(K, 2)
      @test S.reduction.betti == ones(Int, n + 1)
      # H^k = F_2 has one non-zero class, so the own basis class e_k is x^k once
      # x^k ≠ 0: check that x^k generates H^k
      xk = [1]
      for k in 2:n
        xk = cup(S, 1, [1], k - 1, xk)
        @test xk == [1]
      end
      for k in 1:n, j in 0:(n - k)
        @test FpKernel.sq(S, j, (k, 1)) == [binomial(k, j) % 2]
        @test FpKernel.sq_matrix(S, j, k) == reshape([binomial(k, j) % 2], 1, 1)
      end
      # Sq^1 x = x² is non-zero: the computation is not trivially zero
      @test FpKernel.sq(S, 1, (1, 1)) == [1]
    end
  end

  @testset "(e) CP^2: Sq^2 x = x² ≠ 0" begin
    K = s_catalogue("CP^2")
    if isnothing(K)
      s_skip("CP^2")
    else
      S = own_cohomology(K, 2)
      @test S.reduction.betti == [1, 0, 1, 0, 1]
      @test FpKernel.sq(S, 2, (2, 1)) == [1] == cup(S, (2, 1), (2, 1))
      @test size(FpKernel.sq_matrix(S, 1, 2)) == (0, 1)        # H^3 = 0
      @test FpKernel.sq(S, 1, (2, 1)) == Int[]
    end
  end

  @testset "(e) CP^3: Sq^{2j} y^k = C(k, j) y^(k+j)" begin
    K = s_catalogue("CP^3")
    if isnothing(K)
      s_skip("CP^3")
    else
      S = own_cohomology(K, 2)
      @test S.reduction.betti == [1, 0, 1, 0, 1, 0, 1]
      # H^{2k} = F_2, so the own basis class is y^k once y^k ≠ 0
      @test cup(S, (2, 1), (2, 1)) == [1] && cup(S, 4, [1], 2, [1]) == [1]
      for k in 1:3, j in 0:(3 - k)
        @test FpKernel.sq(S, 2j, (2k, 1)) == [binomial(k, j) % 2]
      end
      # Sq^2 y = y² ≠ 0 but Sq^2 y² = 2y³ = 0; the odd squares land in zero groups
      @test FpKernel.sq(S, 2, (2, 1)) == [1] && FpKernel.sq(S, 2, (4, 1)) == [0]
      @test all(size(FpKernel.sq_matrix(S, 1, n)) == (0, 1) for n in (2, 4))
    end
  end

  @testset "(e) HP^2: Sq^4 u = u² ≠ 0, Sq^1 = Sq^2 = Sq^3 = 0 on H^4" begin
    K = s_catalogue("HP^2")
    if isnothing(K)
      s_skip("HP^2")
    else
      S = own_cohomology(K, 2)
      @test S.reduction.betti == [1, 0, 0, 0, 1, 0, 0, 0, 1]
      @test FpKernel.sq(S, 4, (4, 1)) == [1] == cup(S, (4, 1), (4, 1))
      u = S.reps[5][1]
      for j in 1:3
        @test size(FpKernel.sq_matrix(S, j, 4)) == (0, 1)      # H^{4+j} = 0
        # and on cochains Sq^j u is a cocycle, hence a coboundary there
        w = FpKernel.sq_cochain(K, 4, j, u)
        @test is_cocycle(K, 4 + j, w, 2) && is_coboundary(S.reduction, 4 + j, w)
      end
    end
  end

  @testset "(e) K3: Sq^2 = 0 on H^2 (K3 is spin), with a non-degenerate pairing" begin
    K = s_catalogue("K3")
    if isnothing(K)
      s_skip("K3")
    else
      S = own_cohomology(K, 2)
      @test S.reduction.betti == [1, 0, 22, 0, 1]
      M = FpKernel.sq_matrix(S, 2, 2)
      @test M == zeros(Int, 1, 22)
      # Sq^2 x = x², and the cup pairing H^2 × H^2 → H^4 = F_2 is non-degenerate,
      # so the zero row says the form is even, not that H^4 is missed
      G = [only(cup(S, (2, i), (2, j))) for i in 1:22, j in 1:22]
      @test [G[i, i] for i in 1:22] == M[1, :]
      @test !isnothing(matinv(G, 2))
    end
  end

  # Two checks that share nothing with the oracle in oracle/: Sq^n x = x² in the
  # stored basis (cup.jl, which the gate has matched to structure_constants), and
  # rank(Sq^1 : H^k → H^{k+1}) = rank of the first Bockstein = the number of
  # invariant factors of H_k(X; Z) with 2-adic valuation exactly 1 (a summand
  # Z/2^r with r >= 2 is seen by the higher Bocksteins only), from homology.Z.
  @testset "stored basis, every catalogue space: Sq^n x = x², rank Sq^1 from H_*(Z)" begin
    index = joinpath(CACHE, "index.tsv")
    if isfile(index)
      hdr = split(readline(index), '\t')
      col(n) = findfirst(==(n), hdr)
      rows = filter(r -> r[col("has_ring_records")] == "true",
                    [split(l, '\t') for l in readlines(index)[2:end] if !isempty(l)])
      @test length(rows) == 198
      bad, nslots, nsq, nrank, nonzero_sq1 = String[], 0, 0, 0, 0
      for row in rows
        stem, space = String(row[col("stem")]), String(row[col("space")])
        r = gate(prepare_complex(joinpath(CACHE, "$stem.txt")), ring_record_path(RECORDS, stem, 2), 2;
                 stem = stem, space = space, expected_sha = row[col("facets_sha256")])
        if !passed(r)
          push!(bad, "$stem: gate failed: $(gate_message(r))")
          continue
        end
        S, D = r.cohomology, dimension(r.cohomology.K)
        H = read_homology_record(homology_record_path(RECORDS, stem, "Z"))
        length(H.invariant_factors) == D + 1 || push!(bad, "$stem: homology.Z has $(length(H.invariant_factors)) degrees")
        for d in 0:min(D, length(H.invariant_factors) - 1)
          rk = s_rank_mod2(FpKernel.sq_matrix(S, 1, d))
          want = count(f -> s_v2(f) == 1, H.invariant_factors[d + 1])
          nrank += 1
          nonzero_sq1 += rk
          rk == want || push!(bad, "$stem: rank Sq^1 on H^$d is $rk, but H_$d(Z) has $want factors with v_2 = 1")
        end
        for n in 0:D, k in 1:(D - n)
          M = FpKernel.sq_matrix(S, k, n)
          nslots += 1
          size(M) == (n_classes(S, n + k), n_classes(S, n)) || push!(bad, "$stem Sq^$k on H^$n: shape $(size(M))")
          all(x -> x == 0 || x == 1, M) || push!(bad, "$stem Sq^$k on H^$n: entries not residues")
          k > n && !iszero(M) && push!(bad, "$stem Sq^$k on H^$n: non-zero above the instability range")
          if k == n
            for i in 1:n_classes(S, n)
              nsq += 1
              M[:, i] == cup(S, (n, i), (n, i)) || push!(bad, "$stem: Sq^$n x_$i != x_$i²")
            end
          end
        end
      end
      @test isempty(bad)
      isempty(bad) || @info "stored-basis Sq failures" bad
      @test nsq > 0 && nslots > 0 && nrank > 0
      @test nonzero_sq1 > 0         # the rank check is not between zero maps only
    else
      s_skip("index.tsv")
    end
  end

  @testset "arguments, shapes and fast paths" begin
    K = builtin("RP^2 (Kuehnel)")
    S = own_cohomology(K, 2)
    α = S.reps[2][1]
    @test_throws ArgumentError FpKernel.sq_cochain(K, -1, 0, SparseVec())
    @test_throws ArgumentError FpKernel.sq_cochain(K, 1, -1, α)
    @test_throws ArgumentError FpKernel.sq_cochain(K, 1, 1, SparseVec([n_faces(K, 1) + 1], [1]))
    @test_throws ArgumentError FpKernel.sq_cochain(K, 3, 0, SparseVec([1], [1]))   # no 3-faces
    @test_throws ArgumentError FpKernel.sq_cochain(K, 1, 1, SparseVec([0], [1]))
    @test iszero(FpKernel.sq_cochain(K, 1, 2, α))                                 # k > n
    @test iszero(FpKernel.sq_cochain(K, 2, 1, S.reps[3][1]))                      # above dim
    @test iszero(FpKernel.sq_cochain(K, 1, typemax(Int), α))                      # no overflow
    @test iszero(FpKernel.sq_cochain(K, 7, 1, SparseVec()))
    @test iszero(FpKernel.sq_cochain(K, 1, 1, SparseVec([1, 2], [2, 4])))         # even values are 0
    # classes
    @test FpKernel.sq(S, 1, (1, 1)) == [1]
    @test FpKernel.sq(S, 0, (2, 1)) == [1]
    @test FpKernel.sq(S, 1, (2, 1)) == Int[]                                      # above dim
    @test FpKernel.sq(S, typemax(Int), (1, 1)) == Int[]
    @test FpKernel.sq(S, 2, (0, 1)) == [0]                                        # k > n
    @test_throws ArgumentError FpKernel.sq(S, 1, (1, 2))
    @test_throws ArgumentError FpKernel.sq(S, 1, (1, 0))
    @test_throws ArgumentError FpKernel.sq(S, 1, (3, 1))
    @test_throws ArgumentError FpKernel.sq(S, -1, (1, 1))
    @test_throws ArgumentError FpKernel.sq(S, 1, (-1, 1))
    @test_throws ArgumentError FpKernel.sq_matrix(S, -1, 1)
    @test_throws ArgumentError FpKernel.sq_matrix(S, 1, -1)
    @test size(FpKernel.sq_matrix(S, 1, 2)) == (0, 1)
    @test size(FpKernel.sq_matrix(S, 1, 5)) == (0, 0)
    @test size(FpKernel.sq_matrix(S, typemax(Int), 1)) == (0, 1)
    @test FpKernel.sq_matrix(S, 1, 1) == reshape([1], 1, 1)
    # only F_2
    S3 = own_cohomology(K, 3)
    @test_throws ArgumentError FpKernel.sq(S3, 1, (1, 1))
    @test_throws ArgumentError FpKernel.sq_matrix(S3, 1, 1)
    @test_throws ArgumentError FpKernel.sq_matrix(own_cohomology(builtin("S^2"), 5), 1, 1)
    # a stored representative that is not a cocycle is refused, not squared
    j = findfirst(j -> !is_cocycle(K, 1, SparseVec([j], [1]), 2), 1:n_faces(K, 1))
    junk = stored_cohomology(S.reduction, [S.reps[1], [SparseVec([j], [1])], S.reps[3]], S.labels)
    @test_throws ArgumentError FpKernel.sq(junk, 1, (1, 1))
    @test_throws ArgumentError FpKernel.sq_matrix(junk, 1, 1)
    # ... but where the target group is 0 nothing is built, so a non-cocycle source
    # class is not refused: a circle beside a filled triangle, H^1 = F_2, H^2 = 0,
    # with the class of H^1 plus an edge of the triangle (independent, so a basis)
    Kc = complex_from_facets([[0, 1], [0, 2], [1, 2], [3, 4, 5]])
    Oc = own_cohomology(Kc, 2)
    @test [n_classes(Oc, d) for d in 0:2] == [2, 1, 0]
    badc = FpKernel.add(Oc.reps[2][1], SparseVec([face_index(Kc, 1, [3, 4])], [1]), 2)
    Sbadc = stored_cohomology(Oc.reduction, [Oc.reps[1], [badc], Oc.reps[3]], Oc.labels)
    @test is_basis(Sbadc) && !is_cocycle(Kc, 1, badc, 2)
    @test FpKernel.sq_matrix(Sbadc, 1, 1) == zeros(Int, 0, 1)
    @test FpKernel.sq(Sbadc, 1, (1, 1)) == Int[]
    # A degree whose stored classes are not a basis is refused, source or target, before
    # the fast path, as bockstein_matrix refuses it (a "matrix in the stored basis" of a
    # non-basis names nothing). S^3 with a junk class in degree 1, where H^1 = 0:
    K3 = builtin("S^3")
    O3 = own_cohomology(K3, 2)
    j3 = findfirst(j -> !is_cocycle(K3, 1, SparseVec([j], [1]), 2), 1:n_faces(K3, 1))
    junk3 = stored_cohomology(O3.reduction, [O3.reps[1], [SparseVec([j3], [1])], O3.reps[3], O3.reps[4]],
                              [O3.labels[1], ["junk"], O3.labels[3], O3.labels[4]])
    for f in (() -> FpKernel.sq_matrix(junk3, 1, 1), () -> FpKernel.sq(junk3, 1, (1, 1)),
              () -> FpKernel.sq(junk3, 2, (1, 1)), () -> FpKernel.sq_matrix(junk3, 1, 0))  # (as the target)
      err = try f(); nothing catch e; e end
      @test err isa ArgumentError && occursin("not a basis of H^1", err.msg)
    end
    # target degrees (maths review M2), with a non-zero source and target: RP^2 with the
    # class of H^2 duplicated; RP^3 with an extra non-cocycle class in degree 2 (two
    # classes for dim H^2 = 1); RP^3 with its class of degree 2 replaced by a non-cocycle
    # (independent and of the right count: refused by the target cocycle check)
    dup = stored_cohomology(S.reduction, [S.reps[1], S.reps[2], [S.reps[3][1], S.reps[3][1]]],
                            [S.labels[1], S.labels[2], ["w", "w_dup"]])
    R3 = builtin("RP^3 (Kuehnel)")
    O3r = own_cohomology(R3, 2)
    j = findfirst(j -> !is_cocycle(R3, 2, SparseVec([j], [1]), 2), 1:n_faces(R3, 2))
    extra = stored_cohomology(O3r.reduction, [O3r.reps[1], O3r.reps[2], [O3r.reps[3][1], SparseVec([j], [1])],
                                              O3r.reps[4]], [O3r.labels[1], O3r.labels[2], ["x2", "junk"], O3r.labels[4]])
    noncoc = stored_cohomology(O3r.reduction, [O3r.reps[1], O3r.reps[2],
                                               [FpKernel.add(O3r.reps[3][1], SparseVec([j], [1]), 2)], O3r.reps[4]],
                               O3r.labels)
    @test !is_basis(dup) && !is_basis(extra) && is_basis(noncoc) && !is_cocycle(R3, 2, noncoc.reps[3][1], 2)
    for (T, why) in ((dup, "not a basis of H^2"), (extra, "not a basis of H^2"),
                     (noncoc, "of degree 2 is not a cocycle mod 2"))
      for f in (() -> FpKernel.sq_matrix(T, 1, 1), () -> FpKernel.sq(T, 1, (1, 1)))
        err = try f(); nothing catch e; e end
        @test err isa ArgumentError && occursin(why, err.msg)
      end
    end
    @test FpKernel.sq_matrix(O3r, 1, 1) == reshape([1], 1, 1)        # the honest basis: Sq^1 x = x^2
    # nothing in S is mutated
    O = own_cohomology(builtin("RP^3 (Kuehnel)"), 2)
    before = deepcopy((O.reps, O.reduction.B[3].cols, O.bases[3].cols))
    for n in 0:3, k in 0:3
      FpKernel.sq_matrix(O, k, n)
    end
    @test (O.reps, O.reduction.B[3].cols, O.bases[3].cols) == before
  end
end
