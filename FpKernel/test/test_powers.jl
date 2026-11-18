#=
Tests of powers.jl: P^k (odd p) and Sq^k (p = 2) evaluated from the native
May–Steenrod chains.

    julia --project=FpKernel FpKernel/test/test_powers.jl

Without the catalogue cache (cache/canonical/, written by
scripts/export_facets.jl and ignored by git) the catalogue and suspension
testsets are skipped with a warning, never silently passed; the rest builds
its complexes in code.

The suspension tests decide the sign ε of the evaluation (KOSZUL_DEFAULT):
[P^1 σz] = σ[P^1 z] in H^*(ΣK; F_3) for every class z of even degree n, σz of
odd degree n + 1, on ΣCP^3 (n = 2) and ΣHP^2 (n = 4). Exactly one of
ε ∈ {(−1)^n, 1} passes, and it is the Koszul sign (−1)^n.
=#

isdefined(Main, :FPKERNEL_TEST_HELPERS) || include(joinpath(@__DIR__, "helpers.jl"))

"All `m`-element subsets of `0:N`, as ascending vectors."
function m_subsets(N::Int, m::Int)
  out, acc = Vector{Int}[], Int[]
  function rec(start)
    length(acc) == m && return push!(out, copy(acc))
    for u in start:N
      push!(acc, u)
      rec(u + 1)
      pop!(acc)
    end
  end
  rec(0)
  return out
end

"""
Medina-Mardones' Sq^k α = α ∪_{n−k} α over F_2, one simplex at a time
(arXiv:2105.08025, Def. 7, as the contract pins it): for every (n+k)-face σ of
K, the sum over U ⊆ {0..N} with |U| = 2k, U^0 = {u_j : u_j ≡ j (mod 2)} (j from
1), U^1 = U ∖ U^0 and |U^0| = |U^1| = k, of α(d_{U^0}σ)·α(d_{U^1}σ), d_V
deleting the vertices at the positions in V.
"""
function m_mm_square(K, n::Int, k::Int, α::SparseVec)
  N = n + k
  N > dimension(K) && return SparseVec()
  val = Dict(face(K, n, i) => v for (i, v) in zip(α.idx, α.val))
  Us = m_subsets(N, 2k)
  idx = Int[]
  for (s, σ) in enumerate(faces(K, N))
    acc = 0
    for U in Us
      U0 = [u for (j, u) in enumerate(U) if mod(u, 2) == mod(j, 2)]
      length(U0) == k || continue
      U1 = setdiff(U, U0)
      acc += get(val, [σ[i + 1] for i in 0:N if !(i in U0)], 0) *
             get(val, [σ[i + 1] for i in 0:N if !(i in U1)], 0)
    end
    isodd(acc) && push!(idx, s)
  end
  return SparseVec(idx, ones(Int, length(idx)))
end

"ΣK = K ∪ K*a ∪ K*b, the new vertices a < b ordered after every vertex of K."
function m_suspend(K)
  a, b = K.n_vertices, K.n_vertices + 1
  return complex_from_facets(vcat([[f; a] for f in K.facets], [[f; b] for f in K.facets]))
end

"σz on ΣK for a d-cochain z on K: (σz)(τ ∪ {a}) = z(τ), 0 elsewhere."
function m_cone(K, ΣK, d::Int, z::SparseVec, p::Int)
  a = K.n_vertices
  idx = [face_index(ΣK, d + 1, [face(K, d, i); a]) for i in z.idx]
  all(>(0), idx) || error("a cone face τ ∪ {a} is missing from ΣK")
  return sparse_mod(idx, z.val, p)
end

"The catalogue rows with ring records, from CACHE/index.tsv, or `nothing` without it."
function m_catalogue()
  index = joinpath(CACHE, "index.tsv")
  isfile(index) || return nothing
  hdr = split(readline(index), '\t')
  col(n) = findfirst(==(n), hdr)
  rows = [split(l, '\t') for l in readlines(index)[2:end] if !isempty(l)]
  return [(space = String(r[col("space")]), stem = String(r[col("stem")]),
           sha = String(r[col("facets_sha256")])) for r in rows if r[col("has_ring_records")] == "true"]
end

"The gate on one catalogue row at p: a `GateResult` (use its cohomology only if it passed)."
m_gate(row, p; order = DEFAULT_ORDER) =
  gate(prepare_complex(joinpath(CACHE, "$(row.stem).txt"); order = order),
       ring_record_path(RECORDS, row.stem, p), p; stem = row.stem, space = row.space,
       expected_sha = row.sha)

"Stored-basis coordinates of x^m, x the class with coordinates `x` in degree d."
function m_cup_power(S, d::Int, x::Vector{Int}, m::Int)
  y = x
  for j in 2:m
    y = cup(S, d, x, (j - 1) * d, y)
  end
  return y
end

m_unit(m, i) = [Int(j == i) for j in 1:m]

"""
For every stored degree-n class z of S: whether [P^k σz] = σ[P^k z] in
H^{N+1}(ΣK) (N the degree of P^k z), whether P^k σz = λ·σ(P^k z) exactly on
cochains, and whether σ[P^k z] ≠ 0 (so that the check can fail).
"""
function m_suspension_check(S, ΣK, RΣ, n::Int, k::Int; koszul::Bool, λ::Int = 1)
  K, p = S.K, S.p
  N = p == 2 ? n + k : n + 2k * (p - 1)
  holds, exact, nonvacuous = Bool[], Bool[], Bool[]
  for z in S.reps[n + 1]
    σPz = m_cone(K, ΣK, N, FpKernel.power_cochain(K, n, k, z, p; koszul), p)
    Pσz = FpKernel.power_cochain(ΣK, n + 1, k, m_cone(K, ΣK, n, z, p), p; koszul)
    push!(nonvacuous, !is_coboundary(RΣ, N + 1, σPz))
    push!(holds, is_coboundary(RΣ, N + 1, FpKernel.sub(Pσz, σPz, p)))
    push!(exact, Pσz == FpKernel.scale(λ, σPz, p))
  end
  return holds, exact, nonvacuous
end

@testset "reduced powers (powers.jl)" begin

  @testset "p = 2: the chains evaluate to Medina-Mardones' cup-i squares" begin
    rng = SplitMix64(0x5eed)
    # the full 9-simplex: every (n, k) with k <= n, n + k <= 9, on every face
    Δ = complex_from_facets([collect(0:9)])
    for n in 0:9, k in 0:min(n, 9 - n), _ in 1:2
      α = random_cochain(rng, Δ, n, 2)
      @test FpKernel.power_cochain(Δ, n, k, α, 2) == m_mm_square(Δ, n, k, α)
    end
    for name in ("RP^3 (Kuehnel)", "T^3 (3x3x3 Freudenthal)", "S^4", "genus-3 surface")
      K = builtin(name)
      for n in 0:dimension(K), k in 0:min(n, dimension(K) - n)
        α = random_cochain(rng, K, n, 2)
        @test FpKernel.power_cochain(K, n, k, α, 2) == m_mm_square(K, n, k, α)
      end
    end
    # by hand, ComCH's docstring vector ((0,2,3),(0,1,2)) + ((0,1,3),(1,2,3)) on
    # the 3-simplex: α = [0,2,3] + [0,1,2] gives 1, α = [0,1,3] + [0,1,2] gives 0
    Δ3 = complex_from_facets([collect(0:3)])
    f(v) = face_index(Δ3, 2, v)
    @test FpKernel.power_cochain(Δ3, 2, 1, sparse_mod([f([0, 2, 3]), f([0, 1, 2])], [1, 1], 2), 2) ==
          SparseVec([1], [1])
    @test iszero(FpKernel.power_cochain(Δ3, 2, 1, sparse_mod([f([0, 1, 3]), f([0, 1, 2])], [1, 1], 2), 2))
  end

  @testset "P^0 and Sq^0 are the identity, with the Koszul sign" begin
    rng = SplitMix64(0x0)
    Δ = complex_from_facets([collect(0:6)])
    for n in 0:5
      α = random_cochain(rng, Δ, n, 3)
      @test FpKernel.power_cochain(Δ, n, 0, α, 3) == α
      # without it, P^0 = (−1)^n: −id in odd degrees
      @test FpKernel.power_cochain(Δ, n, 0, α, 3; koszul = false) ==
            (iseven(n) ? α : FpKernel.scale(-1, α, 3))
      β = random_cochain(rng, Δ, n, 2)
      @test FpKernel.power_cochain(Δ, n, 0, β, 2) == β
    end
    for n in 0:2, koszul in (true, false)       # p = 5: p(p−1)/2 = 10 is even, no sign
      α = random_cochain(rng, Δ, n, 5)
      @test FpKernel.power_cochain(Δ, n, 0, α, 5; koszul) == α
    end
  end

  @testset "P^1 x = x^p at cochain level in degree 2" begin
    # the chain is the p-fold Alexander–Whitney product (one term, coefficient 1)
    rng = SplitMix64(0x2)
    for p in (3, 5)
      Δ = complex_from_facets([collect(0:(2p + 2))])
      nf = n_faces(Δ, 2)
      α = sparse_mod(1:nf, [1 + randint(rng, p - 1) for _ in 1:nf], p)   # non-zero everywhere
      x = α
      for j in 2:p
        x = cup(Δ, p, 2, α, 2(j - 1), x)
      end
      @test FpKernel.nnz(x) == n_faces(Δ, 2p)
      @test FpKernel.power_cochain(Δ, 2, 1, α, p) == x
    end
  end

  @testset "the image of a coboundary is a cocycle (on the standard simplex)" begin
    # δ(P δβ) = 0: a wrong term breaks this (a wrong global sign does not).
    # Random coboundaries until three have a non-zero image, so it is not vacuous.
    rng = SplitMix64(0xc0b)
    for (p, k, n) in vcat([(3, 1, n) for n in 2:5], [(2, k, n) for k in 1:4 for n in k:(8 - k)])
      N = p == 2 ? n + k : n + 2k * (p - 1)
      Δ = complex_from_facets([collect(0:(N + 1))])
      cocycles, nonzero = true, 0
      for _ in 1:100
        α = coboundary(Δ, n - 1, random_cochain(rng, Δ, n - 1, p), p)
        z = FpKernel.power_cochain(Δ, n, k, α, p)
        cocycles &= is_cocycle(Δ, N, z, p)
        nonzero += !iszero(z)
        nonzero == 3 && break
      end
      @test cocycles
      @test nonzero == 3
    end
  end

  @testset "API: shapes, fast paths, errors" begin
    @test FpKernel.KOSZUL_DEFAULT === true
    K = builtin("RP^2 (Kuehnel)")
    O = own_cohomology(K, 2)
    @test FpKernel.power_matrix(O, 1, 1) == reshape([1], 1, 1)        # Sq^1 x = x^2
    @test FpKernel.power(O, 1, (1, 1)) == [1]
    @test FpKernel.power_matrix(O, 0, 2) == reshape([1], 1, 1)        # Sq^0 = id
    @test FpKernel.power_matrix(O, 1, 2) == zeros(Int, 0, 1)          # H^3: above the dimension
    @test FpKernel.power(O, 1, (2, 1)) == Int[]
    @test_throws ArgumentError FpKernel.power_matrix(O, 2, 1)         # k > n: instability
    @test_throws ArgumentError FpKernel.power_matrix(O, -1, 1)
    @test_throws ArgumentError FpKernel.power(O, 1, (1, 2))           # no class 2
    @test_throws ArgumentError FpKernel.power(O, 1, (3, 1))
    O3 = own_cohomology(K, 3)                                         # H^*(RP^2; F_3) = F_3
    @test FpKernel.power_matrix(O3, 1, 2) == zeros(Int, 0, 0)         # both groups 0
    @test FpKernel.power_matrix(O3, 1, 3) == zeros(Int, 0, 0)
    @test_throws ArgumentError FpKernel.power_matrix(O3, 2, 3)        # 2k > n, even with zero groups
    # cochain level: bad input throws, the fast path builds nothing
    α = SparseVec([1, 2], [1, 1])
    @test_throws ArgumentError FpKernel.power_cochain(K, 1, 1, α, 4)
    @test_throws ArgumentError FpKernel.power_cochain(K, 1, 2, α, 2)
    @test_throws ArgumentError FpKernel.power_cochain(K, 1, 1, SparseVec([n_faces(K, 1) + 1], [1]), 2)
    @test_throws ArgumentError FpKernel.power_cochain(K, 2, 1, SparseVec([n_faces(K, 2) + 1], [1]), 3)
    @test iszero(FpKernel.power_cochain(K, 2, 1, SparseVec([1], [1]), 3))   # N = 6 > 2
    @test iszero(FpKernel.power_cochain(K, 1, 1, SparseVec(), 2))
    # a non-canonical cochain (unsorted, unreduced) is canonicalised first
    @test FpKernel.power_cochain(K, 1, 1, SparseVec([5, 2, 5], [1, 3, 1]), 2) ==
          FpKernel.power_cochain(K, 1, 1, SparseVec([2], [1]), 2)
    # an absurd k is unstable, never wrapped into a stable one: in wrapping
    # arithmetic P^(2^62+1) on degree 2 at p = 3 was evaluated as P^1, and
    # P^(2^62) as P^0 (the identity); an absurd n overflows N and is refused
    T3 = own_cohomology(builtin("T^2 (7 vertices)"), 3)               # H^2 = F_3
    Δ6 = complex_from_facets([collect(0:6)])
    for k in (2^62, 2^62 + 1, typemax(Int))
      @test_throws ArgumentError FpKernel.power_matrix(T3, k, 2)
      @test_throws ArgumentError FpKernel.power(T3, k, (2, 1))
      @test_throws ArgumentError FpKernel.power_cochain(Δ6, 2, k, SparseVec([1, 5, 9], [1, 2, 1]), 3)
    end
    @test_throws ArgumentError FpKernel.power_cochain(K, typemax(Int), 1, SparseVec(), 2)
    @test_throws ArgumentError FpKernel.power_matrix(O, 1, typemax(Int))
    # a stored "representative" that is not a cocycle is refused
    bad = deepcopy(O.reps)
    bad[2][1] = SparseVec([1], [1])
    Sbad = stored_cohomology(O.reduction, bad, O.labels)
    @test_throws ArgumentError FpKernel.power_matrix(Sbad, 1, 1)
    # stored TARGET classes that are not a basis of cocycles are refused too, as
    # bockstein_matrix refuses them (they were evaluated into a "matrix in the stored
    # basis" of a non-basis). RP^2 with the class of H^2 duplicated:
    dup = stored_cohomology(O.reduction, [O.reps[1], O.reps[2], [O.reps[3][1], O.reps[3][1]]],
                            [O.labels[1], O.labels[2], ["w", "w_dup"]])
    @test !is_basis(dup)
    for f in (() -> FpKernel.power_matrix(dup, 1, 1), () -> FpKernel.power(dup, 1, (1, 1)))
      err = try f(); nothing catch e; e end
      @test err isa ArgumentError && occursin("not a basis of H^2", err.msg)
    end
    # RP^3 with an extra non-cocycle class in degree 2 (two classes for dim H^2 = 1),
    # and with its one class of degree 2 replaced by a non-cocycle (a basis, by count
    # and independence, of non-cocycles)
    R3 = builtin("RP^3 (Kuehnel)")
    O3r = own_cohomology(R3, 2)
    j = findfirst(j -> !is_cocycle(R3, 2, SparseVec([j], [1]), 2), 1:n_faces(R3, 2))
    extra = stored_cohomology(O3r.reduction, [O3r.reps[1], O3r.reps[2], [O3r.reps[3][1], SparseVec([j], [1])],
                                              O3r.reps[4]], [O3r.labels[1], O3r.labels[2], ["x2", "junk"], O3r.labels[4]])
    @test !is_basis(extra)
    @test_throws ArgumentError FpKernel.power_matrix(extra, 1, 1)
    @test_throws ArgumentError FpKernel.power(extra, 1, (1, 1))
    noncoc = stored_cohomology(O3r.reduction, [O3r.reps[1], O3r.reps[2],
                                               [FpKernel.add(O3r.reps[3][1], SparseVec([j], [1]), 2)], O3r.reps[4]],
                               O3r.labels)
    @test is_basis(noncoc) && !is_cocycle(R3, 2, noncoc.reps[3][1], 2)
    for f in (() -> FpKernel.power_matrix(noncoc, 1, 1), () -> FpKernel.power(noncoc, 1, (1, 1)))
      err = try f(); nothing catch e; e end
      @test err isa ArgumentError && occursin("of degree 2 is not a cocycle mod 2", err.msg)
    end
    @test FpKernel.power_matrix(O3r, 1, 1) == reshape([1], 1, 1)       # the honest basis: Sq^1 x = x^2
    # power is a column of power_matrix
    T3 = own_cohomology(builtin("T^3 (3x3x3 Freudenthal)"), 2)
    for n in 1:2, k in 1:min(n, 3 - n)
      M = FpKernel.power_matrix(T3, k, n)
      @test size(M) == (n_classes(T3, n + k), n_classes(T3, n))
      @test all(FpKernel.power(T3, k, (n, j)) == M[:, j] for j in 1:n_classes(T3, n))
      @test all(0 .<= M .< 2)
    end
  end

  @testset "p = 2 closed forms on RP^2..RP^4 (own basis)" begin
    # Sq^j x^k = C(k, j) x^(k+j); x^k generates H^k(RP^n; F_2)
    for m in 2:4
      O = own_cohomology(complex_from_facets(kuehnel_rp_facets(m)), 2)
      @test all(m_cup_power(O, 1, [1], k) == [1] for k in 1:m)
      for k in 1:m, j in 0:min(k, m - k)
        @test FpKernel.power_matrix(O, j, k) == reshape([mod(binomial(k, j), 2)], 1, 1)
      end
    end
  end

  @testset "catalogue: P^1 on CP^3 and HP^2 (p = 3); Sq on CP^2, CP^3, HP^2, K3 (p = 2)" begin
    cat = m_catalogue()
    if isnothing(cat)
      @warn "cache/canonical/index.tsv not found: SKIPPING P^1 on CP^3 and HP^2 " *
            "(run scripts/export_facets.jl in the main environment to create it)"
      @test_skip false
    else
      row(space) = only(r for r in cat if r.space == space)
      own(space, p) = own_cohomology(read_complex(joinpath(CACHE, "$(row(space).stem).txt")), p)
      # CP^3: P^1 y = y^3 ≠ 0, stored basis (gate) and own basis
      r = m_gate(row("CP^3"), 3)
      @test passed(r)
      for S in (r.cohomology, own("CP^3", 3))
        y3 = m_cup_power(S, 2, [1], 3)
        @test length(y3) == 1 && y3 != [0]
        @test FpKernel.power_matrix(S, 1, 2) == reshape(y3, 1, 1)
        @test FpKernel.power(S, 1, (2, 1)) == y3
      end
      # HP^2: P^1 : H^4 → H^8 is an isomorphism, P^1 u = c·u^2 with c ≠ 0
      r = m_gate(row("HP^2"), 3)
      @test passed(r)
      coefficient = Int[]
      for S in (r.cohomology, own("HP^2", 3))
        M = FpKernel.power_matrix(S, 1, 4)
        u2 = m_cup_power(S, 4, [1], 2)
        @test size(M) == (1, 1) && M[1, 1] != 0 && u2 != [0]
        push!(coefficient, mod(M[1, 1] * inv_mod(u2[1], 3), 3))
      end
      @info "HP^2: P^1 u = c·u^2 (stored basis, own basis)" c = coefficient
      # the face numbering changes nothing
      for (space, n) in (("CP^3", 2), ("HP^2", 4))
        Ms = [FpKernel.power_matrix(m_gate(row(space), 3; order = o).cohomology, 1, n) for o in FACE_ORDERS]
        @test allequal(Ms)
      end
      # p = 2: Sq^n x = x^2 for |x| = n, Sq^2 (y^2) = 0 on CP^3, K3 is spin (Sq^2 = 0 on H^2)
      for (space, n) in (("CP^2", 2), ("CP^3", 2), ("HP^2", 4))
        r = m_gate(row(space), 2)
        @test passed(r)
        S = r.cohomology
        @test FpKernel.power_matrix(S, n, n) == reshape(m_cup_power(S, n, [1], 2), 1, 1) != zeros(Int, 1, 1)
      end
      S = m_gate(row("CP^3"), 2).cohomology
      @test FpKernel.power_matrix(S, 2, 4) == zeros(Int, 1, 1)
      @test FpKernel.power_matrix(S, 1, 2) == zeros(Int, 0, 1)
      r = m_gate(row("K3"), 2)
      @test passed(r)
      @test n_classes(r.cohomology, 2) == 22
      @test FpKernel.power_matrix(r.cohomology, 2, 2) == zeros(Int, 1, 22)
    end
  end

  @testset "catalogue: every P^k slot at p = 3 on the 198 spaces; none at p = 5, 7, 11" begin
    cat = m_catalogue()
    if isnothing(cat)
      @warn "cache/canonical/index.tsv not found: SKIPPING the P^k slots of the catalogue " *
            "(run scripts/export_facets.jl in the main environment to create it)"
      @test_skip false
    else
      @test length(cat) == 198
      dims = Dict{String,Int}()
      with_slot, nonzero = Set{String}(), String[]
      for row in cat
        r = m_gate(row, 3)
        @test passed(r)
        passed(r) || continue
        S = r.cohomology
        D = dimension(S.K)
        dims[row.space] = D
        for k in 1:D, n in (2k):(D - 4k)            # 2k <= n and n + 2k(p − 1) <= D
          push!(with_slot, row.space)
          M = FpKernel.power_matrix(S, k, n)
          @test size(M) == (n_classes(S, n + 4k), n_classes(S, n))
          all(>(0), size(M)) && push!(nonzero, "$(row.space): P^$k H^$n → H^$(n + 4k) = $M")
          n == 2k || continue
          for j in 1:n_classes(S, n)                 # P^k x = x^3 when |x| = 2k
            @test M[:, j] == m_cup_power(S, n, m_unit(n_classes(S, n), j), 3)
          end
        end
      end
      @test length(dims) == 198
      @info "P^k slots at p = 3 (2k <= n, n + 4k <= dim)" spaces = sort(collect(with_slot)) nonzero_groups = nonzero
      @test with_slot == Set(["S^6", "CP^3", "NotIConnected(5,2)", "HP^2"])
      @test length(nonzero) == 2 && startswith(nonzero[1], "CP^3: P^1 H^2 → H^6") &&
            startswith(nonzero[2], "HP^2: P^1 H^4 → H^8")
      # p >= 5: P^k needs n >= 2k and n + 2k(p − 1) <= dim, so dim >= 2p >= 10 > 8
      @test maximum(values(dims)) == 8
      for p in (5, 7, 11)
        @test !any(n + 2k * (p - 1) <= D for D in values(dims) for k in 1:D for n in (2k):D)
      end
    end
  end

  @testset "suspension decides the sign ε" begin
    cat = m_catalogue()
    if isnothing(cat)
      @warn "cache/canonical/index.tsv not found: SKIPPING the suspension tests that fix the " *
            "sign of P^k on odd-degree classes (run scripts/export_facets.jl to create the cache)"
      @test_skip false
    else
      row(space) = only(r for r in cat if r.space == space)
      rng = SplitMix64(0x5a5a)
      timings = Pair{String,Float64}[]
      # (space, n, k, p): z ∈ H^n(K), σz ∈ H^{n+1}(ΣK); P^1 on σz uses the
      # odd-degree chain (n + 1 = 3, 5), which is where ε matters
      for (space, n, k, p) in (("CP^3", 2, 1, 3), ("HP^2", 4, 1, 3), ("CP^2", 2, 2, 2), ("HP^2", 4, 4, 2))
        t = @elapsed begin
          r = m_gate(row(space), p)
          @test passed(r)
          S = r.cohomology
          K = S.K
          ΣK = m_suspend(K)
          OΣ = own_cohomology(ΣK, p)                        # own-basis reduction of ΣK
          @test [n_classes(OΣ, d) for d in 2:(dimension(K) + 1)] ==
                [n_classes(S, d) for d in 1:dimension(K)]  # H^{d+1}(ΣK) ≅ H^d(K), d >= 1
          # δσ = σδ exactly, at cochain level
          for d in 0:(dimension(K) - 1)
            z = random_cochain(rng, K, d, p)
            @test coboundary(ΣK, d + 1, m_cone(K, ΣK, d, z, p), p) ==
                  m_cone(K, ΣK, d + 1, coboundary(K, d, z, p), p)
          end
          ht, et, nv = m_suspension_check(S, ΣK, OΣ.reduction, n, k; koszul = true)
          hf, ef, _ = m_suspension_check(S, ΣK, OΣ.reduction, n, k; koszul = false,
                                         λ = p == 2 ? 1 : -1)
          @test !isempty(nv) && all(nv)                     # σ[P z] ≠ 0: the check can fail
          @test all(ht) && all(et)                          # Koszul: holds, even on cochains
          if p == 2
            @test all(hf) && all(ef)                        # no signs mod 2
          else
            @test !any(hf)                                  # ε = 1 fails for every class ...
            @test all(ef)                                   # ... as P(σz) = −σ(Pz) exactly
          end
          @info "suspension: $(p == 2 ? "Sq" : "P")^$k σz = σ $(p == 2 ? "Sq" : "P")^$k z on Σ$space, " *
                "|σz| = $(n + 1), p = $p" koszul_holds = all(ht) epsilon_one_holds = all(hf)
        end
        push!(timings, "Σ$space p=$p" => t)
      end
      # Σ²CP^3: [P^1 σ²y] = σ²[y^3] in H^8 uses the degree-4 chain (the one
      # HP^2 uses), against y^3 from cup products alone: it pins that chain's
      # sign (ε = 1 in even degree under either choice)
      t = @elapsed begin
        S = m_gate(row("CP^3"), 3).cohomology
        K = S.K
        ΣK = m_suspend(K)
        Σ2K = m_suspend(ΣK)
        R2 = reduce_coboundaries(Σ2K, 3)
        y = S.reps[3][1]
        y3 = cup(K, 3, 2, y, 4, cup(K, 3, 2, y, 2, y))
        σ2y3 = m_cone(ΣK, Σ2K, 7, m_cone(K, ΣK, 6, y3, 3), 3)
        Pσ2y = FpKernel.power_cochain(Σ2K, 4, 1, m_cone(ΣK, Σ2K, 3, m_cone(K, ΣK, 2, y, 3), 3), 3)
        @test !is_coboundary(R2, 8, σ2y3)
        @test is_coboundary(R2, 8, FpKernel.sub(Pσ2y, σ2y3, 3))
        @test Pσ2y == σ2y3
      end
      push!(timings, "Σ²CP^3 p=3" => t)
      @info "suspension tests, seconds" timings
    end
  end
end
