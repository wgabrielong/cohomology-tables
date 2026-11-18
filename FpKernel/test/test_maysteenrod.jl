#=
Tests of maysteenrod.jl: the May–Steenrod chains built natively.

    julia --project=FpKernel FpKernel/test/test_maysteenrod.jl

Fixed vectors from ComCH's own docstrings, unit tests and notebook outputs at
the pinned commit (e38bb8a63e75eb6f41381d8a49d614148d117cdb), properties of the
construction (ψ is a chain map; the pruned enumeration equals the literal port;
the suspension identity between consecutive tables), and the cross-check the
contract requires: every chain equals its ComCH reference table in
data/steenrod_chains/ exactly (terms, coefficients, order, terms_sha256).
Without that directory the cross-check is skipped with a warning, never
silently passed; everything else needs nothing outside this file.
=#

isdefined(Main, :FPKERNEL_TEST_HELPERS) || include(joinpath(@__DIR__, "helpers.jl"))

# A printed ComCH SimplicialElement, e.g. "2((0,1),(1,2)) + ((0,2),(0,1))", as
# sorted (coefficient, factors) terms.
function m_parse_comch(text::AbstractString)
  terms = Tuple{Int,Vector{Vector{Int}}}[]
  for part in split(text, " + ")
    m = match(r"^(\d*)\((.*)\)$", strip(part))
    isnothing(m) && error("cannot parse ComCH term \"$part\"")
    c = isempty(m.captures[1]) ? 1 : parse(Int, m.captures[1])
    Fs = [parse.(Int, split(x.captures[1], ',')) for x in eachmatch(r"\(([0-9,]+)\)", m.captures[2])]
    push!(terms, (c, Fs))
  end
  return sort!(terms; by = last)
end

# The (p, k, n) of the 24 reference tables: p = 3, k = 1, n = 2..5, and p = 2,
# 1 <= k <= n, n + k <= 9.
m_table_params() = vcat([(3, 1, n) for n in 2:5],
                        [(2, k, n) for k in 1:4 for n in k:(9 - k)])

# The suspension identity on chains: the terms of `hi` (degree n + 1) whose
# factors all end at the last vertex N_{n+1}, with that vertex dropped, as
# sorted terms.
function m_cone_restriction(hi::FpKernel.SteenrodChain)
  out = Tuple{Int,Vector{Vector{Int}}}[]
  for (c, Fs) in hi.terms
    all(F -> last(F) == hi.N, Fs) || continue
    push!(out, (c, [F[1:(end - 1)] for F in Fs]))
  end
  return sort!(out; by = last)
end

m_scaled(terms, λ, p) = sort!([(mod(λ * c, p), Fs) for (c, Fs) in terms if mod(λ * c, p) != 0]; by = last)

# Terms modulo the order of their factors (coefficients summed mod p, zeros
# dropped): what an evaluation on α^{⊗p} as a product of p scalars sees.
function m_unordered(terms, p)
  acc = Dict{Vector{Vector{Int}},Int}()
  for (c, Fs) in terms
    key = sort(Fs)
    acc[key] = mod(get(acc, key, 0) + c, p)
  end
  return Dict(k => v for (k, v) in acc if v != 0)
end

# The terms as nested plain arrays, for JSON3.write.
m_json_terms(terms) = [Any[c, [collect(F) for F in Fs]] for (c, Fs) in terms]

@testset "May–Steenrod chains (maysteenrod.jl)" begin

  @testset "fixed vectors" begin
    # ComCH's docstring and unit test (test_steenrod.py): Sq^1 on degree 2,
    # the cup-1 square on the 3-simplex
    c = FpKernel.steenrod_chain(2, 1, 2)
    @test (c.p, c.k, c.n, c.N) == (2, 1, 2, 3)
    @test c.terms == [(1, [[0, 1, 3], [1, 2, 3]]), (1, [[0, 2, 3], [0, 1, 2]])]
    @test FpKernel.chain_terms_sha256(c) ==
          "0d9e06d309a92f632840322884a7c1ca12f5d3fcf6c7a33171203c56919dce73"
    # P^1 on degree 2 at p = 3: the triple Alexander–Whitney product, x^3
    c = FpKernel.steenrod_chain(3, 1, 2)
    @test c.N == 6 && c.terms == [(1, [[0, 1, 2], [2, 3, 4], [4, 5, 6]])]
    @test FpKernel.chain_terms_sha256(c) ==
          "29907dde4d61bc88a1cdce30cdb61637d1837c9a56d9094be6341dce9f5c43dc"
    # P^1 on degree 3 at p = 3: ComCH's notebook (steenrod_operations.ipynb,
    # cell 16, chain_operations(3, -1, -3)), its 19 terms and its hash
    c = FpKernel.steenrod_chain(3, 1, 3)
    @test c.N == 7 && length(c.terms) == 19
    @test FpKernel.chain_terms_sha256(c) ==
          "173fc48cb6d89552e8b022c08602de417c8df9e47a56d685d499ec8de6b50b93"
    @test c.terms == m_parse_comch(
      "2((0,3,4,5),(0,5,6,7),(0,1,2,3)) + 2((0,4,5,6),(0,1,6,7),(1,2,3,4)) + " *
      "2((0,5,6,7),(0,1,2,7),(2,3,4,5)) + 2((0,1,4,5),(1,5,6,7),(1,2,3,4)) + " *
      "((0,1,5,6),(1,2,6,7),(2,3,4,5)) + 2((0,1,6,7),(1,2,3,7),(3,4,5,6)) + " *
      "2((0,1,2,5),(2,5,6,7),(2,3,4,5)) + 2((0,1,2,6),(2,3,6,7),(3,4,5,6)) + " *
      "2((0,1,2,7),(2,3,4,7),(4,5,6,7)) + ((0,1,2,3),(3,4,5,6),(0,1,6,7)) + " *
      "((0,2,3,4),(4,5,6,7),(0,1,2,7)) + ((0,1,2,3),(3,4,5,6),(1,2,6,7)) + " *
      "2((0,1,3,4),(4,5,6,7),(1,2,3,7)) + ((0,1,2,3),(3,4,5,6),(2,3,6,7)) + " *
      "((0,1,2,4),(4,5,6,7),(2,3,4,7)) + ((0,1,2,3),(3,4,5,6),(3,4,6,7)) + " *
      "2((0,1,2,3),(3,5,6,7),(3,4,5,7)) + ((0,1,2,3),(3,4,5,6),(4,5,6,7)) + " *
      "((0,1,2,3),(3,4,6,7),(4,5,6,7))")
    # the notebook's p = 2 outputs: cell 10 (Sq^1, degree 3), cell 12 (Sq^2, degree 5)
    @test FpKernel.steenrod_chain(2, 1, 3).terms == m_parse_comch(
      "((0,1,2,3),(0,1,3,4)) + ((0,2,3,4),(0,1,2,4)) + ((0,1,2,3),(1,2,3,4)) + ((0,1,3,4),(1,2,3,4))")
    @test FpKernel.steenrod_chain(2, 2, 5).terms == m_parse_comch(
      "((0,1,2,5,6,7),(0,1,2,3,4,5)) + ((0,1,2,3,6,7),(0,1,3,4,5,6)) + " *
      "((0,1,2,3,4,7),(0,1,4,5,6,7)) + ((0,2,3,5,6,7),(0,1,2,3,4,5)) + " *
      "((0,2,3,4,6,7),(0,1,2,4,5,6)) + ((0,2,3,4,5,7),(0,1,2,5,6,7)) + " *
      "((0,3,4,5,6,7),(0,1,2,3,4,5)) + ((0,3,4,5,6,7),(0,1,2,3,5,6)) + " *
      "((0,3,4,5,6,7),(0,1,2,3,6,7)) + ((0,1,2,3,6,7),(1,2,3,4,5,6)) + " *
      "((0,1,2,3,4,7),(1,2,4,5,6,7)) + ((0,1,3,4,6,7),(1,2,3,4,5,6)) + " *
      "((0,1,3,4,5,7),(1,2,3,5,6,7)) + ((0,1,4,5,6,7),(1,2,3,4,5,6)) + " *
      "((0,1,4,5,6,7),(1,2,3,4,6,7)) + ((0,1,2,3,4,7),(2,3,4,5,6,7)) + " *
      "((0,1,2,4,5,7),(2,3,4,5,6,7)) + ((0,1,2,5,6,7),(2,3,4,5,6,7))")
    # the hash is that of the compact JSON, as JSON3 writes it
    for (p, k, n) in [(2, 1, 2), (3, 1, 3), (3, 1, 5), (2, 3, 6)]
      c = FpKernel.steenrod_chain(p, k, n)
      @test FpKernel.chain_terms_sha256(c) == bytes2hex(FpKernel.SHA.sha256(JSON3.write(m_json_terms(c.terms))))
    end
  end

  @testset "the surjection side: ComCH's own vectors, ψ a chain map" begin
    # steenrod_operation_representative (test_surjection.py and the notebook,
    # cell 5), in ComCH's homological (p, s, q)
    surj, d, coeff = FpKernel._may_representative_psq(3, 2, 3)
    @test surj == Dict([1, 2, 3, 1, 2] => 2, [1, 3, 1, 2, 3] => 2, [1, 2, 3, 2, 3] => 2)
    @test (d, coeff) == (2, 2)
    @test FpKernel._may_representative_psq(2, 3, 2)[1] == Dict([1, 2, 1] => 1)
    @test isempty(FpKernel._may_representative_psq(2, 0, 1)[1])     # negative degree: zero
    # the normalising coefficient at p = 3, k = 1, n = 2..5 is +1, −1, −1, +1;
    # truncating division (÷) instead of floor would give +1 at n = 3 and −1 at n = 5
    @test [FpKernel._may_coefficient(3, -1, -n) for n in 2:5] == [1, 2, 2, 1]
    @test [iseven(div(-n, 2) - 1) ? 1 : 2 for n in 2:5] == [1, 1, 2, 2]
    # ((p−1)/2)! enters for odd q: p = 7, q = −3, s = −1 gives (−1)^(−2−1)·3! = −6 ≡ 1
    @test FpKernel._may_coefficient(7, -1, -3) == mod(-6, 7)
    # SurjectionElement.boundary's docstring, McClure–Smith convention
    @test FpKernel._may_boundary(Dict([3, 2, 1, 3, 1, 3] => 1)) ==
          Dict([3, 2, 3, 1, 3] => 1, [2, 1, 3, 1, 3] => -1, [3, 2, 1, 3, 1] => -1)
    # ψ(e_d) = h(op_d ψ(e_{d−1})) is a chain map W → X over Z: ∂ψ(e_d) =
    # T ψ(e_{d−1}) for odd d and N ψ(e_{d−1}) for even d (ComCH tests arity 5,
    # d = 3); support sizes at arity 3 as the analysis predicted
    for r in 2:5, d in 1:(r <= 3 ? 8 : 5)
      op = isodd(d) ? FpKernel._may_transposition(r) : FpKernel._may_norm(r)
      @test FpKernel._may_boundary(FpKernel._may_psi(r, d)) ==
            FpKernel._may_act(op, FpKernel._may_psi(r, d - 1))
    end
    @test [length(FpKernel._may_psi(3, d)) for d in 0:6] == [1, 1, 3, 3, 7, 7, 15]
    # at arity 2, ψ(e_d) = ±(1,2,1,2,...) of length d + 2: the cup-d product
    for d in 0:7
      ψ = FpKernel._may_psi(2, d)
      @test collect(keys(ψ)) == [[isodd(i) ? 1 : 2 for i in 1:(d + 2)]]
      @test abs(only(values(ψ))) == 1
    end
  end

  @testset "input validation and memoisation" begin
    for (p, k, n) in [(4, 1, 2), (1, 1, 2), (0, 0, 0), (9, 1, 4), (3, -1, 2), (3, 1, -1), (2, -1, 3)]
      @test_throws ArgumentError FpKernel.steenrod_chain(p, k, n)
    end
    # instability: Sq^k on degree n < k and P^k on degree n < 2k are zero, and
    # are refused rather than returned as an empty chain
    for (p, k, n) in [(2, 3, 2), (2, 1, 0), (3, 1, 1), (3, 2, 3), (5, 1, 0), (7, 3, 5)]
      err = try FpKernel.steenrod_chain(p, k, n); nothing catch e; e end
      @test err isa ArgumentError && occursin("instability", err.msg)
    end
    # an image degree above MAX_CHAIN_DIMENSION (15) is refused before anything is built
    @test FpKernel.MAX_CHAIN_DIMENSION == 15
    @test_throws ArgumentError FpKernel.steenrod_chain(3, 1, 12)          # N = 16
    @test_throws ArgumentError FpKernel.steenrod_chain(11, 1, 2)          # N = 22
    @test_throws ArgumentError FpKernel.steenrod_chain(2, 8, 8)           # N = 16
    @test FpKernel.steenrod_chain(2, 7, 8).N == 15
    # absurd k and n: instability is decided by comparison and N, d in checked
    # arithmetic, so nothing wraps. In wrapping arithmetic P^(2^62+1) on degree 2
    # at p = 3 was built as the chain of P^1 (d = 0), P^(2^62) as that of P^0, and
    # Sq^1 on degree typemax(Int) had a negative N that passed every size check
    # and went into a build that never returned.
    for (p, k, n) in [(3, 2^62, 2), (3, 2^62 + 1, 2), (5, 2^61 + 1, 2), (7, typemax(Int), 4),
                      (2, typemax(Int), 3), (3, big(2)^70, 2)]
      err = try FpKernel._may_degrees(p, k, n); nothing catch e; e end
      @test err isa ArgumentError && occursin("instability", err.msg)
      err = try FpKernel.steenrod_chain(p, k, n); nothing catch e; e end
      @test err isa ArgumentError && occursin("instability", err.msg)
    end
    for (p, k, n) in [(2, 1, typemax(Int)), (3, 1, typemax(Int)), (3, 2^61, 2^62), (2, 0, big(2)^70)]
      err = try FpKernel._may_degrees(p, k, n); nothing catch e; e end
      @test err isa ArgumentError && occursin("does not fit in an Int", err.msg)
      @test_throws ArgumentError FpKernel.steenrod_chain(p, k, n)    # at once
    end
    # an image degree that fits but exceeds MAX_CHAIN_DIMENSION is no error of
    # _may_degrees (power_cochain returns zero above the dimension); building refuses it
    @test FpKernel._may_degrees(2, 0, typemax(Int)) == (typemax(Int), typemax(Int))
    @test FpKernel._may_degrees(3, 1, 12) == (16, 20)
    @test_throws ArgumentError FpKernel.steenrod_chain(2, 0, typemax(Int))
    # the cut count is formed in BigInt: with p + d beyond typemax(Int) (k = 0 and
    # a huge p) it is far more than _MAY_MAX_WORK, not a wrapped 0
    err = try FpKernel._may_check_size(2^59 + 1, 0, 15, 15, 15 * 2^59); nothing catch e; e end
    @test err isa ArgumentError && occursin("more than $(FpKernel._MAY_MAX_WORK)", err.msg)
    # the work bounds refuse some stable requests with N far below 15 (P^0 at p = 5
    # on degree 4: ψ(e_14) in arity 5 has 145,750 surjections), and every Throws
    # list that can meet them names them
    @test FpKernel._MAY_MAX_SURJECTIONS == 10^5 && FpKernel._MAY_MAX_WORK == 10^9
    err = try FpKernel.steenrod_chain(5, 0, 4); nothing catch e; e end
    @test err isa ArgumentError && occursin("surjections, more than 100000", err.msg)
    # (the docstrings' text, read from the docsystem's metadata, which needs no REPL)
    doctext(name) = join((join(string(x) for x in d.text)
                          for d in values(Base.Docs.meta(FpKernel)[Base.Docs.Binding(FpKernel, name)].docs)), "\n")
    for name in (:FpKernel, :steenrod_chain, :power_cochain, :power_matrix, :power)
      doc = doctext(name)
      @test occursin("_MAY_MAX_SURJECTIONS", doc) && occursin("_MAY_MAX_WORK", doc)
      @test occursin("_MAY_MAX_PRIME", doc)                     # stage-3 review V2
    end
    # and the functions that take p name MAX_PRIME, refused before primality is tested
    for name in (:FpKernel, :steenrod_chain, :power_cochain, :is_prime, :MAX_PRIME, :coefficient_prime,
                 :bockstein_cochain, :bockstein_of_lift, :expected_bockstein_rank, :heavy_stub_record)
      @test occursin("MAX_PRIME", doctext(name))
    end
    # k = 0 is allowed
    @test FpKernel.steenrod_chain(3, 0, 2).N == 2
    # memoised: built once, shared inside the module, a fresh copy for callers
    a, b = FpKernel.steenrod_chain(3, 1, 4), FpKernel.steenrod_chain(3, 1, 4)
    @test a == b && a !== b && a.terms !== b.terms
    @test FpKernel._may_shared_chain(3, 1, 4) === FpKernel._may_shared_chain(3, 1, 4)
    a.terms[1][2][1][1] = 99
    push!(a.terms, (1, [[0], [0], [0]]))
    @test FpKernel.steenrod_chain(3, 1, 4) == b
    @test FpKernel._build_steenrod_chain(3, 1, 4) == b
    @test sprint(show, b) == "SteenrodChain(p = 3, k = 1, n = 4, N = 8, 177 terms)"
  end

  @testset "shape of every chain" begin
    params = vcat(m_table_params(), [(3, 0, n) for n in 0:5], [(2, 0, n) for n in 0:5],
                  [(5, 0, n) for n in 0:2], [(5, 1, 2), (5, 1, 3), (3, 2, 4), (3, 1, 6), (7, 1, 2)])
    for (p, k, n) in params
      c = FpKernel.steenrod_chain(p, k, n)
      @test c.N == (p == 2 ? n + k : n + 2k * (p - 1))
      @test !isempty(c.terms)
      @test all(1 <= t[1] <= p - 1 for t in c.terms)
      @test all(length(t[2]) == p for t in c.terms)
      @test all(length(F) == n + 1 && all(i -> F[i] < F[i + 1], 1:n) && 0 <= F[1] && F[end] <= c.N
                for t in c.terms for F in t[2])
      @test all(isless(c.terms[i - 1][2], c.terms[i][2]) for i in 2:length(c.terms))
    end
    # P^0, Sq^0: the single term ((0..n), ..., (0..n)); its coefficient is
    # (−1)^n at p = 3 (so the Koszul sign makes P^0 the identity), 1 at p = 2, 5
    for n in 0:5
      @test FpKernel.steenrod_chain(3, 0, n).terms == [(mod((-1)^n, 3), fill(collect(0:n), 3))]
      @test FpKernel.steenrod_chain(2, 0, n).terms == [(1, fill(collect(0:n), 2))]
    end
    @test all(FpKernel.steenrod_chain(5, 0, n).terms == [(1, fill(collect(0:n), 5))] for n in 0:2)
    # P^1 on degree 2 is x^p at every odd p: one term, the p-fold AW product
    @test FpKernel.steenrod_chain(5, 1, 2).terms == [(1, [[2i, 2i + 1, 2i + 2] for i in 0:4])]
    @test FpKernel.steenrod_chain(7, 1, 2).terms == [(1, [[2i, 2i + 1, 2i + 2] for i in 0:6])]
  end

  @testset "the pruned enumeration equals the literal port of ComCH's action" begin
    # every cut, every summand, homogeneous filter afterwards, as ComCH does
    params = vcat(m_table_params(), [(3, 0, n) for n in 0:4], [(5, 1, 2), (5, 1, 3), (5, 0, 2),
                                                               (3, 2, 4), (3, 2, 5)])
    for (p, k, n) in params
      c = FpKernel.steenrod_chain(p, k, n)
      surj, d, _ = FpKernel._may_representative_psq(p, -k, -n)
      full = FpKernel._may_action_unfiltered(surj, c.N, p)
      hom = sort!([(v, F) for (F, v) in full if allequal(length.(F))]; by = last)
      @test hom == c.terms
      @test all(length(F) == n + 1 for t in hom for F in t[2])
    end
  end

  @testset "suspension identity between consecutive chains" begin
    # T_{n+1} restricted to the terms whose factors all end at N_{n+1}, that
    # vertex dropped, is λ·T_n: λ = −1 at p = 3, +1 at p = 2. (On ΣK this makes
    # P(σz) = −σ(Pz) at cochain level for odd |z| with ε = 1, and P(σz) = σ(Pz)
    # with the Koszul sign; see test_powers.jl.)
    pairs = vcat([(3, 1, n) for n in 2:4],
                 [(2, k, n) for k in 1:4 for n in k:(8 - k)])
    @test length(pairs) == 3 + 16
    for (p, k, n) in pairs
      lo, hi = FpKernel.steenrod_chain(p, k, n), FpKernel.steenrod_chain(p, k, n + 1)
      @test hi.N == lo.N + 1
      λ = p == 3 ? -1 : 1
      @test m_cone_restriction(hi) == m_scaled(lo.terms, λ, p)
      @test m_cone_restriction(hi) != m_scaled(lo.terms, -λ, p) || p == 2
    end
    # beyond the tables: P^0 at p = 3 (term for term, λ = −1) ...
    for n in 0:4
      lo, hi = FpKernel.steenrod_chain(3, 0, n), FpKernel.steenrod_chain(3, 0, n + 1)
      @test m_cone_restriction(hi) == m_scaled(lo.terms, -1, 3)
    end
    # ... and P^1 at p = 5, where it holds only modulo the order of the factors,
    # which the evaluation (a product of p scalars) does not see: the
    # restriction of T_3 is 3·(AW product) + 3·(the same factors reordered),
    # 6 ≡ 1 = λ times T_2 (λ = +1: p(p−1)/2 = 10 is even, so no Koszul sign either)
    lo, hi = FpKernel.steenrod_chain(5, 1, 2), FpKernel.steenrod_chain(5, 1, 3)
    @test m_cone_restriction(hi) != m_scaled(lo.terms, 1, 5)
    @test m_unordered(m_cone_restriction(hi), 5) == m_unordered(lo.terms, 5)
  end

  @testset "the 24 ComCH reference tables (data/steenrod_chains)" begin
    dir = joinpath(REPO, "data", "steenrod_chains")
    index_path = joinpath(dir, "index.json")
    if isfile(index_path)
      index = JSON3.read(read(index_path, String))
      @test index.comch_commit == "e38bb8a63e75eb6f41381d8a49d614148d117cdb"
      @test index.comch_pinned === true && index.convention == "McClure-Smith"
      @test length(index.tables) == 24
      @test sort([(e.p, e.k, e.n) for e in index.tables]) == sort(m_table_params())
      total_p2 = 0
      for e in index.tables
        bytes = read(joinpath(dir, e.file))
        @test FpKernel.sha256_hex(bytes) == e.file_sha256
        t = JSON3.read(String(bytes))
        @test e.file == "p$(t.p)_k$(t.k)_n$(t.n).json"
        @test (t.p, t.k, t.n, t.N, t.s, t.q) == (e.p, e.k, e.n, e.N, -e.k, -e.n)
        @test t.comch_commit == index.comch_commit && t.comch_pinned === true &&
              t.convention == "McClure-Smith"
        ref = [(Int(x[1]), [Vector{Int}(F) for F in x[2]]) for x in t.terms]
        @test length(ref) == e.term_count
        # the table's own hash, of its terms as stored
        @test FpKernel.sha256_hex(JSON3.write(t.terms)) == t.terms_sha256 == e.terms_sha256
        c = FpKernel.steenrod_chain(e.p, e.k, e.n)
        @test c.N == t.N
        @test length(c.terms) == length(ref)
        @test c.terms == ref                    # every term, coefficient and the order
        @test FpKernel.chain_terms_sha256(c) == t.terms_sha256
        c.terms == ref || @info "chain differs from its ComCH table" e.file length(c.terms) length(ref)
        e.p == 2 && (total_p2 += length(c.terms))
      end
      @test total_p2 == 264
    else
      @warn "data/steenrod_chains/index.json not found: SKIPPING the comparison of the native " *
            "May–Steenrod chains with the ComCH reference tables"
      @test_skip false
    end
  end

  @testset "generation time of the largest chains" begin
    timings = map([(3, 1, 5), (3, 1, 4), (2, 1, 8), (2, 2, 7), (2, 3, 6), (2, 4, 5)]) do (p, k, n)
      FpKernel._build_steenrod_chain(p, k, n)                        # compile
      (p, k, n) => minimum(@elapsed(FpKernel._build_steenrod_chain(p, k, n)) for _ in 1:3)
    end
    @info "May–Steenrod chain build time (best of 3, uncached), seconds" timings
    @test all(t -> t.second < 60, timings)     # a hang guard, not a benchmark
  end

  # Stage-3 review V2. An absurd p must give an ArgumentError or a result, at once.
  # Before: steenrod_chain(50021, 0, 0) and power_cochain(K, 0, 0, x, 1000003)
  # overflowed the stack (the action recursed once per factor); P^0 on degree 1 took
  # 9 s to be refused at p = 11 and still ran after 90 s at p = 23 and 101; residue
  # products overflowed above about 3.04e9 (betti_numbers at p = 4294967311 broke
  # an internal invariant); and is_prime, hence every entry point, never returned
  # on a prime above 3037000499^2. Against the old code the quick failures print
  # first, then is_prime hangs.
  @testset "absurd primes are refused at once (MAX_PRIME, _MAY_MAX_PRIME)" begin
    Δ = complex_from_facets([collect(0:2)])
    x = SparseVec([1], [1])
    err_of(f) = try f(); nothing catch e; e end
    refused(f, what) = (e = err_of(f); e isa ArgumentError && occursin(what, e.msg))
    # building a chain is refused above _MAY_MAX_PRIME = 7, the largest prime with
    # 2p <= MAX_CHAIN_DIMENSION: every P^k with k >= 1 needs N >= 2p, so above it only
    # P^0 could be built (P^0 on degree 0 at p = 11 and 20011 used to be)
    @test FpKernel._MAY_MAX_PRIME == 7 && 2 * 7 <= MAX_CHAIN_DIMENSION < 2 * 11
    for (p, k, n) in [(50021, 0, 0), (1000003, 0, 0), (20011, 0, 0), (11, 0, 0), (11, 0, 1), (13, 0, 2)]
      @test refused(() -> FpKernel.steenrod_chain(p, k, n), "_MAY_MAX_PRIME = 7")
    end
    @test refused(() -> FpKernel.power_cochain(Δ, 0, 0, x, 1000003), "_MAY_MAX_PRIME = 7")
    @test refused(() -> FpKernel.power_matrix(own_cohomology(Δ, 11), 0, 0), "_MAY_MAX_PRIME = 7")
    @test refused(() -> FpKernel.power(own_cohomology(Δ, 13), 0, (0, 1)), "_MAY_MAX_PRIME = 7")
    # only building is refused: at p = 11, P^1 on degree 2 lives on N = 22 > dim and
    # is zero, building nothing, as before
    @test iszero(FpKernel.power_cochain(Δ, 2, 1, x, 11))
    @test FpKernel.power_matrix(own_cohomology(builtin("S^2"), 11), 1, 2) == zeros(Int, 0, 1)
    # and p <= 7 builds as before: P^0 = id at p = 7, P^1 on degree 2 is x^7
    rng = SplitMix64(0x7)
    Δ3 = complex_from_facets([collect(0:3)])
    for n in 0:1
      α = random_cochain(rng, Δ3, n, 7)
      @test FpKernel.power_cochain(Δ3, n, 0, α, 7) == α
    end
    @test FpKernel.steenrod_chain(7, 1, 2).terms == [(1, [[2i, 2i + 1, 2i + 2] for i in 0:6])]
    # MAX_PRIME = 2^31 - 1: products of two residues fit in an Int, so the arithmetic
    # is exact at the bound itself (RP^2 has the F_p-Betti numbers 1, 0, 0 at odd p)
    rp2 = builtin("RP^2 (Kuehnel)")
    @test MAX_PRIME == 2^31 - 1 && is_prime(MAX_PRIME)
    @test betti_numbers(rp2, MAX_PRIME) == [1, 0, 0]
    @test betti_numbers(builtin("T^2 (7 vertices)"), MAX_PRIME) == [1, 2, 1]
    # is_prime compares q <= p ÷ q: q * q <= p overflowed past q = 3037000499, so a
    # prime above 3037000499^2 never returned; now about a second for the largest.
    # (Against the old code a run stops here; what follows would not be safe there.)
    @test is_prime(9223372036854775783)
    @test !is_prime(3037000493^2)             # the largest prime <= isqrt(typemax(Int)), squared
    @test is_prime(3037000493) && !is_prime(typemax(Int)) && !is_prime(3037000499)
    @test [q for q in -3:30 if is_prime(q)] == [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
    # every function that validates a prime refuses one above MAX_PRIME before testing
    # it for primality: the smallest prime above 2^31, the first prime above 2^32,
    # 2^61 - 1, and the largest Int prime (on which is_prime itself used to loop for ever)
    H = read_homology_record(joinpath(RECORDS, "RP_2_28dc0cdb.homology.Z.json"))
    prov = Dict{String,Any}("generator" => "scripts/export_steenrod.jl", "fpkernel_version" => "1.0.0",
                            "git_commit" => "unknown", "git_dirty" => true, "source_sha256" => "ab"^32,
                            "source_files" => ["FpKernel/Project.toml"], "julia_version" => string(VERSION),
                            "date" => "2026-11-18")
    for p in (2147483659, 4294967311, 2^61 - 1, 9223372036854775783)
      @test is_prime(p)
      for f in (() -> FpKernel.steenrod_chain(p, 0, 0), () -> FpKernel.steenrod_chain(p, 1, 2),
                () -> FpKernel.power_cochain(Δ, 0, 0, x, p), () -> FpKernel._may_degrees(p, 0, 0),
                () -> reduce_coboundaries(rp2, p), () -> own_cohomology(rp2, p), () -> betti_numbers(rp2, p),
                () -> bockstein_of_lift(Δ, 0, x, p), () -> expected_bockstein_rank(H, 1, p),
                () -> FpKernel._w_manifold_failure(rp2, p), () -> heavy_stub_record("heavy", p; provenance = prov),
                () -> coefficient_prime("F_$p"))
        @test refused(f, "MAX_PRIME")
      end
      # (bockstein_cochain checks first that the integral coboundary cannot overflow)
      @test refused(() -> bockstein_cochain(Δ, 0, x, p), p > typemax(Int) ÷ 2 ? "could overflow" : "MAX_PRIME")
    end
    @test refused(() -> coefficient_prime("F_99999999999999999989"), "MAX_PRIME")   # beyond typemax(Int)
    # P^0 on degree 1 at p = 23 and 101 (the old ψ still ran after 90 s)
    @test refused(() -> FpKernel.steenrod_chain(23, 0, 1), "_MAY_MAX_PRIME = 7")
    @test refused(() -> FpKernel.steenrod_chain(101, 0, 1), "_MAY_MAX_PRIME = 7")
  end
end
