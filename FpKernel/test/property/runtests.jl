# SPDX-License-Identifier: GPL-3.0-or-later
#
# Property-based tests of FpKernel (Supposition.jl): many complexes whose answer is known without the code under test, built from a few
# closed manifolds by vertex relabelling, bistellar (Pachner) moves, stellar subdivisions, suspension, cones, wedges, connected sums and
# products with a circle. A failure is shrunk to the fewest moves that still fail, and recorded in SuppositionDB/, from which every
# later run replays it first.
#
#   julia --project=FpKernel/test/property FpKernel/test/property/runtests.jl
#
# PROPERTY_EXAMPLES sets the examples per property (default 20: the fast suite; the nightly workflow uses 300) and PROPERTY_SEED the
# seed of the generator (default fixed, so a fast run is reproducible).

using Test, Random, FpKernel, Supposition, Supposition.Data
include(joinpath(@__DIR__, "..", "helpers.jl"))         # sphere_facets, kuehnel_rp_facets, grid_torus_facets, genus_surface_facets

const EXAMPLES = parse(Int, get(ENV, "PROPERTY_EXAMPLES", "20"))
const SEED = parse(UInt, get(ENV, "PROPERTY_SEED", "20261208"))
const DB = Supposition.DirectoryDB(mkpath(joinpath(@__DIR__, "SuppositionDB")))   # local failures, replayed first; git-ignored
config() = Supposition.CheckConfig(; rng = Xoshiro(SEED), max_examples = EXAMPLES, db = DB)

# ---- complexes -----------------------------------------------------------------------------------------------------------------

const Facets = Vector{Vector{Int}}
"Relabel the vertices 0..n-1 in order of first appearance and sort: the canonical form FpKernel reads."
function normal(F)
    lab = Dict{Int,Int}()
    for v in sort!(unique!(reduce(vcat, F)))
        lab[v] = length(lab)
    end
    return sort!([sort!([lab[v] for v in f]) for f in F])
end
vertices(F) = sort!(unique!(reduce(vcat, F)))
dim(F) = maximum(length, F) - 1

# closed manifolds (the bases of the PL moves), and their F_2 Betti numbers
const RP2 = [sort(f) for f in [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5], [0, 5, 1], [1, 2, 4], [2, 3, 5], [3, 4, 1], [4, 5, 2], [5, 1, 3]]]
const T2 = sort!(unique!([sort(mod.(t, 7)) for i in 0:6 for t in ([i, i + 1, i + 3], [i, i + 2, i + 3])]))
const MANIFOLDS = Pair{String,Facets}["S^1" => sphere_facets(1), "S^2" => sphere_facets(2), "S^3" => sphere_facets(3), "RP^2" => RP2,
                                      "T^2" => T2, "RP^3" => normal(kuehnel_rp_facets(3)), "genus 2" => normal(genus_surface_facets(2))]

"A random permutation of the vertex labels."
function relabel(F, seed)
    V = vertices(F); π = shuffle(Xoshiro(seed), V)
    return normal([[π[searchsortedfirst(V, v)] for v in f] for f in F])
end

"The faces of F of every dimension, as sorted vectors."
function all_faces(F)
    S = Set{Vector{Int}}()
    for f in F, m in 1:(1 << length(f)) - 1
        push!(S, [f[i] for i in eachindex(f) if (m >> (i - 1)) & 1 == 1])
    end
    return sort!(collect(S))
end

"""
A bistellar move on a closed combinatorial d-manifold F: a face A whose link is the boundary of a simplex B not in F (B a new vertex
when A is a facet) is replaced: the facets A ∪ (B ∖ b) give way to (A ∖ a) ∪ B. `seed` picks where the search for such an A starts.
Returns F unchanged if no move applies (it always does when A may be a facet).
"""
function bistellar(F, seed)
    d = dim(F); faces = all_faces(F); n = length(faces)
    start = mod(seed, n)
    for t in 0:n - 1
        A = faces[mod(start + t, n) + 1]
        star = [f for f in F if issubset(A, f)]
        link = [setdiff(f, A) for f in star]
        if length(A) == d + 1
            B = [maximum(vertices(F)) + 1]
        else
            B = sort!(unique!(reduce(vcat, link)))
            length(B) == d + 2 - length(A) || continue
            length(link) == length(B) || continue                         # link = ∂B: every face of B of codim 1, once
            any(f -> issubset(B, f), F) && continue                        # B must not be a face already
        end
        newf = [sort!(vcat(setdiff(A, [a]), B)) for a in A]
        any(f -> f in F, newf) && continue
        return normal(vcat([f for f in F if !issubset(A, f)], newf))
    end
    return F
end

"The stellar subdivision of the face chosen by `seed`: a new vertex v, each facet F ⊇ σ replaced by the facets (F ∖ s) ∪ v, s ∈ σ."
function stellar(F, seed)
    faces = filter(f -> length(f) >= 2, all_faces(F))
    σ = faces[mod(seed, length(faces)) + 1]
    v = maximum(vertices(F)) + 1
    out = Facets()
    for f in F
        issubset(σ, f) ? append!(out, [sort!(vcat(setdiff(f, [s]), [v])) for s in σ]) : push!(out, f)
    end
    return normal(out)
end

"The suspension: two new apexes, each joined to every facet."
suspension(F) = (n = maximum(vertices(F)); normal(vcat([vcat(f, [n + 1]) for f in F], [vcat(f, [n + 2]) for f in F])))
"The cone on F."
cone(F) = (n = maximum(vertices(F)); normal([vcat(f, [n + 1]) for f in F]))
"F with its labels moved by `k`."
shift(F, k) = [f .+ k for f in F]
"The wedge: the last vertex of F identified with the first of G."
function wedge(F, G)
    m = maximum(vertices(F))
    return normal(vcat(F, shift(G, m)))                             # vertex 0 of G becomes vertex m of F
end
"""
The connected sum of two closed d-manifolds: a facet removed from each, the two boundaries identified vertex by vertex.
The first facets (in sorted order) are used; G is relabelled so that its facet's vertices meet F's.
"""
function connected_sum(F, G)
    a = F[1]; b = G[1]; m = maximum(vertices(F)) + 1
    lab = Dict(b[i] => a[i] for i in eachindex(b))
    k = m
    for v in vertices(G)
        haskey(lab, v) || (lab[v] = k; k += 1)
    end
    return normal(vcat(F[2:end], [sort!([lab[v] for v in g]) for g in G[2:end]]))
end
"""
The product with the circle ∂Δ^2 (vertices 0, 1, 2) by the staircase triangulation: for a facet f of F and an edge {i < j} of the
circle, the facets of Δ^f × Δ^1 are the monotone paths (f_1,i) … (f_k,i) (f_k,j) … (f_r,j).
"""
function times_circle(F)
    N = maximum(vertices(F)) + 1
    v(x, c) = x + N * c
    out = Facets()
    for f in F, (i, j) in ((0, 1), (1, 2), (0, 2)), k in eachindex(f)
        push!(out, sort!(vcat([v(x, i) for x in f[1:k]], [v(x, j) for x in f[k:end]])))
    end
    return normal(out)
end

# ---- invariants ----------------------------------------------------------------------------------------------------------------

"Rank of an integer matrix mod p."
function rank_mod(M::AbstractMatrix, p::Int)
    A = mod.(Matrix{Int}(M), p); r = 0; m, n = size(A)
    for c in 1:n
        i = findfirst(x -> x != 0, A[r + 1:m, c]); i === nothing && continue
        i += r; r += 1
        A[[r, i], :] = A[[i, r], :]
        inv = invmod(A[r, c], p); A[r, :] = mod.(A[r, :] .* inv, p)
        for k in 1:m
            k != r && A[k, c] != 0 && (A[k, :] = mod.(A[k, :] .- A[k, c] .* A[r, :], p))
        end
        r == m && break
    end
    return r
end

"""
The invariants of F over F_p: Betti numbers, the rank of the cup product H^a ⊗ H^b → H^(a+b) for 1 ≤ a ≤ b, the ranks of β on every
degree, and at p = 2 the ranks of Sq^k, at odd p those of P^1 where stable.
"""
function invariants(F, p::Int)
    K = complex_from_facets(F); d = dimension(K)
    S = own_cohomology(K, p)
    b = [betti(S, n) for n in 0:d]
    cupr = Dict{Tuple{Int,Int},Int}()
    for a in 1:d, c in a:d - a
        (b[a + 1] == 0 || b[c + 1] == 0 || b[a + c + 1] == 0) && (cupr[(a, c)] = 0; continue)
        rows = [cup(S, (a, i), (c, j)) for i in 1:b[a + 1] for j in 1:b[c + 1]]
        cupr[(a, c)] = rank_mod(reduce(hcat, rows), p)
    end
    beta = [n < d ? rank_mod(bockstein_matrix(S, n), p) : 0 for n in 0:d]
    ops = Dict{Tuple{Int,Int},Int}()
    if p == 2
        for n in 1:d, k in 1:n
            n + k <= d && (ops[(n, k)] = rank_mod(sq_matrix(S, k, n), 2))
        end
    else
        for n in 2:d
            n + 2(p - 1) <= d && (ops[(n, 1)] = rank_mod(power_matrix(S, 1, n), p))
        end
    end
    return (; betti = b, cup = cupr, beta, ops)
end
inv23(F) = (invariants(F, 2), invariants(F, 3))

at(v, n) = 0 <= n < length(v) ? v[n + 1] : 0
"I: the invariants of X; J: those of its suspension."
suspends(I, J) = J.betti[1] == 1 && J.betti[2] == I.betti[1] - 1 && J.betti[3:end] == I.betti[2:end] && all(==(0), values(J.cup)) &&
                 all(n -> at(J.beta, n) == (n >= 2 ? at(I.beta, n - 1) : 0), 0:length(J.beta) - 1) &&
                 all(((n, k),) -> J.ops[(n, k)] == get(I.ops, (n - 1, k), 0), keys(J.ops))
"I: the invariants of X; J: those of X × S^1."
kuenneth_circle(I, J) = all(n -> at(J.betti, n) == at(I.betti, n) + at(I.betti, n - 1), 0:length(J.betti)) &&
                        all(n -> at(J.beta, n) == at(I.beta, n) + at(I.beta, n - 1), 0:length(J.beta)) &&
                        all(((n, k),) -> J.ops[(n, k)] == get(I.ops, (n, k), 0) + get(I.ops, (n - 1, k), 0), keys(J.ops))

# ---- generators ----------------------------------------------------------------------------------------------------------------

const seeds = Data.Vectors(Data.Integers(0, 1_000_000); min_size = 1, max_size = 6)
const manifold = Data.SampledFrom(MANIFOLDS)
const anyspace = Data.SampledFrom(vcat(MANIFOLDS, ["S^1 ∨ RP^2" => wedge(sphere_facets(1), RP2), "a graph" => [[0, 1], [1, 2], [0, 2], [2, 3], [3, 4], [2, 4]]]))

# A closed manifold after a sequence of bistellar moves and stellar subdivisions (odd seeds subdivide, even ones flip).
const retriangulations = @composed function retriangulated(m = manifold, s = seeds)
    F = m[2]
    for x in s
        F = isodd(x) ? stellar(F, x ÷ 2) : bistellar(F, x ÷ 2)
    end
    (m[1], m[2], F)
end

# ---- properties ----------------------------------------------------------------------------------------------------------------

@testset "FpKernel properties ($EXAMPLES examples each)" begin
    @check config = config() function relabelling(x = anyspace, s = Data.Integers(0, 1_000_000))
        inv23(x[2]) == inv23(relabel(x[2], s))
    end

    @check config = config() function pl_invariance(t = retriangulations)
        _, F0, F = t
        inv23(F0) == inv23(F)
    end

    @check config = config() function suspension_shift(x = anyspace)
        # reduced Betti numbers shift up by one; every cup product of positive classes vanishes on a suspension; β, Sq^k and P^1
        # commute with the suspension isomorphism, so their ranks shift by one degree (and vanish on H^1(ΣX), from H̃^0(X))
        F = x[2]; ΣF = suspension(F)
        all(p -> suspends(invariants(F, p), invariants(ΣF, p)), (2, 3))
    end

    @check config = config() function cones_are_acyclic(x = anyspace)
        I = invariants(cone(x[2]), 2); J = invariants(cone(x[2]), 3)
        I.betti == [1; zeros(Int, length(I.betti) - 1)] && J.betti == [1; zeros(Int, length(J.betti) - 1)]
    end

    @check config = config() function wedges_add(x = anyspace, y = anyspace)
        all((I = invariants(x[2], p); J = invariants(y[2], p); W = invariants(wedge(x[2], y[2]), p);
             n = max(length(I.betti), length(J.betti));
             pad(v) = vcat(v, zeros(Int, n - length(v)));
             W.betti == vcat(1, (pad(I.betti) .+ pad(J.betti))[2:end])) for p in (2, 3))
    end

    @check config = config() function connected_sums_add(x = manifold, y = manifold)
        dim(x[2]) == dim(y[2]) || return true
        d = dim(x[2]); I = invariants(x[2], 2); J = invariants(y[2], 2); M = invariants(connected_sum(x[2], y[2]), 2)
        M.betti == vcat(1, (I.betti .+ J.betti)[2:d], 1)            # over F_2, for 0 < i < d
    end

    @check config = config() function product_with_circle(x = anyspace)
        # Künneth: b_n(X × S^1) = b_n(X) + b_(n-1)(X); Cartan with u ∈ H^1(S^1) (Op u = 0): Op(x × u) = Op(x) × u, so the rank of β,
        # Sq^k, P^1 on H^n(X × S^1) is the rank on H^n(X) plus the rank on H^(n-1)(X)
        F = x[2]; P = times_circle(F)
        all(p -> kuenneth_circle(invariants(F, p), invariants(P, p)), (2, 3))
    end
end
