# SPDX-License-Identifier: GPL-3.0-or-later
#
# The producer of the integral reduction certificates: for each complex K of the catalogue, a reduction (f, g, h) of its simplicial chain
# complex C = C_*(K; Z) onto a small complex H whose differential is diagonal (each basis element of H_n maps to m·(one basis element of
# H_(n-1)) with m ≥ 2, or to 0, and no element is hit twice), so that
#
#   fg = 1_H,  gf + ∂h + h∂ = 1_C,  f∂ = ∂f,  g∂ = ∂g,  hh = fh = hg = 0.
#
# The certificate certifies H_*(K; Z), and with the ring records' representatives the integral and rational cohomology bases and cup
# products, to a checker that knows nothing of how it was found: CertCheck/ (its own package, no OSCAR, no Teocalli, no code shared with
# this file). This file is untrusted: an error here can make the checker refuse a certificate, never accept a wrong one.
#
# Method: Gaussian elimination with unit pivots (an elementary reduction per pair (σ, τ) with ⟨∂τ, σ⟩ = ±1, composed as it goes), then the
# small remainder is diagonalised degree by degree from the bottom by unimodular changes of basis, and the pairs with m = ±1 are cancelled.
#
#   julia --project=FpKernel scripts/integral_certificates.jl [--only REGEX] [--cache cache/canonical] [--out cache/certificates]
#
# Writes <out>/<stem>.cert (format: CertCheck/README.md) for every facet file in the cache, and prints one line per complex.

module IntegralReduction

using SHA

const SV = Dict{Int,Int}                    # a sparse integer vector: cell index -> coefficient

ck_add(a::Int, b::Int) = Base.Checked.checked_add(a, b)
ck_mul(a::Int, b::Int) = Base.Checked.checked_mul(a, b)
"x += a·y (sparse), dropping zeros; returns x."
function axpy!(x::SV, a::Int, y::SV)
    a == 0 && return x
    for (k, v) in y
        w = ck_add(get(x, k, 0), ck_mul(a, v))
        w == 0 ? delete!(x, k) : (x[k] = w)
    end
    return x
end

"The facets of a canonical facet file (0-based labels, one facet per line, comma-separated)."
read_facets(path) = [sort!(parse.(Int, split(l, ','))) for l in split(read(path, String), '\n') if !isempty(l)]

"The faces of each dimension 0..d, each sorted lexicographically (as vertex lists), and the index of every face."
function faces(facets)
    d = maximum(length.(facets)) - 1
    S = [Set{Vector{Int}}() for _ in 0:d]
    for F in facets, m in 1:(2^length(F) - 1)
        f = [F[i] for i in 1:length(F) if (m >> (i - 1)) & 1 == 1]
        push!(S[length(f)], f)
    end
    cells = [sort!(collect(s)) for s in S]
    index = [Dict(f => i for (i, f) in enumerate(c)) for c in cells]
    return cells, index
end

mutable struct State
    d::Int
    col::Vector{Vector{SV}}           # col[n+1][j]: ∂ of cell j of degree n in the current complex, over degree n-1
    row::Vector{Vector{Set{Int}}}     # row[n+1][i]: the cells of degree n+1 whose boundary contains cell i of degree n
    alive::Vector{BitVector}
    F::Vector{Vector{SV}}             # F[n+1][c]: f of the original cell c of degree n, over the current cells
    Frev::Vector{Vector{Set{Int}}}    # Frev[n+1][x]: the original cells c with x in F(c)
    G::Vector{Vector{SV}}             # G[n+1][x]: g of the current cell x, a chain of the original complex
    Hh::Vector{Vector{SV}}            # Hh[n+1][c]: h of the original cell c of degree n, a chain of degree n+1
end

function State(cells, index)
    d = length(cells) - 1
    N = length.(cells)
    col = [[SV() for _ in 1:N[n + 1]] for n in 0:d]
    row = [[Set{Int}() for _ in 1:N[n + 1]] for n in 0:d]
    for n in 1:d, (j, f) in enumerate(cells[n + 1]), i in eachindex(f)
        b = index[n][deleteat!(copy(f), i)]
        col[n + 1][j][b] = isodd(i - 1) ? -1 : 1
        push!(row[n][b], j)
    end
    F = [[SV(c => 1) for c in 1:N[n + 1]] for n in 0:d]
    Frev = [[Set{Int}(c) for c in 1:N[n + 1]] for n in 0:d]
    G = [[SV(c => 1) for c in 1:N[n + 1]] for n in 0:d]
    Hh = [[SV() for _ in 1:N[n + 1]] for n in 0:d]
    return State(d, col, row, [trues(N[n + 1]) for n in 0:d], F, Frev, G, Hh)
end

"Set F[n][c][x] += a, keeping Frev in step."
function fadd!(S::State, n::Int, c::Int, x::Int, a::Int)
    a == 0 && return
    v = S.F[n + 1][c]
    w = ck_add(get(v, x, 0), a)
    if w == 0
        delete!(v, x); delete!(S.Frev[n + 1][x], c)
    else
        v[x] = w; push!(S.Frev[n + 1][x], c)
    end
end

"Eliminate the pair (σ of degree n-1, τ of degree n), ⟨∂τ, σ⟩ = ε = ±1, composing the elementary reduction into (F, G, Hh)."
function eliminate!(S::State, n::Int, σ::Int, τ::Int)
    dτ = copy(S.col[n + 1][τ]); ε = dτ[σ]
    @assert abs(ε) == 1
    # the other cells y of degree n with σ in ∂y: ∂y -= (⟨∂y,σ⟩ ε) ∂τ, g(y) -= (⟨∂y,σ⟩ ε) g(τ)
    for y in collect(S.row[n][σ])
        y == τ && continue
        a = ck_mul(S.col[n + 1][y][σ], ε)
        cy = S.col[n + 1][y]
        for (k, v) in dτ
            w = ck_add(get(cy, k, 0), -ck_mul(a, v))
            if w == 0
                delete!(cy, k); delete!(S.row[n][k], y)
            else
                cy[k] = w; push!(S.row[n][k], y)
            end
        end
        axpy!(S.G[n + 1][y], -a, S.G[n + 1][τ])
    end
    # f on degree n-1: f(c) = π(f(c)) - (f(c)_σ ε) π(∂τ), and h(c) += (f(c)_σ ε) g(τ)
    for c in collect(S.Frev[n][σ])
        a = ck_mul(S.F[n][c][σ], ε)
        for (k, v) in dτ
            k == σ && continue
            fadd!(S, n - 1, c, k, -ck_mul(a, v))
        end
        fadd!(S, n - 1, c, σ, -S.F[n][c][σ])
        axpy!(S.Hh[n][c], a, S.G[n + 1][τ])
    end
    # f on degree n: drop τ
    for c in collect(S.Frev[n + 1][τ])
        fadd!(S, n, c, τ, -S.F[n + 1][c][τ])
    end
    # remove τ: from the boundaries of the cells of degree n+1, and its own boundary from the row index
    if n + 1 <= S.d
        for z in S.row[n + 1][τ]
            delete!(S.col[n + 2][z], τ)
        end
        empty!(S.row[n + 1][τ])
    end
    for (k, _) in S.col[n + 1][τ]
        delete!(S.row[n][k], τ)
    end
    empty!(S.col[n + 1][τ])
    # remove σ: its boundary from the row index (its coboundary is now τ alone, removed above)
    if n - 1 >= 1
        for (k, _) in S.col[n][σ]
            delete!(S.row[n - 1][k], σ)
        end
    end
    empty!(S.col[n][σ]); empty!(S.row[n][σ])
    S.alive[n + 1][τ] = false; S.alive[n][σ] = false
    empty!(S.G[n + 1][τ]); empty!(S.G[n][σ])
    return nothing
end

"Eliminate unit pivots until none is left, cheapest (Markowitz cost) first in each pass."
function eliminate_units!(S::State)
    steps = 0
    while true
        cand = Tuple{Int,Int,Int,Int}[]               # (cost, n, σ, τ)
        for n in 1:S.d, σ in findall(S.alive[n])
            best = nothing
            for τ in S.row[n][σ]
                abs(S.col[n + 1][τ][σ]) == 1 || continue
                cost = (length(S.row[n][σ]) - 1) * (length(S.col[n + 1][τ]) - 1)
                (best === nothing || cost < best[1]) && (best = (cost, n, σ, τ))
            end
            best === nothing || push!(cand, best)
        end
        isempty(cand) && return steps
        sort!(cand)
        for (cost, n, σ, τ) in cand
            (S.alive[n][σ] && S.alive[n + 1][τ]) || continue
            abs(get(S.col[n + 1][τ], σ, 0)) == 1 || continue
            now = (length(S.row[n][σ]) - 1) * (length(S.col[n + 1][τ]) - 1)
            now <= 2 * cost + 4 || continue           # grown too much since the scan: wait for the next pass
            eliminate!(S, n, σ, τ); steps += 1
        end
    end
end

# ---- the small remainder: diagonalisation by unimodular changes of basis -----------------------------------------------------------

idmat(n) = (M = zeros(BigInt, n, n); for i in 1:n; M[i, i] = 1; end; M)

"Extended gcd: (g, s, t) with s a + t b = g. When a divides b it is (a, 1, 0), a plain elimination, so that a pivot that already divides
its row and column never moves (otherwise the clearing below could cycle); else |g| < |a| and the pivot shrinks."
function xgcd(a::BigInt, b::BigInt)
    rem(b, a) == 0 && return (a, big(1), big(0))
    g, s, t = gcdx(a, b)
    return g < 0 ? (-g, -s, -t) : (g, s, t)
end

"""
Diagonalise A (rows R, cols C) in place: returns (U, Ui, V, Vi) with U*A0*V = A diagonal-ish (A[i,i] ≠ 0 for i ≤ r, all else 0),
U*Ui = 1, V*Vi = 1.
"""
function diagonalise!(A::Matrix{BigInt})
    m, k = size(A)
    U = idmat(m); Ui = idmat(m); V = idmat(k); Vi = idmat(k)
    # row op on A: rows (i, j) ← [s t; -b/g a/g] (rows i, j); U the same; Ui the inverse on columns
    # T = [s t; u v] with det T = ±1, acting on rows (i, j) of A and U (left), or on columns (i, j) of A and V (right); the inverse
    # T^-1 = [v -t; -u s] / det acts on the columns of Ui or the rows of Vi
    function rowop!(i, j, s, t, u, v)
        δ = s * v - t * u; @assert abs(δ) == 1
        for M in (A, U)
            ri = M[i, :]; rj = M[j, :]
            M[i, :] = s .* ri .+ t .* rj; M[j, :] = u .* ri .+ v .* rj
        end
        ci = Ui[:, i]; cj = Ui[:, j]
        Ui[:, i] = δ .* (v .* ci .- u .* cj); Ui[:, j] = δ .* (s .* cj .- t .* ci)
    end
    function colop!(i, j, s, t, u, v)
        δ = s * v - t * u; @assert abs(δ) == 1
        for M in (A, V)
            ci = M[:, i]; cj = M[:, j]
            M[:, i] = s .* ci .+ t .* cj; M[:, j] = u .* ci .+ v .* cj
        end
        ri = Vi[i, :]; rj = Vi[j, :]
        Vi[i, :] = δ .* (v .* ri .- u .* rj); Vi[j, :] = δ .* (s .* rj .- t .* ri)
    end
    r = 0
    while r < min(m, k)
        # pivot: the smallest nonzero entry in the remaining block
        best = nothing
        for j in r + 1:k, i in r + 1:m
            A[i, j] == 0 && continue
            (best === nothing || abs(A[i, j]) < abs(A[best...])) && (best = (i, j))
        end
        best === nothing && break
        r += 1
        i0, j0 = best
        i0 != r && rowop!(r, i0, big(0), big(1), big(1), big(0))          # swaps
        j0 != r && colop!(r, j0, big(0), big(1), big(1), big(0))
        # reduce row and column r by the pivot with nearest-integer quotients (remainders at most half the pivot); a nonzero
        # remainder is smaller than the pivot, so it becomes the next pivot: the entries and the transforms stay small
        while true
            for i in r + 1:m
                A[i, r] == 0 && continue
                q = div(A[i, r], A[r, r], RoundNearest)
                q == 0 || rowop!(i, r, big(1), -q, big(0), big(1))        # row_i -= q row_r
            end
            for j in r + 1:k
                A[r, j] == 0 && continue
                q = div(A[r, j], A[r, r], RoundNearest)
                q == 0 || colop!(j, r, big(1), -q, big(0), big(1))        # col_j -= q col_r
            end
            best = nothing
            for i in r + 1:m
                A[i, r] != 0 && (best === nothing || abs(A[i, r]) < abs(A[best...])) && (best = (i, r))
            end
            for j in r + 1:k
                A[r, j] != 0 && (best === nothing || abs(A[r, j]) < abs(A[best...])) && (best = (r, j))
            end
            best === nothing && break
            best[1] != r && rowop!(r, best[1], big(0), big(1), big(1), big(0))
            best[2] != r && colop!(r, best[2], big(0), big(1), big(1), big(0))
        end
    end
    return U, Ui, V, Vi, r
end


"""
The reduction of the remainder C' (alive cells of S, with its differentials) onto H: per degree, (P, Q) with P Q = 1 the change of basis
(new = old·Q), the diagonal differential, and the unit pairs to cancel. Returns the final pieces in C' coordinates.
"""
function diagonal_reduction(S::State)
    d = S.d
    idx = [findall(S.alive[n + 1]) for n in 0:d]           # current cells per degree, renumbered 1..k
    pos = [Dict(x => i for (i, x) in enumerate(idx[n + 1])) for n in 0:d]
    k = length.(idx)
    D = [zeros(BigInt, n == 0 ? 0 : k[n], k[n + 1]) for n in 0:d]   # D[n+1]: rows degree n-1, cols degree n
    for n in 1:d, (j, x) in enumerate(idx[n + 1]), (y, v) in S.col[n + 1][x]
        D[n + 1][pos[n][y], j] = v
    end
    Q = [idmat(k[n + 1]) for n in 0:d]; P = [idmat(k[n + 1]) for n in 0:d]
    kern = [collect(1:k[1])]                               # kernel coordinates of degree 0: all
    rank = zeros(Int, d + 1)
    for n in 1:d
        K = kern[n]
        nonK = setdiff(1:k[n], K)
        @assert all(iszero, D[n + 1][nonK, :])
        A = D[n + 1][K, :]
        U, Ui, V, Vi, r = diagonalise!(A)
        rank[n + 1] = r
        D[n + 1][K, :] = A
        Q[n + 1] = Q[n + 1] * V; P[n + 1] = Vi * P[n + 1]
        n + 1 <= d && (D[n + 2] = Vi * D[n + 2])
        Q[n][:, K] = Q[n][:, K] * Ui; P[n][K, :] = U * P[n][K, :]
        # signs: make every pivot positive (negate the column's basis vector of degree n)
        for i in 1:r
            if A[i, i] < 0
                D[n + 1][:, i] .= .-D[n + 1][:, i]; Q[n + 1][:, i] .= .-Q[n + 1][:, i]; P[n + 1][i, :] .= .-P[n + 1][i, :]
                n + 1 <= d && (D[n + 2][i, :] .= .-D[n + 2][i, :])
            end
        end
        push!(kern, collect(r + 1:k[n + 1]))
    end
    # classify: source j of degree n (j ≤ rank[n+1]) ↦ m·target K_n[j] of degree n-1
    pairs = [Tuple{Int,Int,BigInt}[] for _ in 0:d]          # pairs[n+1]: (source j in degree n, target i in degree n-1, m)
    for n in 1:d, j in 1:rank[n + 1]
        i = kern[n][j]
        push!(pairs[n + 1], (j, i, D[n + 1][i, j]))
    end
    return (; idx, k, D, Q, P, pairs)
end

"The certificate of the complex in `path`: (text, summary)."
function certificate(path::AbstractString; stem = splitext(basename(path))[1])
    bytes = read(path); sha = bytes2hex(sha256(bytes))
    facets = read_facets(path)
    cells, index = faces(facets)
    S = State(cells, index)
    t0 = time()
    steps = eliminate_units!(S)
    R = diagonal_reduction(S)
    d = S.d; N = length.(cells)
    # kept basis of H per degree (in the diagonalised C' basis): sources and targets with m ≥ 2, and the free elements
    unit_src = [Set{Int}() for _ in 0:d]; unit_tgt = [Set{Int}() for _ in 0:d]
    for n in 1:d, (j, i, m) in R.pairs[n + 1]
        m == 1 && (push!(unit_src[n + 1], j); push!(unit_tgt[n], i))
    end
    keep = [[j for j in 1:R.k[n + 1] if !(j in unit_src[n + 1]) && !(j in unit_tgt[n + 1])] for n in 0:d]
    hpos = [Dict(j => t for (t, j) in enumerate(keep[n + 1])) for n in 0:d]
    # f = P'∘F (rows kept), g = G∘Q' (cols kept), h = Hh + G∘h2∘F with h2(target i) = Q[:, source j] P[i, :]
    io = IOBuffer()
    println(io, "schema cohomology-tables/integral-reduction/1")
    println(io, "stem ", stem)
    println(io, "facets_sha256 ", sha)
    println(io, "cells ", join(N, ' '))
    println(io, "hcells ", join(length.(keep), ' '))
    for n in 1:d, (j, i, m) in R.pairs[n + 1]
        m == 1 && continue
        println(io, "dH ", n, ' ', hpos[n + 1][j], ' ', hpos[n][i], ' ', m)
    end
    # F as a sparse map original c -> current cells (positions)
    cur = [Dict(x => i for (i, x) in enumerate(R.idx[n + 1])) for n in 0:d]
    for n in 0:d
        Pk = R.P[n + 1][keep[n + 1], :]                   # rows kept
        for c in 1:N[n + 1]
            v = zeros(BigInt, length(keep[n + 1]))
            for (x, a) in S.F[n + 1][c]
                v .+= a .* Pk[:, cur[n + 1][x]]
            end
            for (t, a) in enumerate(v)
                a == 0 || println(io, "f ", n, ' ', t, ' ', c, ' ', a)
            end
        end
        for (t, j) in enumerate(keep[n + 1])
            chain = Dict{Int,BigInt}()
            for (pi_, x) in enumerate(R.idx[n + 1]), (c, a) in S.G[n + 1][x]
                q = R.Q[n + 1][pi_, j]; q == 0 && continue
                chain[c] = get(chain, c, big(0)) + q * a
            end
            for c in sort!(collect(keys(chain)))
                chain[c] == 0 || println(io, "g ", n, ' ', c, ' ', t, ' ', chain[c])
            end
        end
    end
    for n in 0:d - 1
        h2 = Dict{Int,Dict{Int,BigInt}}()                 # current-cell x of degree n -> chain over original cells of degree n+1 (via G)
        for (j, i, m) in R.pairs[n + 2]
            m == 1 || continue
            # h2 on C'(diag) maps target i ↦ source j; in C' coordinates: Q_{n+1}[:, j] P_n[i, :]
            for (pi_, x) in enumerate(R.idx[n + 1])
                p = R.P[n + 1][i, pi_]; p == 0 && continue
                dst = get!(h2, x, Dict{Int,BigInt}())
                for (qi, y) in enumerate(R.idx[n + 2])
                    q = R.Q[n + 2][qi, j]; q == 0 && continue
                    for (c, a) in S.G[n + 2][y]
                        dst[c] = get(dst, c, big(0)) + p * q * a
                    end
                end
            end
        end
        for c in 1:N[n + 1]
            chain = Dict{Int,BigInt}(k => big(v) for (k, v) in S.Hh[n + 1][c])
            for (x, a) in S.F[n + 1][c]
                haskey(h2, x) || continue
                for (z, b) in h2[x]
                    chain[z] = get(chain, z, big(0)) + a * b
                end
            end
            for z in sort!(collect(keys(chain)))
                chain[z] == 0 || println(io, "h ", n, ' ', z, ' ', c, ' ', chain[z])
            end
        end
    end
    println(io, "end")
    txt = String(take!(io))
    return txt, (; stem, sha, cells = N, hcells = length.(keep), eliminations = steps, remainder = R.k, seconds = time() - t0)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    using .IntegralReduction
    args = copy(ARGS)
    function opt(name, default)
        i = findfirst(==(name), args)
        i === nothing && return default
        v = args[i + 1]; deleteat!(args, i:i + 1); return v
    end
    repo = normpath(joinpath(@__DIR__, ".."))
    only = Regex(opt("--only", ""))
    cache = opt("--cache", joinpath(repo, "cache", "canonical"))
    out = opt("--out", joinpath(repo, "cache", "certificates"))
    mkpath(out)
    for f in sort(readdir(cache))
        endswith(f, ".txt") || continue
        stem = f[1:end - 4]
        occursin(only, stem) || continue
        txt, s = IntegralReduction.certificate(joinpath(cache, f); stem)
        write(joinpath(out, stem * ".cert"), txt)
        println("$(rpad(stem, 44)) cells $(join(s.cells, ',')) → H $(join(s.hcells, ',')); $(s.eliminations) eliminations, remainder $(join(s.remainder, ',')); ",
                "$(round(s.seconds; digits = 2)) s, $(round(sizeof(txt) / 2^20; digits = 1)) MiB")
        flush(stdout)
    end
end
