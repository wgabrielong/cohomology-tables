# SPDX-License-Identifier: GPL-3.0-or-later
#
# CertCheck: the checker of the certificates behind the catalogue's homology, integral and rational cohomology rings and π_1 triviality.
# It shares no code with what produced them (scripts/integral_certificates.jl, OSCAR/Polymake, Teocalli.jl): it rebuilds the simplicial
# chain complex from the facet text itself and accepts or refuses. A certificate it accepts proves its statement whatever code made it.
#
# What it checks (CertCheck/README.md has the formats and the arguments):
#   - an integral reduction (f, g, h) of C = C_*(K; Z) onto a complex H with a diagonal differential: the seven identities
#     fg = 1, gf + ∂h + h∂ = 1, f∂ = ∂f, g∂ = ∂g, hh = fh = hg = 0; then H_*(K; Z), H_*(K; Q), H_*(K; F_p) read off H against the
#     homology records;
#   - the integral and rational ring records: the representatives are cocycles and a basis of H^*, and every structure constant is
#     the class of the Alexander–Whitney product, all read through g;
#   - the π_1 certificates of the homotopy records: the edge-path presentation rebuilt from the facets, Tietze moves replayed,
#     permutation representations evaluated.

module CertCheck

using JSON3, SHA, Random

export check_reduction, check_pi1, check_space, VERSION_STRING

const VERSION_STRING = "CertCheck 0.1.0"
const SCHEMA = "cohomology-tables/integral-reduction/1"

struct CheckFailure <: Exception
    check::String
    msg::String
end
Base.showerror(io::IO, e::CheckFailure) = print(io, "check $(e.check) failed: $(e.msg)")
need(ok::Bool, check::AbstractString, msg) = ok || throw(CheckFailure(String(check), string(msg)))

# ---- the complex ---------------------------------------------------------------------------------------------------------------

"""
    parse_facets(bytes) -> Vector{Vector{Int}}

The canonical facet text: one facet per line, labels 0..n-1 in increasing order within a facet, separated by commas, lines sorted,
no blank line, no final newline. Anything else is refused.
"""
function parse_facets(bytes::Vector{UInt8})
    s = String(copy(bytes))
    need(!isempty(s) && !endswith(s, "\n") && !occursin('\r', s), "facet_text", "empty, a final newline or a carriage return")
    F = Vector{Int}[]
    for l in split(s, '\n')
        need(!isempty(l) && all(c -> isdigit(c) || c == ',', l), "facet_text", "bad line $(repr(l))")
        f = [parse(Int, x) for x in split(l, ',')]
        need(all(x -> x >= 0, f) && issorted(f; lt = <=) && allunique(f), "facet_text", "facet not strictly increasing: $l")
        push!(F, f)
    end
    need(issorted(F), "facet_text", "facets not sorted")
    need(allunique(F), "facet_text", "repeated facet")
    verts = sort!(unique(reduce(vcat, F)))
    need(verts == collect(0:length(verts) - 1), "facet_text", "labels are not 0..n-1")
    return F
end

"The faces of each dimension, sorted lexicographically; `index[k+1][face]` is the 1-based number of a k-face."
function complex_cells(F)
    d = maximum(length, F) - 1
    S = [Set{Vector{Int}}() for _ in 0:d]
    for f in F
        n = length(f)
        for mask in 1:(1 << n) - 1
            push!(S[count_ones(mask)], [f[i] for i in 1:n if (mask >> (i - 1)) & 1 == 1])
        end
    end
    cells = [sort!(collect(x)) for x in S]
    return cells, [Dict(c => i for (i, c) in enumerate(cs)) for cs in cells]
end

"A sparse integer matrix as triplets; entries are Int when they all fit in 64 bits, else BigInt."
struct SMap{T<:Union{Int,BigInt}}
    nrows::Int
    ncols::Int
    rows::Vector{Int}
    cols::Vector{Int}
    vals::Vector{T}
end
SMap(m::Int, n::Int) = SMap{Int}(m, n, Int[], Int[], Int[])
"The same map with BigInt entries."
widen_map(M::SMap) = SMap{BigInt}(M.nrows, M.ncols, M.rows, M.cols, BigInt.(M.vals))

# Vectors are Int128 with every operation checked (an overflow throws OverflowError, and the identity is then evaluated again over
# BigInt), or BigInt: the arithmetic is always exact over Z.
cadd(a::Int128, b::Int128) = Base.Checked.checked_add(a, b)
cadd(a::BigInt, b::BigInt) = a + b
cmul(a::Int, b::Int128) = Base.Checked.checked_mul(Int128(a), b)
cmul(a::Int, b::BigInt) = a * b
cmul(a::BigInt, b::BigInt) = a * b
vadd(x::Vector{T}, y::Vector{T}) where {T} = T[cadd(a, b) for (a, b) in zip(x, y)]

"M x over Z."
function apply(M::SMap{S}, x::AbstractVector{T}) where {S,T<:Union{Int128,BigInt}}
    length(x) == M.ncols || error("dimension mismatch")
    S === BigInt && T === Int128 && error("a map with big entries applied to an Int128 vector")
    y = T[zero(T) for _ in 1:M.nrows]
    @inbounds for k in eachindex(M.rows)
        xc = x[M.cols[k]]
        iszero(xc) || (r = M.rows[k]; y[r] = cadd(y[r], cmul(M.vals[k], xc)))
    end
    return y
end
"Column j of M as (row, value) pairs."
column(M::SMap, j::Int) = [(M.rows[k], BigInt(M.vals[k])) for k in eachindex(M.cols) if M.cols[k] == j]

"The boundary ∂_n: C_n -> C_(n-1), ∂[v_0..v_n] = Σ_i (-1)^i [v_0..v̂_i..v_n]."
function boundary(cells, index, n::Int)
    M = SMap(length(cells[n]), length(cells[n + 1]))
    for (j, f) in enumerate(cells[n + 1]), i in eachindex(f)
        push!(M.rows, index[n][[f[k] for k in eachindex(f) if k != i]]); push!(M.cols, j); push!(M.vals, isodd(i - 1) ? -1 : 1)
    end
    return M
end

# ---- the certificate -----------------------------------------------------------------------------------------------------------

struct Reduction
    stem::String
    facets_sha256::String
    cells::Vector{Int}
    hcells::Vector{Int}
    dH::Vector{Vector{Tuple{Int,Int,BigInt}}}     # dH[n+1]: (i in H_n, j in H_(n-1), m) for n ≥ 1
    f::Vector{Any}                                # f[n+1]: C_n -> H_n (SMap)
    g::Vector{Any}                                # g[n+1]: H_n -> C_n
    h::Vector{Any}                                # h[n+1]: C_n -> C_(n+1)
end

function read_reduction(text::AbstractString)
    L = split(text, '\n')
    need(!isempty(L) && L[end] == "" && L[end - 1] == "end", "certificate_format", "the certificate does not end with an `end` line")
    hdr = Dict{String,String}()
    i = 1
    for key in ("schema", "stem", "facets_sha256", "cells", "hcells")
        w = split(L[i], ' '; limit = 2)
        need(length(w) == 2 && w[1] == key, "certificate_format", "line $i should be `$key …`")
        hdr[key] = w[2]; i += 1
    end
    need(hdr["schema"] == SCHEMA, "certificate_format", "schema $(hdr["schema"]) is not $SCHEMA")
    cells = parse.(Int, split(hdr["cells"])); hc = parse.(Int, split(hdr["hcells"]))
    need(length(cells) == length(hc), "certificate_format", "cells and hcells have different lengths")
    d = length(cells) - 1
    dH = [Tuple{Int,Int,BigInt}[] for _ in 0:d]
    f = Any[SMap(hc[n + 1], cells[n + 1]) for n in 0:d]
    g = Any[SMap(cells[n + 1], hc[n + 1]) for n in 0:d]
    h = Any[SMap(n < d ? cells[n + 2] : 0, cells[n + 1]) for n in 0:d]
    seen = Set{Tuple{Char,Int,Int,Int}}()
    for l in L[i:end - 2]
        w = split(l, ' ')
        need(length(w) == 5 && w[1] in ("dH", "f", "g", "h"), "certificate_format", "bad line $(repr(l))")
        n = parse(Int, w[2]); r = parse(Int, w[3]); c = parse(Int, w[4])
        v = something(tryparse(Int, w[5]), tryparse(BigInt, String(w[5])), Some(nothing))
        need(v !== nothing, "certificate_format", "an entry is not an integer: $(repr(l))")
        need(0 <= n <= d && !iszero(v), "certificate_format", "bad degree or zero entry: $(repr(l))")
        if w[1] == "dH"
            need(n >= 1 && 1 <= r <= hc[n + 1] && 1 <= c <= hc[n] && v >= 2, "certificate_format", "bad dH line $(repr(l))")
            push!(dH[n + 1], (r, c, v)); continue
        end
        V = w[1] == "f" ? f : w[1] == "g" ? g : h
        M = V[n + 1]
        v isa BigInt && M isa SMap{Int} && (V[n + 1] = M = widen_map(M))
        need(1 <= r <= M.nrows && 1 <= c <= M.ncols, "certificate_format", "index out of range: $(repr(l))")
        key = (w[1][1], n, r, c)
        need(!(key in seen), "certificate_format", "repeated entry: $(repr(l))")
        push!(seen, key)
        push!(M.rows, r); push!(M.cols, c); push!(M.vals, v)
    end
    return Reduction(hdr["stem"], hdr["facets_sha256"], cells, hc, dH, f, g, h)
end

"The diagonal differential of H as a map H_n -> H_(n-1)."
function dH_map(R::Reduction, n::Int)
    M = SMap(R.hcells[n], R.hcells[n + 1])
    for (i, j, m) in R.dH[n + 1]
        push!(M.rows, j); push!(M.cols, i); push!(M.vals, Int(m))
    end
    return M
end

"Sources (in H_n) and targets (in H_(n-1)) of dH_n, each at most once; and no element of H is both a source and a target (dH dH = 0)."
function check_diagonal(R::Reduction)
    d = length(R.cells) - 1
    src = [Dict{Int,BigInt}() for _ in 0:d]; tgt = [Dict{Int,BigInt}() for _ in 0:d]
    for n in 1:d, (i, j, m) in R.dH[n + 1]
        need(!haskey(src[n + 1], i), "h_diagonal", "H_$n element $i is the source of two entries")
        need(!haskey(tgt[n], j), "h_diagonal", "H_$(n - 1) element $j is the target of two entries")
        src[n + 1][i] = m; tgt[n][j] = m
    end
    for n in 0:d, i in keys(src[n + 1])
        need(!haskey(tgt[n + 1], i), "h_diagonal", "H_$n element $i is both a source and a target: dH dH ≠ 0")
    end
    return src, tgt
end

"Compare L(x) and R(x) for x = every unit vector (exact) or `trials` random vectors with entries in [-2^20, 2^20]."
function identity_holds(lhs, rhs, n::Int, mode::Symbol, rng, trials::Int; big::Bool = false)
    xs = mode === :exact ? (begin v = zeros(Int128, n); v[j] = 1; v end for j in 1:n) :
         (Int128.(rand(rng, -2^20:2^20, n)) for _ in 1:trials)
    for x in xs
        big && (xb = BigInt.(x); (lhs(xb) == rhs(xb) || return false); continue)    # the certificate has entries beyond 64 bits
        ok = try
            lhs(x) == rhs(x)
        catch e
            e isa OverflowError || rethrow()
            xb = BigInt.(x); lhs(xb) == rhs(xb)
        end
        ok || return false
    end
    return true
end

"""
    check_reduction(R, F; mode = :auto, trials = 4, seed) -> NamedTuple

The seven identities of the reduction on the chain complex of the facets `F`. `:exact` tests every basis vector; `:random` tests
`trials` random integer vectors per identity (a wrong identity passes one trial with probability at most 1/(2^21+1)); `:auto` is
exact up to 1500 cells. Throws `CheckFailure` on the first identity that fails.
"""
function check_reduction(R::Reduction, F; mode::Symbol = :auto, trials::Int = 4, seed::Integer = 20261208)
    cells, index = complex_cells(F)
    d = length(cells) - 1
    need(length.(cells) == R.cells, "complex_matches_certificate", "the facets have $(length.(cells)) cells, the certificate $(R.cells)")
    mode === :auto && (mode = sum(R.cells) <= 1500 ? :exact : :random)
    rng = Xoshiro(seed)
    bd = [n == 0 ? SMap(0, R.cells[1]) : boundary(cells, index, n) for n in 0:d]       # bd[n+1] = ∂_n
    dh = [n == 0 ? SMap(0, R.hcells[1]) : dH_map(R, n) for n in 0:d]
    src, tgt = check_diagonal(R)
    bigcert = any(M -> M isa SMap{BigInt}, vcat(R.f, R.g, R.h))
    holds(args...) = identity_holds(args...; big = bigcert)
    zC(n, x) = zeros(eltype(x), n < 0 || n > d ? 0 : R.cells[n + 1])
    zH(n, x) = zeros(eltype(x), n < 0 || n > d ? 0 : R.hcells[n + 1])
    ∂(n, x) = n == 0 ? eltype(x)[] : apply(bd[n + 1], x)
    δH(n, x) = n == 0 ? eltype(x)[] : apply(dh[n + 1], x)
    hh(n, x) = n >= d ? eltype(x)[] : apply(R.h[n + 1], x)
    for n in 0:d
        nc = R.cells[n + 1]; nh = R.hcells[n + 1]
        need(holds(x -> apply(R.f[n + 1], apply(R.g[n + 1], x)), identity, nh, :exact, rng, trials), "fg_identity", "fg ≠ 1 on H_$n")
        need(holds(x -> vadd(vadd(apply(R.g[n + 1], apply(R.f[n + 1], x)),
                                           n < d ? apply(bd[n + 2], hh(n, x)) : zC(n, x)),
                                      n > 0 ? apply(R.h[n], ∂(n, x)) : zC(n, x)), identity, nc, mode, rng, trials),
             "homotopy_identity", "gf + ∂h + h∂ ≠ 1 on C_$n")
        n > 0 && need(holds(x -> apply(R.f[n], ∂(n, x)), x -> δH(n, apply(R.f[n + 1], x)), nc, mode, rng, trials),
                      "f_chain_map", "f∂ ≠ ∂f on C_$n")
        n > 0 && need(holds(x -> ∂(n, apply(R.g[n + 1], x)), x -> apply(R.g[n], δH(n, x)), nh, :exact, rng, trials),
                      "g_chain_map", "∂g ≠ g∂ on H_$n")
        if n < d
            need(holds(x -> n + 1 < d ? apply(R.h[n + 2], hh(n, x)) : zC(n + 2, x), x -> zC(n + 2, x), nc, mode, rng, trials),
                 "hh_zero", "hh ≠ 0 on C_$n")
            need(holds(x -> apply(R.f[n + 2], hh(n, x)), x -> zH(n + 1, x), nc, mode, rng, trials), "fh_zero", "fh ≠ 0 on C_$n")
            need(holds(x -> hh(n, apply(R.g[n + 1], x)), x -> zC(n + 1, x), nh, :exact, rng, trials), "hg_zero", "hg ≠ 0 on H_$n")
        end
    end
    return (; cells, index, bd, src, tgt, mode, trials = mode === :exact ? 0 : trials)
end

# ---- groups --------------------------------------------------------------------------------------------------------------------

"The prime-power factors of m ≥ 2, as a sorted list (Z/m ≅ ⊕ Z/p^e)."
function primary(m::Integer)
    out = BigInt[]; m = big(m); p = big(2)
    while p * p <= m
        if m % p == 0
            q = big(1)
            while m % p == 0; m ÷= p; q *= p; end
            push!(out, q)
        end
        p += 1
    end
    m > 1 && push!(out, m)
    return out
end
"A finitely generated abelian group as (free rank, sorted primary parts): two groups are isomorphic iff these are equal."
group_key(free::Integer, torsion) = (Int(free), sort!(reduce(vcat, [primary(m) for m in torsion if m != 1]; init = BigInt[])))

"H_k(K; Z) from the reduction: (free rank, torsion orders) per degree."
function integral_homology(R::Reduction, src, tgt)
    [(count(i -> !haskey(src[k + 1], i) && !haskey(tgt[k + 1], i), 1:R.hcells[k + 1]), sort!(collect(values(tgt[k + 1]))))
     for k in 0:length(R.cells) - 1]
end
"dim H_k(K; F_p) from the reduction."
fp_betti(R::Reduction, src, tgt, p::Integer) =
    [count(i -> (!haskey(src[k + 1], i) && !haskey(tgt[k + 1], i)) || get(src[k + 1], i, 1) % p == 0 || get(tgt[k + 1], i, 1) % p == 0,
           1:R.hcells[k + 1]) for k in 0:length(R.cells) - 1]

"""Index of the lattice spanned by `gens` in Z^s (0 if it has lower rank), by integer row reduction."""
function lattice_index(gens::Vector{Vector{BigInt}}, s::Int)
    s == 0 && return big(1)
    A = [copy(v) for v in gens if any(!iszero, v)]
    det = big(1)
    for c in 1:s
        while true
            nz = [r for r in eachindex(A) if !iszero(A[r][c])]
            isempty(nz) && return big(0)
            p = nz[argmin([abs(A[r][c]) for r in nz])]
            done = true
            for r in nz
                r == p && continue
                q = fld(A[r][c], A[p][c])
                A[r] .-= q .* A[p]
                iszero(A[r][c]) || (done = false)
            end
            if done
                det *= abs(A[p][c])
                deleteat!(A, p)
                break
            end
        end
    end
    return det
end

"Determinant of a square BigInt matrix (Bareiss)."
function bareiss_det(M::Matrix{BigInt})
    n = size(M, 1); n == 0 && return big(1)
    A = copy(M); sgn = 1; prev = big(1)
    for k in 1:n - 1
        if iszero(A[k, k])
            r = findfirst(i -> !iszero(A[i, k]), k + 1:n)
            r === nothing && return big(0)
            r += k
            A[[k, r], :] = A[[r, k], :]; sgn = -sgn
        end
        for i in k + 1:n, j in k + 1:n
            A[i, j] = div(A[i, j] * A[k, k] - A[i, k] * A[k, j], prev)
        end
        prev = A[k, k]
    end
    return sgn * A[n, n]
end

"Rank of a rational matrix (rows as vectors)."
function qrank(rows::Vector{Vector{Rational{BigInt}}})
    A = [copy(r) for r in rows]; rk = 0
    isempty(A) && return 0
    for c in 1:length(A[1])
        p = findfirst(r -> r > rk && !iszero(A[r][c]), eachindex(A))
        p === nothing && continue
        rk += 1; A[rk], A[p] = A[p], A[rk]
        for r in eachindex(A)
            r == rk && continue
            A[r] .-= (A[r][c] / A[rk][c]) .* A[rk]
        end
    end
    return rk
end

# ---- records -------------------------------------------------------------------------------------------------------------------

readjson(path) = JSON3.read(read(path, String))
parse_coef(s, ::Type{BigInt}) = parse(BigInt, String(s))
function parse_coef(s, ::Type{Rational{BigInt}})
    t = String(s)
    occursin('/', t) || return parse(BigInt, t) // 1
    w = split(t, "//")                                # the records write a rational as a//b
    need(length(w) == 2 && !isempty(w[1]) && !isempty(w[2]), "coefficient", "not a rational: $t")
    return parse(BigInt, String(w[1])) // parse(BigInt, String(w[2]))
end

"A cochain from a record's representative: Dict cell -> coefficient (the face must be a k-face of the complex)."
function cochain(rep, index, k::Int, T)
    φ = Dict{Int,T}()
    for t in rep
        face = Int[Int(v) for v in t[:face]]
        need(length(face) == k + 1 && haskey(index[k + 1], face), "representative_faces", "$(face) is not a $k-face of the complex")
        c = index[k + 1][face]
        need(!haskey(φ, c), "representative_faces", "repeated face $(face)")
        φ[c] = parse_coef(t[:coefficient], T)
    end
    return φ
end

"δφ = 0 for a k-cochain φ."
function is_cocycle(φ::Dict, bd, k::Int, d::Int)
    k == d && return true
    B = bd[k + 2]                         # ∂_(k+1): rows k-faces, cols (k+1)-faces; (δφ)(σ) = Σ φ(∂σ)
    acc = Dict{Int,Any}()
    for j in eachindex(B.rows)
        v = get(φ, B.rows[j], nothing)
        v === nothing && continue
        acc[B.cols[j]] = get(acc, B.cols[j], zero(v)) + B.vals[j] * v
    end
    return all(iszero, values(acc))
end

"φ(c) for a chain c given as (cell, coefficient) pairs."
evaluate(φ::Dict, chain) = sum((v * get(φ, c, 0) for (c, v) in chain); init = zero(valtype(φ)))

"The Alexander–Whitney product (φ ∪ ψ)(σ) = φ(σ[0..p]) ψ(σ[p..p+q]) evaluated on a chain of (p+q)-faces."
function cup_evaluate(φ::Dict, ψ::Dict, p::Int, q::Int, chain, cells, index)
    T = valtype(φ)
    s = zero(T)
    for (c, v) in chain
        σ = cells[p + q + 1][c]
        a = get(φ, index[p + 1][σ[1:p + 1]], zero(T)); iszero(a) && continue
        b = get(ψ, index[q + 1][σ[p + 1:end]], zero(T)); iszero(b) && continue
        s += v * a * b
    end
    return s
end

"""
The coordinates of a k-cocycle's class through g: one per free element of H_k (exact) and one per source b of H_k (mod its m).
Returns (free, torsion, moduli).
"""
function class_coords(φ::Dict, R::Reduction, src, tgt, gcols, k::Int)
    free = Any[]; tors = Any[]; mods = BigInt[]
    for i in 1:R.hcells[k + 1]
        haskey(tgt[k + 1], i) && continue
        v = evaluate(φ, gcols[k + 1][i])
        if haskey(src[k + 1], i)
            push!(tors, v); push!(mods, src[k + 1][i])
        else
            push!(free, v)
        end
    end
    return free, tors, mods
end

"Check a ring record (over Z or Q) against the reduction: groups, representatives, basis, structure constants."
function check_ring(rec, R::Reduction, cx, ::Type{T}) where {T}
    cells, index, bd, src, tgt = cx.cells, cx.index, cx.bd, cx.src, cx.tgt
    d = length(cells) - 1
    gcols = [[column(R.g[k + 1], i) for i in 1:R.hcells[k + 1]] for k in 0:d]
    hom = integral_homology(R, src, tgt)
    reps = Dict{Int,Vector{Dict{Int,T}}}(); orders = Dict{Int,Vector{BigInt}}(); coords = Dict{Int,Any}()
    for c in rec[:cohomology]
        k = Int(c[:degree])
        invf = [parse(BigInt, String(x)) for x in c[:invariant_factors]]
        free_k = hom[k + 1][1]; ext = sort!(collect(values(src[k + 1])))         # H^k = Z^free ⊕ Ext(H_(k-1))
        if T === BigInt
            need(group_key(count(iszero, invf), filter(!iszero, invf)) == group_key(free_k, ext), "cohomology_groups",
                 "H^$k: the record has $(String.(c[:invariant_factors])), the reduction Z^$free_k ⊕ $(ext)")
        else
            need(length(invf) == free_k && all(iszero, invf), "cohomology_groups", "H^$k(Q): the record has rank $(length(invf)), the reduction $free_k")
        end
        reps[k] = [cochain(r, index, k, T) for r in c[:cocycle_representatives]]
        need(length(reps[k]) == length(invf), "representative_count", "H^$k: $(length(reps[k])) representatives for $(length(invf)) classes")
        orders[k] = invf
        for (t, φ) in enumerate(reps[k])
            need(is_cocycle(φ, bd, k, d), "representatives_are_cocycles", "H^$k representative $t is not a cocycle")
        end
        coords[k] = [class_coords(φ, R, src, tgt, gcols, k) for φ in reps[k]]
        # the representatives are a basis of H^k
        C = coords[k]
        freeidx = findall(iszero, invf); torsidx = findall(!iszero, invf)
        if T === BigInt
            for t in torsidx
                m = invf[t]; fr, to, mo = C[t]
                need(all(x -> iszero(m * x), fr) && all(j -> iszero(mod(m * to[j], mo[j])), eachindex(to)), "representatives_basis",
                     "H^$k class $t has not order dividing $m")
            end
            Fm = BigInt[C[t][1][j] for t in freeidx, j in 1:free_k]
            need(abs(bareiss_det(Fm)) == 1, "representatives_basis", "H^$k: the free classes are not a basis of the free part")
            s = length(ext)
            if s > 0
                mo = coords[k][1][3]
                gens = Vector{BigInt}[[mod(BigInt(C[t][2][j]), mo[j]) for j in 1:s] for t in torsidx]
                for j in 1:s
                    v = zeros(BigInt, s); v[j] = mo[j]; push!(gens, v)
                end
                need(lattice_index(gens, s) == 1, "representatives_basis", "H^$k: the torsion classes do not generate the torsion")
                need(prod(invf[torsidx]; init = big(1)) == prod(mo; init = big(1)), "representatives_basis", "H^$k: the torsion orders do not multiply to |T|")
            end
        else
            need(qrank([T[C[t][1][j] for j in 1:free_k] for t in freeidx]) == free_k, "representatives_basis", "H^$k(Q): the representatives are dependent")
        end
    end
    # the structure constants: [α_a ∪ α_b] = Σ c_t [α_t]
    function agrees(k, prodc, claim)
        fr, to, mo = prodc
        s = [zero(T) for _ in fr]; u = [zero(T) for _ in to]
        for (t, c) in enumerate(claim)
            iszero(c) && continue
            fr_t, to_t, _ = coords[k][t]
            s .+= c .* fr_t; u .+= c .* to_t
        end
        s == fr || return false
        T === BigInt && return all(j -> iszero(mod(to[j] - u[j], mo[j])), eachindex(to))
        return true
    end
    listed = Set{NTuple{4,Int}}()
    n = 0
    for e in something(get(rec, :structure_constants, nothing), [])
        a, b = e[:a], e[:b]; p, q = Int(a[:degree]), Int(b[:degree]); k = Int(e[:product_degree])
        need(k == p + q && haskey(reps, k), "structure_constants_shape", "product degree $(k) of $(p) and $(q)")
        claim = [parse_coef(x, T) for x in e[:coefficients]]
        need(length(claim) == length(reps[k]), "structure_constants_shape", "$(length(claim)) coefficients for H^$k of $(length(reps[k]))")
        φ = reps[p][Int(a[:index])]; ψ = reps[q][Int(b[:index])]
        prodc = class_of_product(φ, ψ, p, q, R, src, tgt, gcols, cells, index)
        need(agrees(k, prodc, claim), "structure_constants", "$(a[:label]) ∪ $(b[:label]) is not $(String.(e[:coefficients]))")
        push!(listed, (p, Int(a[:index]), q, Int(b[:index]))); n += 1
    end
    complete = get(rec, :structure_constants_complete, false) == true
    nzero = 0
    if complete
        for p in keys(reps), q in keys(reps)
            haskey(reps, p + q) || continue
            for (i, φ) in enumerate(reps[p]), (j, ψ) in enumerate(reps[q])
                (p, i, q, j) in listed && continue
                prodc = class_of_product(φ, ψ, p, q, R, src, tgt, gcols, cells, index)
                need(agrees(p + q, prodc, zeros(T, length(reps[p + q]))), "structure_constants_complete",
                     "the product of H^$p class $i and H^$q class $j is not 0, and the record omits it")
                nzero += 1
            end
        end
    end
    return (; constants = n, omitted_zero = nzero, complete)
end

class_of_product(φ, ψ, p, q, R, src, tgt, gcols, cells, index) =
    (k = p + q; prodf = Any[]; prodt = Any[]; mods = BigInt[];
     for i in 1:R.hcells[k + 1]
         haskey(tgt[k + 1], i) && continue
         v = cup_evaluate(φ, ψ, p, q, gcols[k + 1][i], cells, index)
         haskey(src[k + 1], i) ? (push!(prodt, v); push!(mods, src[k + 1][i])) : push!(prodf, v)
     end;
     (prodf, prodt, mods))

# ---- π_1: the edge-path presentation and Tietze replay ------------------------------------------------------------------------

const PI1_SCHEMA = "teocalli-pi1/2"
const EDGEPATH = "teocalli-edge-path/1: BFS spanning forest from the smallest vertex of each component, neighbours ascending; generators = non-tree edges (u<v) in lexicographic order; relators = triangles a<b<c in lexicographic order, e(ab) e(bc) e(ac)^-1, tree edges deleted, then cyclic reduction, empty and duplicate relators dropped"
const LONG = 200                                  # relators longer than this are not rotated for the duplicate test (part of the construction)

inv_word(w) = Int32[-x for x in reverse(w)]
function free_red(w)
    out = Int32[]
    for x in w
        (!isempty(out) && out[end] == -x) ? pop!(out) : push!(out, x)
    end
    return out
end
function cyc_red(w)
    r = free_red(w); lo, hi = 1, length(r)
    while lo < hi && r[lo] == -r[hi]; lo += 1; hi -= 1; end
    return r[lo:hi]
end
"The duplicate key of a relator: the least of its rotations and those of its inverse; a relator of one letter keys as the positive
letter; one longer than $LONG letters keys as itself."
function dup_key(w::Vector{Int32})
    n = length(w)
    n == 1 && return Int32[abs(w[1])]
    (n == 0 || n > LONG) && return w
    return minimum(vcat(v[s + 1:end], v[1:s]) for v in (w, inv_word(w)) for s in 0:n - 1)
end

mutable struct Pres
    ngens::Int
    alive::BitVector
    rels::Vector{Vector{Int32}}
    keys::Set{Vector{Int32}}
end
function Pres(n::Int, words)
    P = Pres(n, trues(n), Vector{Int32}[], Set{Vector{Int32}}())
    for w in words
        c = cyc_red(w); isempty(c) && continue
        k = dup_key(c); k in P.keys && continue
        push!(P.keys, k); push!(P.rels, c)
    end
    return P
end

"Edge-path presentations of the components (ordered by smallest vertex), by the construction EDGEPATH."
function edge_path(F)
    E = Set{Tuple{Int,Int}}(); Tr = Set{NTuple{3,Int}}(); V = Set{Int}()
    for f in F
        union!(V, f)
        for i in eachindex(f), j in i + 1:length(f)
            push!(E, (f[i], f[j]))
            for k in j + 1:length(f); push!(Tr, (f[i], f[j], f[k])); end
        end
    end
    nbr = Dict(v => Int[] for v in V)
    for (u, v) in E; push!(nbr[u], v); push!(nbr[v], u); end
    for v in keys(nbr); sort!(nbr[v]); end
    comp = Dict{Int,Int}(); tree = Set{Tuple{Int,Int}}(); ncomp = 0
    for v0 in sort!(collect(V))
        haskey(comp, v0) && continue
        ncomp += 1; comp[v0] = ncomp; queue = [v0]; head = 1
        while head <= length(queue)
            u = queue[head]; head += 1
            for v in nbr[u]
                haskey(comp, v) && continue
                comp[v] = ncomp; push!(queue, v); push!(tree, minmax(u, v))
            end
        end
    end
    gid = Dict{Tuple{Int,Int},Int}(); ng = zeros(Int, ncomp)
    for e in sort!(collect(E))
        e in tree && continue
        c = comp[e[1]]; ng[c] += 1; gid[e] = ng[c]
    end
    lab(a, b) = haskey(gid, (a, b)) ? Int32[gid[(a, b)]] : Int32[]
    words = [Vector{Int32}[] for _ in 1:ncomp]
    for (a, b, c) in sort!(collect(Tr))
        push!(words[comp[a]], vcat(lab(a, b), lab(b, c), inv_word(lab(a, c))))
    end
    return [Pres(ng[c], words[c]) for c in 1:ncomp]
end

pres_sha(P::Pres) = bytes2hex(sha256("teocalli-presentation/1\n$(P.ngens)\n" * join((join(r, ",") for r in P.rels), ";")))
moves_sha(moves) = bytes2hex(sha256("teocalli-pi1-moves/1\n" * join(("$x:$i;" for (x, i) in moves))))

"Tietze elimination of generator x by relator i (x occurs once in it): x = w; substitute in the other relators, reduce, drop empty and duplicates."
function tietze!(P::Pres, x::Int, i::Int)
    need(1 <= x <= P.ngens && P.alive[x], "pi1_moves", "generator $x is not alive")
    need(1 <= i <= length(P.rels), "pi1_moves", "no relator $i")
    r = P.rels[i]
    at = findall(g -> abs(g) == x, r)
    need(length(at) == 1, "pi1_moves", "generator $x occurs $(length(at)) times in relator $i")
    k = at[1]
    rest = vcat(r[k + 1:end], r[1:k - 1])
    w = free_red(r[k] > 0 ? inv_word(rest) : rest)
    delete!(P.keys, dup_key(r)); deleteat!(P.rels, i); P.alive[x] = false
    out = Vector{Int32}[]
    for r2 in P.rels
        if any(g -> abs(g) == x, r2)
            delete!(P.keys, dup_key(r2))
            s = Int32[]
            for g in r2
                abs(g) == x ? append!(s, g > 0 ? w : inv_word(w)) : push!(s, g)
            end
            c = cyc_red(s); isempty(c) && continue
            key = dup_key(c); key in P.keys && continue
            push!(P.keys, key); push!(out, c)
        else
            push!(out, r2)
        end
    end
    P.rels = out
end

"Check a π_1 certificate against the facets; returns the verified outcome (trivial, nontrivial or unknown)."
function check_pi1(F, cert)
    need(String(cert[:schema]) == PI1_SCHEMA, "pi1_schema", "schema $(cert[:schema])")
    need(String(cert[:construction]) == EDGEPATH, "pi1_construction", "another construction: $(cert[:construction])")
    Ps = edge_path(F)
    need(length(Ps) == length(cert[:components]), "pi1_components", "$(length(cert[:components])) components, the complex has $(length(Ps))")
    outcomes = Symbol[]; hashes = String[]
    for (P, c) in zip(Ps, cert[:components])
        need(pres_sha(P) == String(c[:presentation_sha256]), "pi1_presentation", "component $(c[:index]): the rebuilt presentation differs")
        kind = String(c[:kind])
        if kind == "tietze"
            moves = [(Int(m[1]), Int(m[2])) for m in c[:moves]]
            for (x, i) in moves; tietze!(P, x, i); end
            need(!any(P.alive) && isempty(P.rels), "pi1_moves", "component $(c[:index]): the moves do not reach the empty presentation")
            need(moves_sha(moves) == String(c[:moves_sha256]), "pi1_moves", "component $(c[:index]): move hash")
            push!(hashes, moves_sha(moves)); push!(outcomes, :trivial)
        elseif kind == "perm"
            imgs = [Int[Int(v) for v in p] for p in c[:images]]
            need(length(imgs) == P.ngens && P.ngens > 0, "pi1_perm", "component $(c[:index]): $(length(imgs)) images for $(P.ngens) generators")
            m = length(imgs[1])
            need(all(p -> sort(p) == collect(1:m), imgs), "pi1_perm", "an image is not a permutation")
            invs = [invperm(p) for p in imgs]
            for r in P.rels
                cur = collect(1:m)
                for g in r
                    h = g > 0 ? imgs[g] : invs[-g]
                    cur = h[cur]                      # read left to right: the point goes through each letter in turn
                end
                need(cur == collect(1:m), "pi1_perm", "component $(c[:index]): a relator is not sent to the identity")
            end
            need(any(p -> p != collect(1:m), imgs), "pi1_perm", "every image is the identity")
            push!(outcomes, :nontrivial)
        elseif kind == "none"
            push!(outcomes, :unknown)
        else
            need(false, "pi1_kind", "unknown kind $kind")
        end
    end
    out = all(==(:trivial), outcomes) ? :trivial : any(==(:nontrivial), outcomes) ? :nontrivial : :unknown
    need(String(cert[:outcome]) == String(out), "pi1_outcome", "stored $(cert[:outcome]), verified $out")
    need(bytes2hex(sha256(join(hashes, "\n"))) == String(cert[:moves_sha256]), "pi1_moves", "overall move hash")
    return out
end

# ---- one space -----------------------------------------------------------------------------------------------------------------

"""
    check_space(stem; facets, certificate, records, mode, trials) -> Dict

Every check for one space: the reduction certificate, then each record found in `records` (homology over Z, Q, F_p; ring records
over Z and Q; the π_1 certificate of the homotopy record). Each check is "pass", "not_applicable" or "fail: <reason>"; a failure
stops the checks that depend on it.
"""
function check_space(stem::AbstractString; facets::AbstractString, certificate::AbstractString, records::AbstractString,
                     mode::Symbol = :auto, trials::Int = 4)
    out = Dict{String,Any}("stem" => stem, "checker" => VERSION_STRING, "checks" => Dict{String,Any}())
    ch = out["checks"]
    function attempt(name, f)
        try
            r = f(); ch[name] = r === nothing ? "pass" : r; return true
        catch e
            e isa CheckFailure || rethrow()
            ch[name] = "fail: $(e.check): $(e.msg)"; return false
        end
    end
    bytes = read(facets); fsha = bytes2hex(sha256(bytes))
    out["facets_sha256"] = fsha
    F = Ref{Any}(nothing); R = Ref{Any}(nothing); cx = Ref{Any}(nothing)
    attempt("facets", () -> (F[] = parse_facets(bytes); nothing)) || return finish(out)
    cbytes = read(certificate)
    out["certificate_sha256"] = bytes2hex(sha256(cbytes))          # of the bytes: SHA.jl on a long String is very slow
    ctext = String(cbytes)
    attempt("certificate_format", () -> (R[] = read_reduction(ctext); need(R[].facets_sha256 == fsha, "certificate_binding",
            "the certificate is for facets $(R[].facets_sha256)"); need(R[].stem == stem, "certificate_binding", "stem $(R[].stem)"); nothing)) ||
        return finish(out)
    ok = attempt("reduction", () -> (cx[] = check_reduction(R[], F[]; mode, trials);
                                     out["mode"] = String(cx[].mode); out["trials"] = cx[].trials; nothing))
    if ok
        hom = integral_homology(R[], cx[].src, cx[].tgt)
        out["homology"] = [Dict("degree" => k - 1, "free_rank" => h[1], "torsion" => string.(h[2])) for (k, h) in enumerate(hom)]
        out["cells"] = R[].cells; out["hcells"] = R[].hcells
        for (ring, file) in (("Z", "$stem.homology.Z.json"), ("Q", "$stem.homology.Q.json"), ("F2", "$stem.homology.F2.json"),
                             ("F3", "$stem.homology.F3.json"), ("F5", "$stem.homology.F5.json"), ("F7", "$stem.homology.F7.json"),
                             ("F11", "$stem.homology.F11.json"))
            path = joinpath(records, file)
            isfile(path) || (ch["homology_$ring"] = "not_applicable"; continue)
            attempt("homology_$ring", () -> begin
                rec = readjson(path)
                need(String(rec[:complex][:facets_sha256]) == fsha, "record_binding", "$file is for other facets")
                for e in rec[:homology]
                    k = Int(e[:degree])
                    if ring == "Z"
                        tors = [parse(BigInt, String(x)) for x in e[:torsion]]
                        need(group_key(Int(e[:rank]), tors) == group_key(hom[k + 1]...), "homology_$ring",
                             "H_$k: the record has rank $(e[:rank]) torsion $(String.(e[:torsion])), the reduction $(hom[k + 1])")
                    elseif ring == "Q"
                        need(Int(e[:rank]) == hom[k + 1][1], "homology_$ring", "H_$k(Q): $(e[:rank]) against $(hom[k + 1][1])")
                    else
                        p = parse(Int, ring[2:end])
                        b = fp_betti(R[], cx[].src, cx[].tgt, p)[k + 1]
                        need(Int(e[:rank]) == b, "homology_$ring", "H_$k(F_$p): $(e[:rank]) against $b")
                    end
                end
                need(length(rec[:homology]) == length(hom), "homology_$ring", "the record has $(length(rec[:homology])) degrees")
                nothing
            end)
        end
        for (ring, T) in (("Z", BigInt), ("Q", Rational{BigInt}))
            path = joinpath(records, "$stem.$ring.json")
            (isfile(path) && haskey(readjson(path), :cohomology)) || (ch["ring_$ring"] = "not_applicable"; continue)
            attempt("ring_$ring", () -> begin
                rec = readjson(path)
                need(String(rec[:complex][:facets_sha256]) == fsha, "record_binding", "$stem.$ring.json is for other facets")
                r = check_ring(rec, R[], cx[], T)
                "pass ($(r.constants) structure constants$(r.complete ? ", $(r.omitted_zero) omitted products checked to be 0" : ""))"
            end)
        end
    end
    path = joinpath(records, "$stem.homotopy.json")
    if isfile(path)
        attempt("pi1", () -> begin
            rec = readjson(path)
            haskey(rec, :pi1) && haskey(rec[:pi1], :certificate) || return "not_applicable"
            cert = rec[:pi1][:certificate]
            need(String(cert[:facets_sha256]) == fsha, "record_binding", "the π_1 certificate is for other facets")
            o = check_pi1(F[], cert)
            "pass ($o)"
        end)
    else
        ch["pi1"] = "not_applicable"
    end
    return finish(out)
end
finish(out) = (out["verdict"] = any(v -> v isa AbstractString && startswith(v, "fail"), values(out["checks"])) ? "fail" : "pass"; out)

end # module
