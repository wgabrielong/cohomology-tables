# SPDX-License-Identifier: GPL-3.0-or-later
#
# The homotopy records (schema cohomology-tables/homotopy-record/1): routes, carry-overs, checks and
# the record itself. Needs JSON3 and SHA only, so the exporter (homotopy/ environment, with
# Teocalli loaded) and the release test (FpKernel's environment, no Teocalli) share it.
#
# Rule: every recorded group comes from a Teocalli.jl computation, on the entry itself (`computed`)
# or carried over from another record or from a model by a cited theorem (`known_by_theorem`). Toda's
# tables, Kenzo's golden files and theorem formulas are checks only. Two kinds of theorem statement
# carry no data and are recorded as such: vanishing (`vanishing_by_theorem`: aspherical or
# contractible) and `not_finitely_generated`.

module HomotopyRecords

using JSON3, SHA

const SCHEMA = "cohomology-tables/homotopy-record/1"
const DEGREES = 2:16                      # degrees every record covers
const BUDGET = (seconds = 1800.0, gib = 12, rss_cap_gib = 18.0)

# ---- groups --------------------------------------------------------------------------------------------------------------------

"A finitely generated abelian group Z^r ⊕ Z/m_1 ⊕ … with m_1 ≤ m_2 ≤ … (each m_i > 1); torsion is kept as a sorted multiset of cyclic orders."
struct Group
    free_rank::Int
    torsion::Vector{Int}
    Group(r::Integer, t::AbstractVector{<:Integer} = Int[]) = new(Int(r), sort!(Int[x for x in t if x != 1]))
end
Base.:(==)(a::Group, b::Group) = a.free_rank == b.free_rank && a.torsion == b.torsion
Base.hash(g::Group, h::UInt) = hash((g.free_rank, g.torsion), h)
const ZERO = Group(0)
Base.:+(a::Group, b::Group) = Group(a.free_rank + b.free_rank, vcat(a.torsion, b.torsion))
"`g` taken `n` times."
rep(g::Group, n::Integer) = Group(g.free_rank * n, repeat(g.torsion, n))
group_dict(g::Group) = Dict{String,Any}("free_rank" => g.free_rank, "torsion" => g.torsion)
group_of(d) = Group(Int(d["free_rank"]), Int[Int(x) for x in d["torsion"]])
function group_string(g::Group)
    parts = String[]
    g.free_rank == 1 && push!(parts, "Z")
    g.free_rank > 1 && push!(parts, "Z^$(g.free_rank)")
    i = 1
    while i <= length(g.torsion)
        j = i
        while j < length(g.torsion) && g.torsion[j + 1] == g.torsion[i]; j += 1; end
        push!(parts, j > i ? "(Z/$(g.torsion[i]))^$(j - i + 1)" : "Z/$(g.torsion[i])")
        i = j + 1
    end
    isempty(parts) ? "0" : join(parts, " + ")
end

# Smith-normal invariants are not needed: Group compares cyclic decompositions with prime-power splitting
# done by `primary`, so Z/6 == Z/2 + Z/3 (Teocalli and the theorem table may write either form).
function primary(g::Group)
    t = Int[]
    for m in g.torsion
        n = m; p = 2
        while n > 1
            if n % p == 0
                q = 1
                while n % p == 0; n ÷= p; q *= p; end
                push!(t, q)
            end
            p += 1
        end
    end
    Group(g.free_rank, t)
end
iso(a::Group, b::Group) = primary(a) == primary(b)

# ---- the catalogue, read from records/ -------------------------------------------------------------------------------------

"""
    Entry

One catalogue entry, read from its integral homology record (or, for the six heavy entries, from a Steenrod stub). `homology[d]` is H_d.
"""
struct Entry
    stem::String
    space::String
    type::Union{Nothing,String}
    heavy::Bool
    dimension::Int
    euler::Int
    homology::Dict{Int,Group}
    complex::Any            # the homology record's `complex` block (nothing for a heavy entry)
    source::Any
    provenance::Any
end

H(e::Entry, d::Integer) = get(e.homology, Int(d), ZERO)
"Reduced homology H̃_d."
Hred(e::Entry, d::Integer) = d == 0 ? Group(H(e, 0).free_rank - 1, H(e, 0).torsion) : H(e, d)

function load_entries(repo::AbstractString)
    recs = joinpath(repo, "records")
    E = Dict{String,Entry}()
    for f in readdir(recs)
        endswith(f, ".homology.Z.json") || continue
        stem = f[1:end - length(".homology.Z.json")]
        d = JSON3.read(read(joinpath(recs, f), String), Dict{String,Any})
        h = Dict{Int,Group}(Int(x["degree"]) => Group(Int(x["rank"]), parse.(Int, x["torsion"])) for x in d["homology"])
        E[stem] = Entry(stem, d["space"], d["topological_type"], false, Int(d["complex"]["dimension"]), Int(d["euler_characteristic"]), h,
                        d["complex"], d["source"], d["provenance"])
    end
    for f in readdir(recs)                       # heavy entries: a Steenrod stub and no homology record
        endswith(f, ".F2.steenrod.json") || continue
        stem = f[1:end - length(".F2.steenrod.json")]
        haskey(E, stem) && continue
        d = JSON3.read(read(joinpath(recs, f), String), Dict{String,Any})
        E[stem] = Entry(stem, d["space"], nothing, true, -1, 0, Dict{Int,Group}(), nothing, nothing, nothing)
    end
    return E
end

by_space(E) = Dict(e.space => e for e in values(E))

# ---- the π_1 gate, as embedded in a record ---------------------------------------------------------------------------------

"""
    GateView

What the routes need from a gate certificate (Teocalli `teocalli-pi1/2`): the outcome, and per component the vertex count, the outcome and the size
of the simplified presentation (generators, relators, total length).
"""
struct GateView
    outcome::String
    components::Vector{NamedTuple{(:index, :outcome, :vertices, :gens, :relators, :length),Tuple{Int,String,Int,Int,Int,Int}}}
end
gate_view(cert) = GateView(String(cert["outcome"]),
    [(index = Int(c["index"]), outcome = String(c["outcome"]), vertices = Int(c["vertices"]), gens = Int(c["simplified"]["gens"]),
      relators = Int(c["simplified"]["relators"]), length = Int(c["simplified"]["length"])) for c in cert["components"]])
"SHA-256 of a certificate in the canonical JSON form used throughout (keys sorted, no whitespace)."
certificate_sha256(cert) = bytes2hex(sha256(canonical_json(cert)))

canonical_json(x) = sprint(io -> canonical_json(io, x))
function canonical_json(io::IO, x)
    if x isa AbstractDict
        print(io, '{')
        for (i, k) in enumerate(sort!(collect(String.(string.(keys(x))))))
            i > 1 && print(io, ',')
            JSON3.write(io, k); print(io, ':')
            canonical_json(io, x[haskey(x, k) ? k : Symbol(k)])
        end
        print(io, '}')
    elseif x isa AbstractVector
        print(io, '[')
        for (i, v) in enumerate(x); i > 1 && print(io, ','); canonical_json(io, v); end
        print(io, ']')
    else
        JSON3.write(io, x)
    end
end

# ---- routes ---------------------------------------------------------------------------------------------------------------------

const HATCHER_COVER = "A covering map induces isomorphisms on π_n for n ≥ 2 (Hatcher, Algebraic Topology, 2002, Prop. 4.1)."
const SCOTT = "Scott, The geometries of 3-manifolds, Bull. London Math. Soc. 15 (1983) 401–487"

"""
    Carry

A carry-over: for degree `k` in `degrees`, π_k of the entry is the direct sum of π_{k + shift} of the named sources (catalogue spaces by name,
or `"model"`). `theorem` and `citation` say why.
"""
struct Carry
    sources::Vector{String}
    degrees::UnitRange{Int}
    shift::Int
    theorem::String
    citation::String
end

"""
    Route

`kind` is `:computed` (Teocalli on the entry), `:carry` (every degree carried over), `:model` (carried over from a Teocalli run on a model of the
universal cover), `:vanishing` (per component), `:nfg` (not finitely generated), `:not_computed` or `:heavy`. `name` is the label in the records and
in MANIFEST.tsv. `carry` is the carry-over (for `:computed`, the one that applies past the entry's own reach, or nothing). `label` holds the
expected H_1 (and H_2) that the topological type implies, checked against the homology record (point 5).
"""
Base.@kwdef struct Route
    kind::Symbol
    name::String
    theorem::String = ""
    citation::String = ""
    carry::Union{Nothing,Carry} = nothing
    reason::String = ""
    model::Any = nothing
    label::Vector{Tuple{Int,Group,String}} = Tuple{Int,Group,String}[]
end

# Carry-overs on computed entries, past their own reach (they are checks where the entry's own value exists).
const DUAN_LIANG = "Duan and Liang, Circle bundles over 4-manifolds, Arch. Math. 85 (2005) 278–282, doi:10.1007/s00013-005-1214-4, arXiv:math/0502469"
const COMPUTED_CARRY = Dict(
    "CP^2" => Carry(["S^5"], 3:last(DEGREES), 0, "S^1 → S^5 → CP^2 gives π_k(CP^2) ≅ π_k(S^5) for k ≥ 3 (long exact sequence of the Hopf fibration).",
                    "Hatcher, Algebraic Topology, 2002, Thm. 4.41 and Example 4.45"),
    "S^2xS^2" => Carry(["S^2", "S^3"], 3:last(DEGREES), 0, "For a simply connected closed 4-manifold M with b_2 = 2, π_k(M) ≅ π_k(S^2 × S^3) = π_k(S^2) ⊕ π_k(S^3) for k ≥ 3.", DUAN_LIANG),
    "CP^2#CP^2" => Carry(["S^2", "S^3"], 3:last(DEGREES), 0, "For a simply connected closed 4-manifold M with b_2 = 2, π_k(M) ≅ π_k(S^2 × S^3) = π_k(S^2) ⊕ π_k(S^3) for k ≥ 3.", DUAN_LIANG),
    "CP^2#-CP^2" => Carry(["S^2", "S^3"], 3:last(DEGREES), 0, "For a simply connected closed 4-manifold M with b_2 = 2, π_k(M) ≅ π_k(S^2 × S^3) = π_k(S^2) ⊕ π_k(S^3) for k ≥ 3.", DUAN_LIANG),
    "S^3xS^2" => Carry(["S^3", "S^2"], first(DEGREES):last(DEGREES), 0, "π_k(X × Y) ≅ π_k(X) ⊕ π_k(Y).", "Hatcher, Algebraic Topology, 2002, Prop. 4.2"),
    "HP^2" => Carry(["S^3"], 3:10, -1, "S^3 → S^11 → HP^2 gives π_k(HP^2) ≅ π_{k−1}(S^3) for k ≤ 10, since π_k(S^11) = 0 for k ≤ 10.",
                    "Hatcher, Algebraic Topology, 2002, Thm. 4.41 and Example 4.47"),
)

lens_pq(space) = (m = match(r"^L\((\d+),(\d+)\)$", space); m === nothing ? nothing : (parse(Int, m[1]), parse(Int, m[2])))
genus(type, kind) = (m = match(Regex("^$(kind) surface of genus (\\d+)\$"), type); m === nothing ? nothing : parse(Int, m[1]))
function brieskorn(space)
    m = match(r"^Sigma\((\d+),(\d+),(\d+)\)$", space)
    m === nothing ? nothing : (parse(Int, m[1]), parse(Int, m[2]), parse(Int, m[3]))
end

const SUMMAND_PI1 = Dict("S^2xS^1" => Group(1), "S^2twistS^1" => Group(1), "RP^3" => Group(0, [2]), "L_3_1" => Group(0, [3]), "-L_3_1" => Group(0, [3]))

"The prime summands of a connected sum named like `(S^2xS^1)#3#RP^3` or `L_3_1#-L_3_1`."
function summands(space::AbstractString)
    m = match(r"^\(([^)]*)\)(.*)$", space)
    if m === nothing
        return String.(split(space, '#'))
    end
    toks = String.(split(m[2], '#'; keepempty = false))
    count = !isempty(toks) && all(isdigit, toks[1]) ? parse(Int, popfirst!(toks)) : 1
    return vcat(fill(String(m[1]), count), toks)
end

const ASPHERICAL_3 = Dict("flat 3-manifold" => "E^3", "Nil 3-manifold" => "Nil", "H^2 x R 3-manifold" => "H^2 × R",
                          "hyperbolic 3-manifold" => "H^3", "hyperbolic dodecahedral space" => "H^3")

"""
    route(e, gate, S) -> Route

The route of entry `e` with gate view `gate`; `S` maps space names to entries (the sources). Throws on an entry no rule covers, or when the
gate's outcome contradicts the route the type implies.
"""
function route(e::Entry, gate::Union{Nothing,GateView}, S)
    e.heavy && return Route(kind = :heavy, name = "not computed (heavy)",
        reason = "heavy entry: the catalogue builds it from an upstream file too large for this release, so there is no facet cache, no π_1 gate and no computation")
    gate === nothing && error("$(e.space): no gate certificate")
    sp, ty = e.space, something(e.type, "")
    ncomp = length(gate.components)
    want(outcome) = gate.outcome == outcome || error("$(sp): the route for type '$(ty)' needs a $(outcome) π_1 gate, the gate says $(gate.outcome)")
    # simply connected, or every component a point
    if gate.outcome == "trivial"
        if ncomp > 1 || e.dimension == 0
            all(c -> c.vertices == 1, gate.components) ||
                error("$(sp): a disconnected or 0-dimensional entry whose components are not all single vertices; no rule covers it")
            return Route(kind = :vanishing, name = "contractible",
                theorem = "Each component is a single vertex, a point: π_1 = 1 (the gate) and acyclic, hence contractible; π_n = 0 for all n.",
                citation = "Whitehead's theorem with the Hurewicz theorem (Hatcher, Algebraic Topology, 2002, Thm. 4.5 and Cor. 4.33)")
        end
        return Route(kind = :computed, name = "Whitehead tower (Teocalli.jl)", carry = get(COMPUTED_CARRY, sp, nothing))
    end
    want("nontrivial")
    ncomp == 1 || error("$(sp): disconnected with a nontrivial π_1; no rule covers it")
    c = only(gate.components)
    # the universal cover is S^3
    if ty == "spherical 3-manifold" || sp == "RP^3" || sp == "Poincare sphere"
        label = Tuple{Int,Group,String}[(2, ZERO, "spherical 3-manifold: H_2 = 0")]
        pq = lens_pq(sp)
        pq === nothing || push!(label, (1, Group(0, [pq[1]]), "L($(pq[1]),$(pq[2])): H_1 = Z/$(pq[1])"))
        sp == "RP^3" && push!(label, (1, Group(0, [2]), "RP^3: H_1 = Z/2"))
        sp == "Poincare sphere" && push!(label, (1, ZERO, "homology sphere: H_1 = 0"))
        return Route(kind = :carry, name = "universal cover S^3",
            carry = Carry(["S^3"], DEGREES, 0, "The universal cover is S^3 (a spherical 3-manifold is S^3/G with G finite acting freely). " * HATCHER_COVER,
                          "Scott 1983, §4; Hatcher, Algebraic Topology, 2002, Prop. 4.1"), label = label)
    end
    if sp in ("S^3xS^1", "S^3twistS^1")
        return Route(kind = :carry, name = "universal cover S^3 × R",
            carry = Carry(["S^3"], DEGREES, 0, "The universal cover is S^3 × R ≃ S^3 (the mapping torus of a self-map of S^3). " * HATCHER_COVER,
                          "Hatcher, Algebraic Topology, 2002, Prop. 4.1"), label = [(1, Group(1), "$(sp): H_1 = Z")])
    end
    if ty == "real projective plane" || ty == "S^2 x R 3-manifold"
        lab = ty == "real projective plane" ? [(1, Group(0, [2]), "RP^2: H_1 = Z/2")] : Tuple{Int,Group,String}[]
        return Route(kind = :carry, name = ty == "real projective plane" ? "universal cover S^2" : "universal cover S^2 × R",
            carry = Carry(["S^2"], DEGREES, 0, (ty == "real projective plane" ? "The universal cover is S^2. " :
                          "The universal cover of a closed S^2 × R 3-manifold is S^2 × R ≃ S^2. ") * HATCHER_COVER,
                          ty == "real projective plane" ? "Hatcher, Algebraic Topology, 2002, Prop. 4.1" : "$(SCOTT), §4; Hatcher, Prop. 4.1"), label = lab)
    end
    for (n, t) in ((4, "real projective 4-space"), (5, "real projective 5-space"))
        ty == t && return Route(kind = :carry, name = "universal cover S^$n",
            carry = Carry(["S^$n"], DEGREES, 0, "The universal cover of RP^$n is S^$n. " * HATCHER_COVER, "Hatcher, Algebraic Topology, 2002, Prop. 4.1"),
            label = [(1, Group(0, [2]), "RP^$n: H_1 = Z/2")])
    end
    if sp == "S^2 x Poincare sphere"
        return Route(kind = :carry, name = "universal cover S^2 × S^3",
            carry = Carry(["S^3xS^2"], DEGREES, 0, "The universal cover is S^2 × S^3 (the Poincaré sphere's is S^3), so π_k ≅ π_k(S^3 × S^2). " * HATCHER_COVER,
                          "Hatcher, Algebraic Topology, 2002, Prop. 4.1"), label = [(1, ZERO, "S^2 × homology sphere: H_1 = 0")])
    end
    # aspherical
    asph(name, why, cite; label = Tuple{Int,Group,String}[]) = Route(kind = :vanishing, name = "aspherical ($name)", theorem = why, citation = cite, label = label)
    sp == "S^1" && return asph("S^1", "The universal cover of S^1 is R, contractible: π_n = 0 for n ≥ 2.", "Hatcher, Algebraic Topology, 2002, Prop. 4.1";
                               label = [(1, Group(1), "S^1: H_1 = Z")])
    if e.dimension == 1
        return asph("graph", "A connected graph has a tree as universal cover, contractible: π_n = 0 for n ≥ 2.", "Hatcher, Algebraic Topology, 2002, Prop. 1A.2 and 4.1")
    end
    ty == "2-torus" && return asph("surface", "The universal cover of T^2 is R^2.", "Hatcher, Algebraic Topology, 2002, Prop. 4.1"; label = [(1, Group(2), "T^2: H_1 = Z^2")])
    ty == "Klein bottle" && return asph("surface", "The universal cover of the Klein bottle is R^2.", "Hatcher, Algebraic Topology, 2002, Prop. 4.1";
                                        label = [(1, Group(1, [2]), "Klein bottle: H_1 = Z + Z/2")])
    g = genus(ty, "orientable")
    if g !== nothing && g >= 1
        return asph("surface", "A closed orientable surface of genus g ≥ 1 has universal cover R^2.", "Hatcher, Algebraic Topology, 2002, Prop. 4.1";
                    label = [(1, Group(2g), "Σ_$g: H_1 = Z^$(2g)")])
    end
    g = genus(ty, "non-orientable")
    if g !== nothing && g >= 2
        return asph("surface", "A closed non-orientable surface of genus g ≥ 2 has universal cover R^2.", "Hatcher, Algebraic Topology, 2002, Prop. 4.1";
                    label = [(1, Group(g - 1, [2]), "N_$g: H_1 = Z^$(g - 1) + Z/2")])
    end
    if haskey(ASPHERICAL_3, ty)
        geo = ASPHERICAL_3[ty]
        return asph("$geo geometry", "A closed 3-manifold with $geo geometry has universal cover R^3.", SCOTT)
    end
    if ty == "Brieskorn homology 3-sphere"
        pqr = brieskorn(sp)
        pqr === nothing && error("$(sp): a Brieskorn sphere whose name is not Sigma(p,q,r)")
        (p, q, r) = pqr
        q * r + p * r + p * q < p * q * r || error("$(sp): 1/p + 1/q + 1/r ≥ 1, not aspherical; no rule covers it")
        return asph("SL_2 geometry", "Σ($p,$q,$r) with 1/$p + 1/$q + 1/$r < 1 has the geometry of the universal cover of SL(2,R), which is R^3.",
                    "Milnor, On the 3-dimensional Brieskorn manifolds M(p,q,r), Ann. of Math. Studies 84 (1975) 175–225; $(SCOTT)";
                    label = [(1, ZERO, "homology sphere: H_1 = 0"), (2, ZERO, "homology sphere: H_2 = 0")])
    end
    # connected sums of 3-manifolds (point 3)
    if ty == "connected sum of 3-manifolds"
        ss = summands(sp)
        length(ss) >= 2 || error("$(sp): a connected sum with fewer than two summands")
        any(==("S^3"), ss) && error("$(sp): a summand is S^3")
        all(s -> haskey(SUMMAND_PI1, s), ss) || error("$(sp): a summand outside $(sort(collect(keys(SUMMAND_PI1))))")
        sort(ss) == ["RP^3", "RP^3"] && error("$(sp): RP^3 # RP^3 has π_1 = Z/2 * Z/2; it is an S^2 × R manifold, not this route")
        h1 = reduce(+, (SUMMAND_PI1[s] for s in ss))
        return Route(kind = :nfg, name = "not finitely generated",
            reason = "π_1 = G_1 * G_2 with both factors nontrivial and not Z/2 * Z/2 (summands $(join(ss, ", ")), none S^3), so the universal cover is ≃ ∨_∞ S^2; " *
                     "by Hilton–Milnor it has infinitely many basic products of weight n − 1, each contributing π_n(S^n) = Z, so π_n is not finitely generated for every n ≥ 2.",
            theorem = "The universal cover of a closed reducible 3-manifold with π_1 = G_1 * G_2 (G_i ≠ 1, not Z/2 * Z/2) is homotopy equivalent to a countably infinite wedge of 2-spheres.",
            citation = "Hilton, On the homotopy groups of the union of spheres, J. London Math. Soc. 30 (1955) 154–172; Milnor, A unique decomposition theorem for 3-manifolds, Amer. J. Math. 84 (1962) 1–7",
            label = [(1, h1, "H_1 = ⊕ H_1 of the summands $(join(ss, ", "))")])
    end
    if sp in ("RP^4#K3", "RP^4#11(S^2xS^2)")
        return Route(kind = :not_computed, name = "not computed",
            reason = "π_1 = Z/2; the universal cover is a simply connected 4-manifold with b_2 = 44 (two copies of the summand), which this release does not compute",
            label = [(1, Group(0, [2]), "$(sp): H_1 = Z/2")])
    end
    # two-complexes
    if e.dimension == 2
        # free π_1 (the gate's presentation has no relators) and H_2 = 0: aspherical, by rule rather than by name
        if c.relators == 0 && H(e, 2) == ZERO
            b = c.gens
            H(e, 1) == Group(b) || error("$(sp): the gate's π_1 is free of rank $b, but H_1 = $(group_string(H(e, 1)))")
            e.euler == 1 - b || error("$(sp): free π_1 of rank $b and H_2 = 0 need χ = 1 − $b = $(1 - b), the homology record says χ = $(e.euler)")
            return asph("2-complex, free π_1",
                "π_1 is free of rank $b (the gate's presentation has no relators) and H_2 = 0. π_2 = H_2 of the universal cover is a finitely generated " *
                "projective Z[F]-module, since the cellular chain complex of the cover splits (Z has projective dimension 1 over Z[F]); by Bass it is free, " *
                "of rank rank H_2(X) = 0 (χ = 1 − $b). So the universal cover is a contractible 2-complex: π_n = 0 for n ≥ 2, and X ≃ ∨_$b S^1.",
                "Bass, Projective modules over free groups are free, J. Algebra 1 (1964) 367–373; Whitehead's theorem with the Hurewicz theorem " *
                "(Hatcher, Algebraic Topology, 2002, Thm. 4.5 and Cor. 4.33)";
                label = [(1, Group(b), "free π_1 of rank $b: H_1 = Z^$b"), (2, ZERO, "aspherical 2-complex with free π_1: H_2 = 0")])
        end
        if c.gens == 1 && c.relators == 1 && c.length >= 2
            q = c.length                              # one generator, one cyclically reduced relator of length q: ⟨a | a^q⟩, π_1 = Z/q
            r = q * e.euler - 1
            return Route(kind = :model, name = "universal cover ∨_$r S^2",
                theorem = "π_1 = Z/$q (the gate's presentation simplifies to ⟨a | a^$q⟩). The universal cover of a finite 2-complex X with finite π_1 = G is a simply " *
                          "connected 2-complex with χ = |G|χ(X) = $q·$(e.euler), so H_2 = Z^$r and it is ≃ ∨_$r S^2. " * HATCHER_COVER,
                citation = "Whitehead's theorem with the Hurewicz theorem (Hatcher, Algebraic Topology, 2002, Thm. 4.5, Cor. 4.33, Prop. 4.1)",
                carry = Carry(["model"], DEGREES, 0, "", ""), model = (r = r, q = q),
                label = [(1, Group(0, [q]), "π_1 = Z/$q: H_1 = Z/$q")])
        end
        return Route(kind = :not_computed, name = "not computed",
            reason = "two-complex whose π_1 the gate reduces neither to ⟨a | a^q⟩ nor to a free group with H_2 = 0 (simplified presentation $(c.gens) generators, $(c.relators) relators); " *
                     "π_2 is a module over Z[π_1] that this release does not compute")
    end
    error("$(sp) (type '$(ty)'): no route")
end

# ---- models (point 4) ----------------------------------------------------------------------------------------------------------

"The facets of r copies of the boundary of the 3-simplex glued at vertex 0, in the canonical text form (sorted, comma-separated, no final newline)."
function wedge_s2_facets(r::Integer)
    F = Vector{Int}[]
    for i in 1:r
        v = [0, 3i - 2, 3i - 1, 3i]
        for drop in 4:-1:1
            push!(F, v[setdiff(1:4, drop)])
        end
    end
    sort!(F)
end
facets_text(F) = join((join(f, ",") for f in F), "\n")
model_stem(r) = "model_wedge_$(r)_S2"

# ---- the batch -------------------------------------------------------------------------------------------------------------------

"""
    jobs(repo, pi1dir) -> Vector{(stem, facets_path, space)}

The Teocalli runs the records need: every entry on the computed route, and one wedge model per r that the model route needs (facets written to
cache/homotopy/models/). Smallest facet files first.
"""
function jobs(repo::AbstractString, pi1dir::AbstractString)
    E = load_entries(repo); S = by_space(E)
    J = Tuple{String,String,String}[]
    rs = Set{Int}()
    for e in values(E)
        e.heavy && continue
        gv = gate_view(JSON3.read(read(joinpath(pi1dir, e.stem * ".json"), String), Dict{String,Any}))
        rt = route(e, gv, S)
        rt.kind === :computed && push!(J, (e.stem, joinpath(repo, "cache", "canonical", e.stem * ".txt"), e.space))
        rt.kind === :model && push!(rs, rt.model.r)
    end
    mkpath(joinpath(repo, "cache", "homotopy", "models"))
    for r in sort!(collect(rs))
        p = joinpath(repo, "cache", "homotopy", "models", model_stem(r) * ".txt")
        write(p, facets_text(wedge_s2_facets(r)))
        push!(J, (model_stem(r), p, "∨_$r S^2 (model)"))
    end
    sort!(J; by = j -> filesize(j[2]))
end

# ---- degrees ---------------------------------------------------------------------------------------------------------------------

const D = Dict{String,Any}
const STATUSES = ("computed", "known_by_theorem", "vanishing_by_theorem", "not_finitely_generated", "over_budget", "not_computed")
const METHOD = "Whitehead tower, Teocalli.jl homotopy_groups (product route: one stage per degree), contractible model"
has_group(d) = d["status"] in ("computed", "known_by_theorem", "vanishing_by_theorem")

"""
    own_from_stream(lines) -> Dict{Int,D}

The degrees 2..16 of one Teocalli run, from its stream (scripts/homotopy_run.jl, scripts/homotopy_batch.jl). A run killed or ended from outside
gets `over_budget` at the degree in progress and `not_computed` above it. Teocalli's `limitation` is recorded as `not_computed`, as its own
`homotopy_dict` does.
"""
function own_from_stream(lines)
    out = Dict{Int,D}()
    for l in lines
        l["type"] == "degree" || continue
        k = Int(l["k"])
        k in DEGREES || continue
        st = String(l["status"])
        cost = D("seconds" => round(Float64(l["seconds"]); digits = 2), "cumulative_seconds" => round(Float64(l["cumulative_seconds"]); digits = 2),
                 "peak_rss_bytes" => Int(l["peak_rss_bytes"]))
        if st == "computed"
            d = D("status" => "computed", "group" => group_dict(group_of(l["group"])), "method" => METHOD, "stage" => Int(l["stage"]),
                  "stage_homology" => [group_dict(group_of(g)) for g in l["stage_homology"]], "cost" => cost)
            d["cost"]["peak_heap_bytes"] = Int(l["peak_heap_bytes"])
        else
            d = D("status" => st == "limitation" ? "not_computed" : st, "reason" => (st == "limitation" ? "Teocalli limitation: " : "") * String(get(l, "reason", "")),
                  "cost" => cost)
            haskey(l, "limit") && (d["limit"] = String(l["limit"]))
        end
        out[k] = d
    end
    fins = [l for l in lines if l["type"] in ("done", "killed", "ended")]
    isempty(fins) && error("the run stream has no done, killed or ended line: the run did not finish")
    fin = last(fins)
    if fin["type"] != "done"
        k0 = maximum(keys(out); init = 1) + 1
        if k0 <= last(DEGREES)
            out[k0] = D("status" => "over_budget", "reason" => String(fin["reason"]))
            fin["type"] == "killed" && (out[k0]["limit"] = String(fin["limit"]))
            for k in k0 + 1:last(DEGREES)
                out[k] = D("status" => "not_computed", "reason" => "not reached: degree $k0 is over budget")
            end
        end
    end
    all(k -> haskey(out, k), DEGREES) || error("the run stream lacks some of the degrees $(DEGREES)")
    return out
end

# ---- the sphere table (checks only) ----------------------------------------------------------------------------------------------

function load_sphere_table(path)
    t = JSON3.read(read(path, String), Dict{String,Any})
    groups = Dict{Tuple{Int,Int},Group}((parse(Int, n), parse(Int, d)) => group_of(g) for (n, row) in t["groups"] for (d, g) in row)
    stable = Dict{Int,Group}(parse(Int, k) => group_of(g) for (k, g) in t["stable_stems"])
    return (groups = groups, stable = stable)
end
"π_d(S^n) from the table: 0 below n, Z at n, the table above n; `nothing` where the table has no cell."
sphere(T, n::Integer, d::Integer) = d < n ? ZERO : d == n ? Group(1) : get(T.groups, (Int(n), Int(d)), nothing)

"""
    sphere_table_selfcheck(T) -> Vector{String}

The table's own consistency (point 2): π_d(S^2) = π_d(S^3) for d ≥ 3; π_d(S^4) ≅ π_{d−1}(S^3) ⊕ π_d(S^7); π_d(S^n) = π^s_{d−n} when 2n ≥ d + 2.
Returns the failures (empty if none).
"""
function sphere_table_selfcheck(T)
    bad = String[]
    for ((n, d), g) in T.groups
        if n == 2 && d >= 3
            h = sphere(T, 3, d); h === nothing || iso(g, h) || push!(bad, "π_$d(S^2) = $(group_string(g)) but π_$d(S^3) = $(group_string(h))")
        end
        if n == 4
            a = sphere(T, 3, d - 1); b = sphere(T, 7, d)
            (a === nothing || b === nothing) && push!(bad, "π_$d(S^4): the table lacks π_$(d - 1)(S^3) or π_$d(S^7)")
            (a === nothing || b === nothing) || iso(g, a + b) || push!(bad, "π_$d(S^4) = $(group_string(g)) but π_$(d - 1)(S^3) ⊕ π_$d(S^7) = $(group_string(a + b))")
        end
        if 2n >= d + 2
            s = get(T.stable, d - n, nothing)
            s === nothing ? push!(bad, "no stable stem $(d - n)") : (iso(g, s) || push!(bad, "π_$d(S^$n) = $(group_string(g)) in the stable range but π^s_$(d - n) = $(group_string(s))"))
        end
    end
    sort!(bad)
end

# ---- Hilton–Milnor ---------------------------------------------------------------------------------------------------------------

mobius(n) = (n == 1 ? 1 : (f = Int[]; m = n; p = 2; while m > 1; if m % p == 0; push!(f, p); m ÷= p; m % p == 0 && return 0; end; p += 1; end; isodd(length(f)) ? -1 : 1))
"The number of basic products of weight w in r letters (Witt's formula)."
witt(r, w) = sum(mobius(e) * big(r)^(w ÷ e) for e in 1:w if w % e == 0) ÷ w

"""
    wedge_expected(T, r, m, d) -> Union{Nothing,Group}

π_d(∨_r S^m) for m ≥ 2 by the Hilton–Milnor theorem: ⊕_{w ≥ 1} π_d(S^{w(m−1)+1})^{W(r,w)}. `nothing` where the table lacks a cell or a count is
too large to expand.
"""
function wedge_expected(T, r::Integer, m::Integer, d::Integer)
    total = ZERO
    w = 1
    while (n = w * (m - 1) + 1) <= d
        s = sphere(T, n, d)
        s === nothing && return nothing
        W = witt(r, w)
        if s != ZERO
            W > 10^6 && return nothing
            total += rep(s, Int(W))
        end
        w += 1
    end
    return total
end

# ---- the context the records are built from --------------------------------------------------------------------------------

"""
    Ctx

Everything a record is built from. The exporter fills `own`, `kenzo`, `certs`, `stage1a`, `teocalli` and `runs` from the run streams, the
golden files and the gate rerun; the release test fills them back from the records themselves and checks that every record is regenerated
byte for byte.
"""
Base.@kwdef mutable struct Ctx
    E::Dict{String,Entry}
    S::Dict{String,Entry}
    T::Any
    manifold::Dict{String,Bool}                  # decided a closed manifold (MANIFEST.tsv stiefel_whitney ≠ "-")
    certs::Dict{String,Any}                      # stem -> rerun certificate
    stage1a::Dict{String,Any}                    # stem -> comparison with the Stage 1a certificate
    own::Dict{String,Dict{Int,D}}                # stem or model stem -> the run's degrees
    kenzo::Dict{String,Dict{Int,Vector{D}}}      # stem -> degree -> Kenzo references
    teocalli::D                                  # the one Teocalli configuration of the release
    runs::Dict{String,D}                         # stem or model stem -> dates and end of its run
    routes::Dict{String,Route} = Dict{String,Route}()
    memo::Dict{Tuple{String,Int},D} = Dict{Tuple{String,Int},D}()
end

function compute_routes!(ctx::Ctx)
    for e in values(ctx.E)
        gv = e.heavy ? nothing : gate_view(ctx.certs[e.stem])
        ctx.routes[e.stem] = route(e, gv, ctx.S)
    end
    ctx
end

record_file(stem) = stem * ".homotopy.json"
carry_theorem(rt::Route) = isempty(rt.carry.theorem) ? (rt.theorem, rt.citation) : (rt.carry.theorem, rt.carry.citation)

"The value of degree `k` of entry `stem` (component 1) by the precedence computed > known_by_theorem > over_budget / not_computed."
function resolve(ctx::Ctx, stem::String, k::Int)
    haskey(ctx.memo, (stem, k)) && return ctx.memo[(stem, k)]
    rt = ctx.routes[stem]
    d = if rt.kind === :computed
        own = ctx.own[stem][k]
        if own["status"] == "computed" || rt.carry === nothing || !(k in rt.carry.degrees)
            deepcopy(own)
        else
            c = carried(ctx, stem, rt, k)
            has_group(c) ? merge(c, D("own" => deepcopy(own))) : deepcopy(own)
        end
    elseif rt.kind in (:carry, :model)
        carried(ctx, stem, rt, k)
    elseif rt.kind === :vanishing                  # the theorem, citation and reason of these three are in the record's `route`
        D("status" => "vanishing_by_theorem", "group" => group_dict(ZERO))
    elseif rt.kind === :nfg
        D("status" => "not_finitely_generated")
    else
        D("status" => "not_computed")
    end
    ctx.memo[(stem, k)] = d
end

function carried(ctx::Ctx, stem::String, rt::Route, k::Int)
    srcs = D[]; gs = Group[]; origin = D[]      # the theorem is the record's route.carry_over
    for s in rt.carry.sources
        sd = k + rt.carry.shift
        if s == "model"
            rec = "model"; r = ctx.own[model_stem(rt.model.r)][sd]; label = "the model ∨_$(rt.model.r) S^2"
        else
            src = ctx.S[s]; rec = record_file(src.stem); r = resolve(ctx, src.stem, sd); label = s
        end
        push!(srcs, D("source_record" => rec, "source_degree" => sd, "source_status" => r["status"]))
        if !has_group(r)
            d = D("status" => r["status"], "sources" => srcs,
                  "reason" => "carried over from π_$sd of $label, which is $(r["status"]): $(get(r, "reason", ""))")
            haskey(r, "limit") && (d["limit"] = r["limit"])
            return d
        end
        push!(gs, group_of(r["group"]))
        r["status"] == "computed" ? push!(origin, D("record" => rec, "degree" => sd)) : append!(origin, get(r, "origin", D[]))
    end
    D("status" => "known_by_theorem", "group" => group_dict(reduce(+, gs)), "sources" => srcs, "origin" => unique(origin))
end

# ---- checks ----------------------------------------------------------------------------------------------------------------------

check(result::Bool, expected::Group, statement; kw...) =
    merge(D("result" => result ? "pass" : "fail", "expected" => group_dict(expected), "statement" => statement), D(String(k) => v for (k, v) in kw))
const TODA = "Toda 1962 (data/homotopy/sphere-groups.json)"

"""
    degree_checks(ctx, stem, k, g) -> D

The checks of a value Teocalli computed for the entry itself; each is applied only where it has an expected value. Kenzo's golden files, the
homotopy type derived from the records (point 6: contractible; ∨_r S^m; a Moore space), Hurewicz, the closed 4-manifold formulas, the
fibrations and products (with the sphere table), and the carry-over where one applies.
"""
function degree_checks(ctx::Ctx, stem::String, k::Int, g::Group)
    e = ctx.E[stem]; T = ctx.T; ch = D()
    refs = get(get(ctx.kenzo, stem, Dict{Int,Vector{D}}()), k, D[])
    if !isempty(refs)
        ok = all(r -> iso(group_of(r["expected"]), g), refs)
        ch["kenzo_golden"] = D("result" => ok ? "pass" : "fail", "references" => refs,
                               "statement" => "Kenzo HOMOTOPY-LIST on the same complex (Teocalli.jl/test/golden/kenzo)")
        any(r -> haskey(r, "kenzo_corrected"), refs) && (ch["kenzo_golden"]["kenzo_corrected"] = "hurewicz_last_stage")
    end
    nz = [d for d in 0:max(e.dimension, 0) if Hred(e, d) != ZERO]
    if isempty(nz)
        ch["contractible"] = check(iso(g, ZERO), ZERO, "π_1 = 1 (gate) and H̃_* = 0 (homology record), so the space is contractible")
    else
        h = nz[1]
        if k <= h
            want = k < h ? ZERO : Hred(e, h)
            ch["hurewicz"] = check(iso(g, want), want, "Hurewicz: π_1 = 1 and H̃_i = 0 for i < $h, so π_k = 0 for k < $h and π_$h ≅ H_$h")
        end
        if length(nz) == 1 && h >= 2
            gh = Hred(e, h)
            if isempty(gh.torsion)
                want = wedge_expected(T, gh.free_rank, h, k)
                if want !== nothing
                    nm = gh.free_rank == 1 ? "toda" : "hilton_milnor"
                    st = gh.free_rank == 1 ? "π_1 = 1 and H̃_* = Z in degree $h only, so ≃ S^$h; $(TODA)" :
                         "π_1 = 1 and H̃_* free of rank $(gh.free_rank) in degree $h only, so ≃ ∨_$(gh.free_rank) S^$h; Hilton–Milnor with $(TODA)"
                    ch[nm] = check(iso(g, want), want, st)
                end
            elseif gh.free_rank == 0 && length(gh.torsion) == 1 && k == h + 1
                q = gh.torsion[1]
                want = h == 2 ? Group(0, [iseven(q) ? 2q : q]) : Group(0, iseven(q) ? [2] : Int[])
                ch["moore"] = check(iso(g, want), want,
                    "π_1 = 1 and H̃_* = Z/$q in degree $h only, so ≃ M(Z/$q,$h); " *
                    (h == 2 ? "π_3 = Γ(Z/$q) (J. H. C. Whitehead, A certain exact sequence, Ann. of Math. 52 (1950) 51–110)" :
                              "π_$(h + 1) = Z/$q ⊗ Z/2 in the stable range (Freudenthal)"))
            end
        end
    end
    if e.dimension == 4 && H(e, 4) == Group(1) && get(ctx.manifold, stem, false)
        b = H(e, 2).free_rank
        if k == 3 && b >= 1                      # b = 0 is S^4 (π_3 = 0, the Hurewicz check); the formula needs b ≥ 1
            want = Group(b * (b + 1) ÷ 2 - 1)
            ch["four_manifold_pi3"] = check(iso(g, want), want, "simply connected closed 4-manifold with b_2 = $b: π_3 = Z^{b(b+1)/2 − 1} (J. H. C. Whitehead's exact sequence)")
        end
        if b == 2 && k >= 3 && (a = sphere(T, 2, k)) !== nothing && (c = sphere(T, 3, k)) !== nothing
            ch["duan_liang"] = check(iso(g, a + c), a + c, "b_2 = 2: π_k ≅ π_k(S^2) ⊕ π_k(S^3) for k ≥ 3 ($(DUAN_LIANG)); $(TODA)")
        end
    end
    fib = Dict("CP^2" => (5, 0, 3:last(DEGREES)), "CP^3" => (7, 0, 3:last(DEGREES)), "HP^2" => (3, -1, 3:10))
    if haskey(fib, e.space) && k in fib[e.space][3]
        (n, sh, _) = fib[e.space]
        want = sphere(T, n, k + sh)
        want === nothing || (ch["fibration_identity"] = check(iso(g, want), want, "π_$k($(e.space)) ≅ π_$(k + sh)(S^$n) (Hopf fibration); $(TODA)"))
    end
    prods = Dict("S^2xS^2" => (2, 2), "S^3xS^2" => (3, 2))
    if haskey(prods, e.space)
        (a, b) = prods[e.space]
        x = sphere(T, a, k); y = sphere(T, b, k)
        (x === nothing || y === nothing) || (ch["product"] = check(iso(g, x + y), x + y, "π_k(S^$a × S^$b) ≅ π_k(S^$a) ⊕ π_k(S^$b); $(TODA)"))
    end
    rt = ctx.routes[stem]
    if rt.carry !== nothing && k in rt.carry.degrees
        c = carried(ctx, stem, rt, k)
        has_group(c) && (ch["carry_over"] = merge(check(iso(g, group_of(c["group"])), group_of(c["group"]), carry_theorem(rt)[1]), D("sources" => c["sources"])))
    end
    ch
end

"The checks of a value a model computed (point 4): Hurewicz and Hilton–Milnor on ∨_r S^2."
function model_checks(ctx::Ctx, r::Int, k::Int, g::Group)
    ch = D()
    k == 2 && (ch["hurewicz"] = check(iso(g, Group(r)), Group(r), "the model ∨_$r S^2: π_2 ≅ H_2 = Z^$r"))
    want = wedge_expected(ctx.T, r, 2, k)
    want === nothing || (ch["hilton_milnor"] = check(iso(g, want), want, "the model ∨_$r S^2: Hilton–Milnor with $(TODA)"))
    ch
end

# ---- the record ------------------------------------------------------------------------------------------------------------------

function manifest_text(rt::Route, degs::Dict{String,Any})
    rt.kind === :vanishing && return "0 for n>=2"
    rt.kind === :nfg && return "not finitely generated for n>=2"
    rt.kind in (:not_computed, :heavy) && return "not computed"
    parts = String[]
    for k in DEGREES
        d = degs[string(k)]
        has_group(d) || break
        push!(parts, "$k:$(replace(group_string(group_of(d["group"])), " " => ""))")
    end
    isempty(parts) ? "not computed" : join(parts, " ")
end

"""
    record(ctx, stem) -> D

The homotopy record of one entry.
"""
function record(ctx::Ctx, stem::String)
    e = ctx.E[stem]; rt = ctx.routes[stem]
    rec = D("schema" => SCHEMA, "space" => e.space, "topological_type" => e.type, "stem" => stem, "degrees" => [first(DEGREES), last(DEGREES)])
    e.heavy || (rec["complex"] = e.complex; rec["source"] = e.source)
    rt_d = D("kind" => String(rt.kind), "name" => rt.name)
    isempty(rt.theorem) || (rt_d["theorem"] = rt.theorem)
    isempty(rt.citation) || (rt_d["citation"] = rt.citation)
    isempty(rt.reason) || (rt_d["reason"] = rt.reason)
    if rt.carry !== nothing
        th, ci = carry_theorem(rt)
        rt_d["carry_over"] = D("sources" => [s == "model" ? "model" : record_file(ctx.S[s].stem) for s in rt.carry.sources],
                               "degrees" => [first(rt.carry.degrees), last(rt.carry.degrees)], "degree_shift" => rt.carry.shift,
                               "theorem" => th, "citation" => ci, "applies" => rt.kind === :computed ? "past the entry's own reach; a check where both exist" : "every degree")
    end
    rec["route"] = rt_d
    if !e.heavy
        cert = ctx.certs[stem]
        rec["pi1"] = D("outcome" => cert["outcome"], "certificate" => cert, "certificate_sha256" => certificate_sha256(cert),
                       "stage1a_comparison" => ctx.stage1a[stem],
                       "method" => "Teocalli.Pi1 (edge-path presentation, Tietze elimination, finite quotients); replay with Teocalli.Pi1.verify_certificate")
    end
    # components and degrees
    comps = D[]
    if rt.kind === :vanishing && !e.heavy && length(ctx.certs[stem]["components"]) > 1
        for c in ctx.certs[stem]["components"]
            push!(comps, D("index" => Int(c["index"]), "vertices" => Int(c["vertices"]),
                           "degrees" => D(string(k) => resolve(ctx, stem, k) for k in DEGREES)))
        end
    else
        degs = D()
        for k in DEGREES
            d = deepcopy(resolve(ctx, stem, k))
            d["status"] == "computed" && (d["checks"] = degree_checks(ctx, stem, k, group_of(d["group"])))
            if rt.kind === :model && d["status"] == "known_by_theorem"
                d["checks"] = model_checks(ctx, rt.model.r, k, group_of(d["group"]))
            end
            haskey(d, "group") && (d["group_text"] = group_string(group_of(d["group"])))
            degs[string(k)] = d
        end
        push!(comps, D("index" => 1, "degrees" => degs))
    end
    rec["components"] = comps
    if rt.kind === :model
        ms = model_stem(rt.model.r); F = wedge_s2_facets(rt.model.r)
        mdegs = D(string(k) => ctx.own[ms][k] for k in DEGREES)
        rec["model"] = D("description" => "∨_$(rt.model.r) S^2: $(rt.model.r) copies of the boundary of the 3-simplex glued at vertex 0, a model of the universal cover",
                         "r" => rt.model.r, "q" => rt.model.q, "facets" => F, "facets_sha256" => bytes2hex(sha256(facets_text(F))),
                         "facets_text" => "one facet per line, vertices separated by commas, no final newline; facets_sha256 is the SHA-256 of that text",
                         "degrees" => mdegs, "run" => ctx.runs[ms])
    end
    # entry-level checks
    labels = D[]
    for (d, g, why) in rt.label
        push!(labels, D("statement" => why, "degree" => d, "expected" => group_dict(g), "observed" => group_dict(H(e, d)),
                        "result" => iso(H(e, d), g) ? "pass" : "fail"))
    end
    isempty(labels) || (rec["checks"] = D("label" => labels))
    # summary and provenance
    degs1 = comps[1]["degrees"]
    rec["summary"] = D("manifest" => manifest_text(rt, degs1),
                       "statuses" => D(s => count(k -> degs1[string(k)]["status"] == s, DEGREES) for s in STATUSES if any(k -> degs1[string(k)]["status"] == s, DEGREES)))
    prov = D("generator" => "scripts/homotopy_export.jl", "values_from" => "Teocalli.jl", "teocalli" => ctx.teocalli)
    runs = String[]
    rt.kind === :computed && push!(runs, stem)
    rt.kind === :model && push!(runs, model_stem(rt.model.r))
    isempty(runs) || (prov["runs"] = [merge(D("run" => r), ctx.runs[r]) for r in runs])
    kc = sort!(unique([r["kenzo_commit"] for c in comps for d in values(c["degrees"])
                       for r in get(get(get(d, "checks", D()), "kenzo_golden", D()), "references", D[])]))   # the commits the checks used
    isempty(kc) || (prov["kenzo_commits"] = kc)
    rec["provenance"] = prov
    rec
end

# ---- JSON out ----------------------------------------------------------------------------------------------------------------

"Pretty JSON with sorted keys and a one-space indent, the layout of the other records."
function pretty_json(x)
    io = IOBuffer()
    pj(io, x, 0)
    println(io)
    String(take!(io))
end
function pj(io, x, ind)
    if x isa AbstractDict
        isempty(x) && return print(io, "{}")
        ks = sort!(collect(String.(string.(keys(x)))))
        println(io, '{')
        for (i, k) in enumerate(ks)
            print(io, ' '^(ind + 1)); JSON3.write(io, k); print(io, ": ")
            pj(io, x[haskey(x, k) ? k : Symbol(k)], ind + 1)
            println(io, i < length(ks) ? "," : "")
        end
        print(io, ' '^ind, '}')
    elseif x isa AbstractVector
        isempty(x) && return print(io, "[]")
        println(io, '[')
        for (i, v) in enumerate(x)
            print(io, ' '^(ind + 1)); pj(io, v, ind + 1); println(io, i < length(x) ? "," : "")
        end
        print(io, ' '^ind, ']')
    elseif x isa AbstractFloat && isfinite(x) && isinteger(x) && abs(x) < 2.0^53
        print(io, Int(x))          # a whole number is written without ".0": JSON3 reads it back as an integer, and the record must round-trip
    else
        JSON3.write(io, x)
    end
end

"""
    ctx_from_records(repo) -> Ctx

The context rebuilt from the homotopy records alone: the inputs each record stores (the Teocalli degrees of the entry and of its model, the
Kenzo references, the certificate, the run dates, the Teocalli configuration) and nothing derived. `record(ctx, stem)` must then give each
record back exactly. Throws if the records disagree on the Teocalli configuration.
"""
function ctx_from_records(repo::AbstractString; records = joinpath(repo, "records"),
                          sphere_table = joinpath(repo, "data", "homotopy", "sphere-groups.json"))
    E = load_entries(repo)
    certs = Dict{String,Any}(); stage1a = Dict{String,Any}(); own = Dict{String,Dict{Int,D}}()
    kenzo = Dict{String,Dict{Int,Vector{D}}}(); runs = Dict{String,D}(); teo = nothing
    for e in values(E)
        rec = JSON3.read(read(joinpath(records, record_file(e.stem)), String), Dict{String,Any})
        p = rec["provenance"]["teocalli"]
        teo === nothing ? (teo = p) : (teo == p || error("$(e.stem): its Teocalli configuration differs from another record's"))
        haskey(rec, "pi1") && (certs[e.stem] = rec["pi1"]["certificate"]; stage1a[e.stem] = rec["pi1"]["stage1a_comparison"])
        for r in get(rec["provenance"], "runs", [])
            runs[r["run"]] = D(k => v for (k, v) in r if k != "run")
        end
        if rec["route"]["kind"] == "computed"
            o = Dict{Int,D}()
            for (ks, d) in rec["components"][1]["degrees"]
                k = parse(Int, ks)
                if haskey(d, "own")
                    o[k] = d["own"]
                else
                    x = D(a => b for (a, b) in d if !(a in ("checks", "group_text")))
                    o[k] = x
                end
                refs = get(get(get(d, "checks", D()), "kenzo_golden", D()), "references", nothing)
                refs === nothing || (get!(kenzo, e.stem, Dict{Int,Vector{D}}())[k] = refs)
            end
            own[e.stem] = o
        end
        if haskey(rec, "model")
            m = rec["model"]
            own[model_stem(Int(m["r"]))] = Dict{Int,D}(parse(Int, k) => d for (k, d) in m["degrees"])
            runs[model_stem(Int(m["r"]))] = m["run"]
        end
    end
    manifold = manifold_flags(repo, E)
    ctx = Ctx(E = E, S = by_space(E), T = load_sphere_table(sphere_table), manifold = manifold, certs = certs, stage1a = stage1a,
              own = own, kenzo = kenzo, teocalli = teo, runs = runs)
    compute_routes!(ctx)
end

"Per stem: whether records/MANIFEST.tsv decides the entry a closed manifold (its stiefel_whitney column is not `-`)."
function manifold_flags(repo, E)
    lines = readlines(joinpath(repo, "records", "MANIFEST.tsv"))
    hdr = split(lines[1], '\t'); isp = findfirst(==("space"), hdr); isw = findfirst(==("stiefel_whitney"), hdr)
    sw = Dict(String(split(l, '\t')[isp]) => String(split(l, '\t')[isw]) for l in lines[2:end] if !isempty(l))
    Dict{String,Bool}(e.stem => get(sw, e.space, "-") != "-" for e in values(E))
end

"Every check result in a record, as (where, name, result)."
function check_results(rec)
    out = Tuple{String,String,String}[]
    for c in get(rec, "components", []), (k, d) in c["degrees"], (nm, ch) in get(d, "checks", D())
        push!(out, ("degree $k", nm, ch["result"]))
    end
    for (nm, v) in get(rec, "checks", D()), ch in v
        push!(out, ("entry", nm, ch["result"]))
    end
    out
end

end # module
