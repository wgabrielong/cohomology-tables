# SPDX-License-Identifier: GPL-3.0-or-later
#
# CertCheck's tests, on complexes built here (no facet cache, no record files): genuine certificates pass; every forgery fails.
# The certificates come from the producer (scripts/integral_certificates.jl), which is untrusted: what is tested is that the checker
# accepts what is right and refuses what is not.
#
#   julia --project=CertCheck CertCheck/test/runtests.jl

using Test, CertCheck, JSON3, SHA, Random
const C = CertCheck
include(joinpath(@__DIR__, "..", "..", "scripts", "integral_certificates.jl"))
const IR = IntegralReduction

canon(F) = join((join(f, ",") for f in sort!([sort(f) for f in F])), "\n")
"A facet file in a fresh directory: (dir, path, bytes)."
function facet_file(F, stem)
    dir = mktempdir(); path = joinpath(dir, stem * ".txt"); write(path, canon(F))
    return dir, path, read(path)
end

const S2 = [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]
const T2 = sort!(unique!([sort(mod.(t, 7)) for i in 0:6 for t in ([i, i + 1, i + 3], [i, i + 2, i + 3])]))
const RP2b = [sort(f) for f in [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5], [0, 5, 1], [1, 2, 4], [2, 3, 5], [3, 4, 1], [4, 5, 2], [5, 1, 3]]]
const RP2 = [sort([v == 0 ? 5 : v == 5 ? 0 : v for v in f]) for f in RP2b]       # the same RP^2 with labels 0 and 5 swapped

"The certificate text of a complex, from the producer."
cert_text(path, stem) = IR.certificate(path; stem)[1]

"Does `f()` fail with a CheckFailure?"
refuses(f) = try; f(); false; catch e; e isa C.CheckFailure || rethrow(); true; end

"Apply one edit to the lines of a certificate (lines between the header and `end`)."
function forge(text, edit)
    L = split(text, '\n'; keepempty = true)
    body = findall(l -> occursin(r"^(dH|f|g|h) ", l), L)
    edit(L, body)
    return join(L, '\n')
end
bump(l) = (w = split(l, ' '); w[5] = string(parse(BigInt, w[5]) + 1); join(w, ' '))

@testset "CertCheck" begin
    @testset "facet text" begin
        @test C.parse_facets(Vector{UInt8}("0,1\n0,2\n1,2")) == [[0, 1], [0, 2], [1, 2]]
        for bad in ("0,1\n0,2\n1,2\n", "0,2\n0,1", "1,0", "0,1\n\n1,2", "0,1,1", "1,2", "0,1\r\n1,2", "")
            @test refuses(() -> C.parse_facets(Vector{UInt8}(bad)))
        end
    end

    @testset "reductions: $name" for (name, F, hom) in (("S^2", S2, [(1, []), (0, []), (1, [])]),
                                                       ("T^2", T2, [(1, []), (2, []), (1, [])]),
                                                       ("RP^2", RP2b, [(1, []), (0, [2]), (0, [])]))
        dir, path, bytes = facet_file(F, name)
        R = C.read_reduction(cert_text(path, name))
        @test R.facets_sha256 == bytes2hex(sha256(bytes))
        for mode in (:exact, :random)
            cx = C.check_reduction(R, C.parse_facets(bytes); mode)
            @test [(f, Int.(t)) for (f, t) in C.integral_homology(R, cx.src, cx.tgt)] == hom
        end
    end

    @testset "forged reductions are refused" begin
        dir, path, bytes = facet_file(RP2b, "RP2")
        F = C.parse_facets(bytes)
        txt = cert_text(path, "RP2")
        hl(L, b) = filter(i -> startswith(L[i], "h "), b)
        forgeries = [
            "an h entry changed" => (L, b) -> (i = first(hl(L, b)); L[i] = bump(L[i])),
            "an h entry dropped" => (L, b) -> deleteat!(L, first(hl(L, b))),
            "an f entry changed" => (L, b) -> (i = first(filter(i -> startswith(L[i], "f 1 "), b)); L[i] = bump(L[i])),
            "a g entry changed" => (L, b) -> (i = first(filter(i -> startswith(L[i], "g 1 "), b)); L[i] = bump(L[i])),
            "the torsion order changed" => (L, b) -> (i = only(filter(i -> startswith(L[i], "dH "), b)); L[i] = replace(L[i], r" 2$" => " 4")),
            "the torsion removed" => (L, b) -> deleteat!(L, only(filter(i -> startswith(L[i], "dH "), b))),
            "a repeated entry" => (L, b) -> insert!(L, first(b), L[first(b)]),
            "an index out of range" => (L, b) -> (i = first(hl(L, b)); w = split(L[i]); w[3] = "999"; L[i] = join(w, ' ')),
        ]
        for (what, edit) in forgeries
            bad = forge(txt, edit)
            @test refuses(() -> C.check_reduction(C.read_reduction(bad), F; mode = :exact))
        end
        # the certificate of another complex with the same cell counts (another RP^2) is refused for these facets by the binding
        dir2, path2, bytes2 = facet_file(RP2, "RP2")
        @test bytes2 != bytes
        R2 = C.read_reduction(cert_text(path2, "RP2"))
        @test R2.facets_sha256 != bytes2hex(sha256(bytes))
        @test refuses(() -> C.check_reduction(R2, F; mode = :exact))      # and its maps do not fit this complex
        # random mode catches a forgery in h on a larger complex too
        dirT, pathT, bytesT = facet_file(T2, "T2")
        badT = forge(cert_text(pathT, "T2"), (L, b) -> (i = last(filter(i -> startswith(L[i], "h 1 "), b)); L[i] = bump(L[i])))
        @test refuses(() -> C.check_reduction(C.read_reduction(badT), C.parse_facets(bytesT); mode = :random))
    end

    @testset "records" begin
        # a homology record and an integral ring record for the torus, the representatives read off f (e* ∘ f is a cocycle)
        dir, path, bytes = facet_file(T2, "T2")
        txt = cert_text(path, "T2"); write(joinpath(dir, "T2.cert"), txt)
        R = C.read_reduction(txt); F = C.parse_facets(bytes)
        cx = C.check_reduction(R, F)
        sha = bytes2hex(sha256(bytes))
        hrec(tors1) = Dict("complex" => Dict("facets_sha256" => sha), "homology" => [
            Dict("degree" => 0, "rank" => 1, "torsion" => String[]), Dict("degree" => 1, "rank" => 2, "torsion" => tors1),
            Dict("degree" => 2, "rank" => 1, "torsion" => String[])])
        reps = Dict(k => [[Dict("face" => cx.cells[k + 1][c], "coefficient" => string(v)) for (c, v) in C.column(C.SMap{Int}(R.f[k + 1].ncols,
                     R.f[k + 1].nrows, R.f[k + 1].cols, R.f[k + 1].rows, R.f[k + 1].vals), t)] for t in 1:R.hcells[k + 1]] for k in 0:2)
        coh = [Dict("degree" => k, "invariant_factors" => fill("0", length(reps[k])), "cocycle_representatives" => reps[k]) for k in 0:2]
        # the products, from the checker itself; then the mathematics: x ∪ y = ±(x ∪ y)-generator for the two classes of H^1, squares 0
        φ = Dict(k => [C.cochain(JSON3.read(JSON3.write(r)), cx.index, k, BigInt) for r in reps[k]] for k in 0:2)
        gcols = [[C.column(R.g[k + 1], i) for i in 1:R.hcells[k + 1]] for k in 0:2]
        prodcoef(a, b) = C.class_of_product(φ[1][a], φ[1][b], 1, 1, R, cx.src, cx.tgt, gcols, cx.cells, cx.index)[1][1]
        @test abs(prodcoef(1, 2)) == 1 && prodcoef(2, 1) == -prodcoef(1, 2) && prodcoef(1, 1) == 0 && prodcoef(2, 2) == 0
        sc(c12) = vcat([Dict("a" => Dict("degree" => 0, "index" => 1, "label" => "1"), "b" => Dict("degree" => k, "index" => i, "label" => "x$k$i"),
                             "product_degree" => k, "coefficients" => [j == i ? "1" : "0" for j in 1:length(reps[k])]) for k in 0:2 for i in 1:length(reps[k])],
                       [Dict("a" => Dict("degree" => k, "index" => i, "label" => "x$k$i"), "b" => Dict("degree" => 0, "index" => 1, "label" => "1"),
                             "product_degree" => k, "coefficients" => [j == i ? "1" : "0" for j in 1:length(reps[k])]) for k in 1:2 for i in 1:length(reps[k])],
                       [Dict("a" => Dict("degree" => 1, "index" => 1, "label" => "x11"), "b" => Dict("degree" => 1, "index" => 2, "label" => "x12"),
                             "product_degree" => 2, "coefficients" => [string(c12)]),
                        Dict("a" => Dict("degree" => 1, "index" => 2, "label" => "x12"), "b" => Dict("degree" => 1, "index" => 1, "label" => "x11"),
                             "product_degree" => 2, "coefficients" => [string(-c12)])])
        ring(coh, c12) = Dict("complex" => Dict("facets_sha256" => sha), "cohomology" => coh, "structure_constants" => sc(c12),
                              "structure_constants_complete" => true)
        checks_of(recs) = (foreach(((f, r),) -> write(joinpath(dir, f), JSON3.write(r)), recs);
                     C.check_space("T2"; facets = path, certificate = joinpath(dir, "T2.cert"), records = dir)["checks"])
        good = prodcoef(1, 2)
        ch = checks_of(["T2.homology.Z.json" => hrec(String[]), "T2.Z.json" => ring(coh, good)])
        @test ch["reduction"] == "pass" && ch["homology_Z"] == "pass" && startswith(ch["ring_Z"], "pass")
        @test ch["homology_Q"] == "not_applicable" && ch["pi1"] == "not_applicable"
        @test startswith(checks_of(["T2.homology.Z.json" => hrec(["2"])])["homology_Z"], "fail")             # wrong torsion
        @test startswith(checks_of(["T2.Z.json" => ring(coh, 2 * good)])["ring_Z"], "fail")                  # wrong structure constant
        coh2 = deepcopy(coh); for t in coh2[2]["cocycle_representatives"][1]; t["coefficient"] = string(2 * parse(Int, t["coefficient"])); end
        @test startswith(checks_of(["T2.Z.json" => ring(coh2, good)])["ring_Z"], "fail")                     # 2x a generator: not a basis
        coh3 = deepcopy(coh); push!(coh3[2]["cocycle_representatives"][1], Dict("face" => first(c for c in cx.cells[2]
            if !any(t -> t["face"] == c, coh3[2]["cocycle_representatives"][1])), "coefficient" => "1"))
        @test startswith(checks_of(["T2.Z.json" => ring(coh3, good)])["ring_Z"], "fail")                     # not a cocycle
        omit = ring(coh, good); omit["structure_constants"] = omit["structure_constants"][1:end - 1]
        @test startswith(checks_of(["T2.Z.json" => omit])["ring_Z"], "fail")                                # a nonzero product omitted
    end

    @testset "π_1 certificates" begin
        # moves found here by a greedy search, hashed as the certificate format says
        function tietze_cert(F)
            P = only(C.edge_path(F)); P0 = deepcopy(P); moves = Tuple{Int,Int}[]
            while any(P.alive)
                found = false
                for (i, r) in enumerate(P.rels), x in findall(P.alive)
                    count(g -> abs(g) == x, r) == 1 || continue
                    C.tietze!(P, x, i); push!(moves, (x, i)); found = true; break
                end
                found || return nothing
            end
            isempty(P.rels) || return nothing
            mh = C.moves_sha(moves)
            Dict("schema" => C.PI1_SCHEMA, "construction" => C.EDGEPATH, "outcome" => "trivial", "moves_sha256" => bytes2hex(sha256(mh)),
                 "components" => [Dict("index" => 1, "kind" => "tietze", "presentation_sha256" => C.pres_sha(P0),
                                       "moves" => [[x, i] for (x, i) in moves], "moves_sha256" => mh)])
        end
        cert = tietze_cert(S2)
        J(x) = JSON3.read(JSON3.write(x))
        @test C.check_pi1(S2, J(cert)) === :trivial
        bad = deepcopy(cert); bad["outcome"] = "nontrivial"
        @test refuses(() -> C.check_pi1(S2, J(bad)))
        bad = deepcopy(cert); bad["components"][1]["presentation_sha256"] = "0"^64
        @test refuses(() -> C.check_pi1(S2, J(bad)))
        bad = deepcopy(cert); pop!(bad["components"][1]["moves"])
        @test refuses(() -> C.check_pi1(S2, J(bad)))
        bad = deepcopy(cert); bad["construction"] = "another"
        @test refuses(() -> C.check_pi1(S2, J(bad)))
        # RP^2: a nontrivial character to Z/2 found by search; the torus: no Tietze certificate of triviality exists
        P = only(C.edge_path(RP2b)); n = P.ngens
        imgs = nothing
        for mask in 1:(1 << n) - 1
            cand = [((mask >> (g - 1)) & 1 == 1) ? [2, 1] : [1, 2] for g in 1:n]
            all(r -> isodd(count(g -> cand[abs(g)] == [2, 1], r)) == false, P.rels) && (imgs = cand; break)
        end
        @test imgs !== nothing
        pc = Dict("schema" => C.PI1_SCHEMA, "construction" => C.EDGEPATH, "outcome" => "nontrivial", "moves_sha256" => bytes2hex(sha256("")),
                  "components" => [Dict("index" => 1, "kind" => "perm", "presentation_sha256" => C.pres_sha(P), "images" => imgs)])
        @test C.check_pi1(RP2b, J(pc)) === :nontrivial
        bad = deepcopy(pc); bad["components"][1]["images"] = [[1, 2] for _ in 1:n]
        @test refuses(() -> C.check_pi1(RP2b, J(bad)))
        bad = deepcopy(pc); bad["components"][1]["images"][1] = [1, 1]
        @test refuses(() -> C.check_pi1(RP2b, J(bad)))
        @test tietze_cert(T2) === nothing
    end
end
