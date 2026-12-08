# SPDX-FileCopyrightText: 2026 Wern Juin Gabriel Ong
# SPDX-License-Identifier: GPL-3.0-or-later
#=
Tests of the odd-p oracle (oracle/odd_oracle.py), from Julia, through its command line only: every complex and every ring record
is built here in code, written under mktempdir(), and handed to `python3 -I -B oracle/odd_oracle.py` as a subprocess. Nothing of
FpKernel is loaded, so the oracle stays a second route: these tests know the answers from the mathematics, not from FpKernel.

  * Moore spaces: β : H^n → H^{n+1} is an isomorphism on M(Z/p, n) and zero on M(Z/p², n), for p = 3, 5, 7 and n = 1, 2, 3
    (suspensions of the mapping cone of the degree-q map S¹ → S¹); torsion prime to p is invisible mod p; spheres have no
    non-zero operation.
  * A stored basis: M(Z/3,1) ⊔ M(Z/3,1), with the basis (x_b, 2x_a) of H¹ and (w_a, w_a + w_b) of H², w_c = β x_c computed here
    from the integer coboundary; β must come out in those coordinates as (2, 1) and (2, 0), whatever the face order, and with a
    representative moved by a coboundary or a zero term added.
  * Fail-closed: thirteen forged inputs, each refused by the named check with exit code 2 and no output file.
  * The batch mode (`--all`) and the comparison with Steenrod records (`--compare`).

    julia --project=FpKernel oracle/test_odd_oracle.jl

`PYTHON` names the interpreter (default python3). The Python tests of the p = 2 oracle stay in oracle/test_sq_oracle.py.
=#

using JSON3, SHA, Test

const ORACLE = normpath(joinpath(@__DIR__, "odd_oracle.py"))
const PYTHON = get(ENV, "PYTHON", "python3")

### -------------------------------------------------------------------------
### Complexes, built in code (facets are sorted vertex vectors)
### -------------------------------------------------------------------------

boundary_of_simplex(m) = [deleteat!(collect(0:m), i) for i in 1:m+1]          # S^(m-1) on 0..m
n_vertices(F) = maximum(maximum, F) + 1
suspension(F) = (a = n_vertices(F); vcat([[f; a] for f in F], [[f; a + 1] for f in F]))
iterated_suspension(F, s) = s == 0 ? F : iterated_suspension(suspension(F), s - 1)
disjoint_union(F, G) = (s = n_vertices(F); vcat(F, [g .+ s for g in G]))

"M(Z/q, 1): the mapping cone of the degree-q map S¹ → S¹ (circle c_0..c_(m-1), source circle o_0..o_(qm-1), cone point w)."
function moore_space(q; m = 3)
  c(i) = mod(i, m)
  o(i) = m + mod(i, q * m)
  w = m + q * m
  F = Set{Vector{Int}}()
  for i in 0:q*m-1
    push!(F, sort([o(i), o(i + 1), c(i + 1)]), sort([o(i), c(i), c(i + 1)]), sort([w, o(i), o(i + 1)]))
  end
  collect(F)
end

"The staircase triangulation of K × L; vertex (v, w) is v·|V(L)| + w."
function product(FK, FL)
  nl = n_vertices(FL)
  out = Set{Vector{Int}}()
  for F in FK, G in FL
    a, b = length(F) - 1, length(G) - 1
    for steps in combinations(a + b, a)
      i = j = 1
      path = [F[1] * nl + G[1]]
      for t in 1:a+b
        t in steps ? (i += 1) : (j += 1)
        push!(path, F[i] * nl + G[j])
      end
      push!(out, path)
    end
  end
  collect(out)
end

"The k-subsets of 1:n."
combinations(n, k) = k == 0 ? [Int[]] : [[c; m] for m in k:n for c in combinations(m - 1, k - 1)]

canonical_text(F) = join([join(f, ",") for f in sort([sort(f) for f in F])], "\n")

"All d-faces of the complex with facets F, sorted."
faces(F, d) = sort(unique([f[c] for f in F if length(f) > d for c in combinations(length(f), d + 1)]))

### -------------------------------------------------------------------------
### Cochains over F_p (Dict face => residue) and their linear algebra, for building records
### -------------------------------------------------------------------------

normal(z, p) = Dict(f => mod(v, p) for (f, v) in z if mod(v, p) != 0)
lincomb(p, terms...) = (out = Dict{Vector{Int},Int}(); for (c, z) in terms, (f, v) in z; out[f] = get(out, f, 0) + c * v; end; normal(out, p))

"Integer coboundary on the d+1-faces: (δa)(s) = Σ_i (-1)^i a(d_i s)."
coboundary_int(F, d, a) = Dict(s => sum((-1)^(i - 1) * get(a, deleteat!(copy(s), i), 0) for i in 1:d+2) for s in faces(F, d + 1))
coboundary(F, d, a, p) = normal(coboundary_int(F, d, a), p)

"β x: lift x to Z (residues 0..p-1), take the integer coboundary, divide by p."
function bockstein(F, d, x, p)
  dx = coboundary_int(F, d, x)
  all(v -> mod(v, p) == 0, values(dx)) || error("δx is not divisible by p")
  normal(Dict(f => div(v, p) for (f, v) in dx), p)
end

"Alexander–Whitney: (a ∪ b)(v_0..v_(i+j)) = a(v_0..v_i) b(v_i..v_(i+j))."
aw_cup(F, a, i, b, j, p) = normal(Dict(s => get(a, s[1:i+1], 0) * get(b, s[i+1:end], 0) for s in faces(F, i + j)), p)

"Coordinates of the cocycle z in the basis `reps` of H^d(K; F_p), by elimination modulo the coboundaries."
function coords(F, d, z, reps, p)
  fd = faces(F, d)
  idx = Dict(f => r for (r, f) in enumerate(fd))
  cols = [reps; d == 0 ? Dict{Vector{Int},Int}[] : [coboundary(F, d - 1, Dict(e => 1), p) for e in faces(F, d - 1)]]
  A = zeros(Int, length(fd), length(cols) + 1)
  for (c, v) in enumerate(cols), (f, x) in v
    A[idx[f], c] = x
  end
  for (f, x) in z
    A[idx[f], end] = x
  end
  pivots = Int[]
  r = 1
  for c in 1:length(cols)
    k = findfirst(i -> A[i, c] != 0, r:size(A, 1))
    k === nothing && continue
    k += r - 1
    A[[r, k], :] = A[[k, r], :]
    A[r, :] = mod.(A[r, :] * invmod(A[r, c], p), p)
    for i in 1:size(A, 1)
      i != r && A[i, c] != 0 && (A[i, :] = mod.(A[i, :] - A[i, c] * A[r, :], p))
    end
    push!(pivots, c)
    r += 1
  end
  all(i -> A[i, end] == 0, r:size(A, 1)) || error("not in the span of the representatives and the coboundaries")
  x = zeros(Int, length(cols))
  for (row, c) in enumerate(pivots)
    x[c] = A[row, end]
  end
  x[1:length(reps)]
end

"""A ring record in the repository's shape; structure constants are the AW products in the stored basis, complete (with
`products = false`, none, and the caller sets them)."""
function make_record(F, name, p, reps, labels; products = true)
  text = canonical_text(F)
  D = length(reps) - 1
  sc = Any[]
  for a in 0:D, b in 0:D-a, (i, x) in enumerate(reps[a+1]), (j, y) in enumerate(reps[b+1])
    products || break
    c = coords(F, a + b, aw_cup(F, x, a, y, b, p), reps[a+b+1], p)
    any(!=(0), c) && push!(sc, Dict("a" => Dict("degree" => a, "index" => i, "label" => labels[a+1][i]),
                                    "b" => Dict("degree" => b, "index" => j, "label" => labels[b+1][j]),
                                    "product_degree" => a + b, "coefficients" => string.(c)))
  end
  rec = Dict{String,Any}(
    "schema" => "cohomology-tables/ring-record/1", "space" => name, "coefficients" => "F_$p",
    "complex" => Dict("dimension" => D, "f_vector" => [length(faces(F, d)) for d in 0:D], "facets_sha256" => bytes2hex(sha256(text))),
    "cohomology" => [Dict("degree" => d, "basis_labels" => labels[d+1],
                          "cocycle_representatives" => [[Dict("face" => f, "coefficient" => string(z[f])) for f in sort(collect(keys(z)))]
                                                        for z in reps[d+1]]) for d in 0:D],
    "structure_constants" => sc, "structure_constants_complete" => true)
  text, rec
end

"A deep, mutable copy of a JSON-shaped value."
copyjson(x) = JSON3.read(JSON3.write(x), Dict{String,Any})

### -------------------------------------------------------------------------
### Running the oracle
### -------------------------------------------------------------------------

"Run the oracle with `args`; return (exit code, stdout, stderr)."
function oracle(args...)
  out, err = IOBuffer(), IOBuffer()
  p = run(pipeline(ignorestatus(`$PYTHON -I -B $ORACLE $args`); stdout = out, stderr = err))
  p.exitcode, String(take!(out)), String(take!(err))
end

"Own-basis mode: the oracle's output for facets F at p."
function own_basis(F, p; dir = mktempdir())
  fp = joinpath(dir, "own.txt")
  write(fp, canonical_text(F))
  out = joinpath(dir, "own.json")
  code, _, se = oracle("--facets", fp, "--p", string(p), "--out", out)
  code == 0 || error("oracle failed on own-basis mode: $se")
  JSON3.read(read(out, String))
end

"Stored-basis mode: (exit code, result or failure record, path of the output)."
function stored(text, rec; dir = mktempdir(), order = nothing)
  fp = joinpath(dir, "space.txt"); write(fp, text)
  rp = joinpath(dir, "space.F3.json"); write(rp, JSON3.write(rec))
  out = joinpath(dir, "space.out.json")
  args = ["--facets", fp, "--record", rp, "--out", out]
  order === nothing || append!(args, ["--face-order", order])
  code, _, se = oracle(args...)
  if code == 0
    return code, JSON3.read(read(out, String)), out
  end
  k = findlast("FAILED (", se)
  code, (k === nothing ? nothing : JSON3.read(se[1:first(k)-1])), out
end

reps_of(res, d) = [Dict(Vector{Int}(t[1]) => Int(t[2]) for t in z) for z in res["representatives"][d+1]]
betas(res) = Dict(op["a"]["degree"] => collect(String, op["coefficients"]) for op in res["operations"] if op["op"] == "beta")

### -------------------------------------------------------------------------
### The stored-basis case: M(Z/3,1) ⊔ M(Z/3,1)
### -------------------------------------------------------------------------

function two_moore(p = 3)
  M = moore_space(p)
  F = disjoint_union(M, M)
  nv = n_vertices(M)
  comp(z) = (cs = unique(maximum(f) < nv ? 1 : 2 for f in keys(z)); length(cs) == 1 || error("mixed class"); cs[1])
  own = own_basis(F, p)
  x = Dict(comp(z) => z for z in reps_of(own, 1))
  w = Dict(c => bockstein(F, 1, x[c], p) for c in 1:2)
  ones = [Dict([v] => 1 for v in (c == 1 ? (0:nv-1) : (nv:2nv-1))) for c in 1:2]
  reps = [ones, [x[2], lincomb(p, (2, x[1]))], [w[1], lincomb(p, (1, w[1]), (1, w[2]))]]
  labels = [["1_a", "1_b"], ["x1_2", "x1_1"], ["w_1", "w_12"]]
  F, reps, labels
end

### -------------------------------------------------------------------------

@testset "odd-p oracle (oracle/odd_oracle.py)" begin

  @testset "Moore spaces: β is an isomorphism on M(Z/p,n) and zero on M(Z/p²,n)" begin
    for p in (3, 5, 7), s in 0:2
      n = 1 + s
      for (q, iso) in ((p, true), (p^2, false))
        res = own_basis(iterated_suspension(moore_space(q), s), p)
        want = zeros(Int, 3 + s); want[1] = 1; want[n+1] = want[n+2] = 1
        @test collect(res["dim_H_Fp"]) == want
        b = betas(res)
        @test all(==("0"), b[0])
        @test any(!=("0"), b[n]) == iso
        @test res["validation"]["bockstein_lift_independent"] == "pass"
      end
      @test collect(own_basis(moore_space(2), p)["dim_H_Fp"]) == [1, 0, 0]   # torsion prime to p is invisible
    end
  end

  @testset "spheres have no non-zero operation" begin
    for p in (3, 5), m in (2, 4, 7)
      res = own_basis(boundary_of_simplex(m), p)
      @test res["n_nonzero_operations"] == 0
      @test collect(res["dim_H_Fp"]) == [d == 0 || d == m - 1 ? 1 : 0 for d in 0:m-1]
    end
  end

  F, reps, labels = two_moore()
  text, rec = make_record(F, "M(Z/3,1) + M(Z/3,1)", 3, reps, labels)
  beta1(res) = [(op["a"]["label"], op["a"]["index"], collect(String, op["coefficients"]))
                for op in res["operations"] if op["op"] == "beta" && op["a"]["degree"] == 1]
  want = [("x1_2", 1, ["2", "1"]), ("x1_1", 2, ["2", "0"])]

  @testset "stored basis: β in the record's coordinates" begin
    code, res, _ = stored(text, rec)
    @test code == 0
    @test res["status"] == "pass" && res["p"] == 3 && collect(res["dim_H_Fp"]) == [2, 2, 2]
    @test beta1(res) == want
    for name in ("facets_sha256", "facet_text_canonical", "representatives_are_cocycles", "representative_count",
                 "representatives_independent", "stored_basis_coordinates", "images_are_cocycles", "bockstein_lift_divisible",
                 "bockstein_lift_independent", "structure_constants_aw")
      @test res["validation"][name] == "pass"
    end
    # the same operations in every face order
    ops = [JSON3.write(stored(text, rec; order = o)[2]["operations"]) for o in ("lex", "revlex", "colex", "revcolex")]
    @test allequal(ops)
    # a representative moved by a coboundary gives the same coordinates
    r2 = copyjson(rec)
    z = Dict(Vector{Int}(t["face"]) => parse(Int, t["coefficient"]) for t in r2["cohomology"][2]["cocycle_representatives"][2])
    z = lincomb(3, (1, z), (1, coboundary(F, 0, Dict([0] => 1), 3)))
    r2["cohomology"][2]["cocycle_representatives"][2] = [Dict("face" => f, "coefficient" => string(z[f])) for f in sort(collect(keys(z)))]
    code, res, _ = stored(text, r2)
    @test code == 0 && beta1(res) == want
    # a zero term is accepted
    r3 = copyjson(rec)
    terms = r3["cohomology"][2]["cocycle_representatives"][1]
    have = Set(t["face"] for t in terms)
    push!(terms, Dict("face" => first(f for f in faces(F, 1) if f ∉ have), "coefficient" => "0"))
    @test stored(text, r3)[1] == 0
  end

  @testset "fail-closed: $what" for (what, check, txt, mutate!) in [
      ("a wrong facets hash", "facets_sha256", text, r -> (r["complex"]["facets_sha256"] = "0"^64)),
      ("a trailing newline", "facets_sha256", text * "\n", identity),
      ("coefficients F_2, Z, F_13 or none", "record_coefficients", text, [r -> (r["coefficients"] = c) for c in ("F_2", "Z", "F_13", nothing)]),
      ("a representative that is not a cocycle", "representatives_are_cocycles", text,
       r -> (t = r["cohomology"][2]["cocycle_representatives"]; t[1] = t[1][1:1])),
      ("one term scaled", "representatives_are_cocycles", text,
       r -> (t = r["cohomology"][2]["cocycle_representatives"][1][1]; v = mod(parse(Int, t["coefficient"]) + 1, 3); t["coefficient"] = string(v == 0 ? 1 : v))),
      ("dependent representatives", "representatives_independent", text,
       r -> (t = r["cohomology"][3]["cocycle_representatives"]; t[2] = [Dict("face" => u["face"], "coefficient" => string(mod(2parse(Int, u["coefficient"]), 3))) for u in t[1]])),
      ("a coboundary as representative", "representatives_independent", text,
       r -> (b = coboundary(F, 0, Dict([3] => 1), 3);
             r["cohomology"][2]["cocycle_representatives"][1] = [Dict("face" => f, "coefficient" => string(b[f])) for f in sort(collect(keys(b)))])),
      ("too few representatives", "representative_count", text,
       r -> (b = r["cohomology"][2]; b["basis_labels"] = b["basis_labels"][1:1]; b["cocycle_representatives"] = b["cocycle_representatives"][1:1];
             r["structure_constants"] = []; r["structure_constants_complete"] = false)),
      ("a coefficient 3, -1, 01 or a number", "representative_coefficients", text,
       [r -> (r["cohomology"][2]["cocycle_representatives"][1][1]["coefficient"] = c) for c in ("3", "-1", "01", 1)]),
      ("a face not in the complex", "representative_faces", text, r -> (r["cohomology"][2]["cocycle_representatives"][1][1]["face"] = [0, 30])),
      ("a wrong structure constant", "structure_constants_aw", text,
       r -> push!(r["structure_constants"], Dict("a" => Dict("degree" => 1, "index" => 1, "label" => "x1_2"),
                                                 "b" => Dict("degree" => 1, "index" => 2, "label" => "x1_1"),
                                                 "product_degree" => 2, "coefficients" => ["1", "0"]))),
      ("a structure constant that is not a residue", "structure_constants_shape", text,
       r -> push!(r["structure_constants"], Dict("a" => Dict("degree" => 1, "index" => 1, "label" => "x1_2"),
                                                 "b" => Dict("degree" => 1, "index" => 2, "label" => "x1_1"),
                                                 "product_degree" => 2, "coefficients" => ["1", "3"])))]
    for m! in (mutate! isa Vector ? mutate! : [mutate!])
      r = copyjson(rec)
      m!(r)
      code, fail, out = stored(txt, r)
      @test code == 2
      @test !isfile(out)
      @test fail !== nothing && fail["failed_check"] == check && fail["validation"][check] == "fail"
    end
  end

  @testset "fail-closed: a stored p-th power that is not P^k (S² × S⁴)" begin
    # P¹ a = 0 for a in H²(S² × S⁴; F_3); a record claiming a·a = b and b·a = ab says a³ ≠ 0.
    G = product(boundary_of_simplex(3), boundary_of_simplex(5))
    own = own_basis(G, 3)
    @test collect(own["dim_H_Fp"]) == [1, 0, 1, 0, 1, 0, 1]
    labs = [collect(String, l) for l in own["basis_labels"]]
    sreps = [reps_of(own, d) for d in 0:6]
    _, r = make_record(G, "S^2 x S^4", 3, sreps, labs; products = false)
    sc(a, b, c) = Dict("a" => Dict("degree" => a, "index" => 1, "label" => labs[a+1][1]),
                       "b" => Dict("degree" => b, "index" => 1, "label" => labs[b+1][1]), "product_degree" => a + b, "coefficients" => [c])
    gtext = canonical_text(G)
    good = copyjson(r); good["structure_constants"] = [sc(2, 2, "0")]; good["structure_constants_complete"] = false
    code, res, _ = stored(gtext, good)
    @test code == 0 && res["validation"]["p_top_equals_stored_power"] == "pass"
    bad = copyjson(r); bad["structure_constants"] = [sc(2, 2, "1"), sc(4, 2, "1")]; bad["structure_constants_complete"] = false
    code, fail, out = stored(gtext, bad)
    @test code == 2 && !isfile(out) && fail["failed_check"] == "p_top_equals_stored_power"
  end

  @testset "command line: single, batch and own-basis modes" begin
    tmp = mktempdir()
    cache, records, out = (mkpath(joinpath(tmp, d)) for d in ("cache", "records", "out"))
    bad = copyjson(rec); bad["complex"]["facets_sha256"] = "f"^64
    for (stem, r) in (("good_00000000", rec), ("bad_11111111", bad))
      write(joinpath(cache, "$stem.txt"), text)
      write(joinpath(records, "$stem.F3.json"), JSON3.write(r))
    end
    write(joinpath(records, "good_00000000.homology.F3.json"), "{}")       # not a ring record: ignored

    single = joinpath(tmp, "single.json")
    code, _, _ = oracle("--facets", joinpath(cache, "good_00000000.txt"), "--record", joinpath(records, "good_00000000.F3.json"), "--out", single)
    @test code == 0
    res = JSON3.read(read(single, String))
    @test res["p"] == 3 && all(k -> haskey(res, k), ("stem", "space", "oracle_version", "operations", "validation", "timings"))
    code, _, _ = oracle("--facets", joinpath(cache, "bad_11111111.txt"), "--record", joinpath(records, "bad_11111111.F3.json"), "--out", joinpath(tmp, "bad.json"))
    @test code == 2 && !isfile(joinpath(tmp, "bad.json"))

    code, _, _ = oracle("--all", "--p", "3", "--cache", cache, "--records", records, "--out", out)
    @test code == 1
    s = JSON3.read(read(joinpath(out, "summary.json"), String))
    @test (s["n_spaces"], s["n_pass"], s["n_failed"]) == (2, 1, 1)
    @test s["failures"][1]["failed_check"] == "facets_sha256"
    @test isfile(joinpath(out, "good_00000000.F3.json")) && isfile(joinpath(out, "bad_11111111.F3.FAILED.json"))

    own = joinpath(tmp, "own.json")
    code, _, _ = oracle("--facets", joinpath(cache, "good_00000000.txt"), "--p", "5", "--out", own)
    @test code == 0
    res = JSON3.read(read(own, String))
    @test (res["basis"], res["p"], collect(res["dim_H_Fp"])) == ("own", 5, [2, 0, 0])
    @test oracle("--facets", joinpath(cache, "good_00000000.txt"), "--out", own)[1] == 2      # own-basis mode needs --p
  end

  @testset "command line: comparison with Steenrod records" begin
    tmp = mktempdir()
    cache, records, out, st = (mkpath(joinpath(tmp, d)) for d in ("cache", "records", "out", "steenrod"))
    stems = ["a_00000000", "b_00000000", "c_00000000", "d_00000000", "e_00000000"]
    for stem in stems
      write(joinpath(cache, "$stem.txt"), text)
      write(joinpath(records, "$stem.F3.json"), JSON3.write(rec))
    end
    code, _, _ = oracle("--all", "--p", "3", "--cache", cache, "--records", records, "--out", out)
    @test code == 0
    for stem in stems[1:4]
      ours = JSON3.read(read(joinpath(out, "$stem.F3.json"), String), Dict{String,Any})
      ops = ours["operations"]
      binding = ours["ring_record"]
      if stem == "b_00000000"         # β → -β: a normalisation slip
        i = findfirst(o -> o["op"] == "beta" && o["a"]["degree"] == 1, ops)
        ops[i]["coefficients"] = ["1", "2"]
      elseif stem == "c_00000000"     # bound to another ring record
        binding["sha256"] = "0"^64
      elseif stem == "d_00000000"     # an entry left out
        ops = filter(o -> !(o["op"] == "beta" && o["a"]["degree"] == 0), ops)
      end
      push!(ops, Dict("op" => "Sq", "k" => 1, "a" => ops[1]["a"], "image_degree" => 2, "coefficients" => ["1", "1"]))   # ignored
      write(joinpath(st, "$stem.F3.steenrod.json"),
            JSON3.write(Dict("schema" => "cohomology-tables/steenrod-record/1", "coefficients" => "F_3", "ring_record" => binding,
                             "status" => "computed", "operations" => ops)))
    end
    cmp = joinpath(tmp, "cmp.json")
    code, _, _ = oracle("--compare", out, "--steenrod", st, "--out", cmp)
    @test code == 1
    c = JSON3.read(read(cmp, String))
    @test Dict(String(k) => v for (k, v) in c["counts"]) == Dict("agree" => 1, "disagree" => 3, "missing" => 1, "oracle_failed" => 0)
    @test Dict(r["stem"] => r["status"] for r in c["stems"]) ==
          Dict("a_00000000" => "agree", "b_00000000" => "disagree", "c_00000000" => "disagree", "d_00000000" => "disagree", "e_00000000" => "missing")
    @test length(first(r for r in c["stems"] if r["stem"] == "b_00000000")["differences"]) == 1
    @test oracle("--compare", out, "--steenrod", st, "--stems", "a_00000000")[1] == 0
  end
end
