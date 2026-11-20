#=
Tests for the Steenrod record builder (src/steenrod_record.jl) and the compute
mode of scripts/export_steenrod.jl.

    julia --project=FpKernel FpKernel/test/test_steenrod_records.jl

runs this file on its own; runtests.jl includes it inside its top-level
testset. Records of complexes built in code come from synthetic ring records
(helpers.jl's `synthetic_record`) and integral homology records written beside
them (`r_homology_dict`), gated in a temporary directory, and the driver runs
in-process on a temporary cache, records directory and output directory.
The catalogue spaces (RP^2, CP^3, HP^2, K3, ...) read cache/canonical/ and
records/, and are skipped with a warning, never silently passed, when the cache
is absent. Everything this file writes goes under mktempdir().
=#

isdefined(Main, :FPKERNEL_TEST_HELPERS) || include(joinpath(@__DIR__, "helpers.jl"))

# A provenance of the right shape for records built here (the driver computes
# the real one; its own tests are below).
const r_PROVENANCE = Dict{String,Any}(
  "generator" => "scripts/export_steenrod.jl", "fpkernel_version" => "1.0.0",
  "git_commit" => "0123456789abcdef0123456789abcdef01234567", "git_dirty" => false,
  "source_sha256" => "ab"^32, "source_files" => ["FpKernel/Project.toml", "scripts/export_steenrod.jl"],
  "julia_version" => "1.12.7", "date" => "2026-11-18")

# The key sets the specification fixes.
const r_KEYS_ODD = sort(["schema", "space", "topological_type", "coefficients", "ring_record", "homology_record",
                         "complex", "vertex_order_convention", "status", "slots", "operations", "zero_by_degree",
                         "wu", "stiefel_whitney", "method", "checks", "provenance", "cost"])
const r_KEYS_2 = sort(vcat(r_KEYS_ODD, "manifold"))
const r_STUB_KEYS = ["coefficients", "not_computed_because", "provenance", "ring_record", "schema",
                     "space", "status"]
const r_INSTABILITY = Dict(2 => "Sq^k x = 0 for k > |x|", 3 => "P^k x = 0 for 2k > |x|",
                           5 => "P^k x = 0 for 2k > |x|", 7 => "P^k x = 0 for 2k > |x|",
                           11 => "P^k x = 0 for 2k > |x|")

# The record checks, by name (written out here, not read from the package: at p = 2
# checks 1 to 9, 15 and 16), and the texts of method.checks and method.P.independence
# (Stage 4 specification, as Amendment A words them).
const r_CHECKS = Dict(2 => sort(["sq_top_equals_square", "sq1_equals_bockstein", "sq1_rank_matches_torsion",
                                 "adem_sq1_sq1", "adem_sq1_sq2", "adem_sq2_sq2", "cartan",
                                 "sw_top_equals_euler_char", "w1_zero_iff_orientable",
                                 "wu_definition", "sw_equals_sq_of_wu"]),
                      3 => sort(["beta_rank_matches_torsion", "beta_beta_zero", "beta_derivation",
                                 "p_top_equals_power", "cartan_p1"]))
r_check_names(p) = r_CHECKS[p == 2 ? 2 : 3]
const r_METHOD_CHECKS = Dict(
  "products_complete" => "cup products are read from the ring record's structure_constants (complete; a pair it " *
                         "omits has product 0); the gate's check 4 has verified every pair against FpKernel's own " *
                         "Alexander-Whitney products",
  "products_computed" => "the ring record stores no structure constants (structure_constants_complete is false), " *
                         "so the cup products the checks need are computed by FpKernel: the Alexander-Whitney " *
                         "product of the stored representatives, in stored-basis coordinates",
  "homology" => "invariant factors and orientability are read from the homology record (homology_record)",
  "definitions" => "docs/STEENROD.md, section Checks",
  "statuses" => "pass: at least one substantive instance was compared and none failed; fail: some instance " *
                "failed; not_applicable: no instance failed and none was substantive (none could be made to fail " *
                "by the record's own operations, wu or stiefel_whitney), or the check's precondition does not hold")
const r_P_INDEPENDENCE =
  "At odd p there is no second evaluation route: the chains are FpKernel's own construction, and ComCH's " *
  "tables only cross-check it in the tests. So the correctness of P^k rests on the tests in " *
  "FpKernel/test/test_powers.jl (P^1 y = y^3 on CP^3; P^1 an isomorphism H^4 -> H^8 on HP^2; the " *
  "suspensions of CP^3 and HP^2 and the double suspension of CP^3, which fixed the sign) and, where one " *
  "applies, on the mathematical checks (the checks field)."

r_keys(d) = sort!([String(k) for k in keys(d)])

"""
An integral homology record, in the shape src/records.jl writes it, for the
complex K of the ring record `ring` (its `complex` block and `space` copied):
free ranks from the Betti numbers over the prime 1000003 (far above any torsion
here) and the torsion summands `torsion`, (degree, order) pairs, stated per
complex.
"""
function r_homology_dict(K, ring::Dict, torsion = Tuple{Int,Int}[])
  free = betti_numbers(K, 1_000_003)
  hom = map(0:dimension(K)) do d
    ts = sort([m for (e, m) in torsion if e == d])
    r = free[d + 1]
    parts = vcat(r == 0 ? String[] : [r == 1 ? "Z" : "Z^$r"], ["Z/$m" for m in ts])
    Dict{String,Any}("degree" => d, "group" => isempty(parts) ? "0" : join(parts, " + "),
                     "invariant_factors" => vcat(fill("0", r), string.(ts)), "torsion" => string.(ts),
                     "rank" => r, "basis_labels" => ["a$(d)_$i" for i in 1:(r + length(ts))])
  end
  return Dict{String,Any}("schema" => HOMOLOGY_RECORD_SCHEMA, "space" => ring["space"], "coefficients" => "Z",
                          "complex" => deepcopy(ring["complex"]), "homology" => hom, "ranks" => free)
end

"""
Gate a synthetic ring record of K over F_p, written as <dir>/<stem>.F<p>.json,
with its integral homology record <dir>/<stem>.homology.Z.json beside it.
"""
function r_gate_synthetic(K, p; space = "synthetic", dir = mktempdir(), seed = 1, torsion = Tuple{Int,Int}[])
  rec = synthetic_record(K, p; seed = seed)
  rec["space"] = space
  stem = record_stem(space)
  path = joinpath(dir, "$stem.F$p.json")
  write(path, json_string(rec))
  write(homology_record_path(dir, stem, "Z"), json_string(r_homology_dict(K, rec, torsion)))
  g = gate(prepare_text(canonical_text(K); label = "$stem.txt"), path, p; stem = stem, space = space)
  return g, path
end

"""
The slot ledger the specification prescribes for dimension D at the prime p,
written out independently of the builder: (op, k, degree, image_degree, status).
"""
function r_expected_slots(D, p)
  out = Any[]
  if p == 2
    for k in 1:20, n in 0:20
      n + k <= D && push!(out, ("Sq", k, n, n + k, k > n ? "zero_by_degree" : "computed"))
    end
  else
    for n in 0:20
      n + 1 <= D && push!(out, ("beta", nothing, n, n + 1, "computed"))
    end
    for k in 1:20, n in 0:20
      m = n + 2k * (p - 1)
      m <= D && push!(out, ("P", k, n, m, 2k > n ? "zero_by_degree" : "computed"))
    end
  end
  return out
end

"""
Every structural rule of the specification on the record `r` built from the
gate result `g`: the exact key set, the ring_record binding and the copied
blocks, the slot ledger (complete, in order, reasons), the operations (one per
source class of every computed slot, in order, zero images included, `[]` for a
zero target, residue strings, equal to the operation's own matrix), the
zero_by_degree rules, the manifold / Wu / Stiefel–Whitney fields, the method
and its chains. Returns nothing; every check is a @test.
"""
function r_check_record(r::Dict, g::GateResult, p::Int)
  S, rr = g.cohomology, g.record
  D = dimension(S.K)
  raw = plain(JSON3.read(read(rr.path)))
  @test r_keys(r) == (p == 2 ? r_KEYS_2 : r_KEYS_ODD)
  @test r["schema"] == STEENROD_RECORD_SCHEMA == "cohomology-tables/steenrod-record/1"
  @test r["space"] == raw["space"] && r["topological_type"] == raw["topological_type"]
  @test r["coefficients"] == raw["coefficients"] == "F_$p"
  # the binding: the name and the SHA-256 of the ring record's bytes
  @test r["ring_record"] == Dict("file" => "$(g.stem).F$p.json", "sha256" => file_sha256(rr.path))
  @test basename(rr.path) == "$(g.stem).F$p.json"
  # copied verbatim from the ring record
  @test r["complex"] == raw["complex"] && r_keys(r["complex"]) == collect(FpKernel.COMPLEX_KEYS)
  @test r["vertex_order_convention"] == raw["vertex_order_convention"]
  @test r["status"] == "computed"
  # the homology record: beside the ring record, of the same complex and space, bound by its bytes
  hpath = homology_record_path(dirname(rr.path), g.stem, "Z")
  @test r["homology_record"] == Dict("file" => "$(g.stem).homology.Z.json", "sha256" => file_sha256(hpath))
  hraw = plain(JSON3.read(read(hpath)))
  @test hraw["complex"] == raw["complex"] && hraw["space"] == raw["space"] && hraw["coefficients"] == "Z"
  # the checks: exactly the names for p, none failing here, as the record's content gives them
  @test r_keys(r["checks"]) == r_check_names(p)
  @test all(v -> v in ("pass", "not_applicable"), values(r["checks"]))
  @test r["checks"] == steenrod_checks(r, S, rr, read_homology_record(hpath))
  @test r["provenance"] == r_PROVENANCE
  @test r_keys(r["cost"]) == ["wall_ms"] && r["cost"]["wall_ms"] isa Int && r["cost"]["wall_ms"] >= 0

  # the slot ledger: complete and in the specified order
  @test [(s["op"], s["k"], s["degree"], s["image_degree"], s["status"]) for s in r["slots"]] ==
        r_expected_slots(D, p)
  for s in r["slots"]
    if s["status"] == "zero_by_degree"
      @test r_keys(s) == ["degree", "image_degree", "k", "op", "reason", "status"]
      @test s["reason"] == "instability: " * r_INSTABILITY[p]
    else
      @test r_keys(s) == ["degree", "image_degree", "k", "op", "status"]
    end
  end

  # operations: one per source class of every computed slot, in slot order and
  # then by index, zero images included
  @test [(e["op"], e["k"], e["a"]["degree"], e["a"]["index"]) for e in r["operations"]] ==
        [(s["op"], s["k"], s["degree"], i) for s in r["slots"] if s["status"] == "computed"
         for i in 1:n_classes(S, s["degree"])]
  for e in r["operations"]
    n, m, i = e["a"]["degree"], e["image_degree"], e["a"]["index"]
    @test r_keys(e) == ["a", "coefficients", "image_degree", "k", "op"]
    @test r_keys(e["a"]) == ["degree", "index", "label"]
    @test e["a"]["label"] == raw["cohomology"][n + 1]["basis_labels"][i]
    @test length(e["coefficients"]) == n_classes(S, m)        # [] when H^m = 0
    @test all(c -> c isa String && c in string.(0:(p - 1)), e["coefficients"])
    M = e["op"] == "Sq" ? sq_matrix(S, e["k"], n) :
        e["op"] == "beta" ? bockstein_matrix(S, n) : power_matrix(S, e["k"], n)
    @test e["coefficients"] == string.(M[:, i])
  end

  # the rules that apply, in order
  rules = Any[]
  any(s -> s["status"] == "zero_by_degree", r["slots"]) &&
    push!(rules, Dict("rule" => "instability", "statement" => r_INSTABILITY[p]))
  push!(rules, Dict("rule" => "dimension",
                    "statement" => "an operation whose image degree exceeds the dimension D = $D is " *
                                   "zero; such operations are not listed in slots"))
  p > 2 && D < 2p &&
    push!(rules, Dict("rule" => "reduced_powers_vanish",
                      "statement" => "every P^k vanishes on this complex for degree reasons: a nonzero " *
                                     "P^k needs 2k <= n and n + 2k(p-1) <= D, hence D >= 2p; here D = $D"))
  @test r["zero_by_degree"] == rules

  # manifold, Wu and Stiefel–Whitney
  if p == 2
    dec = closed_manifold(S.K)
    @test r["manifold"]["closed"] == dec.closed && r["manifold"]["criterion"] == MANIFOLD_CRITERION
    if dec.closed
      @test r_keys(r["manifold"]) == ["closed", "criterion"]
      # Wu and SW again, with the squares evaluated by the May–Steenrod chains
      # (powers.jl), a different route from the record's sq_matrix
      sqm = (k, m) -> power_matrix(S, k, m)
      v = wu_classes(S, sqm; decision = dec)
      w = stiefel_whitney(S, sqm, v; decision = dec)
      @test r["wu"] == [Dict("degree" => d, "coefficients" => string.(v[d + 1])) for d in 0:D]
      @test r["stiefel_whitney"] == [Dict("degree" => d, "coefficients" => string.(w[d + 1])) for d in 0:D]
      @test all(x -> length(x["coefficients"]) == n_classes(S, x["degree"]), r["wu"])
    else
      @test r_keys(r["manifold"]) == ["closed", "criterion", "failed"] && r["manifold"]["failed"] == dec.failed
      @test !isempty(dec.failed)
      @test r["wu"] == "not_applicable" && r["stiefel_whitney"] == "not_applicable"
    end
    @test r_keys(r["method"]) == ["Sq", "checks", "stiefel_whitney", "wu"]
  else
    @test r["wu"] == "not_applicable" && r["stiefel_whitney"] == "not_applicable"
    @test r_keys(r["method"]) == ["P", "beta", "checks"]
    P = r["method"]["P"]
    @test r_keys(P) == ["chains", "construction", "formula", "independence", "koszul_sign", "references"]
    @test P["construction"] == "built natively by FpKernel (src/maysteenrod.jl); equal term for term " *
                               "to ComCH's reference tables in data/steenrod_chains/ (ComCH commit " *
                               "e38bb8a63e75eb6f41381d8a49d614148d117cdb), which nothing reads at run time"
    @test startswith(P["koszul_sign"], "(-1)^(n p (p-1)/2)") && KOSZUL_DEFAULT
    @test P["independence"] == r_P_INDEPENDENCE
    @test any(occursin("Forum Math. 33 (2021) 1507-1526", x) for x in P["references"]) &&
          any(occursin("arXiv:2105.08025", x) for x in P["references"])
    # one chain per computed P slot whose source and target groups are both non-zero
    @test [(c["k"], c["n"]) for c in P["chains"]] ==
          [(s["k"], s["degree"]) for s in r["slots"] if s["op"] == "P" && s["status"] == "computed" &&
           n_classes(S, s["degree"]) > 0 && n_classes(S, s["image_degree"]) > 0]
    for c in P["chains"]
      ch = steenrod_chain(p, c["k"], c["n"])
      @test c == Dict("k" => ch.k, "n" => ch.n, "N" => ch.N, "terms" => length(ch.terms),
                      "terms_sha256" => chain_terms_sha256(ch))
    end
  end
  # method.checks: the texts of the specification, products by structure_constants_complete
  @test r["method"]["checks"] ==
        Dict("products" => r_METHOD_CHECKS[rr.structure_constants_complete ? "products_complete" : "products_computed"],
             "homology" => r_METHOD_CHECKS["homology"], "definitions" => r_METHOD_CHECKS["definitions"],
             "statuses" => r_METHOD_CHECKS["statuses"])
  # the text reads back as the same object
  @test plain(JSON3.read(json_string(r))) == r
  return nothing
end

"Mask the two fields a re-run may change: provenance.date and cost.wall_ms."
r_mask(s) = replace(replace(s, r"\"date\": \"[0-9]{4}-[0-9]{2}-[0-9]{2}\"" => "\"date\": \"D\""),
                    r"\"wall_ms\": [0-9]+" => "\"wall_ms\": 0")

const r_RECORD_NAME = r"^[A-Za-z0-9_]+\.F(2|3|5|7|11)\.steenrod\.json$"

@testset "Steenrod records (steenrod_record.jl, export_steenrod.jl)" begin

  @testset "records of complexes built in code" begin
    @test steenrod_record_path("d", "RP_2_28dc0cdb", 3) == joinpath("d", "RP_2_28dc0cdb.F3.steenrod.json")
    cases = [("RP^2 (Kuehnel)", builtin("RP^2 (Kuehnel)"), (2, 3)),
             ("RP^3 (Kuehnel)", builtin("RP^3 (Kuehnel)"), (2, 3)),
             ("T^2 (7 vertices)", builtin("T^2 (7 vertices)"), (2, 3, 5)),
             ("S^0", builtin("S^0"), (2, 3)),
             ("point", complex_from_facets([[0]]), (2, 3)),
             ("S^6", complex_from_facets(sphere_facets(6)), (2, 3, 7)),
             # S^2 and a disjoint 6-simplex: H^2 = F_p but H^6 = 0, with D = 6
             ("S^2 + simplex", complex_from_facets(vcat(sphere_facets(2), [collect(4:10)])), (2, 3))]
    torsion = Dict("RP^2 (Kuehnel)" => [(1, 2)], "RP^3 (Kuehnel)" => [(1, 2)])   # H_1 = Z/2
    recs = Dict{Tuple{String,Int},Dict{String,Any}}()
    for (name, K, ps) in cases, p in ps
      g, _ = r_gate_synthetic(K, p; space = name, torsion = get(torsion, name, Tuple{Int,Int}[]))
      @test passed(g)
      r = steenrod_record(g, p; provenance = r_PROVENANCE)
      r_check_record(r, g, p)
      recs[(name, p)] = r
    end
    nonzero(r) = [(e["op"], e["k"], e["a"]["degree"], e["coefficients"]) for e in r["operations"]
                  if any(!=("0"), e["coefficients"])]
    # RP^2: Sq^1 x = x^2; v = 1 + x, w = 1 + x + x^2; at p = 3, H^* = F_3 in degree 0 only,
    # so the one computed slot with a source (beta on H^0) has the image [] (H^1 = 0)
    r = recs[("RP^2 (Kuehnel)", 2)]
    @test r["operations"] == [Dict("op" => "Sq", "k" => 1, "image_degree" => 2, "coefficients" => ["1"],
                                   "a" => Dict("degree" => 1, "index" => 1, "label" => "c1_1"))]
    @test [x["coefficients"] for x in r["wu"]] == [["1"], ["1"], ["0"]]
    @test [x["coefficients"] for x in r["stiefel_whitney"]] == [["1"], ["1"], ["1"]]
    @test r["checks"] == Dict("sq_top_equals_square" => "pass", "sq1_equals_bockstein" => "pass",
                              "sq1_rank_matches_torsion" => "pass", "adem_sq1_sq1" => "not_applicable",
                              "adem_sq1_sq2" => "not_applicable", "adem_sq2_sq2" => "not_applicable",
                              "cartan" => "not_applicable", "sw_top_equals_euler_char" => "pass",
                              "w1_zero_iff_orientable" => "pass", "wu_definition" => "pass",
                              "sw_equals_sq_of_wu" => "pass")
    @test all(==("not_applicable"), values(recs[("RP^2 (Kuehnel)", 3)]["checks"]))   # H^* = F_3 in degree 0
    r = recs[("RP^2 (Kuehnel)", 3)]
    @test [(s["op"], s["degree"], s["status"]) for s in r["slots"]] == [("beta", 0, "computed"), ("beta", 1, "computed")]
    @test [(e["a"]["degree"], e["coefficients"]) for e in r["operations"]] == [(0, String[])]
    @test [x["rule"] for x in r["zero_by_degree"]] == ["dimension", "reduced_powers_vanish"]
    # RP^3: Sq^1 x = x^2, Sq^1 x^2 = 0; orientable, w = 1
    r = recs[("RP^3 (Kuehnel)", 2)]
    @test nonzero(r) == [("Sq", 1, 1, ["1"])]
    @test [x["coefficients"] for x in r["stiefel_whitney"]] == [["1"], ["0"], ["0"], ["0"]]
    # T^2: every square vanishes, parallelizable; the zero images are listed
    r = recs[("T^2 (7 vertices)", 2)]
    @test length(r["operations"]) == 2 && isempty(nonzero(r))
    @test [x["coefficients"] for x in r["wu"]] == [["1"], ["0", "0"], ["0"]]
    @test [x["coefficients"] for x in r["stiefel_whitney"]] == [["1"], ["0", "0"], ["0"]]
    @test isempty(nonzero(recs[("T^2 (7 vertices)", 3)])) && isempty(nonzero(recs[("T^2 (7 vertices)", 5)]))
    # S^0 is not connected, so not a closed manifold; the point is one (v = w = 1)
    r = recs[("S^0", 2)]
    @test r["slots"] == [] && r["operations"] == [] && r["wu"] == "not_applicable"
    @test r["manifold"]["failed"] == "not connected: K has 2 connected components (vertices 0 and 1 lie in different ones)"
    r = recs[("point", 2)]
    @test r["manifold"]["closed"] && r["wu"] == r["stiefel_whitney"] ==
          [Dict("degree" => 0, "coefficients" => ["1"])]
    @test [x["rule"] for x in r["zero_by_degree"]] == ["dimension"]
    @test [x["rule"] for x in recs[("point", 3)]["zero_by_degree"]] == ["dimension", "reduced_powers_vanish"]
    # S^6 at p = 3: P^1 on H^2 is a computed slot with a zero source (no entries,
    # no chain), and D = 6 = 2p, so reduced_powers_vanish does not apply
    r = recs[("S^6", 3)]
    @test ("P", 1, 2, "computed") in [(s["op"], s["k"], s["degree"], s["status"]) for s in r["slots"]]
    @test !any(e -> e["op"] == "P", r["operations"]) && r["method"]["P"]["chains"] == []
    @test [x["rule"] for x in r["zero_by_degree"]] == ["instability", "dimension"]
    @test [x["rule"] for x in recs[("S^6", 7)]["zero_by_degree"]] == ["dimension", "reduced_powers_vanish"]
    @test recs[("S^6", 2)]["manifold"]["closed"]
    # P^1 on H^2 of S^2 + a 6-simplex: a non-zero source and a zero target, so
    # an entry with [] and no chain (a chain is listed only when both are non-zero)
    r = recs[("S^2 + simplex", 3)]
    @test [(e["op"], e["k"], e["a"]["degree"], e["coefficients"]) for e in r["operations"] if e["op"] == "P"] ==
          [("P", 1, 2, String[])]
    @test r["method"]["P"]["chains"] == []
    @test recs[("S^2 + simplex", 2)]["manifold"]["failed"] ==
          "not pure: the facet [0, 1, 2] has dimension 2, but K has dimension 6"
    # a record is a function of its inputs: the same text again, but for cost
    g, _ = r_gate_synthetic(builtin("RP^3 (Kuehnel)"), 2; space = "RP^3 (Kuehnel)", torsion = [(1, 2)])
    a = json_string(steenrod_record(g, 2; provenance = r_PROVENANCE))
    @test r_mask(a) == r_mask(json_string(recs[("RP^3 (Kuehnel)", 2)])) && occursin("\"wall_ms\": ", a)
  end

  @testset "the builder refuses what it cannot vouch for" begin
    K = builtin("T^2 (7 vertices)")
    g, path = r_gate_synthetic(K, 3; space = "torus")
    @test passed(g)
    # a pair whose gate failed: a changed structure constant
    rec = synthetic_record(K, 3)
    rec["space"] = "torus"
    x = first(e for e in rec["structure_constants"] if e["a"]["degree"] == 1 && e["b"]["degree"] == 1)
    x["coefficients"] = [string(mod(parse(Int, x["coefficients"][1]) + 1, 3))]
    dir = mktempdir()
    bad = joinpath(dir, "$(record_stem("torus")).F3.json")
    write(bad, json_string(rec))
    gb = gate(prepare_text(canonical_text(K)), bad, 3; stem = record_stem("torus"), space = "torus")
    @test !passed(gb)
    err = try steenrod_record(gb, 3; provenance = r_PROVENANCE); nothing catch e; e end
    @test err isa ArgumentError && occursin("the gate did not pass", err.msg)
    # p must be the gate's
    @test_throws ArgumentError steenrod_record(g, 5; provenance = r_PROVENANCE)
    # the gate result must carry the stem, and the record must be <stem>.F<p>.json
    g0 = gate(prepare_text(canonical_text(K)), path, 3)
    @test passed(g0) && isempty(g0.stem)
    @test_throws ArgumentError steenrod_record(g0, 3; provenance = r_PROVENANCE)
    g1 = gate(prepare_text(canonical_text(K)), path, 3; stem = "other_00000000")
    err = try steenrod_record(g1, 3; provenance = r_PROVENANCE); nothing catch e; e end
    @test err isa ArgumentError && occursin("not other_00000000.F3.json", err.msg)
    # provenance: exactly the keys, of the right shapes
    for (what, forge!) in ["a key missing" => d -> delete!(d, "date"),
                           "an extra key" => d -> (d["host"] = "x"),
                           "git_dirty not a Bool" => d -> (d["git_dirty"] = "false"),
                           "a short commit" => d -> (d["git_commit"] = "0123abc"),
                           "an uppercase source_sha256" => d -> (d["source_sha256"] = "AB"^32),
                           "unsorted source files" => d -> (d["source_files"] = reverse(d["source_files"])),
                           "a date with a time" => d -> (d["date"] = "2026-11-18T00:00"),
                           "an empty version" => d -> (d["fpkernel_version"] = "")]
      d = deepcopy(r_PROVENANCE)
      forge!(d)
      @test_throws ArgumentError steenrod_record(g, 3; provenance = d)
      @test_throws ArgumentError heavy_stub_record("PG64", 3; provenance = d)
    end
    prov = deepcopy(r_PROVENANCE); prov["git_commit"] = "unknown"
    @test steenrod_record(g, 3; provenance = prov)["provenance"]["git_commit"] == "unknown"
    # the homology record: <stem>.homology.Z.json beside the ring record, over Z, with the
    # ring record's complex block and space; otherwise the pair gets no record
    hpath = homology_record_path(dirname(path), record_stem("torus"), "Z")
    good = read(hpath)
    for (forge!, msg) in [nothing => "is missing",
                          (d -> (d["space"] = "other")) => "is for the space \"other\"",
                          (d -> (d["complex"]["facets_sha256"] = "0"^64)) => "describes another complex: its " *
                                                                             "complex block differs from the ring " *
                                                                             "record's in facets_sha256",
                          (d -> (d["complex"]["f_vector"][1] += 1)) => "differs from the ring record's in f_vector",
                          (d -> delete!(d["complex"], "canonicalization")) => "in canonicalization",
                          (d -> (d["coefficients"] = "Q")) => "has coefficients \"Q\", not \"Z\"",
                          (d -> delete!(d, "homology")) => "does not read"]
      if isnothing(forge!)
        rm(hpath)
      else
        d = plain(JSON3.read(good))
        forge!(d)
        write(hpath, json_string(d))
      end
      err = try steenrod_record(g, 3; provenance = r_PROVENANCE); nothing catch e; e end
      @test err isa ArgumentError && occursin(msg, err.msg)
      write(hpath, good)
    end
    # a repeated key is refused: JSON3 keeps both and reads the last
    write(hpath, replace(String(copy(good)), "\"space\": " => "\"space\": \"torus\",\n  \"space\": "; count = 1))
    err = try steenrod_record(g, 3; provenance = r_PROVENANCE); nothing catch e; e end
    @test err isa ArgumentError && occursin("repeats the key \"space\"", err.msg)
    write(hpath, good)
    @test steenrod_record(g, 3; provenance = r_PROVENANCE)["homology_record"] ==
          Dict("file" => "$(record_stem("torus")).homology.Z.json", "sha256" => file_sha256(hpath))
    # the details of the checks, when asked for, are those the record states
    details = RecordCheck[]
    r = steenrod_record(g, 3; provenance = r_PROVENANCE, details = details)
    @test [c.name for c in details] == ["beta_rank_matches_torsion", "beta_beta_zero", "beta_derivation",
                                        "p_top_equals_power", "cartan_p1"]
    @test r["checks"] == Dict(c.name => c.status for c in details)
    # the ring_record binding is to the bytes the gate read: a ring record
    # changed on disk since then is refused
    r = steenrod_record(g, 3; provenance = r_PROVENANCE)
    @test r["ring_record"]["sha256"] == file_sha256(path) == g.record.sha256
    write(path, read(path, String) * " ")
    err = try steenrod_record(g, 3; provenance = r_PROVENANCE); nothing catch e; e end
    @test err isa ArgumentError && occursin("has changed since the gate read it", err.msg)
  end

  @testset "a heavy stub, exactly" begin
    stub = heavy_stub_record("PG64", 3; provenance = r_PROVENANCE)
    @test r_keys(stub) == r_STUB_KEYS
    expected = """
    {
      "coefficients": "F_3",
      "not_computed_because": "no ring record: the catalogue marks PG64 heavy (its cohomology ring was measured not to finish), so there is no stored basis to express operations in",
      "provenance": {
        "date": "2026-11-18",
        "fpkernel_version": "1.0.0",
        "generator": "scripts/export_steenrod.jl",
        "git_commit": "0123456789abcdef0123456789abcdef01234567",
        "git_dirty": false,
        "julia_version": "1.12.7",
        "source_files": ["FpKernel/Project.toml", "scripts/export_steenrod.jl"],
        "source_sha256": "$("ab"^32)"
      },
      "ring_record": null,
      "schema": "cohomology-tables/steenrod-record/1",
      "space": "PG64",
      "status": "not computed"
    }
    """
    @test json_string(stub) == expected
    @test heavy_stub_record("Hom_C5_K5", 11; provenance = r_PROVENANCE)["coefficients"] == "F_11"
    @test_throws ArgumentError heavy_stub_record("", 3; provenance = r_PROVENANCE)
    @test_throws ArgumentError heavy_stub_record("PG64", 4; provenance = r_PROVENANCE)
  end

  @testset "the API reference lists every field of RingRecord and HomologyRecord" begin
    # the homology binding reads RingRecord.path and HomologyRecord's space,
    # coefficients, dimension and facets_sha256: the module docstring (FpKernel.jl,
    # section Records) must name every field, in the list after the type's name
    src = read(joinpath(REPO, "FpKernel", "src", "FpKernel.jl"), String)
    for T in (RingRecord, HomologyRecord)
      at = findfirst("→ `$(nameof(T))` (", src)
      @test !isnothing(at)
      isnothing(at) && continue
      depth, j = 1, last(at)
      while depth > 0
        j = nextind(src, j)
        src[j] == '(' && (depth += 1)
        src[j] == ')' && (depth -= 1)
      end
      list = src[nextind(src, last(at)):prevind(src, j)]
      absent = [f for f in fieldnames(T) if !occursin("`$f`", list) && !occursin("`$f::", list)]
      @test isempty(absent)
      isempty(absent) || @info "fields of $T that FpKernel.jl's docstring does not list" absent
    end
  end

  @testset "oracle/README.md says of odd p what method.P.independence says" begin
    # The oracle covers p = 2 only. For odd p its README names the evidence that the records'
    # method.P.independence names, test_powers.jl's tests first and the checks where one
    # applies, word for word (Markdown's backticks and line breaks aside), in its paragraph on p
    paras = [strip(replace(replace(x, '`' => ""), r"\s+" => " "))
             for x in split(read(joinpath(REPO, "oracle", "README.md"), String), r"\n[ \t]*\n")]
    odd = [x for x in paras if startswith(x, "The oracle covers p = 2 only.")]
    @test length(odd) == 1
    at = findfirst("FpKernel/test/test_powers.jl (", r_P_INDEPENDENCE)
    evidence = r_P_INDEPENDENCE[first(at):findnext(')', r_P_INDEPENDENCE, last(at))]
    @test endswith(evidence, "which fixed the sign)")
    @test occursin("the correctness of P^k rests on the tests in $evidence and, where one applies, on the " *
                   "mathematical checks in the records (their checks field), not on this oracle", join(odd, " "))
  end

  @testset "records of catalogue spaces (cache/canonical, records/)" begin
    index = joinpath(CACHE, "index.tsv")
    if isfile(index) && isdir(RECORDS)
      hdr = split(readline(index), '\t')
      col(n) = findfirst(==(n), hdr)
      rows = [split(l, '\t') for l in readlines(index)[2:end] if !isempty(l)]
      tables = joinpath(REPO, "data", "steenrod_chains", "index.json")
      table_sha = isfile(tables) ?
        Dict((t[:p], t[:k], t[:n]) => String(t[:terms_sha256]) for t in JSON3.read(read(tables))[:tables]) :
        nothing
      isnothing(table_sha) && @warn "data/steenrod_chains/index.json not found: SKIPPING the comparison " *
                                    "of method.P.chains with ComCH's reference tables"
      got = Dict{Tuple{String,Int},Dict{String,Any}}()
      for (space, ps) in (("RP^2", (2, 3)), ("CP^3", (2, 3, 5)), ("HP^2", (2, 3)), ("K3", (2,)),
                          ("M(Z/3,1)", (2, 3)), ("S^0", (2,)), ("point", (2,)))
        row = findfirst(r -> r[col("space")] == space, rows)
        @test !isnothing(row)
        isnothing(row) && continue
        stem = String(rows[row][col("stem")])
        P = prepare_complex(joinpath(CACHE, "$stem.txt"))
        for p in ps
          g = gate(P, ring_record_path(RECORDS, stem, p), p; stem = stem, space = space,
                   expected_sha = rows[row][col("facets_sha256")])
          @test passed(g)
          passed(g) || continue
          r = steenrod_record(g, p; provenance = r_PROVENANCE)
          r_check_record(r, g, p)
          got[(space, p)] = r
        end
      end
      nonzero(r) = [(e["op"], e["k"], e["a"]["degree"], e["coefficients"]) for e in r["operations"]
                    if any(!=("0"), e["coefficients"])]
      @test length(got) == 12
      if length(got) == 12
        # RP^2: Sq^1 x = x^2, w = 1 + x + x^2
        @test nonzero(got[("RP^2", 2)]) == [("Sq", 1, 1, ["1"])]
        @test [x["coefficients"] for x in got[("RP^2", 2)]["stiefel_whitney"]] == [["1"], ["1"], ["1"]]
        # CP^3: Sq^2 y = y^2, Sq^2 y^2 = 0 (C(2,1) = 2); P^1 y = y^3 at p = 3; w = (1+y)^4 = 1
        @test nonzero(got[("CP^3", 2)]) == [("Sq", 2, 2, ["1"])]
        @test nonzero(got[("CP^3", 3)]) == [("P", 1, 2, ["1"])]
        @test got[("CP^3", 3)]["method"]["P"]["chains"] ==
              [Dict("k" => 1, "n" => 2, "N" => 6, "terms" => 1,
                    "terms_sha256" => "29907dde4d61bc88a1cdce30cdb61637d1837c9a56d9094be6341dce9f5c43dc")]
        @test [x["rule"] for x in got[("CP^3", 5)]["zero_by_degree"]] == ["dimension", "reduced_powers_vanish"]
        @test [x["coefficients"] for x in got[("CP^3", 2)]["stiefel_whitney"]] ==
              [["1"], [], ["0"], [], ["0"], [], ["0"]]
        # HP^2: Sq^4 u = u^2, w = 1 + u + u^2; P^1 : H^4 -> H^8 is an isomorphism at p = 3
        @test nonzero(got[("HP^2", 2)]) == [("Sq", 4, 4, ["1"])]
        @test [x["coefficients"] for x in got[("HP^2", 2)]["stiefel_whitney"]] ==
              [["1"], [], [], [], ["1"], [], [], [], ["1"]]
        @test nonzero(got[("HP^2", 3)]) == [("P", 1, 4, ["1"])]
        @test [(c["k"], c["n"], c["N"], c["terms"]) for c in got[("HP^2", 3)]["method"]["P"]["chains"]] ==
              [(1, 4, 8, 177)]
        # K3 is spin: Sq^2 = 0 on H^2 and w = 1
        @test isempty(nonzero(got[("K3", 2)])) && length(got[("K3", 2)]["operations"]) == 22 + 22
        @test all(x -> all(==("0"), x["coefficients"]) || x["degree"] == 0, got[("K3", 2)]["stiefel_whitney"])
        # M(Z/3,1): beta is an isomorphism H^1 -> H^2 at p = 3 (its unit depends on
        # the stored basis); not a manifold (an edge in three triangles)
        @test [x[1:3] for x in nonzero(got[("M(Z/3,1)", 3)])] == [("beta", nothing, 1)]
        @test only(nonzero(got[("M(Z/3,1)", 3)]))[4] in (["1"], ["2"])
        @test got[("M(Z/3,1)", 2)]["manifold"]["failed"] == "the 1-face [0, 1] lies in 3 facets, not in exactly two"
        @test got[("S^0", 2)]["wu"] == "not_applicable" && got[("point", 2)]["manifold"]["closed"]
        # the chains are ComCH's, term for term (by their hashes)
        if !isnothing(table_sha)
          for key in (("CP^3", 3), ("HP^2", 3)), c in got[key]["method"]["P"]["chains"]
            @test c["terms_sha256"] == table_sha[(3, c["k"], c["n"])]
          end
        end
      end
    else
      @warn "cache/canonical/index.tsv or records/ not found: SKIPPING the Steenrod records of " *
            "catalogue spaces (run scripts/export_facets.jl in the main environment to create the cache)"
      @test_skip false
    end
  end

  @testset "the driver: provenance" begin
    D = DriverUnderTest
    # the UTC date by integer arithmetic: the epoch, a second before it, leap
    # days, the century rule (2000 is a leap year, 2100 is not)
    for (t, d) in ((0, "1970-01-01"), (-1, "1969-12-31"), (86399, "1970-01-01"), (86400, "1970-01-02"),
                   (951782400, "2000-02-29"), (951868800, "2000-03-01"), (1700000000, "2023-11-14"),
                   (2000000000, "2033-05-18"), (4102444800, "2100-01-01"), (4107456000, "2100-02-28"),
                   (4107542400, "2100-03-01"), (253402300799, "9999-12-31"))
      @test D.utc_date(t) == d
    end
    # source_sha256, recomputed here from the files themselves
    files = D.source_files()
    src = joinpath(REPO, "FpKernel", "src")
    @test files == sort(vcat("FpKernel/Project.toml", "scripts/export_steenrod.jl",
                             ["FpKernel/src/$f" for f in readdir(src) if endswith(f, ".jl") && !startswith(f, ".")]))
    # FpKernel/src/*.jl as a shell glob reads it: a dot-file (an editor's backup .x.jl) or
    # a directory named *.jl is not a source file
    fake = mktempdir()
    mkpath(joinpath(fake, "FpKernel", "src", "dir.jl"))
    mkpath(joinpath(fake, "scripts"))
    for f in ("FpKernel/Project.toml", "scripts/export_steenrod.jl", "FpKernel/src/a.jl", "FpKernel/src/.a.jl",
              "FpKernel/src/.#b.jl", "FpKernel/src/b.txt")
      write(joinpath(fake, f), f)
    end
    @test D.source_files(fake) == ["FpKernel/Project.toml", "FpKernel/src/a.jl", "scripts/export_steenrod.jl"]
    @test "FpKernel/src/steenrod_record.jl" in files && issorted(files)
    text = join(("$f\t$(bytes2hex(open(FpKernel.SHA.sha256, joinpath(REPO, f))))\n" for f in files))
    @test D.source_sha256(files) == bytes2hex(FpKernel.SHA.sha256(text))
    @test_throws ArgumentError D.source_sha256(reverse(files))
    d0 = D.utc_date()
    prov = D.provenance()
    @test r_keys(prov) == collect(STEENROD_PROVENANCE_KEYS)
    @test prov["generator"] == "scripts/export_steenrod.jl" && prov["fpkernel_version"] == string(kernel_version())
    @test prov["julia_version"] == string(VERSION) && prov["date"] in (d0, D.utc_date())
    @test prov["source_files"] == files && prov["source_sha256"] == D.source_sha256(files)
    @test prov["git_dirty"] isa Bool
    @test prov["git_commit"] == "unknown" || occursin(r"^[0-9a-f]{40}$", prov["git_commit"])
    prov["git_commit"] == "unknown" && @test prov["git_dirty"]
    # a directory that is not a git work tree: "unknown", and dirty
    @test D.git_state(mktempdir()) == ("unknown", true)
    # in a git work tree with a commit, git_state says what git itself writes into a file
    gitbin = Sys.which("git")
    if !isnothing(gitbin) &&
       success(pipeline(`$gitbin -C $REPO rev-parse --verify -q HEAD`; stdout = devnull, stderr = devnull))
      d = mktempdir()
      head, status = joinpath(d, "head"), joinpath(d, "status")
      try
        st = ["status", "--porcelain", "--untracked-files=normal", "--", "FpKernel", "scripts/export_steenrod.jl"]
        run(pipeline(`$gitbin --no-optional-locks -C $REPO rev-parse HEAD`; stdout = head))
        run(pipeline(`$gitbin --no-optional-locks -C $REPO $st`; stdout = status))
        @test D.git_state(REPO) == (String(strip(read(head, String))), !isempty(strip(read(status, String))))
      finally
        rm(d; recursive = true, force = true)
      end
    end
  end

  @testset "the driver: the output directory" begin
    D = DriverUnderTest
    tmp = mktempdir()
    # records/ itself, or anywhere outside the repository (only resolved here, nothing is written)
    @test D.resolve_out(joinpath(REPO, "records")) == D._abs(joinpath(REPO, "records"))
    @test D.resolve_out(joinpath(tmp, "new", "dir")) == D._abs(joinpath(tmp, "new", "dir"))
    @test D.resolve_out(tmp * "/") == D._abs(tmp)
    # anything else inside the repository is refused, before anything is created
    link = joinpath(tmp, "link")
    symlink(joinpath(REPO, "FpKernel"), link)
    absent = joinpath(REPO, "cache", "steenrod-test-$(bytes2hex(rand(UInt8, 6)))")
    for dir in (REPO, joinpath(REPO, "FpKernel"), joinpath(REPO, "records", "sub"), absent,
                joinpath(absent, "deeper"), joinpath(REPO, "records", ".."), link, joinpath(link, "sub"))
      err = try D.resolve_out(dir); nothing catch e; e end
      @test err isa D.UsageError && occursin("is inside the repository", err.msg)
    end
    @test !ispath(absent)
    # letter case: records/ under another spelling is records/ on a case-insensitive file system
    upper = joinpath(REPO, "RECORDS")
    if ispath(upper) && samefile(upper, joinpath(REPO, "records"))
      @test D.resolve_out(upper) == D._abs(upper)
      @test_throws D.UsageError D.resolve_out(joinpath(REPO, "FPKERNEL"))
    end
    # a file is not a directory
    f = joinpath(tmp, "file")
    write(f, "x")
    @test_throws D.UsageError D.resolve_out(f)
    @test_throws D.UsageError D.resolve_out(joinpath(f, "sub"))
    @test D._within(joinpath(tmp, "a", "b"), tmp) && !D._within(tmp * "x", tmp) && D._within(joinpath(link, "x"), REPO)
  end

  @testset "the driver: compute mode end to end" begin
    dir = mktempdir()
    cache, recdir = joinpath(dir, "cache"), joinpath(dir, "records")
    mkpath(cache)
    mkpath(recdir)
    hdr = "space\tstem\theavy\thas_ring_records\tfacets_sha256\n"
    spaces = ["torus7" => builtin("T^2 (7 vertices)"), "rp2k" => builtin("RP^2 (Kuehnel)")]
    torsion = Dict("torus7" => Tuple{Int,Int}[], "rp2k" => [(1, 2)])
    lines = String[]
    for (space, K) in spaces
      stem = record_stem(space)
      text = canonical_text(K)
      write(joinpath(cache, "$stem.txt"), text)
      for p in PRIMES
        rec = synthetic_record(K, p)
        rec["space"] = space
        write(joinpath(recdir, "$stem.F$p.json"), json_string(rec))
        p == 2 && write(homology_record_path(recdir, stem, "Z"), json_string(r_homology_dict(K, rec, torsion[space])))
      end
      push!(lines, "$space\t$stem\tfalse\ttrue\t$(sha256_hex(text))\n")
    end
    hstem = record_stem("heavyspace")
    push!(lines, "heavyspace\t$hstem\ttrue\tfalse\t\n")
    write(joinpath(cache, "index.tsv"), hdr * join(lines))
    tstem, rstem = record_stem("torus7"), record_stem("rp2k")
    report = joinpath(dir, "report.tsv")
    common = ["--cache", cache, "--records", recdir, "--report", report]
    names_in(d) = sort(readdir(d))
    expected_names(stems, ps) = sort(["$s.F$p.steenrod.json" for s in stems for p in ps])

    # usage errors (exit 2): no --out; --out inside the repository (the cache is
    # missing too, so even a broken refusal could not create anything there; the
    # message tells the two apart); --report inside --out; --out with --gate-only
    code, out = run_driver(common)
    @test code == 2 && occursin("--out <dir> is required", out)
    absent = joinpath(REPO, "cache", "steenrod-test-$(bytes2hex(rand(UInt8, 6)))")
    for o in (joinpath(REPO, "FpKernel"), absent, joinpath(REPO, "records", "sub"))
      code, out = run_driver(["--out", o, "--cache", joinpath(dir, "no-cache"), "--records", recdir,
                              "--report", report])
      @test code == 2 && occursin("is inside the repository but is not its records/", out)
    end
    @test !ispath(absent) && !ispath(joinpath(REPO, "records", "sub")) && !isfile(report)
    o1 = joinpath(dir, "out1")
    code, out = run_driver(["--out", o1, "--cache", cache, "--records", recdir, "--report", joinpath(o1, "r.tsv")])
    @test code == 2 && occursin("is inside --out", out) && !ispath(o1)
    code, out = run_driver(["--gate-only", "--out", o1, common...])
    @test code == 2 && occursin("--gate-only writes none", out)
    code, out = run_driver(["--gate-only", "--p", "2,3", common...])
    @test code == 2 && occursin("--p must be one of 2, 3, 5, 7, 11, got 2,3", out)
    code, out = run_driver(["--out", o1, "--p", "2,4", common...])
    @test code == 2 && occursin("got \"4\" (in --p 2,4)", out)
    code, out = run_driver(["--out", o1, "--only", "torus7,nosuch", common...])
    @test code == 2 && occursin("--only nosuch matches no stem or space name", out) && !ispath(o1)
    # a name that contains a comma cannot be an item of a list; the message says what to do
    code, out = run_driver(["--out", o1, "--only", "lens(3,1),torus7", common...])
    @test code == 2 && occursin("--only lens(3 matches no stem", out) &&
          occursin("must be given in an --only of its own, or by its stem", out) && !ispath(o1)

    # the report path is checked before anything is read or created, in both modes: a
    # directory (it would be replaced, with everything in it), a path ending in '/', a
    # report inside --records or --cache (it would replace an input), or inside the
    # repository but not under cache/ (schema review M1)
    rdir = joinpath(dir, "reportdir")
    mkpath(joinpath(rdir, "sub"))
    write(joinpath(rdir, "sub", "important.txt"), "x")
    ring = joinpath(recdir, "$rstem.F2.json")
    before_inputs = Dict(f => read(f) for f in (ring, joinpath(cache, "index.tsv")))
    inrepo = joinpath(REPO, "FpKernel", "steenrod-test-$(bytes2hex(rand(UInt8, 6))).tsv")
    o7 = joinpath(dir, "out7")
    for (rep, why) in ((rdir, "something other than a regular file is there"), (rdir * "/", "does not name a file"),
                       (ring, "is inside --records"), (joinpath(recdir, "new.tsv"), "is inside --records"),
                       (joinpath(cache, "index.tsv"), "is inside --cache"),
                       (inrepo, "is inside the repository but not under its cache/"))
      for mode in (["--out", o7], ["--gate-only"])
        code, out = run_driver([mode..., "--cache", cache, "--records", recdir, "--report", rep, "--only", "rp2k"])
        @test code == 2 && occursin(why, out) && !occursin("[1/", out)
      end
    end
    @test read(joinpath(rdir, "sub", "important.txt"), String) == "x"
    @test all(f -> read(f) == before_inputs[f], keys(before_inputs))
    @test !ispath(o7) && !ispath(inrepo) && !ispath(joinpath(recdir, "new.tsv"))

    # whatever --cache is, a report inside the repository goes directly in its cache/,
    # never in a subdirectory of it: with --cache elsewhere (as here), a report naming
    # a file of the repository's cache/canonical (a facet file, or index.tsv, which only
    # OSCAR can rebuild) or cache/comch-venv was accepted, and the run replaced that file
    # with the TSV and exited 0 (stage-3 review V1). check_report reads and writes
    # nothing, so it is called on those very files; the driver runs below only with a
    # name that is not there.
    D = DriverUnderTest
    rcache = joinpath(REPO, "cache")
    fresh() = "steenrod-test-$(bytes2hex(rand(UInt8, 6)))"
    report_check(rep, mode) =
      try
        D.check_report(D.Config(mode, ["rp2k"], [2], cache, recdir, rep, mode === :compute ? o7 : "");
                       out = mode === :compute ? D._abs(o7) : nothing)
      catch e
        e
      end
    for rep in (joinpath(rcache, "canonical", "index.tsv"), joinpath(rcache, "canonical", "RP_2_28dc0cdb.txt"),
                joinpath(rcache, "comch-venv", "bin", "activate"), joinpath(rcache, "canonical", "$(fresh()).tsv"),
                joinpath(rcache, fresh(), "r.tsv")), mode in (:compute, :gate_only)
      err = report_check(rep, mode)
      @test err isa D.UsageError && occursin("is in a subdirectory of the repository's cache/", err.msg)
    end
    # directly in cache/ is where the defaults put the reports: accepted (nothing written)
    for mode in (:compute, :gate_only)
      rep = joinpath(rcache, "$(fresh()).tsv")
      @test report_check(rep, mode) == D._abs(rep) && !ispath(rep)
    end
    # a symlink from outside the repository to its cache/canonical does not hide it
    if isdir(joinpath(rcache, "canonical"))
      lnk = joinpath(dir, "to-canonical")
      symlink(joinpath(rcache, "canonical"), lnk)
      err = report_check(joinpath(lnk, "index.tsv"), :gate_only)
      @test err isa D.UsageError && occursin("is in a subdirectory of the repository's cache/", err.msg)
    end
    # nor does letter case, on a case-insensitive file system
    upper = joinpath(REPO, "CACHE")
    if isdir(rcache) && ispath(upper) && samefile(upper, rcache)
      err = report_check(joinpath(upper, "CANONICAL", "index.tsv"), :gate_only)
      @test err isa D.UsageError && occursin("is in a subdirectory of the repository's cache/", err.msg)
      @test report_check(joinpath(upper, "x.tsv"), :gate_only) == D._abs(joinpath(upper, "x.tsv"))
    end
    # end to end, both modes: exit 2 before anything is read or created
    junk = joinpath(rcache, "canonical", "$(fresh()).tsv")
    try
      for mode in (["--out", o7], ["--gate-only"])
        code, out = run_driver([mode..., "--cache", cache, "--records", recdir, "--report", junk, "--only", "rp2k"])
        @test code == 2 && occursin("is in a subdirectory of the repository's cache/", out) && !occursin("[1/", out)
        @test !ispath(junk) && !ispath(o7)
      end
    finally
      isfile(junk) && rm(junk)         # only a regression writes it; nothing else there is touched
    end

    # a report or an --out that cannot be created or written is a usage error found
    # before the first pair, not after every record is written (exit 2, not a stack
    # trace and exit 1; schema review m1)
    blocker = joinpath(dir, "blocker")
    write(blocker, "a file: nothing can be created below it")
    o8 = joinpath(dir, "out8")
    code, out = run_driver(["--out", o8, "--cache", cache, "--records", recdir,
                            "--report", joinpath(blocker, "sub", "r.tsv")])
    @test code == 2 && occursin("cannot be written", out) && !occursin("[1/", out) && !ispath(o8)
    code, out = run_driver(["--gate-only", "--cache", cache, "--records", recdir, "--report", joinpath(blocker, "r.tsv")])
    @test code == 2 && occursin("cannot be written", out) && !occursin("[1/", out)
    ro = joinpath(dir, "readonly")
    mkpath(ro)
    chmod(ro, 0o555)
    if (try; touch(joinpath(ro, "probe")); rm(joinpath(ro, "probe")); true; catch; false; end)
      @warn "a read-only directory is writable here (running as root?): SKIPPING the unwritable --out case"
      @test_skip false
    else
      code, out = run_driver(["--out", joinpath(ro, "out"), "--cache", cache, "--records", recdir, "--report", report])
      @test code == 2 && occursin("--out $(joinpath(ro, "out")) cannot be created", out) && !occursin("[1/", out)
      code, out = run_driver(["--out", o8, "--cache", cache, "--records", recdir, "--report", joinpath(ro, "r.tsv")])
      @test code == 2 && occursin("cannot be written", out) && !occursin("[1/", out) && !ispath(o8)
    end
    chmod(ro, 0o755)
    # a report that cannot be written at the end, after the summary, says that the records stand
    err = try DriverUnderTest.final_report(() -> throw(SystemError("opening file", 13)), "r.tsv", "the records written above")
          nothing catch e; e end
    @test err isa DriverUnderTest.UsageError && occursin("the records written above stand", err.msg)

    # the whole catalogue: every pair written, and the heavy stubs
    code, out = run_driver(["--out", o1, common...])
    @test code == 0
    @test occursin("steenrod: 15 records written (10 computed, 5 not computed: heavy), 0 pairs failed", out)
    @test names_in(o1) == expected_names([tstem, rstem, hstem], PRIMES)
    @test all(f -> occursin(r_RECORD_NAME, f), readdir(o1))       # nothing else, no temporary file
    rows = [split(l, '\t') for l in readlines(report)]
    @test rows[1] == ["stem", "space", "p", "check1", "check2", "check3", "check4", "record",
                      "n_operations", "n_nonzero", "wall_ms", "checks", "checks_failed", "message"]
    @test length(rows) == 16 && all(r -> length(r) == 14, rows)
    @test count(r -> r[8] == "computed", rows) == 10 && count(r -> r[8] == "not computed", rows) == 5
    @test only(r for r in rows if r[1] == rstem && r[3] == "2")[9:10] == ["1", "1"]   # Sq^1 x = x^2
    # the checks columns: the statuses of each computed record's checks; - for a stub
    for row in rows[2:end]
      if row[8] == "computed"
        rc = JSON3.read(read(joinpath(o1, "$(row[1]).F$(row[3]).steenrod.json")))[:checks]
        n(s) = count(==(s), values(rc))
        @test row[12] == "pass=$(n("pass"));fail=0;na=$(n("not_applicable"))" && row[13] == "-"
        @test length(rc) == (row[3] == "2" ? 11 : 5)
      else
        @test row[12] == "-" && row[13] == "-"
      end
    end
    @test only(r for r in rows if r[1] == rstem && r[3] == "2")[12] == "pass=7;fail=0;na=4"
    # the summary: every check of every computed record, then each check name
    allc = [v for f in names_in(o1) for v in values(get(JSON3.read(read(joinpath(o1, f))), :checks, Dict()))]
    @test length(allc) == 2 * (11 + 4 * 5)           # two spaces: eleven checks at p = 2, five at each odd p
    @test occursin("checks: $(count(==("pass"), allc)) pass, 0 fail, $(count(==("not_applicable"), allc)) " *
                   "not_applicable over 10 computed records", out)
    for name in vcat(r_CHECKS[2], r_CHECKS[3])
      @test occursin(Regex("\\n +$name: +[0-9]+ pass, 0 fail, [0-9]+ not_applicable\\n"), out)
    end
    @test !occursin("CHECK FAILURES", out) && !occursin("CHECK FAILED", out)
    # the files are the builder's records, with the run's provenance
    r = JSON3.read(read(joinpath(o1, "$rstem.F2.steenrod.json")))
    @test r[:space] == "rp2k" && r[:status] == "computed" && r[:manifold][:closed]
    @test r[:ring_record][:sha256] == file_sha256(joinpath(recdir, "$rstem.F2.json"))
    @test r[:provenance][:source_sha256] == DriverUnderTest.source_sha256(DriverUnderTest.source_files())
    s = JSON3.read(read(joinpath(o1, "$hstem.F5.steenrod.json")))
    @test r_keys(s) == r_STUB_KEYS && s[:status] == "not computed" && s[:ring_record] === nothing
    @test s[:provenance] == r[:provenance]

    # a re-run gives the same bytes but for provenance.date and cost, into a
    # fresh directory and over the old one
    o2 = joinpath(dir, "out2")
    code, _ = run_driver(["--out", o2, common...])
    @test code == 0 && names_in(o2) == names_in(o1)
    @test all(f -> r_mask(read(joinpath(o1, f), String)) == r_mask(read(joinpath(o2, f), String)), names_in(o1))
    before = Dict(f => read(joinpath(o1, f), String) for f in names_in(o1))
    code, _ = run_driver(["--out", o1, common...])
    @test code == 0 && names_in(o1) == sort(collect(keys(before)))
    @test all(f -> r_mask(read(joinpath(o1, f), String)) == r_mask(before[f]), names_in(o1))

    # --only (stems or names, comma lists) and --p: the heavy stub only when named
    o3 = joinpath(dir, "out3")
    code, out = run_driver(["--out", o3, "--only", "torus7,$rstem", "--p", "2,3", common...])
    @test code == 0 && names_in(o3) == expected_names([tstem, rstem], (2, 3))
    @test occursin("steenrod: 4 records written (4 computed, 0 not computed: heavy), 0 pairs failed", out)
    o4 = joinpath(dir, "out4")
    code, out = run_driver(["--out", o4, "--only", "heavyspace", "--p", "7", common...])
    @test code == 0 && names_in(o4) == expected_names([hstem], (7,))
    @test countlines(report) == 2
    @test occursin("checks: 0 pass, 0 fail, 0 not_applicable over 0 computed records", out)

    # a check that fails: the record is still written, and says "fail"; the pair is
    # listed under its line and under CHECK FAILURES with the details; the exit status
    # is 1. Here the homology record is forged to say H_1(rp2k; Z) = Z/4, so rank
    # Sq^1 = 1 should be 0 (v_2(4) = 2); Z/4 has no odd torsion, so beta is unaffected.
    hrp = homology_record_path(recdir, rstem, "Z")
    good = read(hrp)
    d = plain(JSON3.read(good))
    d["homology"][2]["group"], d["homology"][2]["invariant_factors"], d["homology"][2]["torsion"] = "Z/4", ["4"], ["4"]
    write(hrp, json_string(d))
    o11 = joinpath(dir, "out11")
    code, out = run_driver(["--out", o11, common...])
    @test code == 1
    @test occursin("steenrod: 15 records written (10 computed, 5 not computed: heavy), 0 pairs failed", out)
    @test names_in(o11) == expected_names([tstem, rstem, hstem], PRIMES)
    rf = JSON3.read(read(joinpath(o11, "$rstem.F2.steenrod.json")))
    @test rf[:checks][:sq1_rank_matches_torsion] == "fail" && count(==("fail"), values(rf[:checks])) == 1
    @test rf[:homology_record][:sha256] == file_sha256(hrp) && rf[:status] == "computed"
    @test all(f -> !occursin("\"fail\"", read(joinpath(o11, f), String)),
              setdiff(names_in(o11), ["$rstem.F2.steenrod.json"]))
    detail = "sq1_rank_matches_torsion: fail (1 instance, 1 substantive, 1 failed); first failure: rank Sq^1 : " *
             "H^1 -> H^2 is 1 (the record) but H_1(K; Z) has 0 invariant factor(s) f with v_2(f) = 1 " *
             "(its invariant factors: [4])"
    @test occursin("F2:PPPPx", out) && occursin("    CHECK FAILED p=2: " * detail, out)
    @test occursin("CHECK FAILURES (the records are written, and say \"fail\" for these checks):\n" *
                   "  $rstem (rp2k) p=2: " * detail * "\n", out)
    # and the driver's header documents those three: the x after the gate letters, the
    # CHECK FAILED line under the progress line, and the CHECK FAILURES list
    driver_doc = replace(first(split(read(joinpath(REPO, "scripts", "export_steenrod.jl"), String), "\n=#"; limit = 2)),
                         r"\s+" => " ")
    @test occursin("marked x after its gate letters, as in \"F2:PPPPx\"", driver_doc) &&
          occursin("\"CHECK FAILED p=<p>: ...\" per failed check", driver_doc) &&
          occursin("under CHECK FAILURES at the end", driver_doc)
    @test occursin(r"checks: [0-9]+ pass, 1 fail, [0-9]+ not_applicable over 10 computed records", out)
    @test occursin(r"\n +sq1_rank_matches_torsion: +[0-9]+ pass, 1 fail, [0-9]+ not_applicable\n", out)
    rows = [split(l, '\t') for l in readlines(report)]
    frow = only(r for r in rows if r[1] == rstem && r[3] == "2")
    @test frow[8] == "computed" && frow[12] == "pass=6;fail=1;na=4" && frow[13] == "sq1_rank_matches_torsion"
    @test all(r -> r[13] == "-", filter(r -> r !== frow, rows[2:end]))
    # a second failed check is listed too, comma-separated in the report: H_2 forged to Z
    # makes w_1 ≠ 0 contradict orientability
    d["homology"][3]["group"], d["homology"][3]["invariant_factors"], d["homology"][3]["rank"] = "Z", ["0"], 1
    write(hrp, json_string(d))
    code, out = run_driver(["--out", o11, "--only", "rp2k", "--p", "2", common...])
    @test code == 1 && occursin("  $rstem (rp2k) p=2: w1_zero_iff_orientable: fail", out)
    @test split(readlines(report)[2], '\t')[12:13] == ["pass=5;fail=2;na=4", "sq1_rank_matches_torsion,w1_zero_iff_orientable"]

    # a missing homology record, or one of another complex or space, fails the pair:
    # no record, the reason printed, exit 1 (the other pairs are written)
    o12 = joinpath(dir, "out12")
    for (forge!, why) in [nothing => "is missing",
                          (x -> (x["complex"]["f_vector"][2] += 1)) => "describes another complex",
                          (x -> (x["space"] = "torus7")) => "is for the space \"torus7\""]
      if isnothing(forge!)
        rm(hrp)
      else
        x = plain(JSON3.read(good))
        forge!(x)
        write(hrp, json_string(x))
      end
      rm(o12; force = true, recursive = true)
      code, out = run_driver(["--out", o12, common...])
      @test code == 1
      @test occursin("steenrod: 10 records written (5 computed, 5 not computed: heavy), 5 pairs failed", out)
      @test occursin("FAIL p=2: computation: ArgumentError: the homology record $rstem.homology.Z.json", out) &&
            occursin(why, out)
      @test names_in(o12) == expected_names([tstem, hstem], PRIMES)
      @test count(l -> occursin("not written", l), readlines(report)) == 5
    end
    write(hrp, good)

    # a pair whose gate fails gets no record and the run exits 1, after writing
    # every other pair; a record an earlier run left for it is kept, byte for byte,
    # and listed (the exporter deletes nothing)
    rec = synthetic_record(spaces[1].second, 3)
    rec["space"] = "torus7"
    x = first(e for e in rec["structure_constants"] if e["a"]["degree"] == 1 && e["b"]["degree"] == 1)
    x["coefficients"] = [string(mod(parse(Int, x["coefficients"][1]) + 1, 3))]
    write(joinpath(recdir, "$tstem.F3.json"), json_string(rec))
    o5 = joinpath(dir, "out5")
    code, out = run_driver(["--out", o5, common...])
    @test code == 1
    @test occursin("steenrod: 14 records written (9 computed, 5 not computed: heavy), 1 pairs failed", out)
    @test occursin("FAIL p=3: gate: check 4 (structure_constants)", out)
    @test names_in(o5) == setdiff(expected_names([tstem, rstem, hstem], PRIMES), ["$tstem.F3.steenrod.json"])
    @test all(f -> occursin(r_RECORD_NAME, f), readdir(o5))
    @test only(r for r in (split(l, '\t') for l in readlines(report)) if r[1] == tstem && r[3] == "3")[7:9] ==
          ["fail", "not written", "-"]
    kept = read(joinpath(o1, "$tstem.F3.steenrod.json"))
    @test length(readdir(o1)) == 15
    code, out = run_driver(["--out", o1, common...])
    @test code == 1 && occursin("FAIL p=3: gate: check 4 (structure_constants)", out)
    @test occursin("$tstem.F3.steenrod.json: a record this run did not write (the pair failed)", out)
    @test read(joinpath(o1, "$tstem.F3.steenrod.json")) == kept && length(readdir(o1)) == 15
    @test !occursin("removed", out)

    # an index stem that is not record_stem(space) fails the same way
    write(joinpath(recdir, "$tstem.F3.json"), json_string(synthetic_record(spaces[1].second, 3) |>
                                                         (d -> (d["space"] = "torus7"; d))))
    write(joinpath(cache, "index.tsv"), hdr * join(lines) * "badstem\tBAD_00000000\ttrue\tfalse\t\n")
    o6 = joinpath(dir, "out6")
    code, out = run_driver(["--out", o6, common...])
    @test code == 1 && occursin("the index stem BAD_00000000 is not record_stem(\"badstem\")", out)
    @test occursin("steenrod: 15 records written (10 computed, 5 not computed: heavy), 5 pairs failed", out)
    @test !any(f -> startswith(f, "BAD_"), readdir(o6))

    write(joinpath(cache, "index.tsv"), hdr * join(lines))

    # a directory where a record goes is left as it is, with everything in it (it was
    # deleted and replaced): that pair fails, the others are written (schema review M1)
    o9 = joinpath(dir, "out9")
    trap = joinpath(o9, "$rstem.F2.steenrod.json")
    mkpath(joinpath(trap, "inner"))
    write(joinpath(trap, "inner", "f.txt"), "y")
    code, out = run_driver(["--out", o9, "--only", "rp2k", common...])
    @test code == 1 && occursin("FAIL p=2: computation: ", out) &&
          occursin("refusing to write $trap: something other than a regular file is there", out)
    @test read(joinpath(trap, "inner", "f.txt"), String) == "y"
    @test sort(readdir(o9)) == expected_names([rstem], PRIMES)       # the directory, and the other four written

    # the files in DIR that a run should account for but did not write are listed, left
    # as they are, and make the exit status 1 (schema review m2, n5): a record of a stem
    # that is not in the index, and temporary files left by an interrupted write. The
    # scope is the run's primes (and, with --only, its stems); another kind of file is
    # not the exporter's business
    o10 = joinpath(dir, "out10")
    mkpath(o10)
    seeded = ["ZZZ_00000000.F2.steenrod.json", ".ZZZ_00000000.F5.steenrod.json.tmp",
              ".$rstem.F3.steenrod.json.tmp", "notes.txt", "ZZZ_00000000.F2.json"]
    foreach(f -> write(joinpath(o10, f), "{}\n"), seeded)
    code, out = run_driver(["--out", o10, "--p", "2", common...])
    @test code == 1 && occursin("steenrod: 3 records written (2 computed, 1 not computed: heavy), 0 pairs failed", out)
    @test occursin("ZZZ_00000000.F2.steenrod.json: a record this run did not write (no index row", out)
    @test !occursin(".steenrod.json.tmp", out)                        # F3 and F5: not this run's primes
    code, out = run_driver(["--out", o10, common...])
    @test code == 1 && occursin("steenrod: 15 records written (10 computed, 5 not computed: heavy), 0 pairs failed", out)
    @test occursin("ZZZ_00000000.F2.steenrod.json: a record this run did not write", out)
    @test occursin(".ZZZ_00000000.F5.steenrod.json.tmp: a temporary file left by a write that was interrupted", out)
    # the temporary file of a pair this run wrote was its own (consumed by the write)
    @test !ispath(joinpath(o10, ".$rstem.F3.steenrod.json.tmp")) && !occursin(".$rstem.F3", out)
    @test !occursin("notes.txt", out) && !occursin("ZZZ_00000000.F2.json:", out)
    @test all(f -> isfile(joinpath(o10, f)), setdiff(seeded, [".$rstem.F3.steenrod.json.tmp"]))   # nothing removed
    code, out = run_driver(["--out", o10, "--only", "torus7", common...])
    @test code == 0 && !occursin("ZZZ", out)                          # an --only run looks at its stems only
    # the summary line comes before the report is written
    @test findfirst("steenrod: ", out).start < findfirst("report written to", out).start

    # --gate-only is unchanged: it gates the same pairs and writes no record
    code, out = run_driver(["--gate-only", common...])
    @test code == 0 && occursin("gate: 10 (space, p) pairs, 10 passed (0 with check 4 vacuous), 0 failed", out)
    @test countlines(report) == 11 && readlines(report)[1] == join(GATE_REPORT_HEADER, "\t")
  end
end
