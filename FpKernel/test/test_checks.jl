#=
Tests of the record checks (src/checks.jl): each of the sixteen checks (eleven
at p = 2: 1 to 9, 15 and 16; five at odd p: 10 to 14) passes on a case with a
substantive instance, fails on a forged change of one value (a coefficient of
`operations`, `wu` or `stiefel_whitney`, or the homology record's invariant
factors or top group), and is not_applicable on a case with no substantive
instance or whose precondition fails. Built cases also make each
side of an identity, its signs and the order of its factors, and each part of
a liveness rule matter on their own (a right side that is not 0, an instance
live through one term only, a not_applicable case that has instances, in which
one part of the rule is false on every instance), so that a check that drops
or weakens one fails a test without the cache; the diagonal tautologies
(Amendment A) are shown not to be substantive, and the diagonal instances that
are not tautologies (cartan with k even, beta_derivation and cartan_p1 with |x|
even) to be substantive and able to fail; and every coefficient of `wu`
and `stiefel_whitney` of every closed complex built here is shown to be read
(checks 15 and 16). Then: how instances are counted (every one evaluated, a
slot `not computed` skipped, in every check that reads one); the products the
checks compute when a ring record stores none; the refusals; and a sweep over
all 990 catalogue pairs (no check fails; the statuses are pinned, per check and
by a SHA-256 of the whole table, and printed). FpKernel/test/mutation/ measures
these promises: every mutant of checks.jl that changes a check's result or
message on some valid input fails a test here, without the cache.

    julia --project=FpKernel FpKernel/test/test_checks.jl

runs this file on its own; runtests.jl includes it inside its top-level
testset. Complexes built in code get synthetic ring records (helpers.jl's
`synthetic_record`, a mixed stored basis) and integral homology records written
here (free ranks from Betti numbers over a prime far above any torsion, the
torsion stated per complex), gated in mktempdir(). Catalogue spaces read
cache/canonical/ and records/, and are skipped with a warning, never silently
passed, when the cache is absent. Names carry the ck_ prefix: every test file is
included into one module.
=#

isdefined(Main, :FPKERNEL_TEST_HELPERS) || include(joinpath(@__DIR__, "helpers.jl"))

const ck_PROVENANCE = Dict{String,Any}(
  "generator" => "scripts/export_steenrod.jl", "fpkernel_version" => "1.0.0",
  "git_commit" => "0123456789abcdef0123456789abcdef01234567", "git_dirty" => false,
  "source_sha256" => "cd"^32, "source_files" => ["FpKernel/Project.toml", "scripts/export_steenrod.jl"],
  "julia_version" => "1.12.7", "date" => "2026-11-18")

# the names, written out here independently of the package's constants: at p = 2,
# checks 1 to 9, then 15 and 16 (Amendment A)
const ck_NAMES_2 = ["sq_top_equals_square", "sq1_equals_bockstein", "sq1_rank_matches_torsion", "adem_sq1_sq1",
                    "adem_sq1_sq2", "adem_sq2_sq2", "cartan", "sw_top_equals_euler_char", "w1_zero_iff_orientable",
                    "wu_definition", "sw_equals_sq_of_wu"]
const ck_NAMES_ODD = ["beta_rank_matches_torsion", "beta_beta_zero", "beta_derivation", "p_top_equals_power",
                      "cartan_p1"]

# The statuses of the record checks on the 990 catalogue pairs, pinned for the sweep
# below: (pass, fail, not_applicable) per check, and the SHA-256 of the sorted lines
# "<stem>\t<p>\t<check>\t<status>\n", one per check of every pair (198 × 11 + 792 × 5 =
# 6138 lines). A change to a check or to the liveness rules that moves any status fails
# here, before Stage 5's release test could see it. If such a change is intended, the
# sweep prints the new tallies and digest to pin. Amendment A moved cartan (114 → 98
# pass) and beta_derivation (212 → 153), whose passes on diagonal tautologies alone
# became not_applicable, and beta_rank_matches_torsion (391 → 454), now read from n = 0;
# wu_definition and sw_equals_sq_of_wu pass on the 178 closed manifolds (the point
# included) and are not_applicable on the 20 other p = 2 records.
const ck_SWEEP_TALLIES = Dict(
  "sq_top_equals_square" => (139, 0, 59), "sq1_equals_bockstein" => (135, 0, 63),
  "sq1_rank_matches_torsion" => (135, 0, 63), "adem_sq1_sq1" => (110, 0, 88), "adem_sq1_sq2" => (1, 0, 197),
  "adem_sq2_sq2" => (1, 0, 197), "cartan" => (98, 0, 100), "sw_top_equals_euler_char" => (177, 0, 21),
  "w1_zero_iff_orientable" => (127, 0, 71), "wu_definition" => (178, 0, 20),
  "sw_equals_sq_of_wu" => (178, 0, 20), "beta_rank_matches_torsion" => (454, 0, 338),
  "beta_beta_zero" => (204, 0, 588), "beta_derivation" => (153, 0, 639), "p_top_equals_power" => (1, 0, 791),
  "cartan_p1" => (0, 0, 792))
const ck_SWEEP_SHA256 = "57a608d80d800adde2890e02efa872b2ac6b58b8c66f0c5a99018c2b9617aa46"

"The disjoint union of facet lists, relabelled apart."
function ck_disjoint(Fs...)
  out, off = Vector{Vector{Int}}(), 0
  for F in Fs
    lo, hi = minimum(minimum, F), maximum(maximum, F)
    append!(out, [[v - lo + off for v in f] for f in F])
    off += hi - lo + 1
  end
  return out
end

"""
The Moore space M(Z/m, 1): a disk whose boundary, 3m edges long, wraps m times
around a triangle (centre, a ring of 3m vertices, and the annulus to the
boundary). H_1 = Z/m, H_2 = 0.
"""
function ck_moore(m::Int)
  c(i) = mod(i, 3)
  a(j) = 3 + mod(j, 3m)
  o = 3 + 3m
  F = Vector{Int}[]
  for j in 0:(3m - 1)
    push!(F, [o, a(j), a(j + 1)], [a(j), a(j + 1), c(j)], [a(j + 1), c(j), c(j + 1)])
  end
  return F
end

"""
K × L for complexes with ordered vertices: for every pair of facets (f, g), the
maximal chains of f × g in the product order (the staircase triangulation, as
test_bockstein.jl builds it; written out again so that this file runs on its own).
"""
function ck_product(F, G)
  nG = maximum(maximum, G) + 1
  out = Vector{Vector{Int}}()
  for f0 in F, g0 in G
    f, g = sort(f0), sort(g0)
    a, b = length(f) - 1, length(g) - 1
    for mask in 0:((1 << (a + b)) - 1)
      count_ones(mask) == a || continue
      i, j = 1, 1
      σ = [f[1] * nG + g[1]]
      for s in 0:(a + b - 1)
        (mask >> s) & 1 == 1 ? (i += 1) : (j += 1)
        push!(σ, f[i] * nG + g[j])
      end
      push!(out, σ)
    end
  end
  return out
end

"S^2 ∨ S^6: the boundaries of a 3-simplex and of a 7-simplex sharing the vertex 3."
ck_wedge_s2_s6() = vcat(sphere_facets(2), [[v == 0 ? 3 : v + 3 for v in f] for f in sphere_facets(6)])

"""
An integral homology record, in the shape src/records.jl writes it, of the
complex K whose synthetic ring record is `ring` (its complex block and space are
copied): free ranks from the Betti numbers over the prime 1000003, far above any
torsion here, and the torsion summands `torsion`, (degree, order) pairs, stated
per complex.
"""
function ck_homology_dict(K, ring::Dict, torsion)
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
The Steenrod record of the complex built from `facets`, over F_p, as the space
`space`: a synthetic ring record and its homology record are written to a fresh
directory, gated, and built by `steenrod_record`. Returns the record, the gate
result, the homology record and the check details.
"""
function ck_build(facets, p; space, torsion = Tuple{Int,Int}[], seed = 1)
  K = complex_from_facets(facets)
  dir = mktempdir()
  ring = synthetic_record(K, p; seed = seed)
  ring["space"] = space
  stem = record_stem(space)
  path = joinpath(dir, "$stem.F$p.json")
  write(path, json_string(ring))
  hpath = homology_record_path(dir, stem, "Z")
  write(hpath, json_string(ck_homology_dict(K, ring, torsion)))
  g = gate(prepare_text(canonical_text(K); label = "$stem.txt"), path, p; stem = stem, space = space)
  passed(g) || error("the gate failed on $space p=$p: $(gate_message(g))")
  details = RecordCheck[]
  r = steenrod_record(g, p; provenance = ck_PROVENANCE, details = details)
  return (record = r, g = g, H = read_homology_record(hpath), details = details)
end

"The rows of cache/canonical/index.tsv, or `nothing` without the cache."
function ck_index()
  index = joinpath(CACHE, "index.tsv")
  isfile(index) || return nothing
  lines = readlines(index)
  hdr = split(lines[1], '\t')
  col(n) = something(findfirst(==(n), hdr), 0)
  return [(space = String(r[col("space")]), stem = String(r[col("stem")]), sha = String(r[col("facets_sha256")]),
           has = r[col("has_ring_records")] == "true", heavy = r[col("heavy")] == "true")
          for r in (split(l, '\t') for l in lines[2:end] if !isempty(l))]
end

"The Steenrod record of a catalogue space over F_p (as ck_build returns it), or `nothing` without the cache."
function ck_catalogue(space, p)
  rows = ck_index()
  isnothing(rows) && return nothing
  row = rows[something(findfirst(r -> r.space == space, rows), 0)]
  g = gate(prepare_complex(joinpath(CACHE, "$(row.stem).txt")), ring_record_path(RECORDS, row.stem, p), p;
           stem = row.stem, space = row.space, expected_sha = row.sha)
  passed(g) || error("the gate failed on $space p=$p: $(gate_message(g))")
  details = RecordCheck[]
  r = steenrod_record(g, p; provenance = ck_PROVENANCE, details = details)
  return (record = r, g = g, H = read_homology_record(homology_record_path(RECORDS, row.stem, "Z")),
          details = details)
end

ck_skip(what) = (@warn "cache/canonical/index.tsv not found: SKIPPING $what (run scripts/export_facets.jl in " *
                       "the main environment to create the cache)"; @test_skip false)

"The checks of the record `r` (default: b's own), by name."
ck_eval(b, r = b.record; H = b.H) =
  Dict(c.name => c for c in steenrod_check_details(r, b.g.cohomology, b.g.record, H))

"""
A copy of the record `r` with one coefficient of `operations` changed: in the
entry of op^k (k = nothing for beta) on the i-th class of degree n, the residue
at `row` becomes `value`, by default the next residue mod p.
"""
function ck_forge_op(r, op, k, n, i, row; value = nothing)
  f = deepcopy(r)
  p = parse(Int, f["coefficients"][3:end])
  e = only(e for e in f["operations"] if e["op"] == op && e["k"] == k && e["a"]["degree"] == n && e["a"]["index"] == i)
  old = parse(Int, e["coefficients"][row])
  new = isnothing(value) ? mod(old + 1, p) : value
  new == old && error("the forged coefficient is unchanged")
  e["coefficients"][row] = string(new)
  return f
end

"A copy of the record `r` with the coefficient at `row` of w_d flipped."
function ck_forge_sw(r, d, row)
  f = deepcopy(r)
  cs = f["stiefel_whitney"][d + 1]["coefficients"]
  cs[row] = cs[row] == "0" ? "1" : "0"
  return f
end

"A copy of the record `r` with the coefficient at `row` of the Wu class v_d flipped."
function ck_forge_wu(r, d, row)
  f = deepcopy(r)
  cs = f["wu"][d + 1]["coefficients"]
  cs[row] = cs[row] == "0" ? "1" : "0"
  return f
end

"""
A copy of the record `r` with the slot of op^k on H^n (k = nothing for beta) marked
`not computed`, its entries removed.
"""
function ck_not_computed(r, op, k, n)
  f = deepcopy(r)
  s = only(s for s in f["slots"] if s["op"] == op && s["k"] == k && s["degree"] == n)
  s["status"], s["reason"] = "not computed", "a test"
  filter!(e -> !(e["op"] == op && e["k"] == k && e["a"]["degree"] == n), f["operations"])
  return f
end

"The homology record of `b`, changed by `f!` (on its parsed JSON) and read back from a new file."
function ck_forge_homology(f!, b)
  d = plain(JSON3.read(read(b.H.path)))
  f!(d)
  path = joinpath(mktempdir(), basename(b.H.path))
  write(path, json_string(d))
  return read_homology_record(path)
end

"Set H_n of a parsed homology record to the group with the given invariant factors (\"0\" a free summand)."
function ck_set_group!(d, n, factors::Vector{String})
  h = d["homology"][n + 1]
  r, ts = count(==("0"), factors), [f for f in factors if f != "0"]
  parts = vcat(r == 0 ? String[] : [r == 1 ? "Z" : "Z^$r"], ["Z/$t" for t in ts])
  h["group"], h["invariant_factors"], h["torsion"], h["rank"] = isempty(parts) ? "0" : join(parts, " + "),
                                                                   factors, ts, r
  return d
end

### -------------------------------------------------------------------------

@testset "record checks (checks.jl)" begin

  rp(n) = kuehnel_rp_facets(n)
  B2 = Dict(  # p = 2
    "RP^2" => ck_build(rp(2), 2; space = "RP^2 (Kuehnel)", torsion = [(1, 2)]),
    "RP^3" => ck_build(rp(3), 2; space = "RP^3 (Kuehnel)", torsion = [(1, 2)]),
    "RP^5" => ck_build(rp(5), 2; space = "RP^5 (Kuehnel)", torsion = [(1, 2), (3, 2)]),
    # v = 1 + x + x^2, w = (1 + x)^5 = 1 + x + x^4: w_2 = w_3 = 0 are read by check 16 alone
    "RP^4" => ck_build(rp(4), 2; space = "RP^4 (Kuehnel)", torsion = [(1, 2), (3, 2)]),
    "RP^4+S^5" => ck_build(ck_disjoint(rp(4), sphere_facets(5)), 2; space = "RP^4 + S^5",
                           torsion = [(1, 2), (3, 2)]),
    "RP^4+S^6" => ck_build(ck_disjoint(rp(4), sphere_facets(6)), 2; space = "RP^4 + S^6",
                           torsion = [(1, 2), (3, 2)]),
    "T^2" => ck_build(torus7_facets(), 2; space = "T^2 (7 vertices)"),
    "S^2" => ck_build(sphere_facets(2), 2; space = "S^2"),
    "S^3" => ck_build(sphere_facets(3), 2; space = "S^3"),
    "S^6" => ck_build(sphere_facets(6), 2; space = "S^6"),
    "S^1+S^3" => ck_build(ck_disjoint(sphere_facets(1), sphere_facets(3)), 2; space = "S^1 + S^3"),
    "point" => ck_build([[0]], 2; space = "point"),
    # D = 1, the least dimension at which checks 8 and 9 apply
    "S^1" => ck_build(sphere_facets(1), 2; space = "S^1"),
    "S^3+S^6" => ck_build(ck_disjoint(sphere_facets(3), sphere_facets(6)), 2; space = "S^3 + S^6"),
    "S^2+S^3+S^6" => ck_build(ck_disjoint(sphere_facets(2), sphere_facets(3), sphere_facets(6)), 2;
                              space = "S^2 + S^3 + S^6"),
    "RP^2xRP^2" => ck_build(ck_product(rp(2), rp(2)), 2; space = "RP^2 x RP^2",
                            torsion = [(1, 2), (1, 2), (2, 2), (3, 2)]),
    "S^2xS^2+S^5" => ck_build(ck_disjoint(ck_product(sphere_facets(2), sphere_facets(2)), sphere_facets(5)), 2;
                              space = "S^2 x S^2 + S^5"),
    # H^1 = <x>, x·x = 0: cartan's one instance, Sq^1(x·x) = Sq^1 x·x + x·Sq^1 x, holds whatever Sq is
    "S^1xS^2" => ck_build(ck_product(sphere_facets(1), sphere_facets(2)), 2; space = "S^1 x S^2"),
    # H^1 = <x>, x·x = 0, and k = 2: Sq^2(x·x) = (Sq^1 x)^2 is not a tautology
    "S^1+S^2+S^4" => ck_build(ck_disjoint(sphere_facets(1), sphere_facets(2), sphere_facets(4)), 2;
                              space = "S^1 + S^2 + S^4"),
    # the seed whose stored basis of H^1 = <s, x> has c1_1 = s, the circle's class (s·s = 0)
    "S^1+RP^4" => ck_build(ck_disjoint(sphere_facets(1), rp(4)), 2; space = "S^1 + RP^4",
                           torsion = [(1, 2), (3, 2)], seed = 3),
    # 49 classes, over the ring-record writer's 40: no structure constants, so the
    # checks compute the products (FpKernel's cup)
    "RP^2+K_11" => ck_build(ck_disjoint(rp(2), complete_graph_facets(11)), 2; space = "RP^2 + K_11",
                            torsion = [(1, 2)]),
    # one part of a liveness rule false on every instance (the testset "each part of a liveness
    # rule matters alone"); Delta^n, a simplex, raises the dimension and adds only to H^0
    "T^2+D^3" => ck_build(ck_disjoint(torus7_facets(), [collect(0:3)]), 2; space = "T^2 + Delta^3"),
    "S^1+S^1+S^3" => ck_build(ck_disjoint(sphere_facets(1), sphere_facets(1), sphere_facets(3)), 2;
                              space = "S^1 + S^1 + S^3"),
    "S^2xS^2+D^5" => ck_build(ck_disjoint(ck_product(sphere_facets(2), sphere_facets(2)), [collect(0:5)]), 2;
                              space = "S^2 x S^2 + Delta^5"),
    "S^2+S^5" => ck_build(ck_disjoint(sphere_facets(2), sphere_facets(5)), 2; space = "S^2 + S^5"),
    "S^1+S^3+S^4" => ck_build(ck_disjoint(sphere_facets(1), sphere_facets(3), sphere_facets(4)), 2;
                              space = "S^1 + S^3 + S^4"),
    "S^2+S^4+D^6" => ck_build(ck_disjoint(sphere_facets(2), sphere_facets(4), [collect(0:6)]), 2;
                              space = "S^2 + S^4 + Delta^6"),
    "S^1+S^2+S^5" => ck_build(ck_disjoint(sphere_facets(1), sphere_facets(2), sphere_facets(5)), 2;
                              space = "S^1 + S^2 + S^5"),
    "S^2+S^6" => ck_build(ck_disjoint(sphere_facets(2), sphere_facets(6)), 2; space = "S^2 + S^6"),
    "S^2+S^3+S^5" => ck_build(ck_disjoint(sphere_facets(2), sphere_facets(3), sphere_facets(5)), 2;
                              space = "S^2 + S^3 + S^5"),
    "S^2+S^4+S^6" => ck_build(ck_disjoint(sphere_facets(2), sphere_facets(4), sphere_facets(6)), 2;
                              space = "S^2 + S^4 + S^6"))
  m3 = ck_moore(3)
  B3 = Dict(  # odd p
    "M3" => ck_build(m3, 3; space = "M(Z/3,1)", torsion = [(1, 3)]),
    "M3+S^3" => ck_build(ck_disjoint(m3, sphere_facets(3)), 3; space = "M(Z/3,1) + S^3",
                         torsion = [(1, 3)]),
    "T^3" => ck_build(freudenthal_t3_facets(3), 3; space = "T^3 (3x3x3 Freudenthal)"),
    "T^2" => ck_build(torus7_facets(), 3; space = "T^2 (7 vertices)"),
    "S^2" => ck_build(sphere_facets(2), 3; space = "S^2"),
    "S^2+S^6" => ck_build(ck_disjoint(sphere_facets(2), sphere_facets(6)), 3; space = "S^2 + S^6"),
    "T^2+S^6" => ck_build(ck_disjoint(torus7_facets(), sphere_facets(6)), 3; space = "T^2 + S^6"),
    "S^2+S^6 p=5" => ck_build(ck_disjoint(sphere_facets(2), sphere_facets(6)), 5; space = "S^2 + S^6"),
    "T^2+S^6 p=5" => ck_build(ck_disjoint(torus7_facets(), sphere_facets(6)), 5; space = "T^2 + S^6"),
    # odd classes with non-zero products (which anticommute) and a non-zero beta
    "M3xM3" => ck_build(ck_product(m3, m3), 3; space = "M(Z/3,1) x M(Z/3,1)",
                        torsion = [(1, 3), (1, 3), (2, 3), (3, 3)]),
    # beta(x)·y ≠ 0 with beta(x) and y both of odd degree: y·beta(x) = -beta(x)·y
    "M3xT^2" => ck_build(ck_product(m3, torus7_facets()), 3; space = "M(Z/3,1) x T^2",
                         torsion = [(1, 3), (2, 3), (2, 3), (3, 3)]),
    # the same with 32 isolated points: 41 classes, so no structure constants and
    # the checks compute the products (FpKernel's cup)
    "M3xM3+32pts" => ck_build(ck_disjoint(ck_product(m3, m3), [[v] for v in 0:31]), 3;
                              space = "M(Z/3,1) x M(Z/3,1) + 32 points", torsion = [(1, 3), (1, 3), (2, 3), (3, 3)]),
    # D = 6 with H^3 = ... = H^6 = 0: instances of beta_derivation, p_top_equals_power and
    # cartan_p1 exist, and none is substantive
    "T^2+D^6" => ck_build(ck_disjoint(torus7_facets(), [collect(0:6)]), 3; space = "T^2 + Delta^6"),
    # D = 7, every group 1-dimensional: H^0, H^1 = <s>, H^2 = <b>, H^3 = <sb>, H^6 = <c>, H^7 = <sc>
    "S^1x(S^2vS^6)" => ck_build(ck_product(sphere_facets(1), ck_wedge_s2_s6()), 3; space = "S^1 x (S^2 v S^6)"),
    # H^1 = <x>: beta_derivation's one instance, beta(x·x) = beta(x)·x - x·beta(x), holds whatever beta is
    "S^1xS^2" => ck_build(ck_product(sphere_facets(1), sphere_facets(2)), 3; space = "S^1 x S^2"),
    # H^2 = <u>, u·u = 0: beta(u·u) = beta(u)·u + u·beta(u) is not a tautology (|u| even)
    "S^2xS^3" => ck_build(ck_product(sphere_facets(2), sphere_facets(3)), 3; space = "S^2 x S^3"),
    # D = 8, H^2 = <u>, u·u = 0: P^1(u·u) = P^1(u)·u + u·P^1(u) is not a tautology (|u| even)
    "S^2xS^6" => ck_build(ck_product(sphere_facets(2), sphere_facets(6)), 3; space = "S^2 x S^6"),
    # liveness, as at p = 2
    "T^2+D^3" => ck_build(ck_disjoint(torus7_facets(), [collect(0:3)]), 3; space = "T^2 + Delta^3"),
    "S^1+S^1+S^3" => ck_build(ck_disjoint(sphere_facets(1), sphere_facets(1), sphere_facets(3)), 3;
                              space = "S^1 + S^1 + S^3"),
    "S^1+S^2+S^4" => ck_build(ck_disjoint(sphere_facets(1), sphere_facets(2), sphere_facets(4)), 3;
                              space = "S^1 + S^2 + S^4"),
    "S^1+S^1+S^5+S^6" => ck_build(ck_disjoint(sphere_facets(1), sphere_facets(1), sphere_facets(5), sphere_facets(6)),
                                  3; space = "S^1 + S^1 + S^5 + S^6"),
    "S^1+S^2+S^6+S^7" => ck_build(ck_disjoint(sphere_facets(1), sphere_facets(2), sphere_facets(6), sphere_facets(7)),
                                  3; space = "S^1 + S^2 + S^6 + S^7"),
    # H^1 = <x, y, z> and H^2 = H^1·H^1 (T^3), with H^6 ≠ 0: cartan_p1 on H^1 x H^1
    "T^3+S^6" => ck_build(ck_disjoint(freudenthal_t3_facets(3), sphere_facets(6)), 3; space = "T^3 + S^6"),
    # D = 12: P^2 on H^4, the one instance of p_top_equals_power with k = 2
    "S^4+S^12" => ck_build(ck_disjoint(sphere_facets(4), sphere_facets(12)), 3; space = "S^4 + S^12"),
    "S^2xS^2+S^5" => ck_build(ck_disjoint(ck_product(sphere_facets(2), sphere_facets(2)), sphere_facets(5)), 3;
                              space = "S^2 x S^2 + S^5"),
    "S^1+S^2+S^7" => ck_build(ck_disjoint(sphere_facets(1), sphere_facets(2), sphere_facets(7)), 3;
                              space = "S^1 + S^2 + S^7"))
  # the catalogue cases (skipped loudly below when the cache is absent)
  CAT = isnothing(ck_index()) ? nothing :
        Dict(("CP^3", 2) => ck_catalogue("CP^3", 2), ("CP^3", 3) => ck_catalogue("CP^3", 3),
             ("CP^3", 5) => ck_catalogue("CP^3", 5), ("RP^5", 2) => ck_catalogue("RP^5", 2),
             ("L(3,1)", 3) => ck_catalogue("L(3,1)", 3), ("CP^2", 2) => ck_catalogue("CP^2", 2),
             ("RP^4", 2) => ck_catalogue("RP^4", 2))

  # pass with a substantive instance, as the record says; fail; not_applicable
  passes(b, name) = (c = ck_eval(b)[name]; c.status == "pass" && c.n_substantive >= 1 && c.n_failed == 0 &&
                     b.record["checks"][name] == "pass")
  fails(b, r, name; H = b.H) = (c = ck_eval(b, r; H = H)[name]; c.status == "fail" && c.n_failed >= 1 &&
                                !isempty(c.first_failure))
  na(b, name) = (c = ck_eval(b)[name]; c.status == "not_applicable" && c.n_substantive == 0 && c.n_failed == 0 &&
                 b.record["checks"][name] == "not_applicable")
  # the names of the checks that fail on the record r (a forgery of b's), sorted
  failing(b, r) = sort!([c.name for c in values(ck_eval(b, r)) if c.status == "fail"])
  # the closed manifolds among the complexes built at p = 2
  closed2 = sort!([k for (k, b) in B2 if b.record["manifold"]["closed"] === true])

  @testset "the names, the details and the record's checks field" begin
    @test collect(STEENROD_CHECK_NAMES_2) == ck_NAMES_2 && collect(STEENROD_CHECK_NAMES_ODD) == ck_NAMES_ODD
    @test steenrod_check_names(2) === STEENROD_CHECK_NAMES_2
    @test steenrod_check_names(3) === steenrod_check_names(11) === STEENROD_CHECK_NAMES_ODD
    @test_throws ArgumentError steenrod_check_names(4)
    @test_throws ArgumentError steenrod_check_names(1)
    for (bs, names) in ((B2, ck_NAMES_2), (B3, ck_NAMES_ODD)), b in values(bs)
      @test [c.name for c in b.details] == names
      @test sort!(collect(keys(b.record["checks"]))) == sort(names)
      @test b.record["checks"] == Dict(c.name => c.status for c in b.details) ==
            steenrod_checks(b.record, b.g.cohomology, b.g.record, b.H)
      @test all(c -> c.status in ("pass", "fail", "not_applicable"), b.details)
      @test all(c -> c.status != "fail", b.details)
      # pure: the same details again, and from the record read back from its JSON
      again = steenrod_check_details(JSON3.read(json_string(b.record)), b.g.cohomology, b.g.record, b.H)
      @test [(c.name, c.status, c.n_instances, c.n_substantive, c.n_failed) for c in again] ==
            [(c.name, c.status, c.n_instances, c.n_substantive, c.n_failed) for c in b.details]
    end
    # counts: RP^5 at p = 2, Sq^1 Sq^2 = Sq^3 on H^0, H^1, H^2; only H^2 is substantive
    # (Sq^2 x^2 = x^4 ≠ 0, then Sq^1 x^4 = 0 = Sq^3 x^2 in H^5)
    c = ck_eval(B2["RP^5"])["adem_sq1_sq2"]
    @test (c.status, c.n_instances, c.n_substantive, c.n_failed, c.n_skipped) == ("pass", 3, 1, 0, 0)
    @test record_check_summary(c) == "adem_sq1_sq2: pass (3 instances, 1 substantive, 0 failed)"
    @test record_check_summary(ck_eval(B2["S^1+S^3"])["sq_top_equals_square"]) ==
          "sq_top_equals_square: not_applicable (1 instance, 0 substantive, 0 failed)"
    @test record_check_summary(ck_eval(B2["S^1+S^3"])["adem_sq2_sq2"]) ==
          "adem_sq2_sq2: not_applicable (0 instances, 0 substantive, 0 failed)"
    # a failed check: the summary names its first failure
    c = ck_eval(B2["RP^2"], ck_forge_op(B2["RP^2"].record, "Sq", 1, 1, 1, 1))["sq_top_equals_square"]
    @test record_check_summary(c) ==
          "sq_top_equals_square: fail (1 instance, 1 substantive, 1 failed); first failure: Sq^1 c1_1 = [0] " *
          "(the record) but c1_1·c1_1 = [1], in the stored basis of H^2"
    c = ck_eval(B2["point"])["sw_top_equals_euler_char"]
    @test (c.status, c.n_instances, c.n_substantive, c.n_failed, c.n_skipped, c.first_failure, c.note) ==
          ("not_applicable", 0, 0, 0, 0, "", "precondition: the dimension is 0 (n = D >= 1 is required)")
    @test occursin("precondition: the dimension is 0", record_check_summary(c))
  end

  # ---------------------------------------------------------------- p = 2

  @testset "sq_top_equals_square" begin
    b = B2["RP^2"]                                    # Sq^1 x = x^2 ≠ 0
    @test passes(b, "sq_top_equals_square")
    f = ck_forge_op(b.record, "Sq", 1, 1, 1, 1)       # Sq^1 x := 0
    @test fails(b, f, "sq_top_equals_square")
    @test ck_eval(b, f)["sq_top_equals_square"].first_failure ==
          "Sq^1 c1_1 = [0] (the record) but c1_1·c1_1 = [1], in the stored basis of H^2"
    @test passes(B2["RP^5"], "sq_top_equals_square")    # Sq^1 x = x^2, Sq^2 x^2 = x^4
    @test na(B2["S^2"], "sq_top_equals_square")       # no class in H^1
    @test na(B2["S^6"], "sq_top_equals_square")
    # S^1 + S^3: Sq^1 x = x·x for the class of H^1 is an instance, but H^2 = 0
    c = ck_eval(B2["S^1+S^3"])["sq_top_equals_square"]
    @test na(B2["S^1+S^3"], "sq_top_equals_square") && c.n_instances == 1
    # a square that is 0 does not excuse Sq^n x: RP^4 + S^6, Sq^3 x^3 := the class of S^6
    b = B2["RP^4+S^6"]
    f = ck_forge_op(b.record, "Sq", 3, 3, 1, 1)
    @test fails(b, f, "sq_top_equals_square")
    @test occursin("Sq^3 c3_1 = [1] (the record) but c3_1·c3_1 = [0]",
                   ck_eval(b, f)["sq_top_equals_square"].first_failure)
  end

  @testset "sq1_equals_bockstein" begin
    b = B2["RP^2"]
    @test passes(b, "sq1_equals_bockstein")
    f = ck_forge_op(b.record, "Sq", 1, 1, 1, 1)
    @test fails(b, f, "sq1_equals_bockstein")
    @test ck_eval(b, f)["sq1_equals_bockstein"].first_failure ==
          "Sq^1 c1_1 = [0] (the record) but beta c1_1 = [1] (the integral lift), in the stored basis of H^2"
    @test passes(B2["RP^5"], "sq1_equals_bockstein")
    # S^1 + S^3: Sq^1 on H^1 lands in H^2 = 0, an instance that is not substantive
    c = ck_eval(B2["S^1+S^3"])["sq1_equals_bockstein"]
    @test na(B2["S^1+S^3"], "sq1_equals_bockstein") && c.n_instances == 1
    @test na(B2["S^2"], "sq1_equals_bockstein")
  end

  @testset "sq1_rank_matches_torsion" begin
    b = B2["RP^2"]                                    # H_1 = Z/2: rank Sq^1 = 1
    @test passes(b, "sq1_rank_matches_torsion")
    @test fails(b, ck_forge_op(b.record, "Sq", 1, 1, 1, 1), "sq1_rank_matches_torsion")
    H4 = ck_forge_homology(d -> ck_set_group!(d, 1, ["4"]), b)     # H_1 = Z/4: v_2 = 2
    @test fails(b, b.record, "sq1_rank_matches_torsion"; H = H4)
    @test ck_eval(b; H = H4)["sq1_rank_matches_torsion"].first_failure ==
          "rank Sq^1 : H^1 -> H^2 is 1 (the record) but H_1(K; Z) has 0 invariant factor(s) f with v_2(f) = 1 " *
          "(its invariant factors: [4])"
    @test passes(B2["RP^5"], "sq1_rank_matches_torsion") && passes(B2["T^2"], "sq1_rank_matches_torsion")
    @test na(B2["S^2"], "sq1_rank_matches_torsion")   # n = 1 compared, but H^1 = 0
    # S^1 + S^3: n = 1 (H^1 ≠ 0, H^2 = 0) and n = 2 (H^2 = 0), neither substantive
    c = ck_eval(B2["S^1+S^3"])["sq1_rank_matches_torsion"]
    @test na(B2["S^1+S^3"], "sq1_rank_matches_torsion") && c.n_instances == 2
    # every instance is evaluated: a mismatch where H^1 = 0 (not substantive) still fails
    H2 = ck_forge_homology(d -> ck_set_group!(d, 1, ["2"]), B2["S^2"])
    c = ck_eval(B2["S^2"]; H = H2)["sq1_rank_matches_torsion"]
    @test c.status == "fail" && c.n_substantive == 0 && c.n_failed == 1
  end

  @testset "adem_sq1_sq1" begin
    b = B2["RP^3"]                                    # Sq^1 Sq^1 x = Sq^1 x^2 = 0
    @test passes(b, "adem_sq1_sq1")
    f = ck_forge_op(b.record, "Sq", 1, 2, 1, 1)       # Sq^1 x^2 := x^3
    @test fails(b, f, "adem_sq1_sq1")
    @test ck_eval(b, f)["adem_sq1_sq1"].first_failure ==
          "Sq^1 Sq^1 c1_1 = [1], not 0, in the stored basis of H^3 (Sq^1 c1_1 = [1])"
    @test passes(B2["RP^5"], "adem_sq1_sq1")
    @test na(B2["RP^2"], "adem_sq1_sq1")              # no instance: n + 2 <= 2 with n >= 1
    @test na(B2["S^1+S^3"], "adem_sq1_sq1")           # H^2 = 0
    # and H^3 = 0: S^1 + S^2 + S^4, where Sq^1 x lands in H^2 ≠ 0 but Sq^1 Sq^1 x in H^3 = 0
    c = ck_eval(B2["S^1+S^2+S^4"])["adem_sq1_sq1"]
    @test na(B2["S^1+S^2+S^4"], "adem_sq1_sq1") && c.n_instances == 2
  end

  @testset "adem_sq1_sq2" begin
    for key in ("RP^5", "RP^4+S^5")                  # Sq^1 Sq^2 x^2 = Sq^1 x^4 = 0 = Sq^3 x^2
      b = B2[key]
      @test passes(b, "adem_sq1_sq2")
      @test fails(b, ck_forge_op(b.record, "Sq", 1, 4, 1, 1), "adem_sq1_sq2")    # Sq^1 x^4 := the H^5 class
    end
    @test na(B2["RP^2"], "adem_sq1_sq2")              # no instance
    c = ck_eval(B2["S^3"])["adem_sq1_sq2"]            # on H^0: both sides zero by instability
    @test na(B2["S^3"], "adem_sq1_sq2") && c.n_instances == 1
    # the right side is compared: RP^4 + S^6 with Sq^3 x^3 := the class of S^6, while
    # Sq^1 Sq^2 x^3 = 0 (H^5 = 0)
    b = B2["RP^4+S^6"]
    f = ck_forge_op(b.record, "Sq", 3, 3, 1, 1)
    @test fails(b, f, "adem_sq1_sq2")
    @test ck_eval(b, f)["adem_sq1_sq2"].first_failure ==
          "Sq^1 Sq^2 c3_1 = [0] but Sq^3 c3_1 = [1], in the stored basis of H^6"
    # live through Sq^3 alone: S^3 + S^6, on H^3 (H^5 = 0, so Sq^1 Sq^2 is not live)
    c = ck_eval(B2["S^3+S^6"])["adem_sq1_sq2"]
    @test passes(B2["S^3+S^6"], "adem_sq1_sq2") && c.n_substantive == 1
  end

  @testset "adem_sq2_sq2" begin
    b = B2["RP^4+S^6"]                                # Sq^2 Sq^2 x^2 = Sq^2 x^4 = 0 = Sq^3 Sq^1 x^2
    @test passes(b, "adem_sq2_sq2")
    f = ck_forge_op(b.record, "Sq", 2, 4, 1, 1)       # Sq^2 x^4 := the class of S^6
    @test fails(b, f, "adem_sq2_sq2")
    @test ck_eval(b, f)["adem_sq2_sq2"].first_failure ==
          "Sq^2 Sq^2 c2_1 = [1] but Sq^3 Sq^1 c2_1 = [0], in the stored basis of H^6"
    c = ck_eval(B2["S^6"])["adem_sq2_sq2"]
    @test na(B2["S^6"], "adem_sq2_sq2") && c.n_instances == 1
    @test na(B2["RP^5"], "adem_sq2_sq2")
    # the right side is compared: Sq^1 x^2 := x^3 and Sq^3 x^3 := the class of S^6, while
    # Sq^2 Sq^2 x^2 = Sq^2 x^4 = 0 (the class of S^6 is not a multiple of x^4)
    f = ck_forge_op(ck_forge_op(b.record, "Sq", 1, 2, 1, 1), "Sq", 3, 3, 1, 1)
    @test fails(b, f, "adem_sq2_sq2")
    @test occursin("Sq^2 Sq^2 c2_1 = [0] but Sq^3 Sq^1 c2_1 = [1]", ck_eval(b, f)["adem_sq2_sq2"].first_failure)
    # live through Sq^3 Sq^1 alone: S^2 + S^3 + S^6, on H^2 (H^4 = 0, so Sq^2 Sq^2 is not live)
    c = ck_eval(B2["S^2+S^3+S^6"])["adem_sq2_sq2"]
    @test passes(B2["S^2+S^3+S^6"], "adem_sq2_sq2") && c.n_substantive == 1
  end

  @testset "cartan" begin
    b = B2["RP^3"]                                    # Sq^1(x·x) = 0 = Sq^1 x·x + x·Sq^1 x
    @test passes(b, "cartan")
    f = ck_forge_op(b.record, "Sq", 1, 2, 1, 1)
    @test fails(b, f, "cartan")
    @test occursin("Sq^1(c1_1·c1_1) = [1] but the sum over i + j = 1 of Sq^i c1_1 · Sq^j c1_1 is [0]",
                   ck_eval(b, f)["cartan"].first_failure)
    @test passes(B2["RP^5"], "cartan")
    c = ck_eval(B2["S^1+S^3"])["cartan"]              # target H^3 ≠ 0, but H^2 = 0: no live term
    @test na(B2["S^1+S^3"], "cartan") && c.n_instances == 1
    @test na(B2["T^2"], "cartan")                     # D = 2: no instance
    # k = a + b is an instance: on RP^2 x RP^2 only Sq^2(x·y) = Sq^1 x · Sq^1 y (x, y in
    # H^1) reads Sq^2 on H^2, and H^1·H^1 = H^2, so a forged Sq^2 on any class of H^2 fails
    b = B2["RP^2xRP^2"]
    @test passes(b, "cartan")
    for i in 1:3
      @test fails(b, ck_forge_op(b.record, "Sq", 2, 2, i, 1), "cartan")
    end
    # live through the left side alone: S^2 x S^2 + S^5, Sq^1(x·y) in H^5 for x, y in H^2
    # (H^3 = 0, so no term Sq^i x · Sq^j y is live); the two diagonal instances (x = y,
    # x·x = 0 over F_2, k = 1) hold identically and are not substantive
    c = ck_eval(B2["S^2xS^2+S^5"])["cartan"]
    @test passes(B2["S^2xS^2+S^5"], "cartan") && c.n_instances == 4 && c.n_substantive == 2
  end

  @testset "sw_top_equals_euler_char" begin
    b = B2["RP^2"]                                    # w_2 = x^2, chi = 1
    @test passes(b, "sw_top_equals_euler_char")
    @test fails(b, ck_forge_sw(b.record, 2, 1), "sw_top_equals_euler_char")
    @test ck_eval(b, ck_forge_sw(b.record, 2, 1))["sw_top_equals_euler_char"].first_failure ==
          "w_2 = 0 (the record) but chi(K) = 1 (from the stored basis sizes), so chi mod 2 = 1"
    # chi mod 2, not chi: S^2, chi = 2
    @test ck_eval(B2["S^2"], ck_forge_sw(B2["S^2"].record, 2, 1))["sw_top_equals_euler_char"].first_failure ==
          "w_2 = 1 (the record) but chi(K) = 2 (from the stored basis sizes), so chi mod 2 = 0"
    @test passes(B2["T^2"], "sw_top_equals_euler_char")      # w_2 = 0, chi = 0
    @test passes(B2["RP^5"], "sw_top_equals_euler_char")     # odd dimension: chi = 0
    @test fails(B2["T^2"], ck_forge_sw(B2["T^2"].record, 2, 1), "sw_top_equals_euler_char")
    @test na(B2["point"], "sw_top_equals_euler_char")        # D = 0
    @test passes(B2["S^1"], "sw_top_equals_euler_char")      # D = 1: w_1 = 0, chi = 0
    c = ck_eval(B2["S^1+S^3"])["sw_top_equals_euler_char"]   # not closed
    @test na(B2["S^1+S^3"], "sw_top_equals_euler_char") && c.note == "precondition: manifold.closed is false"
  end

  @testset "w1_zero_iff_orientable" begin
    @test passes(B2["RP^2"], "w1_zero_iff_orientable")      # w_1 ≠ 0, H_2 = 0
    b = B2["T^2"]                                           # w_1 = 0, H_2 = Z
    @test passes(b, "w1_zero_iff_orientable")
    @test fails(b, ck_forge_sw(b.record, 1, 1), "w1_zero_iff_orientable")
    @test fails(b, ck_forge_sw(b.record, 1, 2), "w1_zero_iff_orientable")   # w_1 = (0, 1): every coordinate is read
    @test ck_eval(b, ck_forge_sw(b.record, 1, 1))["w1_zero_iff_orientable"].first_failure ==
          "w_1 = [1, 0] is non-zero (the record) but the homology record's H_2(K; Z) is \"Z\""
    @test fails(b, b.record, "w1_zero_iff_orientable"; H = ck_forge_homology(d -> ck_set_group!(d, 2, String[]), b))
    @test fails(B2["RP^2"], ck_forge_sw(B2["RP^2"].record, 1, 1), "w1_zero_iff_orientable")
    @test passes(B2["RP^5"], "w1_zero_iff_orientable")      # orientable: w_1 = 0, H_5 = Z
    @test passes(B2["S^1"], "w1_zero_iff_orientable")       # D = 1: w_1 = 0, H_1 = Z
    @test ck_eval(B2["point"])["w1_zero_iff_orientable"].note ==
          "precondition: the dimension is 0 (n = D >= 1 is required)"
    c = ck_eval(B2["S^2"])["w1_zero_iff_orientable"]
    @test na(B2["S^2"], "w1_zero_iff_orientable") && c.note == "precondition: H^1 = 0, so w_1 = 0 is forced"
    @test na(B2["point"], "w1_zero_iff_orientable") && na(B2["S^1+S^3"], "w1_zero_iff_orientable")
  end

  @testset "wu_definition" begin
    @test closed2 == ["RP^2", "RP^2xRP^2", "RP^3", "RP^4", "RP^5", "S^1", "S^1xS^2", "S^2", "S^3", "S^6", "T^2", "point"]
    # RP^2: v = 1 + x, as <v_1·x, [K]> = <Sq^1 x, [K]> = <x^2, [K]> = 1; one instance per
    # k = 0, 1, 2, each substantive (H^k and H^(2-k) are non-zero)
    b = B2["RP^2"]
    c = ck_eval(b)["wu_definition"]
    @test passes(b, "wu_definition") && (c.n_instances, c.n_substantive) == (3, 3)
    f = ck_forge_wu(b.record, 1, 1)                                 # v_1 := 0
    @test failing(b, f) == ["sw_equals_sq_of_wu", "wu_definition"]
    @test ck_eval(b, f)["wu_definition"].first_failure ==
          "<v_1·c1_1, [K]> = 0 (v_1 = [0], the record's wu) but <Sq^1 c1_1, [K]> = 1 (the record's " *
          "operations), the coordinate in H^2 = F_2"
    # Sq^k y is the record's: Sq^1 x := 0 breaks the instance k = 1
    @test fails(b, ck_forge_op(b.record, "Sq", 1, 1, 1, 1), "wu_definition")
    # a zero_by_degree slot gives 0: v_2 := x^2 is compared with Sq^2 on H^0 = 0
    @test fails(b, ck_forge_wu(b.record, 2, 1), "wu_definition")
    # RP^4 (built): v = 1 + x + x^2; v_1 := 0 and v_2 := 0 each fail it
    b = B2["RP^4"]
    @test [x["coefficients"] for x in b.record["wu"]] == [["1"], ["1"], ["1"], ["0"], ["0"]]
    @test passes(b, "wu_definition") && ck_eval(b)["wu_definition"].n_substantive == 5
    @test failing(b, ck_forge_wu(b.record, 1, 1)) == ["sw_equals_sq_of_wu", "wu_definition"]
    @test failing(b, ck_forge_wu(b.record, 2, 1)) == ["sw_equals_sq_of_wu", "wu_definition"]
    # RP^2 x RP^2: v = (1 + a)(1 + b), so v_2 = ab ≠ 0
    @test any(==("1"), B2["RP^2xRP^2"].record["wu"][3]["coefficients"]) && passes(B2["RP^2xRP^2"], "wu_definition")
    # the point (D = 0): one instance, <v_0·1, [K]> = <1, [K]>
    c = ck_eval(B2["point"])["wu_definition"]
    @test passes(B2["point"], "wu_definition") && (c.n_instances, c.n_substantive) == (1, 1)
    @test fails(B2["point"], ck_forge_wu(B2["point"].record, 0, 1), "wu_definition")
    # every coefficient of wu is read: on every closed complex built here, flipping any
    # one fails the check (v_k pairs non-degenerately with H^(D-k))
    for key in closed2
      x = B2[key]
      for d in 0:dimension(x.g.cohomology.K), row in 1:n_classes(x.g.cohomology, d)
        @test fails(x, ck_forge_wu(x.record, d, row), "wu_definition")
      end
    end
    # not closed: not_applicable, with no instance
    for key in sort!(setdiff(collect(keys(B2)), closed2))
      c = ck_eval(B2[key])["wu_definition"]
      @test na(B2[key], "wu_definition") && c.n_instances == 0 && c.note == "precondition: manifold.closed is false"
    end
  end

  @testset "sw_equals_sq_of_wu" begin
    # RP^2: w = Sq(1 + x) = 1 + x + x^2; m = 0, 1, 2, each substantive
    b = B2["RP^2"]
    c = ck_eval(b)["sw_equals_sq_of_wu"]
    @test passes(b, "sw_equals_sq_of_wu") && (c.n_instances, c.n_substantive) == (3, 3)
    # Sq^j v_i is the record's: Sq^1 x := 0 makes w_2 = Sq^1 v_1 + v_2 = 0
    @test fails(b, ck_forge_op(b.record, "Sq", 1, 1, 1, 1), "sw_equals_sq_of_wu")
    # RP^4 (built): w = (1 + x)^5 = 1 + x + x^4. Flipping w_2 or w_3 fails this check alone:
    # checks 8 and 9 read only w_4 and w_1
    b = B2["RP^4"]
    @test [x["coefficients"] for x in b.record["stiefel_whitney"]] == [["1"], ["1"], ["0"], ["0"], ["1"]]
    @test passes(b, "sw_equals_sq_of_wu")
    f = ck_forge_sw(b.record, 3, 1)                                 # w_3 := x^3
    @test failing(b, f) == ["sw_equals_sq_of_wu"]
    @test ck_eval(b, f)["sw_equals_sq_of_wu"].first_failure ==
          "w_3 = [1] (the record's stiefel_whitney) but the sum over i + j = 3, j <= i, of Sq^j v_i is [0] " *
          "(the record's wu and operations), in the stored basis of H^3"
    @test failing(b, ck_forge_sw(b.record, 2, 1)) == ["sw_equals_sq_of_wu"]
    # and Sq^1 x^2 := x^3 makes w_3 = Sq^1 v_2 + v_3 = x^3
    @test fails(b, ck_forge_op(b.record, "Sq", 1, 2, 1, 1), "sw_equals_sq_of_wu")
    # an instance that is not substantive: S^2, m = 1 with H^1 = 0
    c = ck_eval(B2["S^2"])["sw_equals_sq_of_wu"]
    @test passes(B2["S^2"], "sw_equals_sq_of_wu") && (c.n_instances, c.n_substantive) == (3, 2)
    # every coefficient of stiefel_whitney is read, on every closed complex built here
    for key in closed2
      x = B2[key]
      for d in 0:dimension(x.g.cohomology.K), row in 1:n_classes(x.g.cohomology, d)
        @test fails(x, ck_forge_sw(x.record, d, row), "sw_equals_sq_of_wu")
      end
    end
    for key in sort!(setdiff(collect(keys(B2)), closed2))
      c = ck_eval(B2[key])["sw_equals_sq_of_wu"]
      @test na(B2[key], "sw_equals_sq_of_wu") && c.n_instances == 0 && c.note == "precondition: manifold.closed is false"
    end
  end

  # ---------------------------------------------------------------- odd p

  @testset "beta_rank_matches_torsion" begin
    b = B3["M3"]                                      # H_1 = Z/3: beta : H^1 -> H^2 is onto
    @test passes(b, "beta_rank_matches_torsion")
    @test fails(b, ck_forge_op(b.record, "beta", nothing, 1, 1, 1; value = 0), "beta_rank_matches_torsion")
    H9 = ck_forge_homology(d -> ck_set_group!(d, 1, ["9"]), b)     # Z/9: v_3 = 2
    @test fails(b, b.record, "beta_rank_matches_torsion"; H = H9)
    @test passes(B3["T^3"], "beta_rank_matches_torsion")         # no torsion: rank 0, substantive
    @test na(B3["S^2"], "beta_rank_matches_torsion")             # n = 0 compared, but H^1 = 0
    # beta on H^0 is read: n = 0, 1, 2 on T^3 (H_0 = Z free, so rank 0), and a forged
    # beta(1) fails; at p = 2 the check starts at n = 1 (Sq^1 on H^0 is zero_by_degree)
    b = B3["T^3"]
    @test ck_eval(b)["beta_rank_matches_torsion"].n_instances == 3
    f = ck_forge_op(b.record, "beta", nothing, 0, 1, 1)                # beta(1) := a class of H^1
    @test fails(b, f, "beta_rank_matches_torsion")
    @test occursin("rank beta : H^0 -> H^1 is 1 (the record) but H_0(K; Z) has 0",
                   ck_eval(b, f)["beta_rank_matches_torsion"].first_failure)
    @test ck_eval(B2["T^2"])["sq1_rank_matches_torsion"].n_instances == 1
  end

  @testset "beta_beta_zero" begin
    b = B3["M3+S^3"]                                  # beta beta u = beta(c v) = 0 in H^3
    @test passes(b, "beta_beta_zero")
    f = ck_forge_op(b.record, "beta", nothing, 2, 1, 1)          # beta v := the class of S^3
    @test fails(b, f, "beta_beta_zero")
    @test occursin("beta beta c1_1 = ", ck_eval(b, f)["beta_beta_zero"].first_failure)
    @test passes(B3["T^3"], "beta_beta_zero")
    @test na(B3["T^2"], "beta_beta_zero") && na(B3["M3"], "beta_beta_zero")
  end

  @testset "beta_derivation" begin
    b = B3["T^3"]                                     # beta = 0, and H^1·H^1 spans H^2
    @test passes(b, "beta_derivation")
    f = ck_forge_op(b.record, "beta", nothing, 2, 1, 1)          # beta of one H^2 class := the H^3 class
    @test fails(b, f, "beta_derivation")
    @test occursin("(-1)^1", ck_eval(b, f)["beta_derivation"].first_failure)
    @test na(B3["T^2"], "beta_derivation") && na(B3["M3"], "beta_derivation")
    # the sign (-1)^a and the order of the factors, where they matter: on M(Z/3,1) x
    # M(Z/3,1) the odd classes' products anticommute and beta ≠ 0 (14 of the 16 instances
    # substantive, read from the complete structure constants; the 2 diagonal ones on H^1
    # hold identically)
    b = B3["M3xM3"]
    c = ck_eval(b)["beta_derivation"]
    @test passes(b, "beta_derivation") && c.n_instances == 16 && c.n_substantive == 14
    @test b.g.record.structure_constants_complete
    f = ck_forge_op(b.record, "beta", nothing, 1, 1, 1)
    @test fails(b, f, "beta_derivation")
    # beta(x)·y, not y·beta(x): on M(Z/3,1) x T^2, beta(u⊗s)·(1⊗t) has both factors of odd degree
    @test passes(B3["M3xT^2"], "beta_derivation")
    # instances, none substantive: T^2 + Delta^6 (H^3 = H^4 = 0)
    c = ck_eval(B3["T^2+D^6"])["beta_derivation"]
    @test na(B3["T^2+D^6"], "beta_derivation") && c.n_instances == 9
  end

  @testset "p_top_equals_power" begin
    b = B3["S^2+S^6"]                                 # P^1 x = 0 = x^3 in H^6
    @test passes(b, "p_top_equals_power")
    f = ck_forge_op(b.record, "P", 1, 2, 1, 1)        # P^1 x := the class of S^6
    @test fails(b, f, "p_top_equals_power")
    @test ck_eval(b, f)["p_top_equals_power"].first_failure ==
          "P^1 c2_1 = [1] (the record) but c2_1^3 = [0], in the stored basis of H^6"
    @test na(B3["T^2"], "p_top_equals_power")
    @test na(B3["S^2+S^6 p=5"], "p_top_equals_power") && ck_eval(B3["S^2+S^6 p=5"])["p_top_equals_power"].n_instances == 0
    # an instance that is not substantive: T^2 + Delta^6, P^1 x = x^3 for x in H^2, H^6 = 0
    c = ck_eval(B3["T^2+D^6"])["p_top_equals_power"]
    @test na(B3["T^2+D^6"], "p_top_equals_power") && c.n_instances == 1
    # k = 2: on S^4 + S^12, P^2 x = x^3 for x in H^4 (both 0, in H^12 ≠ 0) is the one instance,
    # and P^2 x := the class of S^12 fails it
    b = B3["S^4+S^12"]
    c = ck_eval(b)["p_top_equals_power"]
    @test passes(b, "p_top_equals_power") && (c.n_instances, c.n_substantive) == (1, 1)
    @test ck_eval(b, ck_forge_op(b.record, "P", 2, 4, 1, 1))["p_top_equals_power"].first_failure ==
          "P^2 c4_1 = [1] (the record) but c4_1^3 = [0], in the stored basis of H^12"
  end

  @testset "cartan_p1" begin
    b = B3["T^2+S^6"]                                 # P^1(x·y) = 0 = P^1 x·y + x·P^1 y (P^1 = 0 on H^1)
    @test passes(b, "cartan_p1")
    f = ck_forge_op(b.record, "P", 1, 2, 1, 1)        # P^1 of the torus's H^2 class := the class of S^6
    @test fails(b, f, "cartan_p1")
    @test na(B3["T^2"], "cartan_p1")
    @test na(B3["T^2+S^6 p=5"], "cartan_p1") && ck_eval(B3["T^2+S^6 p=5"])["cartan_p1"].n_instances == 0
    # instances, none substantive: T^2 + Delta^6, x, y in H^1 with H^6 = 0
    c = ck_eval(B3["T^2+D^6"])["cartan_p1"]
    @test na(B3["T^2+D^6"], "cartan_p1") && c.n_instances == 4
    # the right side x·P^1 y, with its sign. On S^1 x (S^2 v S^6) (H^1 = <s>, H^2 = <b>,
    # H^3 = <sb>, H^6 = <c>, H^7 = <sc>) every P^1 is 0: a pass on 2 substantive instances
    # (the third, P^1(s·s) = P^1 s·s + s·P^1 s, holds whatever P^1 is: s·s = 0 and the
    # right side cancels). P^1 b := c alone breaks P^1(s·b) = s·P^1 b; then P^1(sb) := s·c
    # (in stored coordinates: c1_1·c2_1 = λ c3_1 and c1_1·c6_1 = μ c7_1, so
    # P^1 c3_1 := μ/λ c7_1) restores every instance, with x·P^1 y = s·c ≠ 0 on the right
    b = B3["S^1x(S^2vS^6)"]
    c = ck_eval(b)["cartan_p1"]
    @test passes(b, "cartan_p1") && c.n_instances == 3 && c.n_substantive == 2
    S = b.g.cohomology
    λ, μ = only(cup(S, (1, 1), (2, 1))), only(cup(S, (1, 1), (6, 1)))
    @test λ != 0 && μ != 0
    f = ck_forge_op(b.record, "P", 1, 2, 1, 1; value = 1)
    @test fails(b, f, "cartan_p1")
    g = ck_forge_op(f, "P", 1, 3, 1, 1; value = mod(invmod(λ, 3) * μ, 3))
    c = ck_eval(b, g)["cartan_p1"]
    @test c.status == "pass" && c.n_substantive == 2 && c.n_failed == 0
  end

  @testset "diagonal instances that hold by graded commutativity are not substantive" begin
    # S^1 x S^2 (H^1 = <x>, H^2 = <y>, H^3 = <xy>, x·x = 0): cartan's one instance at p = 2
    # and beta_derivation's one at p = 3 hold whatever the operations are, so neither check
    # passes on them; forged operations that fail other checks leave both not_applicable
    b = B2["S^1xS^2"]
    c = ck_eval(b)["cartan"]
    @test na(b, "cartan") && c.n_instances == 1
    f = ck_forge_op(ck_forge_op(b.record, "Sq", 1, 1, 1, 1), "Sq", 1, 2, 1, 1)   # Sq^1 x := y, Sq^1 y := xy
    cs = ck_eval(b, f)
    @test cs["sq1_equals_bockstein"].status == "fail" && cs["adem_sq1_sq1"].status == "fail"
    @test cs["cartan"].status == "not_applicable" && cs["cartan"].n_substantive == 0
    b = B3["S^1xS^2"]
    c = ck_eval(b)["beta_derivation"]
    @test na(b, "beta_derivation") && c.n_instances == 1
    f = ck_forge_op(ck_forge_op(b.record, "beta", nothing, 1, 1, 1), "beta", nothing, 2, 1, 1)
    cs = ck_eval(b, f)
    @test cs["beta_rank_matches_torsion"].status == "fail" && cs["beta_beta_zero"].status == "fail"
    @test cs["beta_derivation"].status == "not_applicable" && cs["beta_derivation"].n_substantive == 0
    # the exclusion is exactly the diagonal tautology: a diagonal cartan instance with
    # x·x ≠ 0 (RP^3: Sq^1(x·x) is read) stays substantive, as do the off-diagonal ones
    @test ck_eval(B2["RP^3"])["cartan"].n_substantive == 1 && passes(B2["RP^3"], "cartan")
    @test ck_eval(B3["T^3"])["beta_derivation"].n_substantive == 6        # 9 instances on H^1 x H^1, 3 diagonal
    # and the same for cartan_p1: on T^3 + S^6, of its 9 instances on H^1 x H^1 the 6 off the
    # diagonal are substantive (H^2 and H^6 are non-zero), the 3 diagonal ones are not
    c = ck_eval(B3["T^3+S^6"])["cartan_p1"]
    @test passes(B3["T^3+S^6"], "cartan_p1") && (c.n_instances, c.n_substantive) == (9, 6)
  end

  @testset "diagonal instances that are not tautologies stay substantive, and can fail" begin
    # The exclusion is exactly the three tautologies: k odd for cartan, |x| odd for
    # beta_derivation and cartan_p1. With k or |x| even, x·x = 0 makes the left side 0 but the
    # right side does not cancel: Sq^k(x·x) = (Sq^(k/2) x)^2 (the terms (i, j) and (j, i) with
    # i ≠ j cancel in pairs), beta(x·x) = 2 beta(x)·x, P^1(x·x) = 2 P^1(x)·x, which forged
    # operations make non-zero.
    # cartan, k even. S^1 + S^2 + S^4 (H^1 = <x>, H^2 = <y>, H^4 = <z>): the four instances are
    # (x, x) with k = 1 (a tautology) and k = 2, and (x, y), (y, x) with k = 1
    c = ck_eval(B2["S^1+S^2+S^4"])["cartan"]
    @test passes(B2["S^1+S^2+S^4"], "cartan") && (c.n_instances, c.n_substantive) == (4, 3)
    # such an instance fails when (Sq^1 x)^2 can be made non-zero. S^1 + RP^4, H^1 = <s, x>, with
    # c1_1 = s (s·s = 0) and c1_2·c1_2 = x^2: 12 instances, all substantive but the tautology
    # (c1_1, c1_1) with k = 1, and Sq^1 c1_1 := c2_1 = x^2 makes the right side of
    # Sq^2(c1_1·c1_1) x^4 ≠ 0
    b = B2["S^1+RP^4"]
    S = b.g.cohomology
    @test all(iszero, cup(S, (1, 1), (1, 1))) && !all(iszero, cup(S, (1, 2), (1, 2)))
    c = ck_eval(b)["cartan"]
    @test passes(b, "cartan") && (c.n_instances, c.n_substantive) == (12, 11)
    f = ck_forge_op(b.record, "Sq", 1, 1, 1, 1)
    @test fails(b, f, "cartan")
    @test ck_eval(b, f)["cartan"].first_failure ==
          "Sq^2(c1_1·c1_1) = [0] but the sum over i + j = 2 of Sq^i c1_1 · Sq^j c1_1 is [1], in the stored basis " *
          "of H^4"
    # beta_derivation, |x| even. S^2 x S^3 at p = 3 (H^2 = <u>, H^3 = <v>, H^5 = <uv>): one
    # instance, beta(u·u) = beta(u)·u + u·beta(u), and beta u := v fails it
    b = B3["S^2xS^3"]
    c = ck_eval(b)["beta_derivation"]
    @test passes(b, "beta_derivation") && (c.n_instances, c.n_substantive) == (1, 1)
    f = ck_forge_op(b.record, "beta", nothing, 2, 1, 1)
    @test fails(b, f, "beta_derivation")
    @test ck_eval(b, f)["beta_derivation"].first_failure ==
          "beta(c2_1·c2_1) = [0] but beta(c2_1)·c2_1 + (-1)^2 c2_1·beta(c2_1) = [2], in the stored basis of H^5"
    # cartan_p1, |x| even. S^2 x S^6 at p = 3 (H^2 = <u>, H^6 = <v>, H^8 = <uv>): one instance,
    # P^1(u·u) = P^1(u)·u + u·P^1(u), and P^1 u := v fails it. The catalogue has no cartan_p1
    # instance, so built complexes alone pin this
    b = B3["S^2xS^6"]
    c = ck_eval(b)["cartan_p1"]
    @test passes(b, "cartan_p1") && (c.n_instances, c.n_substantive) == (1, 1)
    f = ck_forge_op(b.record, "P", 1, 2, 1, 1)
    @test fails(b, f, "cartan_p1")
    @test ck_eval(b, f)["cartan_p1"].first_failure ==
          "P^1(c2_1·c2_1) = [0] but P^1(c2_1)·c2_1 + c2_1·P^1(c2_1) = [2], in the stored basis of H^8"
  end

  @testset "each part of a liveness rule matters alone" begin
    # An instance is substantive when its target group is non-zero and some term of the
    # identity could be: each rule is a conjunction, some of whose parts are disjunctions.
    # In each complex below one part is false on every instance while the others hold, so
    # the check is not_applicable with instances: a rule that dropped or weakened that part
    # would make it pass. (The cases where a part alone makes an instance live are in each
    # check's testset above.)
    nai(b, name, n) = na(b, name) && ck_eval(b)[name].n_instances == n
    # cartan. T^2 + Delta^3 (H^1 = <x, y>, H^2 = <xy>, H^3 = 0): the target H^3 is 0, though
    # H^2 = H^1·H^1 is not. S^1 + S^1 + S^3 (H^1 = <x, y>, H^2 = 0, H^3 ≠ 0): the target is
    # not, but x·y = 0 and every term Sq^i x · Sq^j y has a factor in H^2 = 0; the two
    # instances (x, y) and (y, x) are off the diagonal, so not tautologies
    @test nai(B2["T^2+D^3"], "cartan", 4) && nai(B2["S^1+S^1+S^3"], "cartan", 4)
    # adem_sq1_sq2, Sq^1 Sq^2 x = Sq^3 x for x in H^n. S^2 x S^2 + Delta^5, n = 2: the target
    # H^5 is 0, though H^4 is not. S^2 + S^5, n = 2: the target is not, but Sq^2 x lands in
    # H^4 = 0 and Sq^3 x = 0 by instability (n < 3). S^1 + S^3 + S^4, n = 1: H^3 and H^4 are
    # non-zero, but Sq^2 x = 0 = Sq^3 x by instability (n < 2). S^2 + S^3 + S^5, n = 2: the target
    # and H^3 are non-zero, but Sq^2 x lands in H^4 = 0 (the group read is H^(n+2), not H^(n+1))
    @test nai(B2["S^2xS^2+D^5"], "adem_sq1_sq2", 4) && nai(B2["S^2+S^5"], "adem_sq1_sq2", 3) &&
          nai(B2["S^1+S^3+S^4"], "adem_sq1_sq2", 4) && nai(B2["S^2+S^3+S^5"], "adem_sq1_sq2", 4)
    # adem_sq2_sq2, Sq^2 Sq^2 x = Sq^3 Sq^1 x. S^2 + S^4 + Delta^6, n = 2: the target H^6 is 0,
    # though H^4 is not. S^1 + S^2 + S^5, n = 1: the target and H^2 are non-zero, but Sq^2 x = 0
    # and Sq^1 x lies in H^2, where Sq^3 is 0 by instability (n < 2). S^2 + S^6, n = 2: the
    # target is non-zero, but Sq^2 x and Sq^1 x land in H^4 = 0 and H^3 = 0
    @test nai(B2["S^2+S^4+D^6"], "adem_sq2_sq2", 4) && nai(B2["S^1+S^2+S^5"], "adem_sq2_sq2", 4) &&
          nai(B2["S^2+S^6"], "adem_sq2_sq2", 3)
    # and live through Sq^2 Sq^2 alone: S^2 + S^4 + S^6, n = 2 (H^4 ≠ 0, H^3 = 0, so Sq^1 x = 0);
    # S^2 + S^3 + S^6, in adem_sq2_sq2's testset, is live through Sq^3 Sq^1 alone
    c = ck_eval(B2["S^2+S^4+S^6"])["adem_sq2_sq2"]
    @test passes(B2["S^2+S^4+S^6"], "adem_sq2_sq2") && (c.n_instances, c.n_substantive) == (4, 1)
    # beta_derivation, at p = 3, on the same T^2 + Delta^3 (the target H^3 is 0) and
    # S^1 + S^1 + S^3 (x·y, beta(x)·y and x·beta(y) all have a factor in H^2 = 0)
    @test nai(B3["T^2+D^3"], "beta_derivation", 4) && nai(B3["S^1+S^1+S^3"], "beta_derivation", 4)
    # and live through one term alone: S^1 + S^2 + S^4 (H^1 = <x>, H^2 = <y>, H^4 = <z>, beta = 0).
    # Of the three instances, (x, x) is the diagonal tautology; (x, y) is live through
    # beta(x)·y in H^2·H^2 alone (x·y and x·beta(y) lie in H^3 = 0), and (y, x) through
    # y·beta(x) alone
    c = ck_eval(B3["S^1+S^2+S^4"])["beta_derivation"]
    @test passes(B3["S^1+S^2+S^4"], "beta_derivation") && (c.n_instances, c.n_substantive) == (3, 2)
    # and through beta(x·y) alone, with H^(a+b) of dimension 1: S^2 x S^2 + S^5 (H^2 = <u, v>,
    # H^4 = <uv>, H^5 ≠ 0, H^3 = 0), all four instances on H^2 x H^2
    c = ck_eval(B3["S^2xS^2+S^5"])["beta_derivation"]
    @test passes(B3["S^2xS^2+S^5"], "beta_derivation") && (c.n_instances, c.n_substantive) == (4, 4)
    # cartan_p1, P^1(x·y) = P^1 x · y + x · P^1 y, where P^1 is 0 on degrees below 2. On
    # S^1 + S^1 + S^5 + S^6 (H^1 = <x, y>, H^2 = 0): the target H^6 is non-zero, but x·y = 0 and
    # P^1 vanishes on H^1, though H^5 is non-zero
    @test nai(B3["S^1+S^1+S^5+S^6"], "cartan_p1", 4)
    # S^1 + S^2 + S^7 (H^1 = <x>, H^2 = <y>, H^7 ≠ 0): the target is non-zero and y has degree 2,
    # but P^1 y lands in H^6 = 0 (and x·y in H^3 = 0)
    @test nai(B3["S^1+S^2+S^7"], "cartan_p1", 3)
    # live through one term alone: S^1 + S^2 + S^6 + S^7 (H^1 = <x>, H^2 = <y>, H^6, H^7 ≠ 0,
    # H^3 = 0). (x, x) is the diagonal tautology; (x, y) is live through x·P^1 y alone, and
    # (y, x) through P^1 y·x alone
    c = ck_eval(B3["S^1+S^2+S^6+S^7"])["cartan_p1"]
    @test passes(B3["S^1+S^2+S^6+S^7"], "cartan_p1") && (c.n_instances, c.n_substantive) == (3, 2)
  end

  @testset "products computed when the ring record stores none" begin
    # over 40 classes: structure_constants_complete is false and the list is empty, so the
    # checks read FpKernel's cup products (memoised), never the empty table
    for (b, name) in ((B2["RP^2+K_11"], "sq_top_equals_square"), (B3["M3xM3+32pts"], "beta_derivation"))
      @test !b.g.record.structure_constants_complete && isempty(b.g.record.structure_constants)
      @test startswith(b.record["method"]["checks"]["products"], "the ring record stores no structure constants")
      @test passes(b, name)
    end
    # Sq^1 x = x·x ≠ 0 for RP^2's class (an empty table would say x·x = 0)
    @test ck_eval(B2["RP^2+K_11"])["sq_top_equals_square"].n_substantive == 46
    # x·y = -y·x for odd x, y: the products are taken in the order of the instance
    c = ck_eval(B3["M3xM3+32pts"])["beta_derivation"]
    @test c.n_instances == 16 && c.n_substantive == 14
    @test fails(B3["M3xM3+32pts"], ck_forge_op(B3["M3xM3+32pts"].record, "beta", nothing, 1, 1, 1), "beta_derivation")
  end

  @testset "catalogue cases (cache/canonical, records/)" begin
    if isnothing(CAT)
      ck_skip("the catalogue cases of the record checks")
    else
      b = CAT[("CP^3", 2)]                            # Sq^2 Sq^2 y = Sq^2 y^2 = 0 = Sq^3 Sq^1 y
      @test passes(b, "adem_sq2_sq2") && passes(b, "cartan") && passes(b, "sq_top_equals_square")
      @test fails(b, ck_forge_op(b.record, "Sq", 2, 4, 1, 1), "adem_sq2_sq2")
      b = CAT[("CP^3", 3)]                            # P^1 y = y^3
      @test passes(b, "p_top_equals_power")
      @test fails(b, ck_forge_op(b.record, "P", 1, 2, 1, 1), "p_top_equals_power")
      @test na(b, "cartan_p1")                        # H^1 = 0 and H^2·H^2 has no room: no instance
      @test na(CAT[("CP^3", 5)], "p_top_equals_power")
      b = CAT[("RP^5", 2)]
      @test passes(b, "adem_sq1_sq2") && passes(b, "adem_sq1_sq1") && passes(b, "cartan")
      @test fails(b, ck_forge_op(b.record, "Sq", 1, 4, 1, 1), "adem_sq1_sq2")
      # L(3,1): beta u = v and u·v ≠ 0, but the one instance of beta_derivation,
      # beta(u·u) = 0 = beta(u)·u - u·beta(u), holds whatever beta is (graded
      # commutativity), so it is not substantive (M(Z/3,1) x M(Z/3,1) above pins the sign)
      b = CAT[("L(3,1)", 3)]
      @test na(b, "beta_derivation") && passes(b, "beta_beta_zero") && passes(b, "beta_rank_matches_torsion")
      @test fails(b, ck_forge_op(b.record, "beta", nothing, 2, 1, 1), "beta_beta_zero")
      # the products were read from the complete structure constants
      @test b.g.record.structure_constants_complete
      # wu_definition and sw_equals_sq_of_wu. CP^2: Sq^2 y = y^2, so v = 1 + y and
      # w = Sq(v) = 1 + y + y^2
      b = CAT[("CP^2", 2)]
      @test [x["coefficients"] for x in b.record["wu"]] == [["1"], [], ["1"], [], ["0"]]
      @test [x["coefficients"] for x in b.record["stiefel_whitney"]] == [["1"], [], ["1"], [], ["1"]]
      @test passes(b, "wu_definition") && passes(b, "sw_equals_sq_of_wu") && b.g.record.structure_constants_complete
      f = ck_forge_wu(b.record, 2, 1)                                # v_2 := 0
      @test failing(b, f) == ["sw_equals_sq_of_wu", "wu_definition"]
      @test ck_eval(b, f)["wu_definition"].first_failure ==
            "<v_2·x2, [K]> = 0 (v_2 = [0], the record's wu) but <Sq^2 x2, [K]> = 1 (the record's operations), " *
            "the coordinate in H^4 = F_2"
      f = ck_forge_sw(b.record, 2, 1)                                # w_2 := 0
      @test failing(b, f) == ["sw_equals_sq_of_wu"]
      @test ck_eval(b, f)["sw_equals_sq_of_wu"].first_failure ==
            "w_2 = [0] (the record's stiefel_whitney) but the sum over i + j = 2, j <= i, of Sq^j v_i is [1] " *
            "(the record's wu and operations), in the stored basis of H^2"
      @test fails(b, ck_forge_op(b.record, "Sq", 2, 2, 1, 1), "wu_definition")      # Sq^2 y := 0
      # RP^4: v = 1 + x + x^2, w = (1 + x)^5 = 1 + x + x^4
      b = CAT[("RP^4", 2)]
      @test [x["coefficients"] for x in b.record["wu"]] == [["1"], ["1"], ["1"], ["0"], ["0"]]
      @test [x["coefficients"] for x in b.record["stiefel_whitney"]] == [["1"], ["1"], ["0"], ["0"], ["1"]]
      @test passes(b, "wu_definition") && passes(b, "sw_equals_sq_of_wu")
      f = ck_forge_wu(b.record, 1, 1)                                # v_1 := 0
      @test failing(b, f) == ["sw_equals_sq_of_wu", "wu_definition"]
      @test startswith(ck_eval(b, f)["wu_definition"].first_failure,
                       "<v_1·x3, [K]> = 0 (v_1 = [0], the record's wu) but <Sq^1 x3, [K]> = 1")    # Sq^1 x^3 = x^4
      f = ck_forge_sw(b.record, 3, 1)                                # w_3 flipped: 0 -> 1
      @test failing(b, f) == ["sw_equals_sq_of_wu"]
      @test startswith(ck_eval(b, f)["sw_equals_sq_of_wu"].first_failure, "w_3 = [1] (the record's stiefel_whitney)")
    end
  end

  @testset "a slot not computed: its instances are skipped, never compared" begin
    b = B2["RP^2"]
    cs = ck_eval(b, ck_not_computed(b.record, "Sq", 1, 1))
    for name in ("sq_top_equals_square", "sq1_equals_bockstein", "sq1_rank_matches_torsion")
      @test cs[name].status == "not_applicable" && cs[name].n_skipped == 1 && cs[name].n_substantive == 0
      @test occursin("1 skipped (a slot not computed)", record_check_summary(cs[name]))
    end
    @test cs["sw_top_equals_euler_char"].status == "pass"          # needs no slot
    # wu_definition's instance k = 1 (Sq^1 x) and sw_equals_sq_of_wu's m = 2 (Sq^1 v_1) are
    # skipped; their other instances are compared, and substantive
    for (name, n) in (("wu_definition", 3), ("sw_equals_sq_of_wu", 3))
      @test (cs[name].status, cs[name].n_instances, cs[name].n_skipped, cs[name].n_substantive) == ("pass", n, 1, n - 1)
    end
    # (status, instances, substantive, skipped) of the checks named
    counts(cs, names) = [(cs[n].status, cs[n].n_instances, cs[n].n_substantive, cs[n].n_skipped) for n in names]
    # every other check that reads a slot. RP^4 + S^6 (D = 6, H^1..H^4 = <x>..<x^4>, H^6 = <s>)
    # with Sq^1 on H^2 "not computed": sq1_equals_bockstein and sq1_rank_matches_torsion skip
    # n = 2; adem_sq1_sq1 skips n = 1 (Sq^1 Sq^1 x reads it second) and n = 2; adem_sq1_sq2
    # skips the two classes of H^0 (Sq^1 Sq^2 1 reads it on Sq^2 1 in H^2); adem_sq2_sq2 skips
    # n = 2; cartan skips the 9 of its 18 instances whose Sq^k on H^(a+b), or a term's Sq^1 on a
    # factor of degree 2, is that slot: (a, b) = (1, 1) with k = 1, (1, 2), (2, 1), (2, 2) with
    # k = 1, 2, and (2, 3), (3, 2) with k = 1. With the slot computed, all are compared
    b = B2["RP^4+S^6"]
    @test counts(ck_eval(b), ck_NAMES_2[2:7]) ==
          [("pass", 4, 3, 0), ("pass", 5, 3, 0), ("pass", 4, 2, 0), ("pass", 5, 1, 0), ("pass", 4, 1, 0),
           ("pass", 18, 13, 0)]
    @test counts(ck_eval(b, ck_not_computed(b.record, "Sq", 1, 2)), ck_NAMES_2[2:7]) ==
          [("pass", 4, 2, 1), ("pass", 5, 2, 1), ("not_applicable", 4, 0, 2), ("pass", 5, 1, 2),
           ("not_applicable", 4, 0, 1), ("pass", 18, 7, 9)]
    # at odd p. T^3 with beta on H^2 "not computed": beta_rank_matches_torsion skips n = 2,
    # beta_beta_zero its 3 instances (beta beta x reads it second), beta_derivation its 9 (each
    # reads beta on H^(a+b) = H^2)
    b = B3["T^3"]
    @test counts(ck_eval(b, ck_not_computed(b.record, "beta", nothing, 2)), ck_NAMES_ODD[1:3]) ==
          [("pass", 3, 2, 1), ("not_applicable", 3, 0, 3), ("not_applicable", 9, 0, 9)]
    # S^1 x (S^2 v S^6) at p = 3 with P^1 on H^2 "not computed": p_top_equals_power's one instance
    # (P^1 b = b^3) and the three of cartan_p1 ((s, s), (s, b), (b, s): each reads P^1 on H^2,
    # on the product or on a factor) are skipped
    b = B3["S^1x(S^2vS^6)"]
    @test counts(ck_eval(b), ck_NAMES_ODD[4:5]) == [("pass", 1, 1, 0), ("pass", 3, 2, 0)]
    @test counts(ck_eval(b, ck_not_computed(b.record, "P", 1, 2)), ck_NAMES_ODD[4:5]) ==
          [("not_applicable", 1, 0, 1), ("not_applicable", 3, 0, 3)]
  end

  @testset "refusals: inputs that do not belong together, records the checks cannot read" begin
    b, S, rec = B2["RP^2"], B2["RP^2"].g.cohomology, B2["RP^2"].g.record
    bad(f!) = (r = deepcopy(b.record); f!(r); try steenrod_check_details(r, S, rec, b.H); nothing catch e; e end)
    e = bad(r -> (r["operations"][1]["a"]["label"] = "other"))
    @test e isa ArgumentError && occursin("its stored label is \"c1_1\"", e.msg)
    e = bad(r -> empty!(r["operations"]))
    @test e isa ArgumentError && occursin("has no entry for Sq^1 of c1_1", e.msg)
    e = bad(r -> push!(r["operations"], deepcopy(r["operations"][1])))
    @test e isa ArgumentError && occursin("a second entry", e.msg)
    e = bad(r -> (r["operations"][1]["coefficients"] = ["1", "0"]))
    @test e isa ArgumentError && occursin("not 1 residue strings", e.msg)
    e = bad(r -> (r["operations"][1]["coefficients"] = ["2"]))
    @test e isa ArgumentError && e.msg == "operations[0]: \"2\" is not a residue in 0:1"
    e = bad(r -> filter!(s -> !(s["k"] == 1 && s["degree"] == 1), r["slots"]))
    @test e isa ArgumentError && occursin("an entry for Sq^1 on H^1, which is not a computed slot", e.msg)
    e = bad(r -> (filter!(s -> !(s["k"] == 1 && s["degree"] == 1), r["slots"]); empty!(r["operations"])))
    @test e isa ArgumentError && occursin("no slot for Sq^1 on H^1, which a check needs", e.msg)
    e = bad(r -> push!(r["slots"], deepcopy(r["slots"][1])))
    @test e isa ArgumentError && occursin("a second slot", e.msg)
    # the refusals of an entry name the operation by its k, not its degree: Sq^1 on H^2 (RP^3)
    br3 = B2["RP^3"]
    bad3(f!) = (r = deepcopy(br3.record); f!(r);
                try steenrod_check_details(r, br3.g.cohomology, br3.g.record, br3.H); nothing catch e; e end)
    sq12e(x) = x["op"] == "Sq" && x["k"] == 1 && x["a"]["degree"] == 2
    e = bad3(r -> filter!(!sq12e, r["operations"]))
    @test e isa ArgumentError && e.msg == "the record has no entry for Sq^1 of c2_1, in a computed slot"
    e = bad3(r -> push!(r["operations"], deepcopy(only(filter(sq12e, r["operations"])))))
    @test e isa ArgumentError && endswith(e.msg, ": a second entry for Sq^1 of c2_1")
    e = bad3(r -> filter!(x -> !(x["op"] == "Sq" && x["k"] == 1 && x["degree"] == 2), r["slots"]))
    @test e isa ArgumentError && endswith(e.msg, ": an entry for Sq^1 on H^2, which is not a computed slot of the record")
    e = bad(r -> (only(s for s in r["slots"] if s["k"] == 1 && s["degree"] == 1)["status"] = "zero_by_degree"))
    @test e isa ArgumentError && occursin("is zero_by_degree, but it is stable", e.msg)
    # and an unstable slot (Sq^2 on H^0) is zero_by_degree, neither computed nor "not computed"
    e = bad(r -> (only(s for s in r["slots"] if s["k"] == 2 && s["degree"] == 0)["status"] = "computed"))
    @test e isa ArgumentError && occursin("slots[2]: Sq^2 on H^0 is zero by instability, not computed", e.msg)
    e = bad(r -> merge!(only(s for s in r["slots"] if s["k"] == 2 && s["degree"] == 0),
                        Dict("status" => "not computed", "reason" => "a test")))
    @test e isa ArgumentError &&
          occursin("slots[2]: Sq^2 on H^0 is zero by instability: its status is zero_by_degree, not \"not computed\"",
                   e.msg)
    # what that refusal closes. On S^1 x S^2 (closed, v = w = 1), v_2 := c2_1 and w_2 := c2_1
    # (Sq(v) in degree 2 for that v) fail wu_definition alone: <v_2·c1_1, [K]> = 1 but
    # <Sq^2 c1_1, [K]> = 0. With the unstable slot Sq^2 on H^1 "not computed", that instance
    # would be skipped and every check would pass on the wrong Wu class
    bw = B2["S^1xS^2"]
    rw = deepcopy(bw.record)
    rw["wu"][3]["coefficients"], rw["stiefel_whitney"][3]["coefficients"] = ["1"], ["1"]
    @test failing(bw, rw) == ["wu_definition"]
    slot = only(s for s in rw["slots"] if s["k"] == 2 && s["degree"] == 1)
    slot["status"], slot["reason"] = "not computed", "a test"
    e = try steenrod_check_details(rw, bw.g.cohomology, bw.g.record, bw.H); nothing catch err; err end
    @test e isa ArgumentError && occursin("Sq^2 on H^1 is zero by instability: its status is zero_by_degree", e.msg)
    # the same refusals at odd p, where the unstable slots are P's and beta is stable. On
    # S^1 x (S^2 v S^6) at p = 3 (D = 7; H^1 = <s>, H^2 = <b>, H^3 = <sb>, H^7 = <sc>),
    # P^1 c3_1 := c7_1 fails cartan_p1 alone: P^1(s·b) ≠ 0 but P^1 s·b + s·P^1 b = 0. Every
    # instance of cartan_p1 also needs the unstable slot P^1 on H^1: with it "not computed",
    # all three would be skipped and no check would fail on the wrong P^1 c3_1. That slot
    # "computed" is refused too, and so is a stable slot (P^1 on H^2, beta on H^1)
    # zero_by_degree
    bq = B3["S^1x(S^2vS^6)"]
    fq = ck_forge_op(bq.record, "P", 1, 3, 1, 1)
    @test failing(bq, fq) == ["cartan_p1"]
    slotq(rq, op, k, n) = only(s for s in rq["slots"] if s["op"] == op && s["k"] == k && s["degree"] == n)
    badq(f!, r0) = (rq = deepcopy(r0); f!(rq);
                    try steenrod_check_details(rq, bq.g.cohomology, bq.g.record, bq.H); nothing catch err; err end)
    e = badq(rq -> merge!(slotq(rq, "P", 1, 1), Dict("status" => "not computed", "reason" => "a test")), fq)
    @test e isa ArgumentError &&
          occursin("slots[8]: P^1 on H^1 is zero by instability: its status is zero_by_degree, not \"not computed\"",
                   e.msg)
    e = badq(rq -> (slotq(rq, "P", 1, 1)["status"] = "computed"), fq)
    @test e isa ArgumentError && occursin("slots[8]: P^1 on H^1 is zero by instability, not computed", e.msg)
    # a stable slot zero_by_degree, its entries removed: accepted, the checks would read it as 0
    zq(op, k, n) = badq(bq.record) do rq
      merge!(slotq(rq, op, k, n), Dict("status" => "zero_by_degree", "reason" => "a test"))
      filter!(x -> !(x["op"] == op && x["k"] == k && x["a"]["degree"] == n), rq["operations"])
    end
    e = zq("P", 1, 2)
    @test e isa ArgumentError && occursin("slots[9]: P^1 on H^2 is zero_by_degree, but it is stable", e.msg)
    e = zq("beta", nothing, 1)
    @test e isa ArgumentError && occursin("slots[1]: beta on H^1 is zero_by_degree, but it is stable", e.msg)
    # the shape of a slot or an entry ("Structural refusals"): an operation that does not exist
    # at p, an image degree other than the one its op, k and n give, or above D, and a list, an
    # object or a value of the wrong kind. Each forgery changes a copy of a built record (a slot
    # or an entry added is a changed copy of one of its own), and is refused with exactly its
    # message. RP^2 at p = 2 (D = 2, one class in each degree): slots[0] and slots[2] are Sq^1
    # and Sq^2 on H^0 (zero_by_degree), slots[1] is Sq^1 on H^1, computed, whose one entry is
    # operations[0] (Sq^1 c1_1); a slot added is slots[3]. Julia 1.12's @test_throws, given an
    # exception value, compares its fields but not its type (ArgumentError("m") passes on
    # error("m")), so the forgeries run through argerr: it lets an ArgumentError through, and
    # turns any other exception into one whose message no test expects
    argerr(f) = try
      f()
    catch thrown
      thrown isa ArgumentError ? rethrow() : error("not an ArgumentError: $(repr(thrown))")
    end
    shape2(f!) = (rs = deepcopy(b.record); f!(rs); argerr(() -> steenrod_check_details(rs, S, rec, b.H)))
    sq11(rs) = slotq(rs, "Sq", 1, 1)
    sq11e(rs) = only(rs["operations"])
    # an operation that does not exist at p = 2: Sq^0 (a slot with its entry, Sq^0 c1_1 := 0,
    # which no check reads: they take Sq^0 = id), an op other than Sq (P; beta, with its null k;
    # "sq"), or missing (compared with isequal, so refused, not a TypeError), a k that is not an
    # integer (1.0, or true: a Bool is not one here; null, and "1", which prints with its quotes;
    # neither may reach an order comparison) or is negative (a slot Sq^-1 on H^1, into H^0, not
    # computed)
    @test_throws ArgumentError("slots[3]: \"Sq\"^0 is not an operation at p = 2") shape2() do rs
      push!(rs["slots"], merge!(copy(sq11(rs)), Dict("k" => 0, "image_degree" => 1)))
      push!(rs["operations"], merge!(deepcopy(sq11e(rs)), Dict("k" => 0, "image_degree" => 1,
                                                               "coefficients" => ["0"])))
    end
    @test_throws ArgumentError("slots[3]: \"P\"^1 is not an operation at p = 2") shape2() do rs
      push!(rs["slots"], merge!(copy(sq11(rs)), Dict("op" => "P", "status" => "not computed", "reason" => "a test")))
    end
    @test_throws ArgumentError("slots[1]: \"beta\"^nothing is not an operation at p = 2") shape2() do rs
      merge!(sq11(rs), Dict("op" => "beta", "k" => nothing))
    end
    @test_throws ArgumentError("slots[1]: \"sq\"^1 is not an operation at p = 2") shape2() do rs
      sq11(rs)["op"] = "sq"
    end
    @test_throws ArgumentError("slots[1]: missing^1 is not an operation at p = 2") shape2() do rs
      sq11(rs)["op"] = missing
    end
    @test_throws ArgumentError("slots[1]: \"Sq\"^1.0 is not an operation at p = 2") shape2() do rs
      sq11(rs)["k"] = 1.0
    end
    @test_throws ArgumentError("slots[1]: \"Sq\"^true is not an operation at p = 2") shape2() do rs
      sq11(rs)["k"] = true
    end
    @test_throws ArgumentError("slots[1]: \"Sq\"^nothing is not an operation at p = 2") shape2() do rs
      sq11(rs)["k"] = nothing
    end
    @test_throws ArgumentError("slots[1]: \"Sq\"^\"1\" is not an operation at p = 2") shape2() do rs
      sq11(rs)["k"] = "1"
    end
    @test_throws ArgumentError("slots[3]: \"Sq\"^-1 is not an operation at p = 2") shape2() do rs
      push!(rs["slots"], merge!(copy(sq11(rs)), Dict("k" => -1, "image_degree" => 0, "status" => "not computed",
                                                    "reason" => "a test")))
    end
    # the image degree: Sq^1 on H^1, its slot and its entry relabelled into H^0 (as large as
    # H^2, so that its matrix reads the same) or above D; Sq^1 on H^0 (zero_by_degree)
    # relabelled into H^2 (as large as H^1), above the image degree its op gives but within D;
    # and a slot Sq^1 on H^2 = H^D, with its entry, whose image degree 3 is the one its op
    # gives, but above D (a refusal of its own)
    @test_throws ArgumentError("slots[1]: Sq^1 on H^1 has image degree 2, not 0 (D = 2)") shape2() do rs
      sq11(rs)["image_degree"] = sq11e(rs)["image_degree"] = 0
    end
    @test_throws ArgumentError("slots[0]: Sq^1 on H^0 has image degree 1, not 2 (D = 2)") shape2() do rs
      slotq(rs, "Sq", 1, 0)["image_degree"] = 2
    end
    @test_throws ArgumentError("slots[1]: Sq^1 on H^1 has image degree 2, not 3 (D = 2)") shape2() do rs
      merge!(sq11e(rs), Dict("image_degree" => 3, "coefficients" => String[]))
      sq11(rs)["image_degree"] = 3
    end
    @test_throws ArgumentError("slots[3]: Sq^1 on H^2 has image degree 3 > D = 2") shape2() do rs
      a2 = Dict{String,Any}("degree" => 2, "index" => 1, "label" => "c2_1")
      push!(rs["operations"], merge!(deepcopy(sq11e(rs)), Dict("image_degree" => 3, "coefficients" => String[],
                                                               "a" => a2)))
      push!(rs["slots"], merge!(copy(sq11(rs)), Dict("degree" => 2, "image_degree" => 3)))
    end
    # a slot that is not one: no list, an element that is not an object, a degree that is
    # negative or not an integer (1.0, true, null), an image degree that is not an integer (2.0,
    # and true on Sq^1 on H^0, whose image degree is 1), and both strings ("1", "2"), which print
    # with their quotes
    @test_throws ArgumentError("the record has no slots list") shape2(rs -> delete!(rs, "slots"))
    @test_throws ArgumentError("slots[1] is not an object") shape2() do rs
      rs["slots"] = Any[rs["slots"]...]
      rs["slots"][2] = "Sq^1 on H^1"
    end
    @test_throws ArgumentError("slots[3]: degree -1, image_degree 0") shape2() do rs
      push!(rs["slots"], merge!(copy(slotq(rs, "Sq", 1, 0)), Dict("degree" => -1, "image_degree" => 0)))
    end
    # a degree or k above D is refused before n + k is formed: given the image degree the sum
    # wraps to (typemax + 1 = typemin), these forged slots used to pass every comparison
    @test_throws ArgumentError("slots[3]: degree $(typemax(Int)) > D = 2") shape2() do rs
      push!(rs["slots"], merge!(copy(sq11(rs)), Dict("degree" => typemax(Int), "image_degree" => typemin(Int),
                                                     "status" => "not computed", "reason" => "a test")))
    end
    @test_throws ArgumentError("slots[3]: Sq^$(typemax(Int)) on H^1 has image degree above D = 2") shape2() do rs
      push!(rs["slots"], merge!(copy(sq11(rs)), Dict("k" => typemax(Int), "image_degree" => typemin(Int),
                                                     "status" => "zero_by_degree", "reason" => "a test")))
    end
    @test_throws ArgumentError("slots[1]: degree 1.0, image_degree 2") shape2(rs -> (sq11(rs)["degree"] = 1.0))
    @test_throws ArgumentError("slots[1]: degree true, image_degree 2") shape2(rs -> (sq11(rs)["degree"] = true))
    @test_throws ArgumentError("slots[1]: degree nothing, image_degree 2") shape2() do rs
      sq11(rs)["degree"] = nothing
    end
    @test_throws ArgumentError("slots[1]: degree 1, image_degree 2.0") shape2(rs -> (sq11(rs)["image_degree"] = 2.0))
    @test_throws ArgumentError("slots[0]: degree 0, image_degree true") shape2() do rs
      slotq(rs, "Sq", 1, 0)["image_degree"] = true
    end
    @test_throws ArgumentError("slots[1]: degree \"1\", image_degree \"2\"") shape2() do rs
      merge!(sq11(rs), Dict("degree" => "1", "image_degree" => "2"))
    end
    # an entry that is not one, or does not fit its slot: no list, an element or its "a" that is
    # not an object, a value of the wrong kind (op; k, a.degree, a.index: 1.0 or true; an image
    # degree 2.0, which isequal would take for 2, and true at p = 3 below), an image degree that
    # is not its slot's, an index outside the classes of its degree
    @test_throws ArgumentError("the record has no operations list") shape2(rs -> delete!(rs, "operations"))
    @test_throws ArgumentError("operations[0] is not an entry") shape2(rs -> (rs["operations"] = Any["Sq^1 c1_1"]))
    @test_throws ArgumentError("operations[0] is not an entry") shape2(rs -> (sq11e(rs)["a"] = "c1_1"))
    shkind = ArgumentError("operations[0]: not an entry {op, k, a: {degree, index, label}, ...}")
    @test_throws shkind shape2(rs -> (sq11e(rs)["op"] = nothing))
    @test_throws shkind shape2(rs -> (sq11e(rs)["k"] = 1.0))
    @test_throws shkind shape2(rs -> (sq11e(rs)["k"] = true))
    @test_throws shkind shape2(rs -> (sq11e(rs)["a"]["degree"] = 1.0))
    @test_throws shkind shape2(rs -> (sq11e(rs)["a"]["degree"] = true))
    @test_throws shkind shape2(rs -> (sq11e(rs)["a"]["index"] = 1.0))
    @test_throws shkind shape2(rs -> (sq11e(rs)["a"]["index"] = true))
    @test_throws shkind shape2(rs -> (sq11e(rs)["image_degree"] = 2.0))
    @test_throws ArgumentError("operations[0]: image_degree 0, the slot's is 2") shape2() do rs
      sq11e(rs)["image_degree"] = 0
    end
    @test_throws ArgumentError("operations[0]: no class 0 in degree 1") shape2(rs -> (sq11e(rs)["a"]["index"] = 0))
    @test_throws ArgumentError("operations[0]: no class 2 in degree 1") shape2(rs -> (sq11e(rs)["a"]["index"] = 2))
    # at odd p, on S^1 x (S^2 v S^6) at p = 3 (D = 7): slots[0..6] are beta on H^0..H^6 and
    # slots[7..10] P^1 on H^0..H^3; a slot added is slots[11]; operations[0] and operations[1]
    # are the entries of beta on H^0 and on H^1. beta with a k, in a slot (1; 0, which the checks
    # use for beta internally; "1", which prints with its quotes) or in an entry (0, which would
    # otherwise be read as k null); an entry's image degree true (beta on H^0, into H^1: true ==
    # 1); P^0 (a slot with its entry, P^0 c2_1 := 0), a k that is not an integer (1.0, true; null
    # and "1", which may not reach an order comparison) or is negative (a slot P^-1 on H^6, into
    # H^2, not computed), Sq at p = 3, another op ("Q") or one missing; P^1 on H^3, its slot and
    # its entry relabelled into H^5 = 0; and beta on H^1, its slot and its entry relabelled into
    # H^3 (as large as H^2), above the image degree beta gives but within D
    shapeq(f!) = (rs = deepcopy(bq.record); f!(rs);
                  argerr(() -> steenrod_check_details(rs, bq.g.cohomology, bq.g.record, bq.H)))
    p1e(rs, n) = only(x for x in rs["operations"] if x["op"] == "P" && x["a"]["degree"] == n)
    betae(rs, n) = only(x for x in rs["operations"] if x["op"] == "beta" && x["a"]["degree"] == n)
    @test_throws ArgumentError("slots[1]: beta has k = 1, not null") shapeq() do rs
      slotq(rs, "beta", nothing, 1)["k"] = 1
    end
    @test_throws ArgumentError("slots[1]: beta has k = 0, not null") shapeq() do rs
      slotq(rs, "beta", nothing, 1)["k"] = 0
    end
    @test_throws ArgumentError("slots[1]: beta has k = \"1\", not null") shapeq() do rs
      slotq(rs, "beta", nothing, 1)["k"] = "1"
    end
    @test_throws ArgumentError("operations[1]: not an entry {op, k, a: {degree, index, label}, ...}") shapeq() do rs
      betae(rs, 1)["k"] = 0
    end
    @test_throws shkind shapeq(rs -> (betae(rs, 0)["image_degree"] = true))
    @test_throws ArgumentError("slots[11]: P^0 is not an operation") shapeq() do rs
      push!(rs["slots"], merge!(copy(slotq(rs, "P", 1, 2)), Dict("k" => 0, "image_degree" => 2)))
      push!(rs["operations"], merge!(deepcopy(p1e(rs, 2)), Dict("k" => 0, "image_degree" => 2,
                                                                "coefficients" => ["0"])))
    end
    @test_throws ArgumentError("slots[9]: P^1.0 is not an operation") shapeq(rs -> (slotq(rs, "P", 1, 2)["k"] = 1.0))
    @test_throws ArgumentError("slots[9]: P^true is not an operation") shapeq(rs -> (slotq(rs, "P", 1, 2)["k"] = true))
    @test_throws ArgumentError("slots[9]: P^nothing is not an operation") shapeq() do rs
      slotq(rs, "P", 1, 2)["k"] = nothing
    end
    @test_throws ArgumentError("slots[9]: P^\"1\" is not an operation") shapeq() do rs
      slotq(rs, "P", 1, 2)["k"] = "1"
    end
    # P^(typemax) on H^2 at p = 3: n + 2k(p - 1) wraps to -2, the forged image degree, and 2k
    # wraps negative, so the slot looked stable and "not computed" was accepted
    @test_throws ArgumentError("slots[11]: P^$(typemax(Int)) on H^2 has image degree above D = 7") shapeq() do rs
      push!(rs["slots"], merge!(copy(slotq(rs, "P", 1, 2)), Dict("k" => typemax(Int), "image_degree" => -2,
                                                                "status" => "not computed", "reason" => "a test")))
    end
    # k = D passes the bound on k (which only keeps n + 2k(p - 1) from overflowing), and is
    # refused for its image degree: P^7 on H^0, into H^28
    @test_throws ArgumentError("slots[11]: P^7 on H^0 has image degree 28 > D = 7") shapeq() do rs
      push!(rs["slots"], merge!(copy(slotq(rs, "P", 1, 2)), Dict("k" => 7, "degree" => 0, "image_degree" => 28,
                                                                "status" => "zero_by_degree", "reason" => "a test")))
    end
    @test_throws ArgumentError("slots[11]: P^-1 is not an operation") shapeq() do rs
      push!(rs["slots"], merge!(copy(slotq(rs, "P", 1, 2)), Dict("k" => -1, "degree" => 6, "image_degree" => 2,
                                                                "status" => "not computed", "reason" => "a test")))
    end
    @test_throws ArgumentError("slots[11]: \"Sq\" is not an operation at p = 3") shapeq() do rs
      sq = Dict("op" => "Sq", "k" => 1, "status" => "not computed", "reason" => "a test")
      push!(rs["slots"], merge!(copy(slotq(rs, "beta", nothing, 1)), sq))
    end
    @test_throws ArgumentError("slots[1]: \"Q\" is not an operation at p = 3") shapeq() do rs
      slotq(rs, "beta", nothing, 1)["op"] = "Q"
    end
    @test_throws ArgumentError("slots[1]: missing is not an operation at p = 3") shapeq() do rs
      slotq(rs, "beta", nothing, 1)["op"] = missing
    end
    @test_throws ArgumentError("slots[10]: P^1 on H^3 has image degree 7, not 5 (D = 7)") shapeq() do rs
      merge!(p1e(rs, 3), Dict("image_degree" => 5, "coefficients" => String[]))
      slotq(rs, "P", 1, 3)["image_degree"] = 5
    end
    @test_throws ArgumentError("slots[1]: beta on H^1 has image degree 2, not 3 (D = 7)") shapeq() do rs
      for x in rs["operations"]
        x["op"] == "beta" && x["a"]["degree"] == 1 && (x["image_degree"] = 3)
      end
      slotq(rs, "beta", nothing, 1)["image_degree"] = 3
    end
    e = bad(r -> (r["manifold"]["closed"] = "yes"))
    @test e isa ArgumentError && occursin("manifold.closed", e.msg)
    # at p = 2, manifold.closed, wu and stiefel_whitney must fit together: a closed record
    # has both as lists of residues for the degrees 0..D, one not closed has neither
    e = bad(r -> (r["wu"] = "not_applicable"))
    @test e isa ArgumentError && occursin("manifold.closed is true but wu is not a list for degrees 0..2", e.msg)
    e = bad(r -> (r["wu"][2]["coefficients"] = ["1", "0"]))
    @test e isa ArgumentError && occursin("wu[1] is not {degree: 1, coefficients: 1 residues}", e.msg)
    # the count named is that of the degree's own classes: T^2, where H^1 has 2 and H^0 1
    bt = B2["T^2"]
    r = deepcopy(bt.record)
    r["wu"][2]["coefficients"] = ["1"]
    e = try steenrod_check_details(r, bt.g.cohomology, bt.g.record, bt.H); nothing catch err; err end
    @test e isa ArgumentError && e.msg == "wu[1] is not {degree: 1, coefficients: 2 residues}"
    e = bad(r -> (r["wu"][2]["coefficients"] = ["2"]))
    @test e isa ArgumentError && occursin("wu[1]: ", e.msg) && occursin("is not a residue in 0:1", e.msg)
    e = bad(r -> (r["stiefel_whitney"][3]["degree"] = 1))
    @test e isa ArgumentError && occursin("stiefel_whitney[2] is not {degree: 2,", e.msg)
    # a list of the wrong length: one class too many, or too few
    for f! in (r -> push!(r["wu"], deepcopy(r["wu"][end])), r -> pop!(r["wu"]))
      e = bad(f!)
      @test e isa ArgumentError && e.msg == "manifold.closed is true but wu is not a list for degrees 0..2"
    end
    b1 = B2["S^1+S^3"]
    bad1(f!) = (r = deepcopy(b1.record); f!(r);
                try steenrod_check_details(r, b1.g.cohomology, b1.g.record, b1.H); nothing catch e; e end)
    e = bad1(r -> (r["wu"] = deepcopy(B2["S^3"].record["wu"])))
    @test e isa ArgumentError && occursin("manifold.closed is false but wu is not \"not_applicable\"", e.msg)
    # a record said closed whose cohomology is not that of a closed F_2-homology manifold:
    # dimensions against Poincaré duality (S^1 + S^3), or a top group that is not F_2 (S^2 + S^2)
    e = bad1(r -> (r["manifold"]["closed"] = true))
    @test e isa ArgumentError && occursin("dim H^0 = 2 and dim H^3 = 1 differ, against Poincaré duality", e.msg)
    two = ck_build(ck_disjoint(sphere_facets(2), sphere_facets(2)), 2; space = "S^2 + S^2")
    r = deepcopy(two.record)
    r["manifold"]["closed"] = true
    e = try steenrod_check_details(r, two.g.cohomology, two.g.record, two.H); nothing catch err; err end
    @test e isa ArgumentError && occursin("manifold.closed is true but H^2 has 2 classes, not 1", e.msg)
    # the same at D = 1 (S^1 + S^1), and a connected complex whose H^D is F_2 but whose
    # dimensions differ in the middle (S^3 v S^1: H^1 ≠ 0, H^2 = 0); each message names the
    # degrees that fail
    said_closed(F, space) = (x = ck_build(F, 2; space = space); r = deepcopy(x.record);
                             r["manifold"]["closed"] = true;
                             try steenrod_check_details(r, x.g.cohomology, x.g.record, x.H); nothing catch err; err end)
    e = said_closed(ck_disjoint(sphere_facets(1), sphere_facets(1)), "S^1 + S^1")
    @test e isa ArgumentError && e.msg == "manifold.closed is true but H^1 has 2 classes, not 1"
    e = said_closed(vcat(sphere_facets(3), [[0, 5], [5, 6], [0, 6]]), "S^3 v S^1")
    @test e isa ArgumentError &&
          e.msg == "manifold.closed is true but dim H^1 = 1 and dim H^2 = 0 differ, against Poincaré duality"
    # a key missing from a slot or an entry: an ArgumentError naming it, never a TypeError
    for (f!, msg) in ((r -> delete!(r["slots"][1], "op"), "slots[0] has no \"op\""),
                      (r -> delete!(r["slots"][1], "status"), "slots[0] has no \"status\""),
                      (r -> delete!(r["operations"][1]["a"], "label"), "operations[0].a has no \"label\""),
                      (r -> delete!(r["operations"][1], "image_degree"), "operations[0] has no \"image_degree\""))
      e = bad(f!)
      @test e isa ArgumentError && occursin(msg, e.msg)
      r = deepcopy(b.record)
      f!(r)
      e = try steenrod_check_details(JSON3.read(json_string(r)), S, rec, b.H); nothing catch err; err end
      @test e isa ArgumentError && occursin(msg, e.msg)          # the same for the record read back from JSON
    end
    e = bad(r -> (r["slots"][1]["status"] = missing))           # a Dict built by hand
    @test e isa ArgumentError && occursin("slots[0]: status missing", e.msg)
    e = bad(r -> (r["ring_record"]["sha256"] = "0"^64))
    @test e isa ArgumentError && occursin("ring_record.sha256", e.msg)
    # the coefficients alone: RP^2's record said over F_3
    e = bad(r -> (r["coefficients"] = "F_3"))
    @test e isa ArgumentError &&
          e.msg == "the record is over \"F_3\", the ring record over \"F_2\" and the cohomology over F_2"
    # the ring record of another complex, which the record cites: of the same dimension (T^2's,
    # whose labels differ) and of another (RP^3's)
    for x in (B2["T^2"], B2["RP^3"])
      r = deepcopy(b.record)
      r["ring_record"]["sha256"] = x.g.record.sha256
      e = try steenrod_check_details(r, S, x.g.record, b.H); nothing catch err; err end
      @test e isa ArgumentError &&
            e.msg == "the ring record is not that of the stored cohomology given (dimension or labels differ)"
    end
    # the record of another prime, the homology of another complex
    b3 = B3["T^2"]
    @test_throws ArgumentError steenrod_check_details(b3.record, S, rec, b.H)
    @test_throws ArgumentError steenrod_check_details(b.record, S, rec, B2["RP^3"].H)
    @test_throws ArgumentError steenrod_check_details(b.record, S, rec,
                                                      ck_forge_homology(d -> (d["space"] = "other"), b))
    @test_throws ArgumentError steenrod_check_details(b.record, S, rec,
                                                      ck_forge_homology(d -> (d["coefficients"] = "Q"), b))
  end

  @testset "all 990 catalogue pairs: no check fails" begin
    rows = ck_index()
    if isnothing(rows)
      ck_skip("the record checks on all catalogue pairs")
    else
      rows = filter(r -> r.has, rows)
      @test length(rows) == 198
      tally = Dict{Tuple{String,String},Int}()
      failures, npairs = String[], 0
      spots = Dict{Tuple{String,Int},Dict{String,Any}}()
      statuslines, np1 = String[], 0
      for row in rows
        P = prepare_complex(joinpath(CACHE, "$(row.stem).txt"))
        for p in PRIMES
          npairs += 1
          g = gate(P, ring_record_path(RECORDS, row.stem, p), p; stem = row.stem, space = row.space,
                   expected_sha = row.sha)
          passed(g) || (push!(failures, "$(row.stem) p=$p: gate: $(gate_message(g))"); continue)
          details = RecordCheck[]
          r = try
            steenrod_record(g, p; provenance = ck_PROVENANCE, details = details)
          catch err
            push!(failures, "$(row.stem) p=$p: " * sprint(showerror, err))
            continue
          end
          [c.name for c in details] == collect(steenrod_check_names(p)) && r["checks"] ==
            Dict(c.name => c.status for c in details) || push!(failures, "$(row.stem) p=$p: checks $(r["checks"])")
          for c in details
            tally[(c.name, c.status)] = get(tally, (c.name, c.status), 0) + 1
            push!(statuslines, "$(row.stem)\t$p\t$(c.name)\t$(c.status)\n")
            c.name == "cartan_p1" && (np1 += c.n_instances)
            c.status == "fail" && push!(failures, "$(row.stem) p=$p: " * record_check_summary(c))
          end
          row.space in ("CP^3", "RP^5", "L(3,1)", "HP^2", "S^0", "S^3xS^2") && (spots[(row.space, p)] = r["checks"])
        end
      end
      @test npairs == 990
      @test isempty(failures)
      isempty(failures) || @info "record checks failing on the catalogue" failures
      lines = ["$(rpad(name, 26)) $(get(tally, (name, "pass"), 0)) pass, $(get(tally, (name, "fail"), 0)) fail, " *
               "$(get(tally, (name, "not_applicable"), 0)) not_applicable" for name in vcat(ck_NAMES_2, ck_NAMES_ODD)]
      @info "record checks on the 990 catalogue pairs (pass, fail, not_applicable)\n" * join(lines, "\n")
      @test all(n -> sum(get(tally, (n, s), 0) for s in ("pass", "fail", "not_applicable")) == 198, ck_NAMES_2)
      @test all(n -> sum(get(tally, (n, s), 0) for s in ("pass", "fail", "not_applicable")) == 792, ck_NAMES_ODD)
      # the statuses, pinned (see ck_SWEEP_TALLIES): 2091 pass, 0 fail, 4047 not_applicable
      got = Dict(n => (get(tally, (n, "pass"), 0), get(tally, (n, "fail"), 0), get(tally, (n, "not_applicable"), 0))
                 for n in vcat(ck_NAMES_2, ck_NAMES_ODD))
      @test got == ck_SWEEP_TALLIES
      @test (sum(first, values(got)), sum(x -> x[2], values(got)), sum(last, values(got))) == (2091, 0, 4047)
      digest = sha256_hex(join(sort!(statuslines)))
      @test length(statuslines) == 6138 && digest == ck_SWEEP_SHA256
      digest == ck_SWEEP_SHA256 || @info "the check statuses on the catalogue differ from the pinned ones" got digest
      # cartan_p1 has no instance at all on the catalogue (at every odd p: no pair of
      # non-zero groups H^a, H^b with a, b >= 1 and a + b + 2(p - 1) <= D)
      @test np1 == 0
      # the spot expectations
      @test spots[("CP^3", 3)]["p_top_equals_power"] == "pass"
      @test spots[("RP^5", 2)]["adem_sq1_sq2"] == "pass"
      @test spots[("CP^3", 2)]["adem_sq2_sq2"] == "pass" && spots[("L(3,1)", 3)]["beta_derivation"] == "not_applicable"
      @test spots[("HP^2", 2)]["sq_top_equals_square"] == "pass"      # Sq^4 u = u^2
      @test all(p -> spots[("CP^3", p)]["p_top_equals_power"] == "not_applicable", (5, 7, 11))
      # checks 15 and 16: on HP^2, v = 1 + u and w = 1 + u + u^2; S^0 is not closed
      @test spots[("HP^2", 2)]["wu_definition"] == spots[("HP^2", 2)]["sw_equals_sq_of_wu"] == "pass"
      @test spots[("S^0", 2)]["wu_definition"] == spots[("S^0", 2)]["sw_equals_sq_of_wu"] == "not_applicable"
      # beta_derivation passes on S^3xS^2 at every odd p through its one even diagonal instance,
      # beta(u·u) = beta(u)·u + u·beta(u) for u in H^2 (not a tautology: |u| is even)
      @test all(p -> spots[("S^3xS^2", p)]["beta_derivation"] == "pass", (3, 5, 7, 11))
    end
  end
end
