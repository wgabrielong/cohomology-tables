#=
The forgery analysis of the release: the figures of the analysis itself that
docs/STEENROD.md states under "What a pass means" and "What the checks do not
cover", recomputed from records/ and the facet cache with FpKernel's own check
code. It does not check what that text adds to explain them or to say what
else verifies the entries, such as the T^3 and T^4 examples, the "why" column
of the table of unguarded entries, the cartan_p1 bullet and the list under
"What verifies them instead".

    julia --project=FpKernel FpKernel/test/test_release_forgery.jl

runtests.jl does not include this file, for its cost: it evaluates the checks
of a record once for each of the 176640 single forgeries, and for the
coordinated forgeries and the scaled betas below (about two minutes in all).
It reads records/ and cache/canonical/ (scripts/export_facets.jl writes the
cache, git ignores it), and skips loudly, with a warning and a skipped test,
without either.

Every computed record is gated through the cache, as in the release
regeneration test, and `steenrod_check_details` is evaluated on it as stored
(its statuses must be the stored ones) and on forged copies:

* single forgeries: every residue in `operations`, `wu` and `stiefel_whitney`
  changed alone to each of the other p - 1 residues. A coefficient is seen when
  some of its forgeries make some check fail. An entry (one source class of one
  computed slot) with at least one coefficient is unguarded when no forgery of
  any of its coefficients does;
* for each pass that no single forgery breaks, the coordinated forgery the
  document describes, which must make that check fail; and every single
  forgery of a coefficient that check reads must be caught by another check;
* beta scaled by each lambda = 2..p-1 on every odd-p record, which must leave
  every status as it is.

The figures it requires are written out below. A change to records/ that
changes one of them fails this file, and docs/STEENROD.md must change with it.
Names carry the frg_ prefix: every test file is included into one module.
=#

isdefined(Main, :FPKERNEL_TEST_HELPERS) || include(joinpath(@__DIR__, "helpers.jl"))

### -------------------------------------------------------------------------
### What docs/STEENROD.md states
### -------------------------------------------------------------------------

# the statuses of the 990 computed records, and the single forgeries of their coefficients
const frg_N_STATUSES, frg_N_FORGERIES = 6138, 176640
# by (p, what is stored): the coefficients, then those caught for every change, for
# some changes only, and never
const frg_TABLE = Dict(
  (2, "Sq") => (9098, 9098, 0, 0), (2, "wu") => (1912, 1912, 0, 0), (2, "stiefel_whitney") => (1912, 1912, 0, 0),
  (3, "beta") => (7537, 7494, 19, 24), (3, "P^1") => (2, 1, 0, 1), (5, "beta") => (7484, 7468, 15, 1),
  (7, "beta") => (7434, 7425, 9, 0), (11, "beta") => (7410, 7409, 1, 0))
# the entries with no coefficient (their target group is 0), by (p, op)
const frg_EMPTY = Dict((2, "Sq") => 148, (3, "beta") => 532, (5, "beta") => 535, (7, "beta") => 542, (11, "beta") => 550)
# the unguarded entries: (space, p, entry) => the stored coefficients, or, for Matching(7),
# their number and the number that are not 0
const frg_UNGUARDED = Dict(
  ("HP^2", 3, "P^1 x4") => ["1"],
  ("(S^2twistS^1)#L_3_1", 3, "beta x1_2") => ["0"],
  ("(S^2twistS^1)#2#L_3_1", 3, "beta x1_3") => ["1", "1"],
  ("Matching(7)", 3, "beta x1") => (21, 14))
# the coefficients never seen outside the unguarded entries: (space, p, entry, position, stored)
const frg_NEVER_ELSEWHERE = [("hyperbolic vol 1.26370924", 5, "beta x1_1", 1, "3")]
# the coefficients seen for some changes only: by p, and those stored non-zero of which
# only the change to 0 is caught
const frg_SOME_BY_P = Dict(3 => 19, 5 => 15, 7 => 9, 11 => 1)
const frg_SOME_ONLY_TO_ZERO = 41
# the passes, those a single forged coefficient breaks, and the others by (check, p)
const frg_N_PASSES, frg_N_SINGLE = 2091, 1848
const frg_MULTI = Dict(("adem_sq1_sq1", 2) => 41, ("beta_beta_zero", 3) => 39, ("beta_beta_zero", 5) => 40,
                       ("beta_beta_zero", 7) => 41, ("beta_beta_zero", 11) => 41,
                       ("sq1_rank_matches_torsion", 2) => 5, ("w1_zero_iff_orientable", 2) => 36)
const frg_SQ1_RANK_SPACES = ["Klein bottle", "N_3", "N_4", "N_5", "N_6"]
# the coordinated changes that break those: (fewest, most) by check
const frg_CHANGES = Dict("adem_sq1_sq1" => (2, 2), "beta_beta_zero" => (2, 2), "sq1_rank_matches_torsion" => (2, 4),
                         "w1_zero_iff_orientable" => (2, 10))
# sw_top_equals_euler_char: its passes in odd dimension, and all its passes
const frg_SW_TOP_ODD = (145, 177)

### -------------------------------------------------------------------------
### The analysis
### -------------------------------------------------------------------------

"The rows of cache/canonical/index.tsv with ring records, or `nothing` without the cache."
function frg_index()
  index = joinpath(CACHE, "index.tsv")
  isfile(index) || return nothing
  lines = readlines(index)
  hdr = split(lines[1], '\t')
  col(n) = findfirst(==(n), hdr)
  return [(space = String(r[col("space")]), stem = String(r[col("stem")]), sha = String(r[col("facets_sha256")]))
          for r in (split(l, '\t') for l in lines[2:end] if !isempty(l)) if r[col("has_ring_records")] == "true"]
end

frg_failing(d, S, rec, H) = Set{String}(c.name for c in steenrod_check_details(d, S, rec, H) if c.status == "fail")
frg_statuses(d, S, rec, H) = Dict{String,String}(c.name => c.status for c in steenrod_check_details(d, S, rec, H))

"An entry's name as the document gives it: `Sq^1 x1`, `beta x1_2`, `P^1 x4`."
frg_entry(e) = string(e["op"] == "beta" ? "beta" : "$(e["op"])^$(e["k"])", " ", e["a"]["label"])
"What a coefficient of an entry counts as in the table: `Sq`, `beta` or `P^k`."
frg_kind(e) = e["op"] == "P" ? "P^$(e["k"])" : e["op"]

"""
The coordinated forgery that the document describes for a pass of `check` that
no single forged coefficient breaks, applied to `d` in place; returns the number
of coefficients changed (0 when there is none to make).
"""
function frg_coordinated!(d, check, p, dims)
  D = length(dims) - 1
  if check in ("adem_sq1_sq1", "beta_beta_zero")
    # the operation vanishes on H^n and on H^(n+1): forge x -> y and y -> z
    op = p == 2 ? "Sq" : "beta"
    n = findfirst(n -> dims[n + 1] > 0 && dims[n + 2] > 0 && dims[n + 3] > 0, 1:(D - 2))
    isnothing(n) && return 0
    entry(m) = only(e for e in d["operations"] if e["op"] == op && (p != 2 || e["k"] == 1) &&
                    e["a"]["degree"] == m && e["a"]["index"] == 1)
    A, B = entry(n), entry(n + 1)
    (all(==("0"), A["coefficients"]) && all(==("0"), B["coefficients"])) || return 0
    A["coefficients"][1] = "1"
    B["coefficients"][1] = "1"
    return 2
  elseif check == "sq1_rank_matches_torsion"
    # Sq^1 : H^1 -> H^2 = F_2 has rank 1: zero every non-zero coefficient of it
    n = 0
    for e in d["operations"]
      (e["op"] == "Sq" && e["k"] == 1 && e["a"]["degree"] == 1) || continue
      for i in eachindex(e["coefficients"])
        e["coefficients"][i] == "0" || (e["coefficients"][i] = "0"; n += 1)
      end
    end
    return n
  elseif check == "w1_zero_iff_orientable"
    # w_1 != 0 on a non-orientable complex: zero every non-zero coordinate of it
    cs = d["stiefel_whitney"][2]["coefficients"]
    n = count(!=("0"), cs)
    fill!(cs, "0")
    return n
  end
  return 0
end

"Whether a coefficient (its kind, and the degree of its entry or class) is one that `check` reads."
function frg_reads(check, kind, deg, D)
  check in ("adem_sq1_sq1", "sq1_rank_matches_torsion") && return kind == "Sq^1" && 1 <= deg <= D - 1
  check == "beta_beta_zero" && return kind == "beta" && 1 <= deg <= D - 1
  check == "w1_zero_iff_orientable" && return kind == "stiefel_whitney" && deg == 1
  return false
end

"""
The analysis over every computed record: a NamedTuple of tallies and lists (see
the testsets below for what each holds).
"""
function frg_analyse(rows)
  A = (statuses = Ref(0), mismatches = String[],
       table = Dict{Tuple{Int,String},Vector{Int}}(),      # (p, kind) => [coefficients, every, some, never]
       empty = Dict{Tuple{Int,String},Int}(),
       entries = Dict{Tuple{String,Int,String},Vector{Any}}(),   # (space, p, entry) => [stored, ever caught]
       never = Tuple{String,Int,String,Int,String}[],
       some = Any[],                                        # (space, p, entry, position, stored, caught, catchers)
       wu_both = Ref(true), sw_by_16 = Ref(true), top_by_15 = Ref(0),
       examples = Dict{Tuple{String,Int,String,Int},Vector{Pair{String,Set{String}}}}(),
       passes = Ref(0), single = Ref(0), multi = Dict{Tuple{String,Int},Vector{String}}(),
       changes = Dict{String,Vector{Int}}(), coordinated_fail = Ref(0), reads_uncaught = String[],
       scaled = Ref(0), scaled_changed = String[], sw_top = [0, 0], forgeries = Ref(0),
       beta11 = Dict{String,Any}())
  keep = Set([("L(3,1)", 3, "beta x1", 1), ("hyperbolic vol 1.26370924", 5, "beta x1_1", 1)])
  for r in rows
    P = prepare_complex(joinpath(CACHE, "$(r.stem).txt"))
    H = read_homology_record(homology_record_path(RECORDS, r.stem, "Z"))
    for p in PRIMES
      g = gate(P, ring_record_path(RECORDS, r.stem, p), p; stem = r.stem, space = r.space, expected_sha = r.sha)
      passed(g) || error("the gate fails on $(r.space) at p = $p: $(gate_message(g))")
      S, rec = g.cohomology, g.record
      d = plain(JSON3.read(read(steenrod_record_path(RECORDS, r.stem, p), String)))
      D = length(rec.labels) - 1
      dims = [n_classes(S, k) for k in 0:D]
      base = frg_statuses(d, S, rec, H)
      for (name, st) in base
        A.statuses[] += 1
        st == d["checks"][name] || push!(A.mismatches, "$(r.space) p=$p $name: stored $(d["checks"][name]), now $st")
      end
      closed = p == 2 && d["manifold"]["closed"] == true
      broken = Set{String}()                      # the checks some single forgery makes fail
      every = Dict{Tuple{String,Int},Bool}()       # (kind, degree) => every forgery of every such coefficient caught
      function forge!(cs, i, kind, deg, entry, top)
        orig = cs[i]
        caught, catchers, fails = String[], Set{String}(), Pair{String,Set{String}}[]
        for alt in 0:(p - 1)
          string(alt) == orig && continue
          cs[i] = string(alt)
          f = try
            frg_failing(d, S, rec, H)
          finally
            cs[i] = orig
          end
          A.forgeries[] += 1
          push!(fails, string(alt) => f)
          union!(broken, f)
          isempty(f) || (push!(caught, string(alt)); union!(catchers, f))
          kind == "wu" && !("wu_definition" in f && "sw_equals_sq_of_wu" in f) && (A.wu_both[] = false)
          kind == "stiefel_whitney" && !("sw_equals_sq_of_wu" in f) && (A.sw_by_16[] = false)
          top && !("wu_definition" in f) && (A.top_by_15[] += 1)
        end
        row = get!(A.table, (p, kind == "Sq" || startswith(kind, "Sq^") ? "Sq" : kind), [0, 0, 0, 0])
        row[1] += 1
        all_caught = length(caught) == p - 1
        row[all_caught ? 2 : isempty(caught) ? 4 : 3] += 1
        every[(kind, deg)] = get(every, (kind, deg), true) && all_caught
        if !isnothing(entry)
          isempty(caught) && push!(A.never, (r.space, p, entry, i, orig))
          !all_caught && !isempty(caught) && push!(A.some, (r.space, p, entry, i, orig, caught, catchers))
          (r.space, p, entry, i) in keep && (A.examples[(r.space, p, entry, i)] = fails)
        end
        return !isempty(caught)
      end
      for e in d["operations"]
        cs = e["coefficients"]
        kind = frg_kind(e) == "Sq" ? "Sq^$(e["k"])" : frg_kind(e)
        if isempty(cs)
          A.empty[(p, e["op"])] = get(A.empty, (p, e["op"]), 0) + 1
          continue
        end
        name = frg_entry(e)
        seen = false
        for i in eachindex(cs)
          seen |= forge!(cs, i, kind, e["a"]["degree"], name, closed && e["op"] == "Sq" && e["image_degree"] == D)
        end
        A.entries[(r.space, p, name)] = Any[copy(cs), seen]
      end
      if closed
        for key in ("wu", "stiefel_whitney"), de in d[key], i in eachindex(de["coefficients"])
          forge!(de["coefficients"], i, key, de["degree"], nothing, false)
        end
      end
      # the passes: broken by a single forged coefficient, or by the coordinated forgery
      for (name, st) in base
        st == "pass" || continue
        A.passes[] += 1
        if name in broken
          A.single[] += 1
          continue
        end
        push!(get!(A.multi, (name, p), String[]), r.space)
        d2 = deepcopy(d)
        n = frg_coordinated!(d2, name, p, dims)
        push!(get!(A.changes, name, Int[]), n)
        n > 0 && frg_statuses(d2, S, rec, H)[name] == "fail" && (A.coordinated_fail[] += 1)
        for ((kind, deg), ok) in every
          frg_reads(name, kind, deg, D) && !ok && push!(A.reads_uncaught, "$(r.space) p=$p $name: $kind on H^$deg")
        end
      end
      if get(base, "sw_top_equals_euler_char", "") == "pass"
        A.sw_top[2] += 1
        isodd(D) && (A.sw_top[1] += 1)
      end
      # beta -> lambda beta
      if p != 2
        for λ in 2:(p - 1)
          d2 = deepcopy(d)
          for e in d2["operations"]
            e["op"] == "beta" && (e["coefficients"] = [string(mod(λ * parse(Int, x), p)) for x in e["coefficients"]])
          end
          A.scaled[] += 1
          frg_statuses(d2, S, rec, H) == base || push!(A.scaled_changed, "$(r.space) p=$p λ=$λ")
        end
      end
      if r.space == "hyperbolic vol 1.26370924" && p == 5
        A.beta11["dims"] = dims
        A.beta11["columns"] = [[parse(Int, x) for x in e["coefficients"]]
                               for e in d["operations"] if e["op"] == "beta" && e["a"]["degree"] == 1]
      end
    end
  end
  return A
end

### -------------------------------------------------------------------------

@testset "the forgery analysis of the release (docs/STEENROD.md, Checks)" begin
  rows = frg_index()
  have = isdir(RECORDS) && any(endswith(".steenrod.json"), readdir(RECORDS))
  if isnothing(rows)
    @warn "cache/canonical/index.tsv not found: SKIPPING the forgery analysis (run scripts/export_facets.jl in " *
          "the main environment to create the cache)"
    @test_skip false
  elseif !have
    @warn "records/ holds no *.steenrod.json: SKIPPING the forgery analysis (records/ has none until Stage 5)"
    @test_skip false
  else
    t = time()
    A = frg_analyse(rows)
    @info "the forgery analysis" forgeries = A.forgeries[] seconds = round(time() - t; digits = 1)

    @testset "the checks evaluated on the records as stored give the stored statuses" begin
      @test A.statuses[] == frg_N_STATUSES
      @test A.forgeries[] == frg_N_FORGERIES
      @test isempty(A.mismatches)
      isempty(A.mismatches) || @info "statuses that differ from the stored ones" A.mismatches
    end

    @testset "the coefficients: caught for every change, for some only, never" begin
      got = Dict(k => Tuple(v) for (k, v) in A.table)
      @test got == frg_TABLE
      got == frg_TABLE || @info "the coefficients, by (p, kind): coefficients, every, some, never" got
      @test A.empty == frg_EMPTY
      A.empty == frg_EMPTY || @info "the entries with no coefficient" A.empty
      # every Sq coefficient is caught (above); every one into the top degree of a closed
      # manifold by wu_definition, the Wu manifold's Sq^2 on H^3 among them
      @test A.top_by_15[] == 0
      @test all(!(x[2] == 2) for x in A.never)
      @test A.entries[("Wu manifold", 2, "Sq^2 x3")][2]
      # every wu coefficient is caught by wu_definition and by sw_equals_sq_of_wu, every
      # stiefel_whitney coefficient by sw_equals_sq_of_wu
      @test A.wu_both[] && A.sw_by_16[]
    end

    @testset "the unguarded entries, and the coefficients never seen" begin
      unguarded = Dict(k => v[1] for (k, v) in A.entries if !v[2])
      @test sort!(collect(keys(unguarded))) == sort!(collect(keys(frg_UNGUARDED)))
      for (k, want) in frg_UNGUARDED
        got = get(unguarded, k, nothing)
        @test !isnothing(got) && (want isa Tuple ? (length(got), count(!=("0"), got)) == want : got == want)
      end
      isempty(setdiff(keys(unguarded), keys(frg_UNGUARDED))) || @info "unguarded entries" unguarded
      # never seen: every coefficient of those entries, and one more
      inside = [x for x in A.never if haskey(frg_UNGUARDED, (x[1], x[2], x[3]))]
      @test length(inside) == sum(length(v[1]) for (k, v) in A.entries if !v[2])
      @test length(inside) == 1 + 21 + 1 + 2
      @test count(x -> x[3] != "P^1 x4", inside) == 24
      outside = [x for x in A.never if !haskey(frg_UNGUARDED, (x[1], x[2], x[3]))]
      @test outside == frg_NEVER_ELSEWHERE
      # there, beta : H^1 -> H^2 is invertible whatever that coefficient is
      dims, cols = A.beta11["dims"], A.beta11["columns"]
      @test dims[2] == dims[3] == 2 && length(cols) == 2
      @test all(c -> mod((c * cols[2][2] - cols[2][1] * cols[1][2]), 5) != 0, 0:4)
      @test cols[1][1] == 3
    end

    @testset "the coefficients seen for some changes only: beta, and only through its rank" begin
      @test all(x -> startswith(x[3], "beta "), A.some)
      @test Dict(p => count(x -> x[2] == p, A.some) for p in (3, 5, 7, 11)) == frg_SOME_BY_P
      @test all(x -> x[7] == Set(["beta_rank_matches_torsion"]), A.some)
      @test count(x -> x[5] != "0" && x[6] == ["0"], A.some) == frg_SOME_ONLY_TO_ZERO
      # L(3,1) at p = 3: beta x1 = 2; changed to 0 the rank drops, changed to 1 nothing sees it
      ex = A.examples[("L(3,1)", 3, "beta x1", 1)]
      @test ex == ["0" => Set(["beta_rank_matches_torsion"]), "1" => Set{String}()]
    end

    @testset "every pass can be broken: by one forged coefficient, or by the coordinated forgery" begin
      @test A.passes[] == frg_N_PASSES
      @test A.single[] == frg_N_SINGLE
      got = Dict(k => length(v) for (k, v) in A.multi)
      @test got == frg_MULTI
      got == frg_MULTI || @info "passes no single forged coefficient breaks, by (check, p)" got
      @test sum(values(got)) == frg_N_PASSES - frg_N_SINGLE
      @test sort(A.multi[("sq1_rank_matches_torsion", 2)]) == frg_SQ1_RANK_SPACES
      @test A.coordinated_fail[] == frg_N_PASSES - frg_N_SINGLE
      @test Dict(k => extrema(v) for (k, v) in A.changes) == frg_CHANGES
      @test isempty(A.reads_uncaught)
      isempty(A.reads_uncaught) || @info "single forgeries a multi-change pass reads that no check catches" A.reads_uncaught
    end

    @testset "beta -> lambda beta changes no status of any odd-p record" begin
      @test A.scaled[] == 198 * (1 + 3 + 5 + 9)
      @test isempty(A.scaled_changed)
      isempty(A.scaled_changed) || @info "statuses changed by scaling beta" A.scaled_changed
    end

    @testset "sw_top_equals_euler_char: its passes in odd dimension" begin
      @test Tuple(A.sw_top) == frg_SW_TOP_ODD
    end
  end
end
