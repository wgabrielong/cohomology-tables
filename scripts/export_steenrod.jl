#!/usr/bin/env julia
#=
Steenrod operations for the ring records: the FpKernel driver.

    julia --project=FpKernel scripts/export_steenrod.jl --gate-only
    julia --project=FpKernel scripts/export_steenrod.jl --gate-only --only RP^2 --only K3
    julia --project=FpKernel scripts/export_steenrod.jl --gate-only --only HP_2_688e1aab --p 3
    julia --project=FpKernel scripts/export_steenrod.jl --gate-only --cache cache/canonical \
        --records records --report cache/steenrod_gate.tsv

It runs in the FpKernel environment, without OSCAR and without the main package:
the point is an independent check of the ring records, not a second reading of
them through the same code.

`--gate-only` (Stage 2, the only mode so far) runs FpKernel's gate (see
FpKernel/src/gate.jl) on every space with ring records and every p in
{2, 3, 5, 7, 11}: the record's `vertex_order_convention` and
`complex.canonicalization` are the writer's texts and its `complex` block has
exactly the writer's keys; the facet file's SHA-256 (hashed as a stream) is the
record's `facets_sha256` and the index's, compared before the file is loaded or
parsed at all; the parsed complex has the record's dimension, vertex count,
f-vector and facet count; the stored
representatives are cocycles over F_p; they are independent modulo
coboundaries and there are dim H^d of them; their Alexander-Whitney products
reproduce `structure_constants`, whose completeness flag is derived from the
record (n_basis <= 40), never trusted. The spaces come from
cache/canonical/index.tsv (written by scripts/export_facets.jl, as is
cache/canonical/<stem>.txt); rows with `has_ring_records` false are skipped,
and every row with `has_ring_records` true must carry a 64-digit lowercase hex
`facets_sha256`. `--only` takes a stem or a space name and may be repeated, as
may `--p`. The report is a TSV with one row per (space, p) -- stem, space, p,
check1..check4 (pass / fail / vacuous / skipped), seconds, message -- written
atomically; the default is cache/steenrod_gate.tsv, which is gitignored with
the rest of cache/. Nothing under records/ is written.

`seconds` is each pair's wall time net of JIT compilation and of parsing the
facet file (shared by the primes): one discarded warm-up pair per prime runs
first (on the selected space with the largest facet file), and
FpKernel.timed_net subtracts whatever compilation Julia still reports. Garbage
collection pauses are real time and stay in, so a small pair can show tens of
milliseconds now and then.

Exit status: 0 when every pair passes, 1 when any pair fails (or, on a run
without `--only`, when the index and records/ disagree about which spaces have
ring records), 2 for a usage or input error.

Stage 3 adds the modes that compute the operations and write
records/<stem>.F<p>.steenrod.json; each pair is gated first and nothing is
written for a pair that fails.
=#

using FpKernel

const REPO = normpath(joinpath(@__DIR__, ".."))
const INDEX_COLUMNS = ["space", "stem", "heavy", "has_ring_records", "facets_sha256"]
const USAGE = """
usage: julia --project=FpKernel scripts/export_steenrod.jl --gate-only
         [--only <stem or space name>]... [--p <prime>]...
         [--cache <dir>] [--records <dir>] [--report <tsv>]"""

struct UsageError <: Exception
  msg::String
end
Base.showerror(io::IO, e::UsageError) = print(io, e.msg)

"What one invocation asks for."
struct Config
  mode::Symbol              # :gate_only; Stage 3 adds the compute/write modes
  only::Vector{String}
  primes::Vector{Int}
  cache::String
  records::String
  report::String
end

function parse_args(args::Vector{String})
  mode = nothing
  only, primes = String[], Int[]
  cache = joinpath(REPO, "cache", "canonical")
  records = joinpath(REPO, "records")
  report = joinpath(REPO, "cache", "steenrod_gate.tsv")
  i = 1
  value(flag) = i + 1 <= length(args) ? args[i + 1] : throw(UsageError("$flag needs a value"))
  while i <= length(args)
    a = args[i]
    if a == "--gate-only"
      isnothing(mode) || mode == :gate_only || throw(UsageError("more than one mode given"))
      mode = :gate_only
      i += 1
      continue
    elseif a == "--only"
      push!(only, value(a))
    elseif a == "--p"
      p = tryparse(Int, value(a))
      (isnothing(p) || !(p in GATE_PRIMES)) &&
        throw(UsageError("--p must be one of $(join(GATE_PRIMES, ", ")), got $(args[i + 1])"))
      p in primes || push!(primes, p)
    elseif a == "--cache"
      cache = value(a)
    elseif a == "--records"
      records = value(a)
    elseif a == "--report"
      report = value(a)
    else
      throw(UsageError("unrecognised argument \"$a\""))
    end
    i += 2
  end
  isnothing(mode) &&
    throw(UsageError("no mode given; Stage 2 implements --gate-only only"))
  isempty(primes) && (primes = collect(GATE_PRIMES))
  return Config(mode, only, sort!(primes), cache, records, report)
end

### -------------------------------------------------------------------------
### The index
### -------------------------------------------------------------------------

"One row of cache/canonical/index.tsv."
struct IndexRow
  space::String
  stem::String
  heavy::Bool
  has_ring_records::Bool
  facets_sha256::String
end

function _parse_bool(s, what)
  s == "true" && return true
  s == "false" && return false
  throw(ArgumentError("$what: expected true or false, got \"$s\""))
end

"""
Read the index by header name, so a reordered or extended column set still
reads; a missing required column, a short row, a duplicate stem, or a row with
ring records whose `facets_sha256` is not 64 lowercase hex digits is an error.
"""
function read_index(path::AbstractString)
  isfile(path) || throw(ArgumentError("index not found: $path (run scripts/export_facets.jl)"))
  lines = filter(!isempty, split(read(path, String), '\n'))
  isempty(lines) && throw(ArgumentError("index $path is empty"))
  header = String.(split(rstrip(lines[1], '\r'), '\t'))
  col = Dict(h => k for (k, h) in enumerate(header))
  for c in INDEX_COLUMNS
    haskey(col, c) || throw(ArgumentError("index $path has no column \"$c\" (header: $(join(header, ", ")))"))
  end
  rows = IndexRow[]
  for (ln, l) in enumerate(lines[2:end])
    f = String.(split(rstrip(l, '\r'), '\t'))
    length(f) == length(header) ||
      throw(ArgumentError("index $path line $(ln + 1): $(length(f)) fields, header has $(length(header))"))
    row = IndexRow(f[col["space"]], f[col["stem"]],
                   _parse_bool(f[col["heavy"]], "line $(ln + 1) heavy"),
                   _parse_bool(f[col["has_ring_records"]], "line $(ln + 1) has_ring_records"),
                   f[col["facets_sha256"]])
    # The index hash is the second reference the gate compares the facet bytes
    # with (before parsing them); a blank one would silently disable it.
    !row.has_ring_records || occursin(r"^[0-9a-f]{64}$", row.facets_sha256) ||
      throw(ArgumentError("index $path line $(ln + 1) ($(row.stem)): has_ring_records is true but " *
                          "facets_sha256 \"$(row.facets_sha256)\" is not 64 lowercase hex digits"))
    push!(rows, row)
  end
  stems = [r.stem for r in rows]
  length(unique(stems)) == length(stems) || throw(ArgumentError("index $path repeats a stem"))
  return rows
end

"The rows to gate: those with ring records, narrowed by `--only` (stem or space name)."
function select_rows(rows::Vector{IndexRow}, only::Vector{String})
  isempty(only) && return filter(r -> r.has_ring_records, rows)
  out = IndexRow[]
  for o in only
    hit = filter(r -> r.stem == o || r.space == o, rows)
    isempty(hit) && throw(UsageError("--only $o matches no stem or space name in the index"))
    for r in hit
      r.has_ring_records ||
        throw(UsageError("--only $o: $(r.space) has no ring records, so there is nothing to gate"))
      r in out || push!(out, r)
    end
  end
  return out
end

"""
Stems that have a ring record in `dir` (any `<stem>.F<p>.json`), for checking
that the index covers every space with records.
"""
function ring_record_stems(dir::AbstractString)
  stems = Set{String}()
  for f in readdir(dir)
    m = match(r"^([A-Za-z0-9_]+)\.F[0-9]+\.json$", f)
    isnothing(m) || push!(stems, m.captures[1])
  end
  return stems
end

### -------------------------------------------------------------------------
### --gate-only
### -------------------------------------------------------------------------

_status_letter(c::CheckResult) =
  c.status === :pass ? "P" : c.status === :vacuous ? "v" : c.status === :fail ? "F" : "-"

gate_row(P::PreparedComplex, cfg::Config, row::IndexRow, p::Int) =
  gate(P, ring_record_path(cfg.records, row.stem, p), p;
       stem = row.stem, space = row.space, expected_sha = row.facets_sha256)

"""
The row whose pair is gated once per prime, untimed and unreported, before the
timed loop: the selected row with the largest facet file (the first of them on a
tie), so that the warm-up reaches the gate's code in every degree. The index's
first row, the point, would compile almost nothing. FpKernel.timed_net subtracts
compile time where Julia reports it (1.11 on); on 1.10 this warm-up is what
keeps JIT time out of the first timed pairs.
"""
function warmup_row(cache::AbstractString, rows::Vector{IndexRow})
  # the largest facet file that is the file the index vouches for: one failing
  # check 1 would compile almost nothing
  path(r) = joinpath(cache, "$(r.stem).txt")
  sizes = [isfile(path(r)) ? filesize(path(r)) : -1 for r in rows]
  for k in sortperm(sizes; rev = true)
    sizes[k] < 0 && break
    prepare_complex(path(rows[k])).sha256 == rows[k].facets_sha256 && return rows[k]
  end
  return rows[argmax(sizes)]
end

function run_gate(cfg::Config, rows::Vector{IndexRow})
  # A discarded warm-up pair per prime, so that compiling the gate is charged to
  # no pair. Its result is not reported: the same pair is gated again, and
  # timed, in the loop.
  wrow = warmup_row(cfg.cache, rows)
  warm = prepare_complex(joinpath(cfg.cache, "$(wrow.stem).txt"))
  for p in cfg.primes
    gate_row(warm, cfg, wrow, p)
  end
  results = GateResult[]
  prep_seconds = 0.0
  for (k, row) in enumerate(rows)
    P = prepare_complex(joinpath(cfg.cache, "$(row.stem).txt"))
    line = "[$(lpad(k, length(string(length(rows)))))/$(length(rows))] $(rpad(row.stem, 40))"
    for p in cfg.primes
      r = gate_row(P, cfg, row, p)
      # Stage 3 computes from r.cohomology here, before it is dropped.
      push!(results, verdict(r))
      line *= " F$p:" * join(_status_letter.(r.checks)) * (passed(r) ? "" : "!")
    end
    # reading and hashing, plus the one parse (done by the first prime whose
    # record's hash matched, and not charged to that pair)
    prep_seconds += P.read_seconds + P.parse_seconds
    println(line)
    for r in results[(end - length(cfg.primes) + 1):end]
      passed(r) || println("    FAIL p=$(r.p): ", gate_message(r))
    end
    flush(stdout)
  end
  return results, prep_seconds
end

function write_report(path::AbstractString, results::Vector{GateResult})
  dir = dirname(abspath(path))
  isdir(dir) || mkpath(dir)
  io = IOBuffer()
  println(io, join(GATE_REPORT_HEADER, "\t"))
  for r in results
    println(io, join(gate_report_row(r), "\t"))
  end
  FpKernel._write_atomic(path, String(take!(io)))
  return path
end

function summarize(results::Vector{GateResult}, wall::Float64, prep_seconds::Float64,
                   coverage_problems::Vector{String})
  npass = count(passed, results)
  nfail = length(results) - npass
  vac = filter(r -> r.checks[4].status === :vacuous, results)
  println()
  # The headline never counts a vacuous check 4 as a comparison made.
  println("gate: $(length(results)) (space, p) pairs, $npass passed ($(length(vac)) with check 4 vacuous), " *
          "$nfail failed")
  for (k, name) in enumerate(CHECK_NAMES)
    counts = Dict(s => count(r -> r.checks[k].status === s, results)
                  for s in (:pass, :vacuous, :fail, :skipped))
    println("  check $k ($name): ", join(("$(counts[s]) $s" for s in (:pass, :vacuous, :fail, :skipped)
                                          if counts[s] > 0), ", "))
  end
  if !isempty(vac)
    println("  check 4 vacuous (n_basis > max_basis = $MAX_BASIS, so structure_constants_complete = false ",
            "and no entries stored, as the ring-record writer does):")
    for r in vac
      println("    ", r.space, " (", r.stem, ") p=", r.p)
    end
  end
  slow = sort(results; by = r -> -r.seconds)[1:min(5, length(results))]
  println("  slowest pairs (net of JIT compilation): ",
          join(("$(r.stem) p=$(r.p) $(round(r.seconds; digits = 2)) s" for r in slow), "; "))
  println("  wall time $(round(wall; digits = 1)) s (facet reading and parsing $(round(prep_seconds; digits = 1)) s, " *
          "gate $(round(sum(r -> r.seconds, results; init = 0.0); digits = 1)) s)")
  if nfail > 0
    println("FAILED pairs:")
    for r in results
      passed(r) || println("  ", r.stem, " (", r.space, ") p=", r.p, ": ", gate_message(r))
    end
  end
  if !isempty(coverage_problems)
    println("COVERAGE problems (index vs records/):")
    foreach(s -> println("  ", s), coverage_problems)
  end
end

function gate_only(cfg::Config)
  t0 = time()
  rows = read_index(joinpath(cfg.cache, "index.tsv"))
  todo = select_rows(rows, cfg.only)
  isempty(todo) && throw(UsageError("nothing to gate: no index row has ring records"))
  coverage = String[]
  if isempty(cfg.only)
    on_disk = ring_record_stems(cfg.records)
    indexed = Set(r.stem for r in todo)
    for s in sort!(collect(setdiff(on_disk, indexed)))
      push!(coverage, "$s has ring records in $(cfg.records) but is not marked has_ring_records in the index")
    end
    for s in sort!(collect(setdiff(indexed, on_disk)))
      push!(coverage, "$s is marked has_ring_records in the index but has no ring record in $(cfg.records)")
    end
  end
  skipped = count(r -> !r.has_ring_records, rows)
  println("FpKernel $(kernel_version()) gate: $(length(todo)) spaces x primes $(cfg.primes)",
          isempty(cfg.only) ? " ($skipped index rows without ring records skipped)" : "")
  println("  cache $(cfg.cache)\n  records $(cfg.records)\n  report $(cfg.report)")
  println("  per pair: F<p>:<checks 1-4>, P pass, v vacuous, F fail, - skipped; ! marks a failed pair")
  results, prep = run_gate(cfg, todo)
  write_report(cfg.report, results)
  summarize(results, time() - t0, prep, coverage)
  println("report written to $(cfg.report)")
  return all(passed, results) && isempty(coverage)
end

function main(args::Vector{String})
  cfg = try
    parse_args(args)
  catch err
    err isa UsageError || rethrow()
    println(stderr, "error: ", err.msg, "\n", USAGE)
    return 2
  end
  ok = try
    cfg.mode == :gate_only ? gate_only(cfg) : throw(UsageError("mode $(cfg.mode) is not implemented"))
  catch err
    (err isa UsageError || err isa ArgumentError || err isa SystemError) || rethrow()
    println(stderr, "error: ", sprint(showerror, err))
    return 2
  end
  return ok ? 0 : 1
end

# Run as a script, always. FpKernel's tests include this file to call `main` and
# `read_index` in-process; they define FPKERNEL_DRIVER_INCLUDED in the including
# module first, and nothing else turns `main` off.
isdefined(@__MODULE__, :FPKERNEL_DRIVER_INCLUDED) || exit(main(ARGS))
