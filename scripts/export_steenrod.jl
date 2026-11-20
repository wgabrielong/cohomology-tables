#!/usr/bin/env julia
#=
Steenrod operations for the ring records: the FpKernel driver.

    julia --project=FpKernel scripts/export_steenrod.jl --out DIR
    julia --project=FpKernel scripts/export_steenrod.jl --out DIR --only RP^2,K3 --p 2,3
    julia --project=FpKernel scripts/export_steenrod.jl --out records    # the release
    julia --project=FpKernel scripts/export_steenrod.jl --gate-only
    julia --project=FpKernel scripts/export_steenrod.jl --gate-only --only RP^2 --only K3
    julia --project=FpKernel scripts/export_steenrod.jl --gate-only --only HP_2_688e1aab --p 3
    julia --project=FpKernel scripts/export_steenrod.jl --gate-only --cache cache/canonical \
        --records records --report cache/steenrod_gate.tsv

It runs in the FpKernel environment, without OSCAR and without the main package:
the point is an independent check of the ring records, not a second reading of
them through the same code.

Computing records (the default mode; `--out DIR` is required, exit 2 without
it). Every space with ring records (from cache/canonical/index.tsv, as below)
and every p in {2, 3, 5, 7, 11} (or `--p`) is gated exactly as `--gate-only`
gates it (the same `gate` call), and only a pair that passes is computed:
FpKernel.steenrod_record builds the record from the gate's verified stored
basis (see FpKernel/src/steenrod_record.jl for the fields), and it is written
atomically (FpKernel._write_atomic) to DIR/<stem>.F<p>.steenrod.json. A pair
that fails the gate, or whose computation throws, gets no record (the exporter
deletes nothing: a record of it that an earlier run left in DIR is kept as it
is, and the scan below lists it): the reason is printed, the other pairs
carry on, and the exit status is 1. An index row whose stem is not
`record_stem(space)` fails the same way, and so does a pair whose record path
holds something other than a regular file (a directory, say), which is left as
it is: _write_atomic's `mv(...; force = true)` would delete it with everything
in it. The six heavy catalogue entries have no ring records; each gets a `not
computed` stub per p, but only when the run covers the whole catalogue (no
`--only`) or `--only` names it. In this mode `--only` and `--p` also take
comma-separated lists; a value that is a stem or a space name as a whole (such
as "L(3,1)") is not split, but a name that itself contains a comma cannot be one
item of a list: give it in an `--only` of its own, or by its stem (`--only
'L(3,1)' --only RP^2,K3`).

Each computed record also binds the integral homology record
<stem>.homology.Z.json of the --records directory (`homology_record`: its file
and SHA-256), which must describe the ring record's complex (the same `complex`
block, all six keys) and space; a pair without it, or with another complex's or
space's, fails like a computation (no record, exit 1). And it carries the record
checks (FpKernel/src/checks.jl; eleven at p = 2, five at odd p), evaluated on the
record as it is written: a check is pass, fail or not_applicable. A record with
a check that fails is still written (the record says "fail"), but the pair is
listed under its progress line (marked x after its gate letters, as in
"F2:PPPPx", with a line "CHECK FAILED p=<p>: ..." per failed check) and again
under CHECK FAILURES at the end, with the details of every failed check (its
instances, how many were substantive and how many failed, and the first
failure, naming the classes by their stored labels), and the exit status is 1.

DIR must be the repository's records/ or a directory outside the repository
(created if absent; compared by inode, so symlinks and letter case do not
matter); any other directory inside the repository is refused with exit 2
before anything is read or created. Nothing but files named
<stem>.F<p>.steenrod.json is written in DIR (_write_atomic's temporary
`.<name>.tmp` exists only while one is written, and is renamed or removed
before the write returns, unless the process is killed in between, as by
SIGINT or SIGKILL, which can leave one behind), and a `--report` inside DIR is
refused. After the run, DIR is scanned for the files this run should account
for but did not write: records <stem>.F<p>.steenrod.json, for the run's primes
(and, with `--only`, its stems), that the run did not write (the record of a
pair that failed, or of a space no longer in the index), and leftover temporary
files .<stem>.F<p>.steenrod.json.tmp. They are listed, left as they are, and
make the exit status 1. A record kept this way is still bound, by its
ring_record.sha256, to the ring record it was computed from.

The report (`--report`) is checked before anything is read or computed: it
must name a file that is absent or a regular file (not a directory, nor a path
ending in '/'), outside --out, --records and --cache, and, inside the
repository, only directly in cache/ (gitignored, where the defaults put it),
never in a subdirectory of it, whatever --cache is (cache/canonical holds the
facet files and their index, which only OSCAR can rebuild; cache/comch-venv the
ComCH environment); exit 2 otherwise, since _write_atomic would replace
whatever is there. Its directory
is created, and its writability tested with the temporary file the write will
use, before the first pair runs (exit 2 if that fails). The summary line is
printed before the report is written; a report that still cannot be written at
the end is an error after it (exit 2).

Every record carries the same provenance, computed once per run: generator;
fpkernel_version (FpKernel's Project.toml); git_commit (`git rev-parse HEAD`,
or "unknown" without git); git_dirty (whether `git status --porcelain
--untracked-files=normal -- FpKernel scripts/export_steenrod.jl` prints
anything, i.e. whether the code that ran differs from the commit, untracked
files included and the gitignored Manifest.toml not; true when git cannot
tell); source_sha256 (the SHA-256 of the text of "<relpath>\t<sha256>\n" lines,
sorted by relpath, over FpKernel/Project.toml, FpKernel/src/*.jl (as a shell
glob reads it: names starting with a dot, such as an editor's backup, are not
included) and scripts/export_steenrod.jl) with source_files (those relpaths); julia_version;
and date (the UTC date at the start of the run, YYYY-MM-DD, by integer
arithmetic on time(), with no package). git only reads (`--no-optional-locks`).
A record's `cost.wall_ms` is its gate plus its operations and its checks
(reading the homology record included), net of JIT compilation and of the
facet parse shared by the primes (FpKernel.timed_net);
one discarded warm-up pair per prime, gate and record, runs first, as below. A
re-run from the same clean commit, on the same Julia, writes the same bytes
except provenance.date and cost.

The compute report (`--report`, default cache/steenrod_export.tsv, gitignored)
is a TSV written atomically, with one row per (space, p) of the run: stem,
space, p; check1..check4 (the gate's pass / fail / vacuous / skipped, or not_run
for a heavy stub); record (the status of the record written: computed,
partially computed, or not computed for a heavy stub; not written when the
pair failed); n_operations and n_nonzero (the entries of `operations`, and
those with a non-zero coefficient; - when nothing was computed); wall_ms (the
record's cost.wall_ms; for a failed pair the gate's time; - for a stub); checks
("pass=<n>;fail=<n>;na=<n>": how many of the record's checks are pass, fail and
not_applicable, for a computed record; - otherwise); checks_failed (the names of
the record's failed checks, comma-separated, or - when none failed or nothing
was computed); and message (why the pair failed, or why a stub is not computed).

Exit status in this mode: 0 when every pair was written and no check failed; 1
when any pair failed the gate or its computation, after the others are written,
or any record written has a check that failed (also, on a run without
`--only`, when the index and the records directory disagree about which spaces
have ring records, or an index row has neither ring records nor the heavy mark;
and on any run when DIR holds files it should account for but did not write, as
above); 2 for a usage or input error (an --out that cannot be created or a
--report that cannot be written included). The summary has the line "checks:
<pass> pass, <fail> fail, <na> not_applicable over <C> computed records" (the
statuses of every check of every computed record written), then one line per
check name with its pass, fail and not_applicable counts; it ends with the line
"steenrod: N records written (C computed, H not computed: heavy), F pairs
failed", printed before the report is written.

`--gate-only` (Stage 2) runs FpKernel's gate (see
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
the rest of cache/. The report path is checked and its writability tested
before any pair is gated, as in compute mode (exit 2). Nothing under records/
is written.

`seconds` is each pair's wall time net of JIT compilation and of parsing the
facet file (shared by the primes): one discarded warm-up pair per prime runs
first (on the selected space with the largest facet file), and
FpKernel.timed_net subtracts whatever compilation Julia still reports. Garbage
collection pauses are real time and stay in, so a small pair can show tens of
milliseconds now and then.

Exit status: 0 when every pair passes, 1 when any pair fails (or, on a run
without `--only`, when the index and records/ disagree about which spaces have
ring records), 2 for a usage or input error. `--gate-only` writes no record,
and refuses `--out`.
=#

using FpKernel

const REPO = normpath(joinpath(@__DIR__, ".."))
const INDEX_COLUMNS = ["space", "stem", "heavy", "has_ring_records", "facets_sha256"]
const USAGE = """
usage: julia --project=FpKernel scripts/export_steenrod.jl --out <dir>
         [--only <stem or space name>[,...]]... [--p <prime>[,...]]...
         [--cache <dir>] [--records <dir>] [--report <tsv>]
       julia --project=FpKernel scripts/export_steenrod.jl --gate-only
         [--only <stem or space name>]... [--p <prime>]...
         [--cache <dir>] [--records <dir>] [--report <tsv>]
       (a name that contains a comma, such as L(3,1), cannot be an item of an
       --only list: give it in an --only of its own, or by its stem)"""

struct UsageError <: Exception
  msg::String
end
Base.showerror(io::IO, e::UsageError) = print(io, e.msg)

"What one invocation asks for."
struct Config
  mode::Symbol              # :gate_only, or :compute (the default: write Steenrod records)
  only::Vector{String}      # as given; compute mode may split a value at commas (select_compute_rows)
  primes::Vector{Int}
  cache::String
  records::String
  report::String
  out::String               # compute mode: the output directory as given; "" with --gate-only
end

function parse_args(args::Vector{String})
  mode = nothing
  only, primes, plists = String[], Int[], String[]
  cache = joinpath(REPO, "cache", "canonical")
  records = joinpath(REPO, "records")
  report = nothing
  out = nothing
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
      v = value(a)
      if occursin(',', v)
        push!(plists, v)          # a list of primes: compute mode only, checked below
      else
        p = tryparse(Int, v)
        (isnothing(p) || !(p in GATE_PRIMES)) &&
          throw(UsageError("--p must be one of $(join(GATE_PRIMES, ", ")), got $(args[i + 1])"))
        p in primes || push!(primes, p)
      end
    elseif a == "--cache"
      cache = value(a)
    elseif a == "--records"
      records = value(a)
    elseif a == "--report"
      report = value(a)
    elseif a == "--out"
      out = value(a)
    else
      throw(UsageError("unrecognised argument \"$a\""))
    end
    i += 2
  end
  if mode == :gate_only
    isnothing(out) || throw(UsageError("--out is for computing records; --gate-only writes none"))
    isempty(plists) ||
      throw(UsageError("--p must be one of $(join(GATE_PRIMES, ", ")), got $(first(plists))"))
    report = something(report, joinpath(REPO, "cache", "steenrod_gate.tsv"))
  else
    mode = :compute
    (isnothing(out) || isempty(out)) &&
      throw(UsageError("--out <dir> is required to compute records (the repository's records/, " *
                       "or a directory outside the repository); --gate-only only gates"))
    for v in plists, s in split(v, ',')
      p = tryparse(Int, s)
      (isnothing(p) || !(p in GATE_PRIMES)) &&
        throw(UsageError("--p must be one of $(join(GATE_PRIMES, ", ")), got \"$s\" (in --p $v)"))
      p in primes || push!(primes, p)
    end
    report = something(report, joinpath(REPO, "cache", "steenrod_export.tsv"))
  end
  isempty(primes) && (primes = collect(GATE_PRIMES))
  return Config(mode, only, sort!(primes), cache, records, report, something(out, ""))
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
  check_report(cfg)                       # before anything is read or created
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
  prepare_report(cfg.report)
  results, prep = run_gate(cfg, todo)
  summarize(results, time() - t0, prep, coverage)
  final_report(() -> write_report(cfg.report, results), cfg.report, "the gate's results above")
  println("report written to $(cfg.report)")
  return all(passed, results) && isempty(coverage)
end

### -------------------------------------------------------------------------
### The report path (both modes)
### -------------------------------------------------------------------------

# Why FpKernel._write_atomic may not write `path`, or nothing. It writes the
# temporary file .<name>.tmp beside `path` (`open(tmp, "w")`, which would write
# through a symbolic link) and then calls `mv(tmp, path; force = true)`, which
# deletes whatever is at `path`, a directory with everything in it included. So
# `path` must be absent or a regular file (a symlink to one is replaced, not
# followed), and the temporary file absent or a regular file, not a link.
function _unsafe_target(path::AbstractString)
  ispath(path) && !isfile(path) && return "something other than a regular file is there (a directory?)"
  tmp = joinpath(dirname(path), ".$(basename(path)).tmp")
  islink(tmp) && return "its temporary file $tmp is a symbolic link"
  ispath(tmp) && !isfile(tmp) && return "its temporary file $tmp is not a regular file"
  return nothing
end

"""
Check `--report` before anything is read, computed or created (a UsageError,
exit 2, otherwise; see the header): a file path, not one ending in '/' or naming
'.' or '..'; absent or a regular file (with its temporary file); not inside
`out` (compute mode), --records or --cache, whose files it would replace; and,
inside the repository, only directly in its cache/, whatever --cache is: never
in a subdirectory of cache/ (cache/canonical holds the facet files and their
index, which only OSCAR can rebuild; cache/comch-venv the ComCH environment).
The repository's cache/ counts by inode as well (a symlink to it, or to a
directory below it, from outside the repository).
"""
function check_report(cfg::Config; out::Union{Nothing,String} = nothing)
  r = cfg.report
  (isempty(r) || basename(r) in ("", ".", "..")) &&
    throw(UsageError("--report \"$r\" does not name a file (a path ending in '/' names a directory)"))
  path = _abs(r)
  why = _unsafe_target(path)
  isnothing(why) ||
    throw(UsageError("--report $r cannot be written: $why, and writing the report would replace it"))
  isnothing(out) || !_within(path, out) ||
    throw(UsageError("--report $r is inside --out $out, where nothing but " *
                     "<stem>.F<p>.steenrod.json files is written"))
  for (flag, dir) in (("--records", cfg.records), ("--cache", cfg.cache))
    _within(path, dir) &&
      throw(UsageError("--report $r is inside $flag $dir, whose files are the run's input; " *
                       "writing the report there could replace one"))
  end
  # Not only the --cache in use: the repository's own cache/canonical must be
  # safe from a run whose --cache is elsewhere (stage-3 review V1).
  cache = joinpath(REPO, "cache")
  in_cache = _within(path, cache)
  _within(path, REPO) && !in_cache &&
    throw(UsageError("--report $r is inside the repository but not under its cache/; put the report " *
                     "directly in cache/ (gitignored, where the defaults put it) or outside the repository"))
  in_cache && !_same_dir(dirname(path), cache) &&
    throw(UsageError("--report $r is in a subdirectory of the repository's cache/, not directly in it; " *
                     "the subdirectories hold files a report must never replace (cache/canonical: the " *
                     "facet files and index.tsv, which only OSCAR can rebuild; cache/comch-venv), " *
                     "whatever --cache is; put the report directly in cache/ or outside the repository"))
  return path
end

# Whether the directories `a` and `b` are the same: the same path, or (both
# existing) the same inode, so that neither a symlink nor letter case hides it.
_same_dir(a::AbstractString, b::AbstractString) =
  _abs(a) == _abs(b) || (isdir(a) && isdir(b) && samefile(a, b))

"""
Create the report's directory and check, with the temporary file
FpKernel._write_atomic will use (created and removed), that the report can be
written there, before any pair runs: a UsageError (exit 2) otherwise, rather
than a failure found after every record is written.
"""
function prepare_report(report::AbstractString)
  path = _abs(report)
  tmp = joinpath(dirname(path), ".$(basename(path)).tmp")
  try
    mkpath(dirname(path))
    open(io -> nothing, tmp, "w")
    rm(tmp)
  catch err
    (err isa SystemError || err isa Base.IOError) || rethrow()
    throw(UsageError("--report $report cannot be written: " * sprint(showerror, err)))
  end
  return path
end

# Write the report at the end, after the summary: a failure here (the path was
# checked writable before the run) is an error of its own (exit 2) whose message
# says that `what` stands.
function final_report(write::Function, report::AbstractString, what::AbstractString)
  try
    write()
  catch err
    (err isa SystemError || err isa Base.IOError) || rethrow()
    throw(UsageError("the report $report could not be written ($what stand): " * sprint(showerror, err)))
  end
  return nothing
end

### -------------------------------------------------------------------------
### Computing records (the default mode)
### -------------------------------------------------------------------------

"The columns of the compute report (see the header)."
const EXPORT_REPORT_HEADER = ["stem", "space", "p", "check1", "check2", "check3", "check4", "record",
                              "n_operations", "n_nonzero", "wall_ms", "checks", "checks_failed", "message"]

"One (space, p) of a compute run: what was written for it, or why nothing was."
struct PairOutcome
  stem::String
  space::String
  p::Int
  checks::Vector{String}        # the gate's four statuses; "not_run" for a heavy stub
  record::String                # the status of the record written, or "not written"
  n_operations::Int             # -1 when nothing was computed
  n_nonzero::Int                # -1 when nothing was computed
  wall_ms::Int                  # cost.wall_ms; the gate's time for a failed pair; -1 for a stub
  gate_seconds::Float64
  closed::Union{Nothing,Bool}   # manifold.closed of a p = 2 record
  message::String
  checks_run::Vector{RecordCheck}   # the record's checks, in order; empty when nothing was computed
end

written(o::PairOutcome) = o.record != "not written"
is_stub(o::PairOutcome) = o.record == "not computed"
computed_record(o::PairOutcome) = written(o) && !is_stub(o)
failed_checks(o::PairOutcome) = filter(c -> c.status == "fail", o.checks_run)

"The report's `checks` cell: pass=<n>;fail=<n>;na=<n> for a computed record, - otherwise."
checks_cell(o::PairOutcome) =
  computed_record(o) ? "pass=$(count(c -> c.status == "pass", o.checks_run));" *
                       "fail=$(count(c -> c.status == "fail", o.checks_run));" *
                       "na=$(count(c -> c.status == "not_applicable", o.checks_run))" : "-"
"The report's `checks_failed` cell: the failed checks' names, comma-separated, or -."
checks_failed_cell(o::PairOutcome) = (f = failed_checks(o); isempty(f) ? "-" : join((c.name for c in f), ","))

_count(x::Int) = x < 0 ? "-" : string(x)
export_report_row(o::PairOutcome) =
  [o.stem, FpKernel._oneline(o.space), string(o.p), o.checks..., o.record, _count(o.n_operations),
   _count(o.n_nonzero), _count(o.wall_ms), checks_cell(o), checks_failed_cell(o), FpKernel._oneline(o.message)]

# `path` absolute and normalised, without a trailing slash.
function _abs(path::AbstractString)
  a = rstrip(normpath(abspath(path)), '/')
  return isempty(a) ? "/" : String(a)
end

# The deepest existing ancestor of the absolute path `path` (itself if it exists).
function _existing_ancestor(path::String)
  q = path
  while !ispath(q)
    parent = dirname(q)
    parent == q && break
    q = parent
  end
  return q
end

# Whether `path` (which need not exist) is the directory `dir` or lies below it:
# lexically, or because its deepest existing ancestor is `dir` or lies below it,
# compared by inode, so that neither a symlink nor letter case hides it.
function _within(path::AbstractString, dir::AbstractString)
  p, d = _abs(path), _abs(dir)
  (p == d || startswith(p, d == "/" ? "/" : d * "/")) && return true
  ispath(d) || return false
  q = realpath(_existing_ancestor(p))
  while true
    samefile(q, d) && return true
    parent = dirname(q)
    parent == q && return false
    q = parent
  end
end

"""
The output directory of a compute run, absolute and normalised: the
repository's records/, or a directory outside the repository (created later,
if absent). Any other directory inside the repository, or a path that is not a
directory, is a UsageError (exit 2), raised before anything is read or created.
"""
function resolve_out(dir::AbstractString)
  out = _abs(dir)
  ispath(out) && !isdir(out) && throw(UsageError("--out $dir is not a directory"))
  base = _existing_ancestor(out)
  isdir(base) || throw(UsageError("--out $dir cannot be created: $base is not a directory"))
  records = joinpath(REPO, "records")
  isdir(out) && isdir(records) && samefile(out, records) && return out
  _within(out, REPO) &&
    throw(UsageError("--out $dir is inside the repository but is not its records/ directory; " *
                     "write to records/ or to a directory outside the repository"))
  return out
end

const _RECORD_NAME = r"^[A-Za-z0-9_]+\.F[0-9]+\.steenrod\.json$"

"""
Write one record, atomically, as `<out>/<stem>.F<p>.steenrod.json`: the only
kind of file written in `out`. Refused (an ArgumentError, so the pair fails and
is reported) when something other than a regular file is at that path or at its
temporary path (see `_unsafe_target`): FpKernel._write_atomic would delete a
directory there with everything in it.
"""
function write_steenrod(out::String, stem::AbstractString, p::Int, text::AbstractString)
  path = steenrod_record_path(out, stem, p)
  occursin(_RECORD_NAME, basename(path)) && dirname(path) == out ||
    throw(ArgumentError("refusing to write $path: the exporter writes only <stem>.F<p>.steenrod.json in $out"))
  why = _unsafe_target(path)
  isnothing(why) || throw(ArgumentError("refusing to write $path: $why; it is left as it is"))
  return FpKernel._write_atomic(path, text)
end

"""
The rows a compute run covers, in order (the index's, or `--only`'s): rows with
ring records, and heavy rows without them; and (no `--only`) the rows that are
neither, which get nothing and are reported. `--only` takes a stem or a space
name; a value that names none as a whole is split at its commas.
"""
function select_compute_rows(rows::Vector{IndexRow}, only::Vector{String})
  isempty(only) && return filter(r -> r.has_ring_records || r.heavy, rows),
                          filter(r -> !(r.has_ring_records || r.heavy), rows)
  hits(o) = filter(r -> r.stem == o || r.space == o, rows)
  names = String[]
  for o in only
    if !isempty(hits(o))
      push!(names, o)
      continue
    end
    parts = String.(split(o, ','))
    for q in parts
      isempty(hits(q)) &&
        throw(UsageError("--only $q matches no stem or space name in the index" *
                         (length(parts) > 1 ? " (from --only $o, split at its commas; a name that " *
                                              "contains a comma, such as L(3,1), must be given in an " *
                                              "--only of its own, or by its stem)" : "")))
      push!(names, q)
    end
  end
  todo = IndexRow[]
  for o in names, r in hits(o)
    r.has_ring_records || r.heavy ||
      throw(UsageError("--only $o: $(r.space) has no ring records and is not marked heavy, so " *
                       "there is nothing to write"))
    r in todo || push!(todo, r)
  end
  return todo, IndexRow[]
end

### provenance

# `git <args>` in `repo`, read-only (no optional locks): its stdout, or nothing
# when git is missing or fails. `read` takes the output from a pipe, to its end,
# before it checks the exit status. An IOBuffer passed as stdout would not do:
# Julia 1.10 does not wait for the copy into it (julia#52461).
function _git(args::Vector{String}, repo::AbstractString)
  git = Sys.which("git")
  isnothing(git) && return nothing
  try
    return read(pipeline(`$git --no-optional-locks -C $repo $args`; stderr = devnull), String)
  catch err
    err isa InterruptException && rethrow()
    return nothing
  end
end

"`(git_commit, git_dirty)` for the provenance: see the header."
function git_state(repo::AbstractString = REPO)
  head = _git(["rev-parse", "HEAD"], repo)
  commit = isnothing(head) ? "unknown" : String(strip(head))
  occursin(r"^([0-9a-f]{40}|[0-9a-f]{64})$", commit) || (commit = "unknown")
  status = _git(["status", "--porcelain", "--untracked-files=normal", "--", "FpKernel",
                 "scripts/export_steenrod.jl"], repo)
  return commit, commit == "unknown" || isnothing(status) || !isempty(strip(status))
end

"""
    utc_date(t = time()) -> String

The UTC calendar date of the Unix time `t`, as "YYYY-MM-DD", by integer
arithmetic (Howard Hinnant's days-to-civil algorithm), so the driver needs no
Dates package.
"""
function utc_date(t::Real = time())
  z = fld(floor(Int, t), 86400) + 719468               # days since 0000-03-01
  era = fld(z, 146097)
  doe = z - 146097 * era                               # day of the 400-year era, 0:146096
  yoe = (doe - doe ÷ 1460 + doe ÷ 36524 - doe ÷ 146096) ÷ 365   # 0:399
  doy = doe - (365 * yoe + yoe ÷ 4 - yoe ÷ 100)        # day of the March-based year, 0:365
  mp = (5 * doy + 2) ÷ 153                             # month from March, 0:11
  d = doy - (153 * mp + 2) ÷ 5 + 1
  m = mp < 10 ? mp + 3 : mp - 9
  y = yoe + 400 * era + (m <= 2)
  return string(lpad(y, 4, '0'), '-', lpad(m, 2, '0'), '-', lpad(d, 2, '0'))
end

"""
The files `source_sha256` covers, as sorted relative paths: FpKernel/Project.toml,
FpKernel/src/*.jl as a shell glob reads it (no name starting with a dot, such as
an editor's backup `.x.jl`), scripts/export_steenrod.jl.
"""
function source_files(repo::AbstractString = REPO)
  src = joinpath(repo, "FpKernel", "src")
  files = ["FpKernel/Project.toml", "scripts/export_steenrod.jl"]
  append!(files, ["FpKernel/src/$f" for f in readdir(src)
                  if endswith(f, ".jl") && !startswith(f, ".") && isfile(joinpath(src, f))])
  return sort!(files)
end

"The SHA-256 of the text of the \"<relpath>\\t<sha256>\\n\" lines of `files` (sorted by relpath)."
function source_sha256(files::Vector{String}, repo::AbstractString = REPO)
  issorted(files) && allunique(files) || throw(ArgumentError("the source files must be sorted and distinct"))
  io = IOBuffer()
  for f in files
    print(io, f, '\t', file_sha256(joinpath(repo, f)), '\n')
  end
  return sha256_hex(take!(io))
end

"The provenance every record of one run carries (see the header)."
function provenance(repo::AbstractString = REPO; t::Real = time())
  v = kernel_version()
  isnothing(v) && error("FpKernel has no version: is it loaded from its Project.toml?")
  commit, dirty = git_state(repo)
  files = source_files(repo)
  return Dict{String,Any}("generator" => "scripts/export_steenrod.jl", "fpkernel_version" => string(v),
                          "git_commit" => commit, "git_dirty" => dirty,
                          "source_sha256" => source_sha256(files, repo), "source_files" => files,
                          "julia_version" => string(VERSION), "date" => utc_date(t))
end

### the run

_letters(checks::Vector{String}) =
  join(c == "pass" ? "P" : c == "vacuous" ? "v" : c == "fail" ? "F" : "-" for c in checks)

"Gate one (space, p) and, if it passed, compute and write its record."
function compute_pair(P::PreparedComplex, cfg::Config, row::IndexRow, p::Int, out::String,
                      prov::Dict{String,Any})
  r = gate_row(P, cfg, row, p)
  checks = [string(c.status) for c in r.checks]
  failed(msg) = PairOutcome(row.stem, row.space, p, checks, "not written", -1, -1,
                            round(Int, 1000 * r.seconds), r.seconds, nothing, msg, RecordCheck[])
  passed(r) || return failed("gate: " * gate_message(r))
  try
    row.stem == record_stem(row.space) ||
      throw(ArgumentError("the index stem $(row.stem) is not record_stem($(repr(row.space))) = " *
                          record_stem(row.space)))
    details = RecordCheck[]
    rec = steenrod_record(r, p; provenance = prov, details = details)
    # what the record says is what is reported: the details are of the same checks
    Dict(c.name => c.status for c in details) == rec["checks"] ||
      error("internal error: the check details are not the record's checks")
    write_steenrod(out, row.stem, p, json_string(rec))
    ops = rec["operations"]
    return PairOutcome(row.stem, row.space, p, checks, rec["status"], length(ops),
                       count(e -> any(!=("0"), e["coefficients"]), ops), rec["cost"]["wall_ms"],
                       r.seconds, p == 2 ? rec["manifold"]["closed"] : nothing, "", details)
  catch err
    err isa InterruptException && rethrow()
    return failed("computation: " * sprint(showerror, err))
  end
end

"Write the `not computed` stub of a heavy space for one p."
function heavy_pair(row::IndexRow, p::Int, out::String, prov::Dict{String,Any})
  checks = fill("not_run", 4)
  try
    row.stem == record_stem(row.space) ||
      throw(ArgumentError("the index stem $(row.stem) is not record_stem($(repr(row.space))) = " *
                          record_stem(row.space)))
    write_steenrod(out, row.stem, p, json_string(heavy_stub_record(row.space, p; provenance = prov)))
    return PairOutcome(row.stem, row.space, p, checks, "not computed", -1, -1, -1, 0.0, nothing,
                       "heavy: the catalogue has no ring record, so there is no stored basis", RecordCheck[])
  catch err
    err isa InterruptException && rethrow()
    return PairOutcome(row.stem, row.space, p, checks, "not written", -1, -1, -1, 0.0, nothing,
                       "heavy stub: " * sprint(showerror, err), RecordCheck[])
  end
end

function run_compute(cfg::Config, todo::Vector{IndexRow}, out::String, prov::Dict{String,Any})
  computed_rows = filter(r -> r.has_ring_records, todo)
  if !isempty(computed_rows)
    # A discarded warm-up pair per prime, gate and record, so that compiling
    # them is charged to no pair (see run_gate). Nothing is written for it, and
    # a failure here is reported by the same pair in the loop.
    wrow = warmup_row(cfg.cache, computed_rows)
    warm = prepare_complex(joinpath(cfg.cache, "$(wrow.stem).txt"))
    for p in cfg.primes
      r = gate_row(warm, cfg, wrow, p)
      passed(r) || continue
      try
        steenrod_record(r, p; provenance = prov)
      catch err
        err isa InterruptException && rethrow()
      end
    end
  end
  outcomes = PairOutcome[]
  prep_seconds = 0.0
  w = length(string(length(todo)))
  for (k, row) in enumerate(todo)
    line = "[$(lpad(k, w))/$(length(todo))] $(rpad(row.stem, 40))"
    if row.has_ring_records
      P = prepare_complex(joinpath(cfg.cache, "$(row.stem).txt"))
      new = PairOutcome[]
      for p in cfg.primes
        o = compute_pair(P, cfg, row, p, out, prov)
        push!(new, o)
        line *= " F$p:" * _letters(o.checks) * (written(o) ? "" : "!") * (isempty(failed_checks(o)) ? "" : "x")
      end
      prep_seconds += P.read_seconds + P.parse_seconds
    else                               # heavy: select_compute_rows keeps no other kind
      new = [heavy_pair(row, p, out, prov) for p in cfg.primes]
      line *= all(written, new) ? " heavy: not-computed stubs" : " heavy: stub not written!"
    end
    append!(outcomes, new)
    println(line)
    for o in new
      written(o) || println("    FAIL p=$(o.p): ", o.message)
      for c in failed_checks(o)
        println("    CHECK FAILED p=$(o.p): ", record_check_summary(c))
      end
    end
    flush(stdout)
  end
  return outcomes, prep_seconds
end

function write_export_report(path::AbstractString, outcomes::Vector{PairOutcome})
  dir = dirname(abspath(path))
  isdir(dir) || mkpath(dir)
  io = IOBuffer()
  println(io, join(EXPORT_REPORT_HEADER, "\t"))
  for o in outcomes
    println(io, join(export_report_row(o), "\t"))
  end
  FpKernel._write_atomic(path, String(take!(io)))
  return path
end

const _RECORD_OR_TMP = r"^(\.)?([A-Za-z0-9_]+)\.F([0-9]+)\.steenrod\.json(\.tmp)?$"

"""
The files in `out` that this run should account for but did not write (see the
header), each with why: the records `<stem>.F<p>.steenrod.json` for the run's
primes (with `--only`, of its stems) that the run did not write, and the leftover
temporary files `.<stem>.F<p>.steenrod.json.tmp` of the same scope. Nothing is
removed; the caller lists them and exits 1.
"""
function unaccounted_files(out::String, cfg::Config, todo::Vector{IndexRow}, outcomes::Vector{PairOutcome})
  wrote = Set((o.stem, o.p) for o in outcomes if written(o))
  scope = Set(r.stem for r in todo)
  found = String[]
  for f in readdir(out)
    m = match(_RECORD_OR_TMP, f)
    isnothing(m) && continue
    dot, stem, pstr, tmp = m.captures
    isnothing(dot) == isnothing(tmp) || continue        # "<name>" or ".<name>.tmp" only
    p = tryparse(Int, pstr)
    (isnothing(p) || !(p in cfg.primes)) && continue
    isempty(cfg.only) || stem in scope || continue
    if !isnothing(tmp)
      push!(found, "$f: a temporary file left by a write that was interrupted")
    elseif !((stem, p) in wrote)
      push!(found, "$f: a record this run did not write" *
                   (stem in scope ? " (the pair failed)" :
                    " (no index row with ring records or the heavy mark has the stem $stem)"))
    end
  end
  return sort!(found)
end

# "checks: <pass> pass, <fail> fail, <na> not_applicable over <C> computed records", then a
# line per check name of the run's primes with its counts (see the header)
function summarize_checks(computed::Vector{PairOutcome}, primes::Vector{Int})
  all_checks = [c for o in computed for c in o.checks_run]
  n(s, cs) = count(c -> c.status == s, cs)
  println("  checks: $(n("pass", all_checks)) pass, $(n("fail", all_checks)) fail, " *
          "$(n("not_applicable", all_checks)) not_applicable over $(length(computed)) computed records")
  names = String[]
  2 in primes && append!(names, STEENROD_CHECK_NAMES_2)
  any(!=(2), primes) && append!(names, STEENROD_CHECK_NAMES_ODD)
  w = maximum(length, names; init = 0)
  for name in names
    cs = filter(c -> c.name == name, all_checks)
    println("    ", rpad(name * ":", w + 1), " $(n("pass", cs)) pass, $(n("fail", cs)) fail, ",
            "$(n("not_applicable", cs)) not_applicable")
  end
  return nothing
end

function summarize_compute(outcomes::Vector{PairOutcome}, wall::Float64, prep_seconds::Float64,
                           coverage::Vector{String}, unaccounted::Vector{String}, out::String,
                           primes::Vector{Int})
  computed = filter(computed_record, outcomes)
  stubs = filter(is_stub, outcomes)
  failed = filter(!written, outcomes)
  gated = filter(o -> o.checks[1] != "not_run", outcomes)
  gate_ok(o) = all(c -> c == "pass" || c == "vacuous", o.checks)
  println()
  println("  gate: $(length(gated)) (space, p) pairs, $(count(gate_ok, gated)) passed " *
          "($(count(o -> gate_ok(o) && o.checks[4] == "vacuous", gated)) with check 4 vacuous), " *
          "$(count(!gate_ok, gated)) failed")
  for p in sort!(unique([o.p for o in computed]))
    os = filter(o -> o.p == p, computed)
    println("  p = $p: $(length(os)) records, $(sum(o -> o.n_operations, os)) operations, " *
            "$(sum(o -> o.n_nonzero, os)) non-zero",
            p == 2 ? "; manifold: $(count(o -> o.closed === true, os)) closed, " *
                     "$(count(o -> o.closed === false, os)) not closed" : "")
  end
  summarize_checks(computed, primes)
  slow = sort(computed; by = o -> -o.wall_ms)[1:min(5, length(computed))]
  isempty(slow) ||
    println("  slowest pairs (gate + operations + checks, net of JIT compilation): ",
            join(("$(o.stem) p=$(o.p) $(o.wall_ms) ms" for o in slow), "; "))
  gate_s = sum(o -> o.gate_seconds, gated; init = 0.0)
  ops_s = sum(o -> o.wall_ms / 1000 - o.gate_seconds, computed; init = 0.0)
  println("  wall time $(round(wall; digits = 1)) s (facet reading and parsing " *
          "$(round(prep_seconds; digits = 1)) s, gate $(round(gate_s; digits = 1)) s, " *
          "operations and checks $(round(ops_s; digits = 1)) s)")
  if !isempty(failed)
    println("FAILED pairs (no record written):")
    for o in failed
      println("  ", o.stem, " (", o.space, ") p=", o.p, ": ", o.message)
    end
  end
  check_failed = filter(o -> !isempty(failed_checks(o)), computed)
  if !isempty(check_failed)
    println("CHECK FAILURES (the records are written, and say \"fail\" for these checks):")
    for o in check_failed, c in failed_checks(o)
      println("  ", o.stem, " (", o.space, ") p=", o.p, ": ", record_check_summary(c))
    end
  end
  if !isempty(coverage)
    println("COVERAGE problems (index vs records):")
    foreach(s -> println("  ", s), coverage)
  end
  if !isempty(unaccounted)
    println("FILES in $out that this run did not write (left as they are; they are not this run's records):")
    foreach(s -> println("  ", s), unaccounted)
  end
  return length(computed), length(stubs), length(failed), length(check_failed)
end

function compute(cfg::Config)
  t0 = time()
  out = resolve_out(cfg.out)              # before anything is read or created
  check_report(cfg; out = out)
  rows = read_index(joinpath(cfg.cache, "index.tsv"))
  todo, neither = select_compute_rows(rows, cfg.only)
  isempty(todo) && throw(UsageError("nothing to write: no selected index row has ring records or the heavy mark"))
  coverage = String[]
  if isempty(cfg.only)
    on_disk = ring_record_stems(cfg.records)
    indexed = Set(r.stem for r in todo if r.has_ring_records)
    for s in sort!(collect(setdiff(on_disk, indexed)))
      push!(coverage, "$s has ring records in $(cfg.records) but is not marked has_ring_records in the index")
    end
    for s in sort!(collect(setdiff(indexed, on_disk)))
      push!(coverage, "$s is marked has_ring_records in the index but has no ring record in $(cfg.records)")
    end
    for r in neither
      push!(coverage, "$(r.stem) ($(r.space)) has no ring records and is not marked heavy, so nothing is written for it")
    end
  end
  prov = provenance()
  nheavy = count(r -> !r.has_ring_records, todo)
  println("FpKernel $(kernel_version()) steenrod: $(length(todo) - nheavy) spaces with ring records",
          nheavy > 0 ? " and $nheavy heavy" : "", " x primes $(cfg.primes)")
  println("  cache $(cfg.cache)\n  records $(cfg.records)\n  out $out\n  report $(cfg.report)")
  println("  git $(prov["git_commit"])$(prov["git_dirty"] ? " (dirty)" : ""), source_sha256 ",
          first(prov["source_sha256"], 12), "..., date $(prov["date"])")
  println("  per pair: F<p>:<gate checks 1-4>, P pass, v vacuous, F fail, - skipped; ! marks a pair with no record, " *
          "x a record with a failed check (listed below it)")
  prepare_report(cfg.report)              # before --out is created: a bad report leaves nothing
  try
    mkpath(out)
  catch err
    (err isa SystemError || err isa Base.IOError) || rethrow()
    throw(UsageError("--out $(cfg.out) cannot be created: " * sprint(showerror, err)))
  end
  outcomes, prep = run_compute(cfg, todo, out, prov)
  unaccounted = unaccounted_files(out, cfg, todo, outcomes)
  ncomp, nstub, nfail, ncheck = summarize_compute(outcomes, time() - t0, prep, coverage, unaccounted, out,
                                                  cfg.primes)
  println("steenrod: $(ncomp + nstub) records written ($ncomp computed, $nstub not computed: heavy), " *
          "$nfail pairs failed")
  final_report(() -> write_export_report(cfg.report, outcomes), cfg.report, "the records written above")
  println("report written to $(cfg.report)")
  return nfail == 0 && ncheck == 0 && isempty(coverage) && isempty(unaccounted)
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
    cfg.mode == :gate_only ? gate_only(cfg) : compute(cfg)
  catch err
    (err isa UsageError || err isa ArgumentError || err isa SystemError || err isa Base.IOError) || rethrow()
    println(stderr, "error: ", sprint(showerror, err))
    return 2
  end
  return ok ? 0 : 1
end

# Run as a script, always. FpKernel's tests include this file to call `main` and
# `read_index` in-process; they define FPKERNEL_DRIVER_INCLUDED in the including
# module first, and nothing else turns `main` off.
isdefined(@__MODULE__, :FPKERNEL_DRIVER_INCLUDED) || exit(main(ARGS))
