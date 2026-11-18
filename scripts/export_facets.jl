#!/usr/bin/env julia
#=
Freeze the input complexes: write the canonical facet text of every space that
has ring records into the gitignored cache, checked against those records.

    julia --project=. scripts/export_facets.jl              # every entry with ring records
    julia --project=. scripts/export_facets.jl --only K3 --only "L(3,1)"
    julia --project=. scripts/export_facets.jl --out /tmp/canonical
    julia --project=. scripts/export_facets.jl --records records

For each catalogue entry, heavy ones included, whose seven ring records
`<stem>.{Z,Q,F2,F3,F5,F7,F11}.json` are all present, this runs `build(e)` and
writes `canonical_form(K)` byte for byte, with no trailing newline, to
`cache/canonical/<stem>.txt`, where `<stem>` is `record_prefix(name)` without
its trailing dot. That text is exactly what `facets_sha256` hashes and what
`_pinned` reads, so code that does not load OSCAR (FpKernel/) starts from the
very complexes the records were computed from.

A text is written only once its SHA-256 equals the `facets_sha256` of all seven
ring records, and the written file is read back and hashed again. A mismatch, a
failed build or an unreadable record is reported with the stem and the expected
and observed hashes; every entry is still tried, and the script exits non-zero
at the end. Nothing is deleted: a file from an earlier run stays until a later
run replaces it with a verified text.

It also writes `cache/canonical/index.tsv`, one row per catalogue entry in
catalogue order: `space, stem, heavy, has_ring_records, facets_sha256`. The
hash column is read off the files on disk when the index is written -- the
SHA-256 of `<stem>.txt` when that file matches all seven ring records, empty
otherwise -- so a `--only` run still leaves a truthful row for every entry.

These files are facet lists, and this repository redistributes no
triangulations: `cache/` is gitignored, and `--out` refuses a directory inside
the repository but outside `cache/`. See docs/PROVENANCE.md.
=#

using Oscar
include(joinpath(@__DIR__, "..", "src", "CohomologyTables.jl"))
using .CohomologyTables
import SHA

const REPO = dirname(@__DIR__)

# The seven ring records of a space, by the coefficient tag `record_filename`
# gives them. The homology records (`<stem>.homology.<tag>.json`) are not read.
const RING_TAGS = ["Z", "Q", "F2", "F3", "F5", "F7", "F11"]

const INDEX_HEADER = ["space", "stem", "heavy", "has_ring_records", "facets_sha256"]

# The main environment has no JSON reader. The records come from the writer in
# src/records.jl, one key per line; a ring record holds this key exactly once,
# in its `complex` block, and anything else is treated as an error.
const FACETS_KEY = r"\"facets_sha256\":\s*\"([^\"]*)\""

sha256_hex(x) = bytes2hex(SHA.sha256(x))

"`record_prefix(name)` without its trailing dot, e.g. `RP_2_<8 hex>`."
function record_stem(name::AbstractString)
  p = record_prefix(name)
  endswith(p, ".") || error("record_prefix($(repr(name))) = $(repr(p)) does not end in a dot")
  return String(chop(p))
end

ring_record_paths(recdir, stem) = [joinpath(recdir, "$stem.$tag.json") for tag in RING_TAGS]

"The `facets_sha256` of each ring record, in `RING_TAGS` order; throws on anything malformed."
function recorded_hashes(paths)
  return map(paths) do p
    ms = collect(eachmatch(FACETS_KEY, read(p, String)))
    length(ms) == 1 ||
      error("$(basename(p)) has $(length(ms)) facets_sha256 keys, expected exactly 1")
    h = String(ms[1].captures[1])
    occursin(r"^[0-9a-f]{64}$", h) ||
      error("$(basename(p)) has a malformed facets_sha256 $(repr(h))")
    h
  end
end

function parse_args(args)
  out, records, only = joinpath(REPO, "cache", "canonical"), joinpath(REPO, "records"), String[]
  i = 1
  while i <= length(args)
    flag = args[i]
    flag in ("--only", "--out", "--records") ||
      error("unrecognised argument $(repr(flag)); see the header of scripts/export_facets.jl")
    i < length(args) || error("$flag needs a value")
    if flag == "--only"
      push!(only, args[i + 1])
    elseif flag == "--out"
      out = args[i + 1]
    else
      records = args[i + 1]
    end
    i += 2
  end
  return normpath(abspath(out)), normpath(abspath(records)), only
end

"Refuse an output directory inside the repository but outside its gitignored cache/."
function check_outdir(outdir)
  under(dir, root) = startswith(rstrip(dir, '/') * "/", rstrip(root, '/') * "/")
  under(outdir, REPO) && !under(outdir, joinpath(REPO, "cache")) && error(
    "--out $outdir is inside the repository but outside cache/, where facet lists " *
    "could be committed; use a directory under cache/ or outside the repository")
  return nothing
end

function main(args)
  started = time()
  outdir, recdir, only = parse_args(args)
  check_outdir(outdir)
  isdir(recdir) || error("no records directory at $recdir")
  entries = catalogue(; heavy = true)
  unknown = setdiff(only, [e.name for e in entries])
  isempty(unknown) ||
    error("not in the catalogue: $(join(repr.(unknown), ", ")); see catalogue_names()")
  todo = isempty(only) ? entries : filter(e -> e.name in only, entries)
  mkpath(outdir)
  println("canonical facet text for $(length(todo)) catalogue entries -> $outdir")
  println("ring records from $recdir; $(sage_version())")

  failures = String[]
  with_rings, exported, verified = 0, 0, 0
  for e in todo
    flush(stdout)
    stem = record_stem(e.name)
    paths = ring_record_paths(recdir, stem)
    present = isfile.(paths)
    if !all(present)
      # A space has all seven ring records or none; anything in between means
      # the records directory is not what the catalogue expects.
      if any(present)
        push!(failures, "$(e.name) [$stem]: only some ring records exist; missing " *
                        join(basename.(paths[.!present]), ", "))
        println("  PARTIAL   ", e.name)
      else
        println("  no rings  ", e.name)
      end
      continue
    end
    with_rings += 1
    t = time()
    want = try
      recorded_hashes(paths)
    catch err
      push!(failures, "$(e.name) [$stem]: unreadable ring record -- $(sprint(showerror, err))")
      println("  BAD REC   ", e.name)
      continue
    end
    text = try
      canonical_form(build(e))
    catch err
      push!(failures, "$(e.name) [$stem]: could not build -- $(sprint(showerror, err))")
      println("  FAILED    ", e.name)
      continue
    end
    got = sha256_hex(text)
    if any(!=(got), want)
      expected = ["$h ($(join([tag for (tag, w) in zip(RING_TAGS, want) if w == h], ",")))"
                  for h in unique(want)]
      push!(failures, "$(e.name) [$stem]: facets_sha256 mismatch -- observed $got, " *
                      "expected $(join(expected, "; "))")
      println("  MISMATCH  ", e.name)
      continue
    end
    verified += 1
    path = joinpath(outdir, "$stem.txt")
    try
      CohomologyTables._write_atomic(path, text)
      on_disk = sha256_hex(read(path))
      on_disk == got || error("the file on disk hashes to $on_disk, not $got")
    catch err
      push!(failures, "$(e.name) [$stem]: could not write $path -- $(sprint(showerror, err))")
      println("  BAD WRITE ", e.name)
      continue
    end
    exported += 1
    println("  ok        ", rpad(e.name, 30), " ", stem, ".txt  ",
            round(time() - t; digits = 1), " s")
  end
  flush(stdout)

  # The index covers the whole catalogue whatever `--only` said, and is read
  # off the files on disk, each checked against its ring records again.
  rows = Vector{String}[]
  for e in entries
    stem = record_stem(e.name)
    paths = ring_record_paths(recdir, stem)
    has = all(isfile, paths)
    file = joinpath(outdir, "$stem.txt")
    listed = ""
    if isfile(file)
      got = sha256_hex(read(file))
      want = has ? (try recorded_hashes(paths) catch; String[] end) : String[]
      if !isempty(want) && all(==(got), want)
        listed = got
      else
        push!(failures, "$(e.name) [$stem]: $file is present but " *
              (has ? "does not match all seven ring records" : "the entry has no ring records") *
              " (left in place, not indexed)")
      end
    end
    push!(rows, [e.name, stem, string(e.heavy), string(has), listed])
  end
  for r in rows, f in r
    occursin(r"[\t\r\n]", f) && error("index field $(repr(f)) contains a tab or newline")
  end
  index = joinpath(outdir, "index.tsv")
  CohomologyTables._write_atomic(index, join(join.(vcat([INDEX_HEADER], rows), "\t") .* "\n"))
  known = Set(r[2] * ".txt" for r in rows)
  stray = sort!([f for f in readdir(outdir) if endswith(f, ".txt") && !(f in known)])

  println()
  println("entries    ", length(todo),
          length(todo) == length(entries) ? "" : " of $(length(entries)) (--only)",
          ", $with_rings with ring records")
  println("exported   ", exported)
  println("verified   ", verified, " (SHA-256 equal to facets_sha256 in all seven ring records)")
  println("failures   ", length(failures))
  println("index      ", index, ": ", length(rows), " rows, ",
          count(r -> !isempty(r[5]), rows), " with a verified file")
  println("wall time  ", round(time() - started; digits = 1), " s")
  isempty(stray) || println("note: $(length(stray)) .txt file(s) in $outdir match no catalogue ",
                            "entry: ", join(stray, ", "))
  if !isempty(failures)
    println("\n$(length(failures)) failure(s):")
    for f in failures
      println("  ", f)
    end
    exit(1)
  end
end

main(ARGS)
