#!/usr/bin/env julia
#=
Rebuild the pinned facet lists of the nine SurfaceOfGenus entries with Sage, and
write the ones missing from cache_dir().

    julia scripts/rebuild_pins.jl
    julia scripts/rebuild_pins.jl --manifest records/MANIFEST.tsv

Each pinned row of the manifest (a Sage row whose `file` names a pin) is built
by rebuild_pin, under the PYTHONHASHSEED that PIN_SEEDS records for its pin, and
the build's canonical form must hash to the row's facets_sha256. A missing pin
is then written, as that canonical form with no trailing newline. A pin already
there is compared with the build and never overwritten. Any mismatch is a hard
failure. The seeds reproduce the pins with SageMath 10.3 on its Python 3.11;
another Sage or Python version may build differently, and then this script
fails rather than write a wrong pin.

The pins are facet lists that Sage's GPL-2.0-or-later library produces. They
stay in the local cache, outside the repository; see docs/PROVENANCE.md.
=#

using Oscar
include(joinpath(@__DIR__, "..", "src", "CohomologyTables.jl"))
using .CohomologyTables

function read_manifest(path)
  lines = readlines(path)
  isempty(lines) && error("empty manifest: $path")
  header = split(lines[1], '\t')
  return [Dict(zip(header, split(l, '\t'))) for l in lines[2:end] if !isempty(strip(l))]
end

function main(args)
  i = findfirst(==("--manifest"), args)
  path = isnothing(i) ? joinpath(@__DIR__, "..", "records", "MANIFEST.tsv") : args[i + 1]
  isfile(path) || error("no manifest at $path -- run scripts/export_records.jl first")
  sage_available() || error("no working Sage at `$(get(ENV, "SAGE", "sage"))` (set SAGE to override)")
  rows = filter(r -> r["kind"] == "sage" && !isempty(get(r, "file", "")), read_manifest(path))
  println("rebuilding $(length(rows)) pins into $(cache_dir()) with: $(sage_version())")
  written, kept, bad = 0, 0, String[]
  for r in rows
    name, file, want = r["space"], r["file"], r["facets_sha256"]
    try
      e = find_space(name)
      e.recipe.file == file ||
        error("the manifest names $file for $name, the catalogue $(e.recipe.file)")
      K = rebuild_pin(e)
      got = facets_sha256(K)
      if got != want
        push!(bad, "$name: PYTHONHASHSEED=$(PIN_SEEDS[file]) built $got; the manifest has $want")
        println("  MISMATCH  ", name)
        continue
      end
      text = canonical_form(K)
      dest = joinpath(cache_dir(), file)
      if ispath(dest) || islink(dest)
        if isfile(dest) && rstrip(read(dest, String), '\n') == text
          kept += 1
          println("  ok        ", rpad(name, 10), file, " (already there)")
        else
          push!(bad, "$name: $dest is not the rebuilt pin; it was left as it is")
          println("  DIFFERS   ", name)
        end
      else
        tmp = dest * ".tmp"
        try
          write(tmp, text)
          mv(tmp, dest)
        finally
          rm(tmp; force = true)
        end
        written += 1
        println("  written   ", rpad(name, 10), file)
      end
    catch err
      push!(bad, "$name: $(sprint(showerror, err))")
      println("  FAILED    ", name)
    end
    flush(stdout)
  end
  println("\n$written written, $kept already there, $(length(bad)) failed")
  if !isempty(bad)
    for b in bad
      println("  ", b)
    end
    error("pin rebuild failed -- no existing pin was overwritten")
  end
end

main(ARGS)
