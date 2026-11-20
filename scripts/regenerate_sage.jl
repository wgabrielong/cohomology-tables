#!/usr/bin/env julia
#=
Rebuild every Sage-sourced complex named in records/MANIFEST.tsv and verify it
against the hash recorded there.

    julia scripts/regenerate_sage.jl
    julia scripts/regenerate_sage.jl --manifest records/MANIFEST.tsv

Sage's example definitions and vertex labellings can change between releases, so
the recorded version string is load-bearing. A version difference is reported;
a hash mismatch is a hard failure, not a warning -- the record was computed from
a different complex than the one your Sage just built.

A pinned entry (its `file` names the pin, as for the nine SurfaceOfGenus
surfaces) is built under the PYTHONHASHSEED that PIN_SEEDS records for its pin,
under which SageMath 10.3, on its Python 3.11, reproduces the pin exactly, and
must match its hash like any other. The exception is an entry marked not
reproducible: for it, a hash mismatch falls back to comparing the f-vector and
the integral homology, and a difference there is still a hard failure.

Sage library code is GPL-2.0-or-later. This repository invokes the constructors
and does not copy any facet list out of Sage; see docs/PROVENANCE.md.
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

"""
For an entry marked not reproducible, whose complex a fresh Sage build need not
reproduce, compare the f-vector and the integral homology against the manifest.
Every complex SurfaceOfGenus has returned for a given surface shares both, so a
difference here is a real failure: Sage is now building a different space, if
the homology differs, or else a triangulation with an f-vector that no earlier
build had.

Read from the manifest rather than by scanning `records/`: a space has more than
one record (a ring record per coefficient ring, and a homology record per ring),
so picking one by filename prefix was ambiguous.
"""
function check_invariants(K, row)
  want_f = get(row, "f_vector", "")
  isempty(want_f) && return (false, "no recorded f-vector")
  join(collect(Int, f_vector(K)), ",") == want_f || return (false, "f-vector differs")
  want_h = get(row, "integral_homology", "")
  isempty(want_h) && return (true, "f-vector matches; no recorded homology")
  join(integral_homology_symbols(K), ",") == want_h ||
    return (false, "integral homology differs")
  return (true, "f-vector and homology match")
end

function main(args)
  i = findfirst(==("--manifest"), args)
  path = isnothing(i) ? joinpath(@__DIR__, "..", "records", "MANIFEST.tsv") : args[i + 1]
  isfile(path) || error("no manifest at $path -- run scripts/export_records.jl first")
  sage_available() || error("no working Sage at `$(get(ENV, "SAGE", "sage"))` (set SAGE to override)")
  here = sage_version()
  rows = filter(r -> r["kind"] == "sage", read_manifest(path))
  println("verifying $(length(rows)) Sage models with: $here")
  ok, bad, drift = 0, String[], String[]
  for r in rows
    name, want = r["space"], r["facets_sha256"]
    r["sage_version"] == here || push!(drift, "$name recorded under $(r["sage_version"])")
    pin = get(r, "file", "")
    try
      seed = isempty(pin) ? nothing : PIN_SEEDS[pin]
      under = isnothing(seed) ? "" : " under PYTHONHASHSEED=$seed"
      K = sage(r["call"]; seed)
      got = facets_sha256(K)
      if got == want
        ok += 1
        println("  ok        ", rpad(name, 24), "simplicial_complexes.", r["call"], under)
      elseif get(r, "reproducible", "true") == "false"
        # This constructor's output can change between processes: check the
        # f-vector and the homology instead, and still fail if those differ.
        inv_ok, why = check_invariants(K, r)
        inv_ok ? (ok += 1) : push!(bad, "$name: $why")
        println(inv_ok ? "  ok (inv)  " : "  MISMATCH  ", rpad(name, 24),
                inv_ok ? "not reproducible; $why" : why)
      else
        push!(bad, "$name (simplicial_complexes.$(r["call"])$under): expected $want, got $got" *
                   (isnothing(seed) ? "" : "; the seed was found for SageMath 10.3 on Python 3.11"))
        println("  MISMATCH  ", name)
      end
    catch err
      push!(bad, "$name: $(sprint(showerror, err))")
      println("  FAILED    ", name)
    end
    flush(stdout)
  end
  println("\n$ok verified, $(length(bad)) failed")
  if !isempty(drift)
    println("$(length(drift)) recorded under a different Sage version:")
    for d in drift
      println("  ", d)
    end
  end
  if !isempty(bad)
    for b in bad
      println("  ", b)
    end
    error("Sage regeneration failed -- the recorded complexes are not what this " *
          "Sage builds; do not trust the affected records")
  end
end

main(ARGS)
